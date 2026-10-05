/*
 * gzip2 — FASTQ-aware compressor / decompressor
 *
 * Compress:   gzip2 [options] input.fastq        -> input.fastq.gz2
 * Decompress: gzip2 -d input.fastq.gz2           -> input.fastq
 * Stream:     gzip2 -c input.fastq.gz2           -> stdout
 *
 * Internally: FASTQ -> FASTR (binary, header-compressed, AUTO encoding) -> gzip
 * Compression is fused inside toFASTR: each worker thread converts its chunk to
 * FASTR AND gzip-deflates that chunk, and the ordered writer merges the
 * compressed blocks in original order into one standard gzip stream. No temp
 * file, no separate gzip stage, no pipe; the same --threads count drives the
 * whole pipeline. The .gz2 file is a single standard gzip stream (readable by
 * gunzip); the payload is FASTR binary and the gzip COMMENT records parameters.
 *
 * Usage:
 *   gzip2 [--mode INT] [--seq_type STR] [--level INT] [--threads INT]
 *         [--keep] [--force] [-o OUT] input.fastq
 *   gzip2 -d [--threads INT] [--keep] [--force] [-o OUT] input.fastq.gz2
 *   gzip2 -c [--threads INT] input.fastq.gz2
 *   gzip2 -l input.fastq.gz2
 *   gzip2 --bench input.fastq   (run compress+decompress benchmark vs plain gzip)
 */
#ifndef _GNU_SOURCE
#  define _GNU_SOURCE
#endif
#ifndef _FILE_OFFSET_BITS
#  define _FILE_OFFSET_BITS 64
#endif
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <unistd.h>
#include <fcntl.h>
#include <sys/stat.h>
#include <sys/wait.h>
#include <sys/time.h>
#include <errno.h>
#include <zlib.h>
#include <time.h>
#include <libgen.h>
#include <pthread.h>

#define GZIP2_VERSION    "1.2.0"
#define GZIP2_EXT        ".gz2"
#define CHUNK_IN         (256 * 1024)   /* 256 KB I/O chunk for pipe reads    */
#define CHUNK_Z          (256 * 1024)   /* 256 KB zlib output buffer          */
#define DEFAULT_LEVEL    6
#define DEFAULT_MODE     2
#define DEFAULT_SEQ_TYPE "illumina"
#define DEFAULT_THREADS  0              /* 0 = auto                            */

/* ── helpers ──────────────────────────────────────────────────────────────── */
static double now_sec(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + ts.tv_nsec * 1e-9;
}

static int64_t file_size(const char *path)
{
    struct stat st;
    return (stat(path, &st) == 0) ? (int64_t)st.st_size : -1;
}

/* Resolve toFASTR/toFASTQ path: same directory as this binary first, then PATH. */
static int find_tool(const char *self_path, const char *tool_name,
                     char *out, size_t outsz)
{
    /* Try directory of self first */
    char tmp[4096];
    snprintf(tmp, sizeof(tmp), "%s", self_path);
    char *dir = dirname(tmp);
    snprintf(out, outsz, "%s/%s", dir, tool_name);
    if (access(out, X_OK) == 0) return 0;

    /* Fall back to PATH */
    snprintf(out, outsz, "%s", tool_name);
    return 0;   /* execvp will search PATH */
}

/* ── gzip stream reader ───────────────────────────────────────────────────── */
typedef struct {
    FILE    *infile;
    z_stream zs;
    uint8_t *inbuf;
    uint8_t *outbuf;
    int      initialised;
    int      eof;
} GzipReader;

static int gzip_reader_init(GzipReader *gr, FILE *infile)
{
    memset(gr, 0, sizeof(*gr));
    gr->infile  = infile;
    gr->inbuf   = (uint8_t *)malloc(CHUNK_IN);
    gr->outbuf  = (uint8_t *)malloc(CHUNK_Z);
    if (!gr->inbuf || !gr->outbuf) return -1;

    /* Skip the gzip header (ID1 ID2 CM FLG MTIME XFL OS) and optional fields */
    uint8_t id[2];
    if (fread(id, 1, 2, infile) != 2 || id[0] != 0x1F || id[1] != 0x8B) {
        fprintf(stderr, "gzip2: not a gzip file\n");
        return -1;
    }
    uint8_t cm, flg;
    fread(&cm, 1, 1, infile);
    fread(&flg, 1, 1, infile);
    /* skip MTIME(4) + XFL(1) + OS(1) */
    fseeko(infile, 6, SEEK_CUR);
    /* FEXTRA */
    if (flg & 0x04) {
        uint16_t xlen;
        fread(&xlen, 2, 1, infile);
        fseeko(infile, xlen, SEEK_CUR);
    }
    /* FNAME */
    if (flg & 0x08) { while (fgetc(infile) != 0 && !feof(infile)); }
    /* FCOMMENT */
    if (flg & 0x10) { while (fgetc(infile) != 0 && !feof(infile)); }
    /* FHCRC */
    if (flg & 0x02) fseeko(infile, 2, SEEK_CUR);

    gr->zs.zalloc = Z_NULL;
    gr->zs.zfree  = Z_NULL;
    gr->zs.opaque = Z_NULL;
    gr->zs.avail_in = 0;
    gr->zs.next_in  = Z_NULL;
    if (inflateInit2(&gr->zs, -15) != Z_OK) return -1;
    gr->initialised = 1;
    return 0;
}

/* Read up to 'want' bytes of decompressed data. Returns bytes read, 0=EOF, -1=err. */
static ssize_t gzip_reader_read(GzipReader *gr, uint8_t *dest, size_t want)
{
    if (!gr->initialised || gr->eof) return 0;
    gr->zs.next_out  = dest;
    gr->zs.avail_out = (uInt)want;
    while (gr->zs.avail_out > 0) {
        if (gr->zs.avail_in == 0) {
            size_t n = fread(gr->inbuf, 1, CHUNK_IN, gr->infile);
            if (n == 0) { gr->eof = 1; break; }
            gr->zs.avail_in = (uInt)n;
            gr->zs.next_in  = gr->inbuf;
        }
        int ret = inflate(&gr->zs, Z_NO_FLUSH);
        if (ret == Z_STREAM_END) { gr->eof = 1; break; }
        if (ret != Z_OK && ret != Z_BUF_ERROR) return -1;
    }
    return (ssize_t)(want - gr->zs.avail_out);
}

static void gzip_reader_free(GzipReader *gr)
{
    if (gr->initialised) inflateEnd(&gr->zs);
    free(gr->inbuf);
    free(gr->outbuf);
}

/* ── compress: FASTQ -> toFASTR (--gzip) -> .gz2 ────────────────────────────
 * toFASTR converts AND gzip-compresses each chunk inside its own worker
 * thread, then merges the compressed blocks in original chunk order into one
 * standard gzip stream. No temp file, no separate gzip stage, no pipe — the
 * conversion and compression are fused and fully parallel. The same --threads
 * count drives the whole pipeline. ──────────────────────────────────────── */
static int do_compress(const char *self_path, const char *input_path,
                       const char *output_path, int mode,
                       const char *seq_type, int level, int threads,
                       int keep, int verbose)
{
    char toFASTR_path[4096];
    find_tool(self_path, "toFASTR", toFASTR_path, sizeof(toFASTR_path));

    int nthreads = threads > 0 ? threads : (int)sysconf(_SC_NPROCESSORS_ONLN);
    if (nthreads < 1) nthreads = 1;

    char mode_str[8], threads_str[8], level_str[8];
    snprintf(mode_str,    sizeof mode_str,    "%d", mode);
    snprintf(threads_str, sizeof threads_str, "%d", nthreads);
    snprintf(level_str,   sizeof level_str,   "%d", level);

    char comment[256];
    snprintf(comment, sizeof comment,
             "FASTR:mode=%d:seq_type=%s:encoding=auto:version=%s",
             mode, seq_type, GZIP2_VERSION);

    const char *args[] = {
        toFASTR_path, input_path, output_path,
        "--mode", mode_str,
        "--seq_type", seq_type,
        "--encoding", "auto",
        "--threads", threads_str,
        "--gzip", "--gzip_level", level_str,
        "--gzip_comment", comment,
        NULL
    };

    double t0 = now_sec();
    pid_t pid = fork();
    if (pid < 0) { perror("fork"); return 1; }
    if (pid == 0) {
        if (!verbose) {
            int devnull = open("/dev/null", O_WRONLY);
            if (devnull >= 0) { dup2(devnull, STDERR_FILENO); close(devnull); }
        }
        execvp(toFASTR_path, (char *const *)args);
        _exit(127);
    }
    int status; waitpid(pid, &status, 0);
    int exit_code = WIFEXITED(status) ? WEXITSTATUS(status) : 1;
    if (exit_code != 0) {
        fprintf(stderr, "gzip2: toFASTR failed (exit %d)\n", exit_code);
        unlink(output_path);
        return 1;
    }

    if (verbose) {
        int64_t in_sz  = file_size(input_path);
        int64_t out_sz = file_size(output_path);
        fprintf(stderr, "gzip2: %s -> %s  (%.1f MB -> %.1f MB, ratio %.2fx, %d threads, %.2fs)\n",
                input_path, output_path,
                (double)in_sz/(1024*1024), (double)out_sz/(1024*1024),
                (double)in_sz/(double)(out_sz>0?out_sz:1), nthreads, now_sec()-t0);
    }
    if (!keep) unlink(input_path);
    return 0;
}

/* ── decompress: .gz2 -> inflate -> FASTR temp -> toFASTQ -> FASTQ ───────── */
static int do_decompress(const char *self_path, const char *input_path,
                         const char *output_path, int use_stdout,
                         int threads, int keep, int verbose)
{
    char toFASTQ_path[4096];
    find_tool(self_path, "toFASTQ", toFASTQ_path, sizeof(toFASTQ_path));

    FILE *infile = fopen(input_path, "rb");
    if (!infile) {
        fprintf(stderr, "gzip2: cannot open %s: %s\n", input_path, strerror(errno));
        return 1;
    }

    GzipReader gr;
    if (gzip_reader_init(&gr, infile) != 0) {
        fprintf(stderr, "gzip2: failed to read gzip header from %s\n", input_path);
        fclose(infile);
        return 1;
    }

    /* Write decompressed FASTR to a pipe; toFASTQ reads from the other end.
     * toFASTQ needs a seekable file (for metadata parsing) — we write to a
     * temporary file first, then run toFASTQ on it. */
    char tmpfile[4096];
    snprintf(tmpfile, sizeof(tmpfile), "%s.fastr_tmp_%d", input_path, (int)getpid());

    FILE *tf = fopen(tmpfile, "wb");
    if (!tf) {
        fprintf(stderr, "gzip2: cannot create temp file %s: %s\n",
                tmpfile, strerror(errno));
        gzip_reader_free(&gr);
        fclose(infile);
        return 1;
    }

    uint8_t *buf = (uint8_t *)malloc(CHUNK_IN);
    ssize_t  n;
    while ((n = gzip_reader_read(&gr, buf, CHUNK_IN)) > 0)
        fwrite(buf, 1, (size_t)n, tf);
    free(buf);
    fclose(tf);
    gzip_reader_free(&gr);
    fclose(infile);

    /* Run toFASTQ on the temp FASTR file */
    char threads_str[8];
    snprintf(threads_str, sizeof(threads_str), "%d", threads > 0 ? threads : 1);

    const char *out_arg = use_stdout ? "-" : output_path;
    const char *args[] = {
        toFASTQ_path, tmpfile, out_arg,
        "--threads", threads_str,
        NULL
    };

    pid_t pid = fork();
    if (pid < 0) { perror("fork"); unlink(tmpfile); return 1; }

    if (pid == 0) {
        int devnull = open("/dev/null", O_WRONLY);
        if (devnull >= 0) { dup2(devnull, STDERR_FILENO); close(devnull); }
        execvp(toFASTQ_path, (char *const *)args);
        _exit(127);
    }

    int status;
    waitpid(pid, &status, 0);
    unlink(tmpfile);

    int exit_code = WIFEXITED(status) ? WEXITSTATUS(status) : 1;
    if (exit_code != 0) {
        fprintf(stderr, "gzip2: toFASTQ failed (exit %d)\n", exit_code);
        return 1;
    }

    if (!keep) unlink(input_path);
    if (verbose)
        fprintf(stderr, "gzip2: %s -> %s\n", input_path,
                use_stdout ? "(stdout)" : output_path);
    return 0;
}

/* ── list / inspect ──────────────────────────────────────────────────────── */
static void do_list(const char *path)
{
    FILE *f = fopen(path, "rb");
    if (!f) { fprintf(stderr, "gzip2: cannot open %s\n", path); return; }

    uint8_t id[2];
    fread(id, 1, 2, f);
    if (id[0] != 0x1F || id[1] != 0x8B) {
        fprintf(stderr, "gzip2: %s is not a gzip file\n", path);
        fclose(f); return;
    }
    uint8_t cm, flg;
    fread(&cm, 1, 1, f);
    fread(&flg, 1, 1, f);

    uint32_t mtime;
    fread(&mtime, 4, 1, f);
    fseeko(f, 2, SEEK_CUR);  /* XFL + OS */

    if (flg & 0x04) { uint16_t x; fread(&x, 2, 1, f); fseeko(f, x, SEEK_CUR); }
    char fname[512] = "";
    if (flg & 0x08) { int c, i=0; while ((c=fgetc(f))>0 && i<(int)sizeof(fname)-1) fname[i++]=c; fname[i]=0; }
    char comment[512] = "";
    if (flg & 0x10) { int c, i=0; while ((c=fgetc(f))>0 && i<(int)sizeof(comment)-1) comment[i++]=c; comment[i]=0; }

    int64_t fsz = file_size(path);
    printf("File:    %s\n", path);
    printf("Size:    %.2f MB\n", (double)fsz / (1024*1024));
    if (fname[0])    printf("Name:    %s\n", fname);
    if (comment[0])  printf("Comment: %s\n", comment);
    fclose(f);
}

/* ── benchmark ───────────────────────────────────────────────────────────── */
static void do_bench(const char *self_path, const char *fastq_path,
                     int mode, const char *seq_type, int threads)
{
    int64_t orig_size = file_size(fastq_path);
    printf("=== gzip2 benchmark ===\n");
    printf("Input: %s  (%.1f MB)\n\n", fastq_path, (double)orig_size/(1024*1024));

    /* ── gzip2 compress ─────────────────────────────────────────────── */
    char gz2_path[4096];
    snprintf(gz2_path, sizeof(gz2_path), "%s.gz2", fastq_path);

    double t0 = now_sec();
    do_compress(self_path, fastq_path, gz2_path, mode, seq_type, 6, threads, 1, 0);
    double t_gz2_enc = now_sec() - t0;
    int64_t gz2_size = file_size(gz2_path);

    /* ── plain gzip compress ────────────────────────────────────────── */
    char gz_path[4096];
    snprintf(gz_path, sizeof(gz_path), "%s.gz", fastq_path);

    t0 = now_sec();
    char gz_cmd[4096];
    snprintf(gz_cmd, sizeof(gz_cmd), "gzip -6 -k -f \"%s\" -c > \"%s\"", fastq_path, gz_path);
    system(gz_cmd);
    double t_gz_enc = now_sec() - t0;
    int64_t gz_size = file_size(gz_path);

    printf("COMPRESSION:\n");
    printf("  gzip2: %.3fs  %.1f MB  ratio %.2fx\n",
           t_gz2_enc, (double)gz2_size/(1024*1024), (double)orig_size/gz2_size);
    printf("  gzip:  %.3fs  %.1f MB  ratio %.2fx\n",
           t_gz_enc,  (double)gz_size/(1024*1024),  (double)orig_size/gz_size);
    printf("  gzip2 is %.1f%% smaller than gzip, %.1fx faster to compress\n\n",
           (1.0 - (double)gz2_size/gz_size)*100.0, t_gz_enc/t_gz2_enc);

    /* ── gzip2 decompress ───────────────────────────────────────────── */
    char out_gz2[4096], out_gz[4096];
    snprintf(out_gz2, sizeof(out_gz2), "%s.from_gz2.fastq", fastq_path);
    snprintf(out_gz,  sizeof(out_gz),  "%s.from_gz.fastq",  fastq_path);

    t0 = now_sec();
    do_decompress(self_path, gz2_path, out_gz2, 0, threads, 1, 0);
    double t_gz2_dec = now_sec() - t0;

    t0 = now_sec();
    char gunzip_cmd[4096];
    snprintf(gunzip_cmd, sizeof(gunzip_cmd), "gzip -d -k -f \"%s\" -c > \"%s\"",
             gz_path, out_gz);
    system(gunzip_cmd);
    double t_gz_dec = now_sec() - t0;

    printf("DECOMPRESSION:\n");
    printf("  gzip2: %.3fs\n", t_gz2_dec);
    printf("  gzip:  %.3fs\n", t_gz_dec);
    printf("  gzip2 decompression is %.1fx %s than gzip\n\n",
           t_gz_dec > t_gz2_dec ? t_gz_dec/t_gz2_dec : t_gz2_dec/t_gz_dec,
           t_gz_dec > t_gz2_dec ? "faster" : "slower");

    /* ── correctness check ──────────────────────────────────────────── */
    char diff_cmd[4096];
    snprintf(diff_cmd, sizeof(diff_cmd), "diff \"%s\" \"%s\" > /dev/null 2>&1",
             fastq_path, out_gz2);
    int match = system(diff_cmd) == 0;
    printf("CORRECTNESS: gzip2 output %s original FASTQ\n\n",
           match ? "matches" : "DIFFERS FROM");

    /* Cleanup */
    unlink(gz2_path); unlink(gz_path);
    unlink(out_gz2);  unlink(out_gz);
}

/* ── output path helpers ─────────────────────────────────────────────────── */
static void make_compress_path(const char *input, char *out, size_t outsz)
{
    snprintf(out, outsz, "%s%s", input, GZIP2_EXT);
}

static void make_decompress_path(const char *input, char *out, size_t outsz)
{
    size_t len = strlen(input);
    size_t extlen = strlen(GZIP2_EXT);
    if (len > extlen && strcmp(input + len - extlen, GZIP2_EXT) == 0) {
        snprintf(out, outsz, "%.*s", (int)(len - extlen), input);
    } else {
        snprintf(out, outsz, "%s.fastq", input);
    }
}

/* ── usage ───────────────────────────────────────────────────────────────── */
static void usage(const char *prog)
{
    fprintf(stderr,
        "Usage: %s [options] input\n"
        "\n"
        "  input.fastq   -> compress to input.fastq.gz2\n"
        "  input.gz2     -> decompress to input.fastq  (use -d)\n"
        "\n"
        "MODES:\n"
        "  (default)           Compress FASTQ to .gz2\n"
        "  -d / --decompress   Decompress .gz2 to FASTQ\n"
        "  -c / --stdout       Decompress to stdout\n"
        "  -l / --list         Show .gz2 file information\n"
        "  --bench FILE        Benchmark gzip2 vs gzip on FILE\n"
        "\n"
        "COMPRESS OPTIONS:\n"
        "  --mode INT          FASTR mode 1/2/3 [%d]\n"
        "  --seq_type STR      Sequencer type [%s]\n"
        "  --level INT         gzip compression level 1-9 [%d]\n"
        "\n"
        "COMMON OPTIONS:\n"
        "  --threads INT       Worker threads for conversion AND gzip [auto = all cores]\n"
        "  -k / --keep         Keep input file after compress/decompress\n"
        "  -f / --force        Overwrite existing output\n"
        "  -o FILE             Output file path\n"
        "  -v / --verbose      Show compression statistics\n"
        "\n"
        "EXAMPLES:\n"
        "  %s sample.fastq                     # compress\n"
        "  %s -d sample.fastq.gz2              # decompress\n"
        "  %s -c sample.fastq.gz2 | head -8    # stream first 2 reads\n"
        "  %s --bench sample.fastq             # compare vs plain gzip\n",
        prog, DEFAULT_MODE, DEFAULT_SEQ_TYPE, DEFAULT_LEVEL,
        prog, prog, prog, prog);
}

/* ── main ────────────────────────────────────────────────────────────────── */
int main(int argc, char *argv[])
{
    if (argc < 2) { usage(argv[0]); return 1; }

    int         decompress  = 0;
    int         use_stdout  = 0;
    int         list_mode   = 0;
    int         bench_mode  = 0;
    int         keep        = 0;
    int         force       = 0;
    int         verbose     = 0;
    int         level       = DEFAULT_LEVEL;
    int         fastr_mode  = DEFAULT_MODE;
    int         threads     = DEFAULT_THREADS;
    const char *seq_type    = DEFAULT_SEQ_TYPE;
    const char *output_path = NULL;
    const char *input_path  = NULL;

#define NEXTARG(name) (i+1<argc ? argv[++i] : (fprintf(stderr,"Missing value for %s\n",name), exit(1), ""))
    for (int i = 1; i < argc; i++) {
        if      (!strcmp(argv[i],"-d") || !strcmp(argv[i],"--decompress")) decompress=1;
        else if (!strcmp(argv[i],"-c") || !strcmp(argv[i],"--stdout"))   { decompress=1; use_stdout=1; }
        else if (!strcmp(argv[i],"-l") || !strcmp(argv[i],"--list"))       list_mode=1;
        else if (!strcmp(argv[i],"--bench"))                               bench_mode=1;
        else if (!strcmp(argv[i],"-k") || !strcmp(argv[i],"--keep"))       keep=1;
        else if (!strcmp(argv[i],"-f") || !strcmp(argv[i],"--force"))      force=1;
        else if (!strcmp(argv[i],"-v") || !strcmp(argv[i],"--verbose"))    verbose=1;
        else if (!strcmp(argv[i],"--mode"))       fastr_mode = atoi(NEXTARG("--mode"));
        else if (!strcmp(argv[i],"--seq_type"))   seq_type   = NEXTARG("--seq_type");
        else if (!strcmp(argv[i],"--level"))      level      = atoi(NEXTARG("--level"));
        else if (!strcmp(argv[i],"--threads"))    threads    = atoi(NEXTARG("--threads"));
        else if (!strcmp(argv[i],"-o"))           output_path= NEXTARG("-o");
        else if (argv[i][0] == '-' && argv[i][1] == '-') {
            fprintf(stderr, "gzip2: unknown option '%s'\n", argv[i]);
            return 1;
        }
        else if (!input_path) input_path = argv[i];
        else { fprintf(stderr, "gzip2: unexpected argument '%s'\n", argv[i]); return 1; }
    }

    if (!input_path) { usage(argv[0]); return 1; }

    /* Clamp level */
    if (level < 1) level = 1;
    if (level > 9) level = 9;

    /* Bench mode */
    if (bench_mode) {
        do_bench(argv[0], input_path, fastr_mode, seq_type, threads);
        return 0;
    }

    /* List mode */
    if (list_mode) {
        do_list(input_path);
        return 0;
    }

    /* Build output path if not given */
    char auto_output[4096];
    if (!output_path) {
        if (decompress)
            make_decompress_path(input_path, auto_output, sizeof(auto_output));
        else
            make_compress_path(input_path, auto_output, sizeof(auto_output));
        output_path = auto_output;
    }

    /* Check overwrite */
    if (!use_stdout && !force && access(output_path, F_OK) == 0) {
        fprintf(stderr, "gzip2: %s already exists; use -f to overwrite\n", output_path);
        return 1;
    }

    if (decompress)
        return do_decompress(argv[0], input_path, output_path, use_stdout,
                             threads, keep, verbose);
    else
        return do_compress(argv[0], input_path, output_path, fastr_mode,
                           seq_type, level, threads, keep, verbose);
}
