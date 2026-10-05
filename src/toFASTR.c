/*
 * toFASTR.c — Convert FASTQ files to FASTR compressed format.
 */
#define _FILE_OFFSET_BITS 64  /* large-file support: off_t / fseeko are 64-bit */
#include "toFASTR_chunk_processor.h"
#include "toFASTR_header_compression.h"
#include "toFASTR_quality_processing.h"
#include "data_structures.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>      /* strcasecmp */
#include <time.h>
#include <stdint.h>
#include <unistd.h>       /* fork, execv, dup2, unlink */
#include <fcntl.h>        /* open */
#include <sys/wait.h>     /* waitpid */
#include <sys/types.h>

#ifdef _WIN32
#include <windows.h>
#else
#include <pthread.h>
#endif

#include "ordered_pool.h"

static const char *VERSION = "2.2.0";

/* -------------------------------------------------------------------------
 * Inline gzip output (--gzip): each worker compresses the FASTR bytes of its
 * own chunk (in the worker thread); the ordered writer concatenates the
 * pre-compressed blocks into ONE standard gzip stream. Blocks are independent
 * raw-deflate segments ended with Z_SYNC_FLUSH (byte-aligned), so their
 * concatenation is a valid raw-deflate stream that plain gunzip decodes; with
 * 8 MB chunks the lack of a cross-chunk dictionary costs negligible ratio.
 * Per-block CRC32s are stitched in order with crc32_combine.
 * ------------------------------------------------------------------------- */
#include <zlib.h>

/* Deflate `in` as one independent raw segment ending at a byte boundary.
 * Returns malloc'd buffer (caller frees); sets *outn and *crc. NULL on error. */
static uint8_t *gz_deflate_block(const uint8_t *in, size_t n, int level,
                                 size_t *outn, uint32_t *crc)
{
    z_stream zs; memset(&zs, 0, sizeof zs);
    if (deflateInit2(&zs, level, Z_DEFLATED, -15, 8, Z_DEFAULT_STRATEGY) != Z_OK)
        return NULL;
    size_t cap = deflateBound(&zs, n) + 64;
    uint8_t *out = (uint8_t *)malloc(cap);
    if (!out) { deflateEnd(&zs); return NULL; }
    zs.next_in = (Bytef *)in; zs.avail_in = (uInt)n;
    size_t used = 0; int ret;
    do {
        if (used == cap) {
            cap *= 2;
            uint8_t *t = (uint8_t *)realloc(out, cap);
            if (!t) { free(out); deflateEnd(&zs); return NULL; }
            out = t;
        }
        zs.next_out = out + used; zs.avail_out = (uInt)(cap - used);
        ret = deflate(&zs, Z_SYNC_FLUSH);
        if (ret == Z_STREAM_ERROR) { free(out); deflateEnd(&zs); return NULL; }
        used = cap - zs.avail_out;
    } while (zs.avail_out == 0);
    deflateEnd(&zs);
    *outn = used;
    *crc  = (uint32_t)crc32(crc32(0L, Z_NULL, 0), in, (uInt)n);
    return out;
}

typedef struct { FILE *out; int level; uint32_t crc; uint64_t isize; } GzSink;

static void gz_sink_begin(GzSink *s, FILE *out, int level, const char *comment)
{
    s->out = out; s->level = level; s->crc = crc32(0L, Z_NULL, 0); s->isize = 0;
    uint8_t hdr[10] = { 0x1F, 0x8B, Z_DEFLATED, 0x10, 0,0,0,0, 0, 0xFF };
    fwrite(hdr, 1, 10, out);
    if (comment && *comment) fwrite(comment, 1, strlen(comment) + 1, out);
    else fputc(0, out);
}

/* Append a worker-precompressed block (crc/orig of its uncompressed bytes). */
static void gz_sink_append(GzSink *s, const uint8_t *comp, size_t comp_n,
                           uint32_t blk_crc, size_t orig)
{
    if (comp_n) fwrite(comp, 1, comp_n, s->out);
    s->crc = (uint32_t)crc32_combine(s->crc, blk_crc, (z_off_t)orig);
    s->isize += orig;
}

/* Compress `data` here (serial) and append — used for the metadata header and
 * the first chunk, which are produced outside the worker pool. */
static void gz_sink_write_plain(GzSink *s, const uint8_t *data, size_t n)
{
    size_t cn; uint32_t c;
    uint8_t *cb = gz_deflate_block(data, n, s->level, &cn, &c);
    if (cb) { gz_sink_append(s, cb, cn, c, n); free(cb); }
}

static void gz_sink_finish(GzSink *s)
{
    /* terminating empty final (BFINAL) block, then gzip trailer */
    z_stream zs; memset(&zs, 0, sizeof zs);
    deflateInit2(&zs, s->level, Z_DEFLATED, -15, 8, Z_DEFAULT_STRATEGY);
    uint8_t fin[16]; zs.next_in = (Bytef *)""; zs.avail_in = 0;
    zs.next_out = fin; zs.avail_out = sizeof fin;
    deflate(&zs, Z_FINISH);
    size_t finlen = sizeof(fin) - zs.avail_out;
    deflateEnd(&zs);
    fwrite(fin, 1, finlen, s->out);

    uint32_t crc = s->crc, isize = (uint32_t)(s->isize & 0xFFFFFFFFUL);
    uint8_t tr[8] = { (uint8_t)crc,(uint8_t)(crc>>8),(uint8_t)(crc>>16),(uint8_t)(crc>>24),
                      (uint8_t)isize,(uint8_t)(isize>>8),(uint8_t)(isize>>16),(uint8_t)(isize>>24) };
    fwrite(tr, 1, 8, s->out);
}

/* -------------------------------------------------------------------------
 * Adapters that plug the FASTQ->FASTR chunk pipeline into ordered_pool.
 * next_job streams chunks (producer thread), process encodes them (workers),
 * write_result emits encoded bytes in chunk order (single writer thread).
 * -------------------------------------------------------------------------*/
typedef struct {
    FILE *outfile;
    FILE *headers_file;
    int   extract_headers;
    int  *total;
    GzSink *gz;        /* non-NULL => append worker-precompressed blocks here */
} EncWriteCtx;

static void *enc_next_job(void *ctx)
{
    return chunk_generator_next((ChunkGenerator *)ctx);
}

static void *enc_process(void *job, void *pctx)
{
    const WorkerParams *p = (const WorkerParams *)pctx;
    WorkerResult *r = process_chunk_worker((const ChunkDesc *)job, p);
    /* Worker thread compresses its own chunk's FASTR bytes (parallel). */
    if (r && p->gzip_level > 0 && r->processed_bytes) {
        size_t cn; uint32_t c;
        uint8_t *cb = gz_deflate_block(r->processed_bytes, r->processed_len,
                                       p->gzip_level, &cn, &c);
        if (cb) {
            r->gz_bytes = cb; r->gz_len = cn; r->gz_crc = c;
            r->gz_orig_len = r->processed_len;
            free(r->processed_bytes); r->processed_bytes = NULL; r->processed_len = 0;
        }
    }
    return r;
}

static void enc_free_job(void *job)
{
    chunk_desc_free((ChunkDesc *)job);
}

static void enc_free_result(void *res)
{
    worker_result_free((WorkerResult *)res);
}

static void enc_write_result(void *res_, void *wctx_)
{
    WorkerResult *res = (WorkerResult *)res_;
    EncWriteCtx  *w   = (EncWriteCtx *)wctx_;
    if (!res) return;
    if (w->gz) {
        /* Concatenate the worker-precompressed block in chunk order. */
        if (res->gz_bytes || res->gz_orig_len)
            gz_sink_append(w->gz, res->gz_bytes, res->gz_len, res->gz_crc, res->gz_orig_len);
    } else if (res->processed_bytes) {
        fwrite(res->processed_bytes, 1, res->processed_len, w->outfile);
    }
    if (w->extract_headers && w->headers_file && res->headers_data)
        fwrite(res->headers_data, 1, res->headers_data_len, w->headers_file);
    *w->total += res->count;
}

/* -------------------------------------------------------------------------
 * write_sequencer_metadata
 * -------------------------------------------------------------------------*/
static void write_sequencer_metadata(FILE *outfile,
                                      const CommonMetadata *metadata,
                                      const char *sequencer_type,
                                      const char *structure,
                                      int paired_end,
                                      int phred_alphabet_max,
                                      const char *paired_end_mode,
                                      int start_idx,
                                      int end_idx,
                                      const uint8_t *grayscale_map,
                                      int mode,
                                      int second_head,
                                      int n_qual_char,
                                      int encoding_nibble,
                                      int encoding_9bit)
{
    (void)start_idx; (void)end_idx; (void)phred_alphabet_max;
    const char *instrument    = "";
    const char *sample_id     = "";
    const char *run_number    = "";
    const char *run_date      = "";
    const char *run_start_time = "";
    const char *flow_cell     = "";
    const char *accession     = "";
    const char *length_str    = "";

    char accession_buf[256] = "";
    char instrument_buf[256] = "";
    char run_date_buf[256]   = "";
    char run_time_buf[256]   = "";

    if (metadata) {
        const char *sra_val = common_metadata_get(metadata, "sra");
        if (sra_val) {
            strncpy(accession_buf, sra_val, sizeof(accession_buf)-1);
            /* Strip trailing delimiters */
            for (const char *del = ". _/:"; *del; del++) {
                char *p = strchr(accession_buf, *del);
                if (p) { *p = '\0'; break; }
            }
            accession = accession_buf;
        }

        if (strncmp(sequencer_type, "pacbio", 6) == 0 ||
            strcmp(sequencer_type, "pacbio_hifi_sra") == 0 ||
            strcmp(sequencer_type, "pacbio_clr_sra")  == 0) {
            const char *movie = common_metadata_get(metadata, "movie");
            if (movie) {
                char *mv = strdup(movie);
                char *p = strtok(mv, "_");
                if (p) strncpy(instrument_buf, p, sizeof(instrument_buf)-1);
                p = strtok(NULL, "_");
                if (p && strlen(p) == 6) strncpy(run_date_buf, p, sizeof(run_date_buf)-1);
                p = strtok(NULL, "_");
                if (p && strlen(p) == 6) strncpy(run_time_buf, p, sizeof(run_time_buf)-1);
                free(mv);
            }
            instrument = instrument_buf;
            run_date   = run_date_buf;
            run_start_time = run_time_buf;
        } else if (strcmp(sequencer_type, "illumina")     == 0 ||
                   strcmp(sequencer_type, "old_illumina") == 0 ||
                   strcmp(sequencer_type, "illumina_sra") == 0) {
            const char *v;
            if ((v = common_metadata_get(metadata, "instrument"))) instrument = v;
            if ((v = common_metadata_get(metadata, "flowcell")))   flow_cell  = v;
            if ((v = common_metadata_get(metadata, "run_id")))     run_number = v;
        } else if (strcmp(sequencer_type, "ont") == 0 ||
                   strcmp(sequencer_type, "ont_sra") == 0) {
            const char *v;
            if ((v = common_metadata_get(metadata, "sampleid"))) sample_id  = v;
            if ((v = common_metadata_get(metadata, "runid")))    run_number = v;
        } else if (strcmp(sequencer_type, "sra") == 0) {
            const char *pfx = common_metadata_get(metadata, "prefix");
            const char *acc = common_metadata_get(metadata, "accession");
            if (pfx && acc) {
                snprintf(accession_buf, sizeof(accession_buf), "%s%s", pfx, acc);
                accession = accession_buf;
            }
        }

        if (common_metadata_get(metadata, "has_length") ||
            (structure && strstr(structure, "length=") != NULL))
            length_str = "y";
    }

    /* Gray values */
    uint8_t gN = grayscale_map ? grayscale_map[(uint8_t)'N'] : 0;
    uint8_t gA = grayscale_map ? grayscale_map[(uint8_t)'A'] : 3;
    uint8_t gC = grayscale_map ? grayscale_map[(uint8_t)'C'] : 66;
    uint8_t gG = grayscale_map ? grayscale_map[(uint8_t)'G'] : 129;
    uint8_t gT = grayscale_map ? grayscale_map[(uint8_t)'T'] : 192;

    fprintf(outfile, "#ACCESSION=%s\n",         accession);
    fprintf(outfile, "#INSTRUMENT=%s\n",        instrument);
    fprintf(outfile, "#SAMPLE-ID=%s\n",         sample_id);
    fprintf(outfile, "#RUN-NUMBER=%s\n",        run_number);
    fprintf(outfile, "#RUN-DATE(YYYYMMDD)=%s\n",run_date);
    fprintf(outfile, "#RUN-START-TIME=%s\n",    run_start_time);
    fprintf(outfile, "#FLOW-CELL=%s\n",         flow_cell);
    fprintf(outfile, "#GRAY_VALS=%d,%d,%d,%d,%d\n", gN, gA, gC, gG, gT);
    fprintf(outfile, "#ENCODING=%s\n",
            encoding_9bit ? "nonet" : (encoding_nibble ? "nibble" : "byte"));
    fprintf(outfile, "#LENGTH=%s\n",  length_str);
    fprintf(outfile, "#SECOND_HEAD=%s\n", second_head ? "y" : "");
    /* N_QUALITY: the ASCII quality char used for N-base positions.
     * Stored so the decoder can restore it faithfully on reconstruction.
     * Empty when no N bases were found in the input.                    */
    if (n_qual_char > 0)
        fprintf(outfile, "#N_QUALITY=%c\n", (char)n_qual_char);
    else
        fprintf(outfile, "#N_QUALITY=\n");
    fprintf(outfile, "#PAIRED-END=%s\n",  paired_end  ? "1" : "");
    fprintf(outfile, "#PAIRED-END-SAME-FILE=%s\n",
            (paired_end && paired_end_mode && strcmp(paired_end_mode, "same_file") == 0) ? "1" : "");

    /* Write STRUCTURE before QUAL_SCALE so the decoder's flush on QUAL_SCALE
     * already has current_structure set when it creates the MetadataBlock. */
    if (mode == 3) {
        fprintf(outfile, "#STRUCTURE=\n");
    } else if (structure && structure[0]) {
        fprintf(outfile, "#STRUCTURE=%s\n", structure);
    } else {
        fprintf(outfile, "#STRUCTURE=\n");
    }

}

/* -------------------------------------------------------------------------
 * convert_fastq_to_fastr
 * -------------------------------------------------------------------------*/
static void convert_fastq_to_fastr(
    const char *fastq_path,
    const uint8_t *base_map,
    const char *output_path,
    const uint8_t *phred_map,
    const uint8_t *quality_lookup_table,
    const char *quality_map_header,
    const char *quality_decode_header,
    int binary,
    int compress_headers,
    const char *sequencer_type,
    const char *sra_accession,
    int keep_bases,
    int keep_quality,
    int multiple_flowcells,
    int remove_repeating_header,
    int phred_alphabet_max,
    int paired_end,
    const char *paired_end_mode,
    size_t chunk_size_bytes,
    int num_workers,
    int adaptive_sample_size,
    int mode,
    const char *mode3_input_headers,
    int second_head,
    int n_qual_char,
    int verbose,
    int encoding_nibble,
    int encoding_9bit,
    int gzip_level,
    const char *gzip_comment)
{
    (void)multiple_flowcells;
    int gzip = (gzip_level > 0);
    FILE   *realout = NULL;     /* gzip: the actual .gz file              */
    GzSink  sink;               /* gzip: framing state                    */
    char   *meta_buf = NULL;    /* gzip: captured metadata header bytes   */
    size_t  meta_buf_len = 0;

    fprintf(stderr, "Converting sequences from %s...\n", fastq_path);

    /* Build BYTE_LOOKUP: text for each 0-255 value ("000".."255") */
    static char byte_strs[256][4];
    const char *BYTE_LOOKUP[256];
    for (int i = 0; i < 256; i++) {
        snprintf(byte_strs[i], 4, "%03d", i);
        BYTE_LOOKUP[i] = byte_strs[i];
    }

    /* Header extraction for mode 3 */
    int extract_headers = 0;
    char headers_output_path[1024] = "";
    if (mode == 3) {
        extract_headers = 1;
        if (mode3_input_headers) {
            strncpy(headers_output_path, mode3_input_headers, sizeof(headers_output_path)-1);
        } else {
            /* strip extension from output_path and add _headers.txt */
            strncpy(headers_output_path, output_path, sizeof(headers_output_path)-1);
            char *dot = strrchr(headers_output_path, '.');
            if (dot) *dot = '\0';
            strncat(headers_output_path, "_headers.txt",
                    sizeof(headers_output_path) - strlen(headers_output_path) - 1);
        }
        fprintf(stderr, "Mode 3: Extracting headers to %s\n", headers_output_path);
    }

    /* Worker parameters (shared across all chunks) */

    /* Pre-compute lut_max_q for build_encode_table.
     * LUT is indexed by Phred (0..93); search that range only.        */
    int lut_max_q = -1;
    if (quality_lookup_table) {
        for (int q = 93; q >= 0; q--) {
            if (quality_lookup_table[q] > 0) { lut_max_q = q; break; }
        }
    }
    /* Build the fused (base_ascii, qual_ascii) -> disk_byte encode table.
     * Only used in the non-nibble, non-9bit, non-keep_bases path. 9-bit
     * (bit-plane) keeps the band byte and raw Phred separate and combines them
     * in the writer. */
    uint8_t *encode_table = (!encoding_nibble && !encoding_9bit && !keep_bases && phred_map)
        ? build_encode_table(base_map, phred_map, quality_lookup_table, lut_max_q)
        : NULL;

    WorkerParams wparams = {0};
    wparams.base_map             = base_map;
    wparams.phred_map            = phred_map;
    wparams.encode_table         = encode_table;
    wparams.compress_headers     = compress_headers;
    wparams.sequencer_type       = sequencer_type;
    wparams.keep_bases           = keep_bases;
    wparams.keep_quality         = keep_quality;
    wparams.quality_lookup_table = quality_lookup_table;
    wparams.BYTE_LOOKUP       = BYTE_LOOKUP;
    wparams.binary            = binary;
    wparams.remove_repeating_header = remove_repeating_header;
    wparams.adaptive_structure      = NULL;
    wparams.adaptive_delimiter      = NULL;
    wparams.adaptive_sample_size    = adaptive_sample_size;
    wparams.extract_headers  = extract_headers;
    wparams.mode             = mode;
    wparams.encoding_nibble  = encoding_nibble;
    wparams.encoding_9bit    = encoding_9bit;
    wparams.verbose          = verbose;
    wparams.gzip_level       = gzip_level;

    /* Open output files. In gzip mode the real .gz file gets the gzip header
     * now, and `outfile` is a memory stream capturing the (small) FASTR
     * metadata header — compressed as the first block once it's complete. */
    FILE *outfile;
    if (gzip) {
        realout = (strcmp(output_path, "-") == 0) ? stdout : fopen(output_path, "wb");
        if (!realout) { perror("fopen output"); return; }
        gz_sink_begin(&sink, realout, gzip_level, gzip_comment);
        outfile = open_memstream(&meta_buf, &meta_buf_len);
        if (!outfile) { perror("open_memstream"); if (realout != stdout) fclose(realout); return; }
    } else {
        outfile = (strcmp(output_path, "-") == 0) ? stdout : fopen(output_path, "wb");
        if (!outfile) { perror("fopen output"); return; }
    }
    FILE *headers_file = NULL;
    if (extract_headers && headers_output_path[0]) {
        headers_file = fopen(headers_output_path, "wb");
        if (!headers_file) perror("fopen headers");
    }

    /* Write file-type marker. Always the first line of every .fastr output,
     * regardless of mode or sequencer type, so the format is unambiguously
     * identifiable from the very first bytes of the file. */
    fprintf(outfile, "#FILE-TYPE=FASTR\n");
    /* Always record the mode too: the reader's metadata parser defaults to
     * mode 2 when it can't find a #MODE= line, and it decides where the
     * header block ends by scanning for it. Before this marker line existed,
     * a headerless mode-0 file began with '@' at byte 0, which short-circuited
     * that scan (data starts at byte 0, mode guess never mattered). Now that
     * every file has at least one header line, that short-circuit no longer
     * fires, so the mode must always be explicit to avoid mode-2 being
     * assumed for mode-0/1/3 output. */
    fprintf(outfile, "#MODE=%d\n", mode);

    /* Write SRA accession if provided */
    if (sra_accession) fprintf(outfile, "#%s\n", sra_accession);

    /* Create chunk generator */
    ChunkGenerator *gen = chunk_generator_create(fastq_path, chunk_size_bytes);
    if (!gen) { if (outfile != stdout) fclose(outfile); return; }

    /* Process FIRST chunk to get structure/delimiter */
    ChunkDesc *first_chunk = chunk_generator_next(gen);
    if (!first_chunk) {
        chunk_generator_free(gen); if (outfile != stdout) fclose(outfile); return;
    }

    WorkerResult *first_result = process_chunk_worker(first_chunk, &wparams);
    chunk_desc_free(first_chunk);

    /* Extract structure/delimiter from first chunk */
    char *structure_template = first_result->structure ? strdup(first_result->structure) : NULL;
    char *delimiter          = first_result->delimiter ? strdup(first_result->delimiter) : NULL;
    CommonMetadata *current_flowcell_metadata =
        first_result->metadata ? first_result->metadata : NULL;
    if (first_result->metadata) first_result->metadata = NULL; /* take ownership */
    int total_sequences = first_result->count;

    /* Update worker params with detected structure/delimiter */
    wparams.adaptive_structure = structure_template;
    wparams.adaptive_delimiter = delimiter;

    /* Write full metadata header unconditionally, for every mode and
     * sequencer type, so all .fastr outputs carry the same header line
     * count regardless of mode. */
    {
        fprintf(outfile, "#VERSION=%s\n", VERSION);
        const char *seq_type_display = sequencer_type;
        char seq_type_buf[128];
        if (sra_accession && strstr(sequencer_type, "_sra") == NULL) {
            snprintf(seq_type_buf, sizeof(seq_type_buf), "%s_sra", sequencer_type);
            seq_type_display = seq_type_buf;
        }
        fprintf(outfile, "#SEQ-TYPE=%s\n", seq_type_display);
        /* Write quality map so the .fastr file is self-describing. Always
         * emit this line (empty when not applicable) so every .fastr header
         * has the same fixed line count regardless of encoding choice. */
        fprintf(outfile, "#QUALITY_MAP=%s\n", quality_map_header ? quality_map_header : "");
        /* Optional exact per-slot decode representatives (nibble lossless).
         * Always emit this line too, for the same fixed-header-size reason. */
        fprintf(outfile, "#QUALITY_DECODE=%s\n", quality_decode_header ? quality_decode_header : "");
        write_sequencer_metadata(outfile,
            current_flowcell_metadata, sequencer_type,
            structure_template, paired_end, phred_alphabet_max, paired_end_mode,
            0, -1, base_map, mode, second_head, n_qual_char, encoding_nibble, encoding_9bit);
        /* Fixed metadata block above (#FILE-TYPE through #STRUCTURE) is always
         * 21 lines: 6 written directly here (FILE-TYPE, MODE, VERSION,
         * SEQ-TYPE, QUALITY_MAP, QUALITY_DECODE) + 15 from
         * write_sequencer_metadata. That's odd, so add one reserved padding
         * line to make the header itself 22 lines (even).
         *
         * Modes 0, 1, and 2 each always write an even number of data lines
         * per record (4, 2, and 2 respectively), so an even header plus an
         * even number of data lines keeps the *total* line count of every
         * .fastr file even for those three modes, regardless of sequencer
         * type or encoding.
         *
         * KNOWN EXCEPTION: mode 3 writes exactly 1 data line per record in
         * the main .fastr file (its headers live in a separate sidecar
         * file), so its total line count is odd whenever the record count
         * is odd. Fixing that would require changing the per-record marker
         * count / decode-loop assumptions in _process_mode_3 (see
         * toFASTQ_reconstruction_worker.c), which was intentionally left
         * alone to avoid destabilizing that performance-critical path. */
        fprintf(outfile, "#PAD=\n");
    }

    /* In gzip mode, the metadata header is now complete in the memory stream:
     * close it and emit it as the first compressed block. Subsequent chunk
     * bytes go to the gzip sink (workers pre-compress; first chunk here). */
    if (gzip) {
        fclose(outfile);          /* flush memstream -> meta_buf / meta_buf_len */
        outfile = NULL;
        gz_sink_write_plain(&sink, (const uint8_t *)meta_buf, meta_buf_len);
        free(meta_buf); meta_buf = NULL;
    }

    /* Write first chunk data */
    if (gzip) {
        if (first_result->processed_bytes)
            gz_sink_write_plain(&sink, first_result->processed_bytes, first_result->processed_len);
    } else if (first_result->processed_bytes) {
        fwrite(first_result->processed_bytes, 1, first_result->processed_len, outfile);
    }
    if (extract_headers && headers_file && first_result->headers_data)
        fwrite(first_result->headers_data, 1, first_result->headers_data_len, headers_file);
    worker_result_free(first_result);

    /* Process remaining chunks */
    if (num_workers <= 1) {
        /* Single-threaded */
        ChunkDesc *chunk;
        while ((chunk = chunk_generator_next(gen)) != NULL) {
            WorkerResult *res = process_chunk_worker(chunk, &wparams);
            chunk_desc_free(chunk);
            if (res) {
                if (gzip) {
                    if (res->processed_bytes)
                        gz_sink_write_plain(&sink, res->processed_bytes, res->processed_len);
                } else if (res->processed_bytes) {
                    fwrite(res->processed_bytes, 1, res->processed_len, outfile);
                }
                if (extract_headers && headers_file && res->headers_data)
                    fwrite(res->headers_data, 1, res->headers_data_len, headers_file);
                total_sequences += res->count;
                worker_result_free(res);
            }
        }
    } else {
        /* Multi-threaded: persistent, order-preserving pipeline.
         * The producer (this thread) streams chunks from the generator, a pool
         * of worker threads encodes them in parallel, and a single writer thread
         * emits results strictly in chunk order — so the output is byte-for-byte
         * identical to the single-threaded path while reading, encoding and
         * writing all overlap.  In gzip mode each worker also deflates its own
         * chunk and the writer concatenates the blocks into the gzip stream. */
        EncWriteCtx wc;
        wc.outfile = outfile;
        wc.headers_file = headers_file;
        wc.extract_headers = extract_headers;
        wc.total = &total_sequences;
        wc.gz = gzip ? &sink : NULL;
        ordered_pool_run(num_workers,
                         enc_next_job, enc_process, enc_write_result,
                         enc_free_job, enc_free_result,
                         gen, &wparams, &wc);
    }

    chunk_generator_free(gen);
    if (gzip) {
        gz_sink_finish(&sink);
        if (realout && realout != stdout) fclose(realout);
    } else if (outfile && outfile != stdout) {
        fclose(outfile);
    }
    if (headers_file) {
        fclose(headers_file);
        fprintf(stderr, "Headers saved to: %s\n", headers_output_path);
    }
    common_metadata_free(current_flowcell_metadata);
    free(structure_template);
    free(delimiter);
    free(encode_table);

    fprintf(stderr, "Total sequences written: %d\n", total_sequences);
}

/* -------------------------------------------------------------------------
 * main
 * -------------------------------------------------------------------------*/
static void print_usage(const char *prog)
{
    fprintf(stderr,
        "toFASTR %s — FASTQ-to-FASTR compressor\n"
        "Developed by the ALSER Lab, a research lab at Georgia State University, USA.\n"
        "Version %s, 2026.\n"
        "\n"
        "Usage: %s [options] input.fastq output.fastr\n"
        "\n"
        "Compresses a FASTQ file into the compact FASTR format. Bases (and, depending\n"
        "on the mode, their quality scores) are packed into integers or binary, while\n"
        "read headers are compressed or stripped. Every setting used is recorded in the\n"
        "FASTR header, so the decoder (toFASTQ) reconstructs the data with no flags.\n"
        "\n"
        "OPERATION MODES (--mode):\n"
        "  0   Compress headers only; bases and quality are left as plain text.\n"
        "  1   Encode bases to binary; headers kept verbatim (exact, lossless round-trip).\n"
        "  2   Compress headers and encode bases.            [default, general purpose]\n"
        "  3   Move repeating headers to <output>_headers.txt and encode bases.\n"
        "\n"
        "ON-DISK ENCODING (--encoding); give the word, its bit width, or 'auto':\n"
        "  auto        Scan the input's non-N quality scores and pick the encoding\n"
        "              automatically for a lossless result:                   [default]\n"
        "                <=3 distinct values -> nibble   (mapped directly, lossless)\n"
        "                4-63 distinct       -> byte     (lossless)\n"
        "                >63 distinct        -> nonet    (full Phred94, lossless)\n"
        "              In a text mode (0) it resolves to byte. The chosen encoding is\n"
        "              recorded in the header, so decoding stays self-describing.\n"
        "  byte | 8    One byte stores one base together with one quality score (up to\n"
        "              63 quality levels via a lookup table). Explicit byte uses a 1-to-1\n"
        "              Phred->slot map from Phred 0: Phred 0-62 are lossless and Phred\n"
        "              >=63 is capped down. (Override with --qual_lookup/--qual_linear.)\n"
        "  nibble | 4  One byte stores two bases together with two quality scores (4 bits\n"
        "              each). Explicit nibble is lossless when the data has <=3 distinct\n"
        "              quality values (mapped directly); with >3 it bins quality into 3\n"
        "              fixed tiers Low[0..19]/Medium[20..29]/High[30..93] (lossy). Smallest\n"
        "              output on disk. Requires a binary mode (1, 2, or 3).\n"
        "  nonet | 9   Like byte encoding, but adds one extra bit per byte so that the\n"
        "              full range of all 94 quality scores (Phred 0-93) is stored\n"
        "              losslessly — no --qual_lookup LUT required. Decodes quickly and\n"
        "              compresses well with gzip. Requires a binary mode (1, 2, or 3);\n"
        "              the --qual_* options are ignored.\n"
        "\n"
        "QUALITY SCALING (overrides for an explicit byte/nibble; ignored by nonet/auto):\n"
        "  --qual_linear        Map the full 0-93 quality range linearly onto the available\n"
        "                       slots (error at most 1 Phred unit). Needs no input scan.\n"
        "                       Requires an explicit --encoding byte or nibble.\n"
        "  --qual_lookup FILE   Use an explicit quality lookup table read from FILE. The\n"
        "                       file is two-column text: each row pairs an original quality\n"
        "                       value with the value it maps to, in the range 0-N, where\n"
        "                       N=62 for byte encoding or N=2 for nibble encoding. See\n"
        "                       luts/dummy_lut.txt for an example. Requires an explicit\n"
        "                       --encoding byte or nibble.\n"
        "\n"
        "SEQUENCER & HEADERS:\n"
        "  --seq_type STR       Header layout used for compression: adaptive | none |\n"
        "                       illumina | old_illumina | ont | pacbio_hifi | pacbio_clr |\n"
        "                       sra. 'adaptive' detects the layout automatically. [adaptive]\n"
        "  --no_second_head     Drop the header duplicated on the '+' line. By default\n"
        "                       toFASTR detects this line, records #SECOND_HEAD=y, and\n"
        "                       toFASTQ restores it during decoding.\n"
        "\n"
        "BASE BANDS (advanced; the defaults are correct for almost everyone):\n"
        "  --gray_N INT         Band start for N [0] (must be 0).\n"
        "  --gray_A INT         Band start for A [byte/nonet:1,  nibble:1 ].\n"
        "  --gray_C INT         Band start for C [byte/nonet:64, nibble:4 ].\n"
        "  --gray_G INT         Band start for G [byte/nonet:127, nibble:7 ].\n"
        "  --gray_T INT         Band start for T [byte/nonet:190, nibble:10].\n"
        "                       Valid sets: byte/nonet {1,64,127,190}; nibble {1,4,7,10}.\n"
        "                       All four bands must be distinct.\n"
        "\n"
        "DIAGNOSTICS:\n"
        "  --qual_hist          Print quality-score histograms (separately for non-N and N\n"
        "                       bases), then exit. Accepts a FASTQ, or a .fastr (which is\n"
        "                       decoded first, so the histogram reflects reconstructed\n"
        "                       values). No output file is written.\n"
        "\n"
        "PERFORMANCE:\n"
        "  --threads INT        Number of worker threads [auto = number of CPU cores].\n"
        "  --chunk_size_mb INT  Size of each processing chunk, in MB [8].\n"
        "  --gzip               Write a gzip-compressed .fastr (standard gzip stream).\n"
        "                       Each worker thread converts AND deflates its own chunk,\n"
        "                       and the blocks are merged in order — fused, parallel, no\n"
        "                       temp file. Decompress with gunzip (then toFASTQ), or gzip2.\n"
        "  --gzip_level INT     gzip level 1-9 for --gzip [6].\n"
        "  --verbose 0|1        Print per-chunk progress [0].\n"
        "\n"
        "EXAMPLES:\n"
        "  # General-purpose compression (headers + bases), Illumina headers:\n"
        "  %s reads.fastq reads.fastr --mode 2 --seq_type illumina\n"
        "\n"
        "  # Lossless full-range quality (e.g. ONT/PacBio) with verbatim headers:\n"
        "  %s reads.fastq reads.fastr --mode 1 --seq_type none --encoding nonet\n"
        "\n"
        "  # Decoding (no flags needed; all settings come from the FASTR header):\n"
        "  toFASTQ reads.fastr out.fastq\n",
        VERSION, VERSION, prog, prog, prog);
}

/* Case-insensitive check for a trailing suffix (e.g. ".fastr"). */
static int path_has_suffix(const char *path, const char *suf)
{
    size_t lp = strlen(path), ls = strlen(suf);
    return lp >= ls && strcasecmp(path + lp - ls, suf) == 0;
}

/* Reconstruct a .fastr to a temporary FASTQ via the sibling toFASTQ binary,
 * then print quality histograms of the reconstructed data.  Returns 0 on
 * success.  The histogram therefore reflects exactly what reconstruction
 * produces (post-quantization quality values). */
static int qual_hist_from_fastr(const char *fastr_path, const char *argv0)
{
    /* Verify the input is readable up front (toFASTQ exits 0 even if missing). */
    FILE *chk = fopen(fastr_path, "rb");
    if (!chk) { fprintf(stderr, "ERROR: cannot open FASTR file: %s\n", fastr_path); return -1; }
    fclose(chk);

    /* Resolve the toFASTQ executable next to argv0 (fall back to PATH). */
    char exe[4096];
    const char *slash = strrchr(argv0, '/');
    if (slash) {
        size_t dlen = (size_t)(slash - argv0) + 1;
        if (dlen >= sizeof(exe) - 16) { strcpy(exe, "toFASTQ"); }
        else { memcpy(exe, argv0, dlen); strcpy(exe + dlen, "toFASTQ"); }
    } else {
        strcpy(exe, "toFASTQ");
    }

    char tmpl[] = "/tmp/fastr_qual_hist_XXXXXX";
    int fd = mkstemp(tmpl);
    if (fd < 0) { perror("mkstemp"); return -1; }
    close(fd);

    fprintf(stderr, "Reconstructing FASTQ from '%s' for histogram...\n", fastr_path);
    pid_t pid = fork();
    if (pid < 0) { perror("fork"); unlink(tmpl); return -1; }
    if (pid == 0) {
        /* Child: silence toFASTQ's own stdout/stderr so only the histogram
         * (printed by the parent afterwards) appears on stdout. */
        int devnull = open("/dev/null", O_WRONLY);
        if (devnull >= 0) { dup2(devnull, STDOUT_FILENO); dup2(devnull, STDERR_FILENO); }
        char *args[] = { exe, (char *)fastr_path, tmpl, NULL };
        execv(exe, args);
        execvp("toFASTQ", args);   /* fall back to PATH if sibling not found */
        _exit(127);
    }

    int status = 0;
    int waited_ok = (waitpid(pid, &status, 0) >= 0 && WIFEXITED(status) && WEXITSTATUS(status) == 0);

    /* toFASTQ returns 0 even on some failures, so also require non-empty output. */
    long out_size = -1;
    FILE *of = fopen(tmpl, "rb");
    if (of) { fseek(of, 0, SEEK_END); out_size = ftell(of); fclose(of); }

    if (!waited_ok || out_size <= 0) {
        fprintf(stderr, "ERROR: could not reconstruct FASTQ from '%s' "
                        "(toFASTQ not found, failed, or produced no output).\n", fastr_path);
        unlink(tmpl);
        return -1;
    }

    int rc = print_quality_histogram(tmpl, fastr_path, 33);
    unlink(tmpl);
    return rc;
}

int main(int argc, char *argv[])
{
    if (argc < 3) { print_usage(argv[0]); return 1; }

    /* Defaults */
    const char *input_path  = NULL;
    const char *output_path = NULL;
    int mode = -1;
    const char *qual_lookup_path = NULL;
    int         qual_linear      = 0;
    const char *seq_type        = "adaptive";
    int compress_hdr    = 0;   /* set internally by --mode; no longer a CLI flag */
    int rm_repeat_hdr   = 0;   /* set internally by --mode; no longer a CLI flag */
    int qual_hist       = 0;   /* --qual_hist: print histograms and exit         */
    int adaptive_sample = 10;
    const char *mode3_headers   = NULL;
    int gray_N = 0, gray_A = 1, gray_C = 64, gray_G = 127, gray_T = 190;
    /* Encoding is now chosen via a single enum.  AUTO (the default) scans the
     * input and selects nibble/byte/nonet from the non-N quality diversity;
     * the explicit values keep the encoding fixed.  enc_nibble/enc_9bit are
     * derived from this AFTER resolution (see "Resolve encoding" below). */
    enum { ENC_AUTO, ENC_NIBBLE, ENC_BYTE, ENC_NONET } enc_choice = ENC_AUTO;
    int enc_nibble = 0;   /* 0 = byte encoding, 1 = nibble (2 bases/byte)        */
    int enc_9bit   = 0;   /* 1 = 9-bit lossless encoding (base + full Phred94)   */
    int gray_user_set = 0;
    /* These three are no longer CLI options; their values are derived entirely
     * from --mode below (mode 0 keeps bases/quality as text, modes 1/2/3 encode). */
    int bin_write = 1, keep_bases = 0, keep_qual = 0;
    int second_head = -1;  /* -1 = auto-detect from input file */
    int no_second_head = 0;  /* --no_second_head: strip even if detected */
    int threads = 0, chunk_size_mb = 8, verbose_flag = 0;  /* threads 0 = auto-detect */
    int paired = 0;
    int gzip_level = 0;              /* 0 = plain FASTR; >0 = inline gzip output */
    const char *gzip_comment = NULL; /* optional gzip COMMENT field             */
    const char *paired_mode = "same_file";

    /* Parse positional args first */
#define NEXTVAL(name) (i+1 < argc ? argv[++i] : (fprintf(stderr,"Missing value for " name "\n"), exit(1), ""))
    for (int i = 1; i < argc; i++) {
        if      (strcmp(argv[i], "--mode")          == 0) mode             = atoi(NEXTVAL("--mode"));
        else if (strcmp(argv[i], "--qual_lookup")    == 0) { qual_lookup_path = NEXTVAL("--qual_lookup"); }
        else if (strcmp(argv[i], "--qual_linear")    == 0) { qual_linear = 1; }
        else if (strcmp(argv[i], "--seq_type")       == 0) seq_type        = NEXTVAL("--seq_type");
        else if (strcmp(argv[i], "--qual_hist")      == 0) qual_hist = 1;
        else if (strcmp(argv[i], "--adaptive_sample")== 0) adaptive_sample=atoi(NEXTVAL("--adaptive_sample"));
        else if (strcmp(argv[i], "--mode3_headers")  == 0) mode3_headers = NEXTVAL("--mode3_headers");
        else if (strcmp(argv[i], "--encoding")       == 0) {
            /* Accept the word form or the bit-width number, plus 'auto':
             *   auto         -> scan input, pick nibble/byte/nonet (default)
             *   nibble | 4   -> 4-bit nibble encoding
             *   byte   | 8   -> 8-bit byte encoding
             *   nonet  | 9   -> 9-bit (bit-plane) encoding  (alias: 9bit) */
            const char *e = NEXTVAL("--encoding");
            if      (strcmp(e, "auto")   == 0)                          { enc_choice = ENC_AUTO; }
            else if (strcmp(e, "nibble") == 0 || strcmp(e, "4") == 0)   { enc_choice = ENC_NIBBLE; }
            else if (strcmp(e, "byte")   == 0 || strcmp(e, "8") == 0)   { enc_choice = ENC_BYTE;   }
            else if (strcmp(e, "nonet")  == 0 || strcmp(e, "9bit") == 0 || strcmp(e, "9") == 0) { enc_choice = ENC_NONET; }
            else { fprintf(stderr, "ERROR: --encoding must be 'auto', 'nibble'/'4', 'byte'/'8', or 'nonet'/'9'\n"); return 1; }
        }
        else if (strcmp(argv[i], "--gray_N")         == 0) { gray_N = atoi(NEXTVAL("--gray_N")); gray_user_set = 1; }
        else if (strcmp(argv[i], "--gray_A")         == 0) { gray_A = atoi(NEXTVAL("--gray_A")); gray_user_set = 1; }
        else if (strcmp(argv[i], "--gray_C")         == 0) { gray_C = atoi(NEXTVAL("--gray_C")); gray_user_set = 1; }
        else if (strcmp(argv[i], "--gray_G")         == 0) { gray_G = atoi(NEXTVAL("--gray_G")); gray_user_set = 1; }
        else if (strcmp(argv[i], "--gray_T")         == 0) { gray_T = atoi(NEXTVAL("--gray_T")); gray_user_set = 1; }
        else if (strcmp(argv[i], "--no_second_head") == 0) no_second_head = 1;
        else if (strcmp(argv[i], "--threads")        == 0) threads       = atoi(NEXTVAL("--threads"));
        else if (strcmp(argv[i], "--chunk_size_mb")  == 0) chunk_size_mb = atoi(NEXTVAL("--chunk_size_mb"));
        else if (strcmp(argv[i], "--gzip")           == 0) { if (gzip_level == 0) gzip_level = 6; }
        else if (strcmp(argv[i], "--gzip_level")      == 0) { gzip_level = atoi(NEXTVAL("--gzip_level")); if (gzip_level < 1) gzip_level = 1; if (gzip_level > 9) gzip_level = 9; }
        else if (strcmp(argv[i], "--gzip_comment")    == 0) { gzip_comment = NEXTVAL("--gzip_comment"); }
        else if (strcmp(argv[i], "--verbose")        == 0) verbose_flag  = atoi(NEXTVAL("--verbose"));
        else if (strcmp(argv[i], "--paired")         == 0) paired        = atoi(NEXTVAL("--paired"));
        else if (strcmp(argv[i], "--paired_mode")    == 0) paired_mode   = NEXTVAL("--paired_mode");
        else if (argv[i][0] == '-' && argv[i][1] == '-') {
            fprintf(stderr, "ERROR: Unknown option '%s'\n", argv[i]);
            return 1;
        }
        else if (!input_path)  input_path  = argv[i];
        else if (!output_path) output_path = argv[i];
    }

    /* Diagnostic mode: print quality histograms (non-N and N bases) and exit.
     * Accepts FASTQ directly, or a .fastr (reconstructed first via toFASTQ).
     * Only an input path is required; no .fastr output is produced. */
    if (qual_hist) {
        if (!input_path) {
            fprintf(stderr, "ERROR: --qual_hist requires an input FASTQ or FASTR path.\n");
            return 1;
        }
        if (path_has_suffix(input_path, ".fastr"))
            return qual_hist_from_fastr(input_path, argv[0]) == 0 ? 0 : 1;
        return print_quality_histogram(input_path, input_path, 33) == 0 ? 0 : 1;
    }

    if (!input_path || !output_path) { print_usage(argv[0]); return 1; }

    /* Resolve thread count: 0/negative => auto-detect online CPUs (capped so a
     * very large core count doesn't balloon the in-flight chunk buffers). */
    if (threads <= 0) {
        threads = ordered_pool_default_threads();
        if (threads > 16) threads = 16;
    }

    /* Mode shortcuts */
    if (mode == 0) {
        compress_hdr = 1; bin_write = 0; keep_bases = 1; keep_qual = 1;
    } else if (mode == 1) {
        compress_hdr = 0; bin_write = 1;
    } else if (mode == 2) {
        compress_hdr = 1; bin_write = 1;
    } else if (mode == 3) {
        compress_hdr = 1; rm_repeat_hdr = 1; bin_write = 1;
    }

    /* Phred alphabet (declared early: the auto-encoding scan below clamps to it). */
    int phred_alphabet_max = 93;  /* Phred+33 with 94 levels; fixed */

    /* ====================================================================
     * Resolve the encoding and decide how quality will be scaled.
     *
     * AUTO (the default) scans the non-N quality diversity and selects:
     *     <= 3 distinct  -> nibble  (observed values mapped directly, lossless)
     *     4 .. 63        -> byte    (lossless observed-value LUT)
     *     > 63           -> nonet   (full Phred94, lossless, no LUT)
     *
     * Explicit encodings:
     *     nibble -> lossless when the data has <= 3 distinct non-N quality
     *               values (mapped directly); otherwise the fixed Low/Medium/
     *               High 3-bin tiers (lossy).  This needs the distinct count,
     *               so explicit nibble also scans (early-stopping at >3).
     *     byte   -> fixed 1-to-1 from Phred 0, capping anything above slot 63.
     *               No scan.
     *     nonet  -> raw Phred94, lossless, no LUT.  No scan.
     * Explicit overrides --qual_lookup / --qual_linear replace the per-encoding
     * scaling for byte/nibble and skip the distinct-count scan entirely.
     * ==================================================================== */

    /* Explicit quality overrides (--qual_lookup / --qual_linear) are only
     * meaningful for an explicitly chosen byte or nibble encoding. */
    int qual_override = (qual_lookup_path ? 1 : 0) + (qual_linear ? 1 : 0);
    if (qual_override > 1) {
        fprintf(stderr, "ERROR: --qual_lookup and --qual_linear are mutually "
                        "exclusive. Specify at most one.\n");
        return 1;
    }
    if (qual_override && enc_choice == ENC_AUTO) {
        fprintf(stderr, "ERROR: --qual_lookup / --qual_linear require an explicit "
                        "--encoding byte or --encoding nibble (not auto).\n");
        return 1;
    }
    if (qual_override && enc_choice == ENC_NONET) {
        fprintf(stderr, "ERROR: nonet encoding is lossless and ignores quality "
                        "scaling; remove --qual_lookup / --qual_linear.\n");
        return 1;
    }

    /* Scan results, reused by the LUT dispatch so the input is scanned at most
     * once. */
    uint8_t present[256];
    memset(present, 0, sizeof(present));
    int scan_done = 0, n_distinct = 0, scan_min_q = 0, scan_max_q = 0;
    int scanned_n_qual_char = 0;
    int auto_quality = 0;   /* 1 => build the lossless observed-value LUT       */

    /* A scan is needed to (a) choose the encoding under AUTO, or (b) decide
     * lossless-vs-3-bin for an explicit nibble with no override.  In a text
     * mode (no packing) the choice is moot. */
    int text_mode = (mode == 0 || !bin_write || keep_bases);

    if (enc_choice == ENC_AUTO && text_mode) {
        /* Text passthrough: resolve to byte so band/validation logic is
         * concrete; no quality LUT is applied to text records. */
        enc_choice = ENC_BYTE;
    } else if (enc_choice == ENC_AUTO) {
        fprintf(stderr, "Scanning %s for quality distribution (auto encoding)...\n",
                input_path);
        /* early_stop_over = 63: once a 64th distinct value appears the answer is
         * nonet (lossless for any input), so the scan halts early. */
        if (scan_quality_info(input_path, 33, present, &scanned_n_qual_char,
                              &scan_min_q, &scan_max_q, &n_distinct, 63) < 0) {
            fprintf(stderr, "ERROR: Could not scan input file for quality values.\n");
            return 1;
        }
        scan_done = 1;
        if (scan_max_q > phred_alphabet_max) scan_max_q = phred_alphabet_max;

        if      (n_distinct <= 3)  enc_choice = ENC_NIBBLE;
        else if (n_distinct <= 63) enc_choice = ENC_BYTE;
        else                       enc_choice = ENC_NONET;

        auto_quality = (enc_choice != ENC_NONET);  /* nonet needs no LUT */

        if (enc_choice == ENC_NONET)
            fprintf(stderr,
                "Auto encoding: >63 distinct non-N quality values "
                "(scan stopped early) -> nonet (lossless full Phred94).\n");
        else
            fprintf(stderr,
                "Auto encoding: %d distinct non-N quality value%s "
                "(Phred [%d..%d]) -> %s.\n",
                n_distinct, n_distinct == 1 ? "" : "s", scan_min_q, scan_max_q,
                enc_choice == ENC_NIBBLE ? "nibble (lossless)"
                                         : "byte (lossless)");
    } else if (enc_choice == ENC_NIBBLE && !qual_override && !text_mode) {
        /* Explicit nibble, default scaling: lossless if <= 3 distinct values,
         * otherwise the fixed 3-bin tiers.  early_stop_over = 3 means the scan
         * halts as soon as a 4th distinct value appears (the 3-bin tiers don't
         * depend on the full distribution), and otherwise runs to completion so
         * the <=3 lossless map has the exact observed values. */
        fprintf(stderr, "Scanning %s for quality distribution (nibble)...\n",
                input_path);
        if (scan_quality_info(input_path, 33, present, &scanned_n_qual_char,
                              &scan_min_q, &scan_max_q, &n_distinct, 3) < 0) {
            fprintf(stderr, "ERROR: Could not scan input file for quality values.\n");
            return 1;
        }
        scan_done = 1;
        if (scan_max_q > phred_alphabet_max) scan_max_q = phred_alphabet_max;

        if (n_distinct <= 3) {
            auto_quality = 1;   /* lossless observed-value map */
            fprintf(stderr,
                "Nibble: %d distinct non-N quality value%s (Phred [%d..%d]) "
                "-> mapped directly (lossless).\n",
                n_distinct, n_distinct == 1 ? "" : "s", scan_min_q, scan_max_q);
        } else {
            auto_quality = 0;   /* fall through to the fixed 3-bin tiers */
            fprintf(stderr,
                "Nibble: >3 distinct non-N quality values (scan stopped early) "
                "-> fixed Low/Medium/High 3-bin scaling (lossy).\n");
        }
    }

    /* Derive the concrete encoding flags consumed by the rest of the pipeline. */
    enc_nibble = (enc_choice == ENC_NIBBLE) ? 1 : 0;
    enc_9bit   = (enc_choice == ENC_NONET)  ? 1 : 0;

    /* Nibble encoding: 2 bases/byte. Requires a binary mode (1/2/3) and uses the
     * fixed 4-bit band offsets N=0,A=1,C=4,G=7,T=10 (quality scaled 1-3). */
    int lut_max_scaled = 63;
    if (enc_nibble) {
        if (mode == 0 || !bin_write || keep_bases) {
            /* Nibble packs 2 bases/byte, which is incompatible with a text mode
             * that stores bases as text. Rather than abort, warn and fall back
             * to byte encoding so the run still proceeds. */
            fprintf(stderr, "WARNING: --encoding nibble requires a binary mode (1, 2, or 3); "
                            "mode 0 stores bases as text. Falling back to byte encoding.\n");
            enc_nibble = 0;   /* proceed with the byte-encoding algorithm */
        } else {
            if (!gray_user_set) { gray_N = 0; gray_A = 1; gray_C = 4; gray_G = 7; gray_T = 10; }
            lut_max_scaled = 3;
        }
    }

    /* 9-bit (bit-plane) encoding: a byte plane in the standard byte-encoding
     * format plus a 1-bit-per-base companion plane (the "+63" high bit). Needs a
     * binary mode (1/2/3). Unlike byte/nibble it does NOT quantise quality
     * through a LUT — each of A/C/G/T carries the full 94 Phred scores (0..93)
     * losslessly. It deliberately keeps the standard byte-mode bands
     * {N:0,A:1,C:64,G:127,T:190} so the byte plane and the multi-chunk splitter
     * reuse the byte path unchanged. */
    if (enc_9bit) {
        if (mode == 0 || !bin_write || keep_bases) {
            fprintf(stderr, "WARNING: --encoding nonet requires a binary mode (1, 2, or 3); "
                            "mode 0 stores bases as text. Falling back to byte encoding.\n");
            enc_9bit = 0;
        }
        /* else: keep the byte-mode default grayscale bands (no change). */
    }

    /* -----------------------------------------------------------------------
     * Validate gray (grayscale) values for the chosen encoding.
     *
     * The gray values define where each base's quality band sits on disk.
     * The constraints are strict: only specific starting values are legal
     * because bands must exactly tile the available value space.
     *
     * gray_N is always 0: N bases carry no quality and are stored as byte 0.
     *
     * Byte encoding (1 base/byte, 63 quality levels per base):
     *   Each band spans [gray_X .. gray_X + 62].
     *   Valid starting values: {1, 64, 127, 190} — the only four non-overlapping
     *   bands of width 63 that fit in [1..253] (0=N, 254/255=escape bytes).
     *   All four values must be distinct.
     *
     * Nibble encoding (2 bases/byte, 3 quality levels per base):
     *   Valid starting values: {1, 4, 7, 10} — the four 3-value bands within
     *   the 12 usable nibble positions (nibble 0=N, 13-15=padding/reserved).
     *   All four values must be distinct.
     * ----------------------------------------------------------------------- */
    {
        /* gray_N must always be 0. */
        if (gray_N != 0) {
            fprintf(stderr,
                "ERROR: --gray_N must be 0 (N bases are always stored as byte value 0).\n");
            return 1;
        }

        int bases[4] = { gray_A, gray_C, gray_G, gray_T };
        const char *names[4] = { "A", "C", "G", "T" };

        if (enc_nibble) {
            /* Nibble: valid starts are {1, 4, 7, 10}. */
            int valid_nibble[4] = { 1, 4, 7, 10 };
            for (int i = 0; i < 4; i++) {
                int ok = 0;
                for (int j = 0; j < 4; j++)
                    if (bases[i] == valid_nibble[j]) { ok = 1; break; }
                if (!ok) {
                    fprintf(stderr,
                        "ERROR: --gray_%s %d is invalid for nibble encoding.\n"
                        "       Nibble mode packs 2 bases per byte with 3 quality levels each.\n"
                        "       Valid starting values are {1, 4, 7, 10} (one per base band).\n"
                        "       Defaults: --gray_A 1 --gray_C 4 --gray_G 7 --gray_T 10\n",
                        names[i], bases[i]);
                    return 1;
                }
            }
        } else {
            /* Byte: valid starts are {1, 64, 127, 190}. */
            int valid_byte[4] = { 1, 64, 127, 190 };
            for (int i = 0; i < 4; i++) {
                int ok = 0;
                for (int j = 0; j < 4; j++)
                    if (bases[i] == valid_byte[j]) { ok = 1; break; }
                if (!ok) {
                    fprintf(stderr,
                        "ERROR: --gray_%s %d is invalid for byte encoding.\n"
                        "       Byte mode stores one base per byte with 63 quality levels.\n"
                        "       Valid starting values are {1, 64, 127, 190} (one per base band).\n"
                        "       Defaults: --gray_A 1 --gray_C 64 --gray_G 127 --gray_T 190\n",
                        names[i], bases[i]);
                    return 1;
                }
            }
        }

        /* All four values must be distinct. */
        for (int i = 0; i < 4; i++) {
            for (int j = i + 1; j < 4; j++) {
                if (bases[i] == bases[j]) {
                    fprintf(stderr,
                        "ERROR: --gray_%s and --gray_%s both set to %d.\n"
                        "       Each base must use a different band starting value.\n",
                        names[i], names[j], bases[i]);
                    return 1;
                }
            }
        }
    }

    /* Build the quality lookup table.
     *
     * Precedence:
     *   nonet            -> no LUT (raw Phred94, lossless)
     *   --qual_lookup    -> explicit LUT file (byte/nibble)
     *   --qual_linear    -> fixed linear LUT (byte/nibble)
     *   auto_quality     -> lossless observed-value LUT from the auto scan
     *   else (explicit)  -> fixed per-encoding default (build_explicit_lut):
     *                       byte = 1-to-1 from Phred 0; nibble = 3-bin tiers.
     */
    uint8_t *quality_lookup_table = NULL;
    char    *quality_map_header   = NULL;   /* written to .fastr header */
    char    *quality_decode_header = NULL;  /* optional #QUALITY_DECODE reps  */
    int      n_qual_char          = 0;      /* ASCII quality byte for N-base positions */

    /* If the auto scan ran, it already found the N-base quality byte. */
    if (scan_done && scanned_n_qual_char > 0)
        n_qual_char = scanned_n_qual_char;

    if (enc_9bit) {
        fprintf(stderr,
            "nonet encoding: each A/C/G/T carries the full 94 Phred "
            "scores (0..93) losslessly; no quality LUT used.\n");

    } else if (qual_lookup_path) {
        quality_lookup_table = load_quality_lookup_table(qual_lookup_path,
                                                          lut_max_scaled, NULL);
        if (!quality_lookup_table) {
            fprintf(stderr, "ERROR: Failed to load quality lookup table from: %s\n",
                    qual_lookup_path);
            return 1;
        }
        quality_map_header = lut_to_header_string(quality_lookup_table);

    } else if (qual_linear) {
        quality_lookup_table = build_linear_lut(lut_max_scaled);
        if (!quality_lookup_table) {
            fprintf(stderr, "ERROR: Failed to build linear quality LUT.\n");
            return 1;
        }
        quality_map_header = lut_to_header_string(quality_lookup_table);

    } else if (auto_quality) {
        /* Lossless observed-value LUT (auto byte/nibble, or explicit nibble with
         * <=3 distinct), built from the present[] bitmap captured by the scan.
         * The selection message was already printed during resolution. */
        quality_lookup_table = build_auto_lut(present, n_distinct,
                                              scan_min_q, scan_max_q,
                                              lut_max_scaled, seq_type);
        if (!quality_lookup_table) {
            fprintf(stderr, "ERROR: Failed to build auto quality LUT.\n");
            return 1;
        }
        quality_map_header = lut_to_header_string(quality_lookup_table);

        /* Nibble's 3 quality slots have no spare buffer slot, so the decoder's
         * largest/smallest sweep cannot recover a gapped middle value.  When
         * the data fits losslessly (<= n_slots distinct), record the exact
         * per-slot representatives so the decoder reproduces them verbatim. */
        if (enc_nibble && n_distinct <= lut_max_scaled) {
            int32_t reps[63];
            int nrep = build_decode_representatives(present, quality_lookup_table, reps);
            if (nrep > 0)
                quality_decode_header = decode_reps_to_header_string(reps, nrep);
        }

    } else {
        /* Explicit byte/nibble with no quality override: fixed, scan-free
         * per-encoding scaling. */
        quality_lookup_table = build_explicit_lut(lut_max_scaled);
        if (!quality_lookup_table) {
            fprintf(stderr, "ERROR: Failed to build explicit quality LUT.\n");
            return 1;
        }
        quality_map_header = lut_to_header_string(quality_lookup_table);
        if (lut_max_scaled == 63)
            fprintf(stderr,
                "Explicit byte: 1-to-1 Phred->slot from 0 "
                "(lossless Phred 0..62; Phred >=63 capped down).\n");
        /* (explicit nibble's >3 3-bin selection was reported during resolution) */
    }

    /* Build base map */
    uint8_t base_map[256];
    memset(base_map, 0, sizeof(base_map));
    base_map[(uint8_t)'N'] = (uint8_t)gray_N;
    base_map[(uint8_t)'A'] = (uint8_t)gray_A;
    base_map[(uint8_t)'G'] = (uint8_t)gray_G;
    base_map[(uint8_t)'C'] = (uint8_t)gray_C;
    base_map[(uint8_t)'T'] = (uint8_t)gray_T;
    /* Also handle lowercase */
    base_map[(uint8_t)'n'] = (uint8_t)gray_N;
    base_map[(uint8_t)'a'] = (uint8_t)gray_A;
    base_map[(uint8_t)'g'] = (uint8_t)gray_G;
    base_map[(uint8_t)'c'] = (uint8_t)gray_C;
    base_map[(uint8_t)'t'] = (uint8_t)gray_T;

    int max_base = gray_N > gray_A ? gray_N : gray_A;
    if (gray_G > max_base) max_base = gray_G;
    if (gray_C > max_base) max_base = gray_C;
    if (gray_T > max_base) max_base = gray_T;
    if (enc_nibble) {
        if (max_base + 2 > 12) {
            fprintf(stderr, "ERROR: nibble base offsets too high. max(%d) + 2 must be <= 12 "
                            "(nibble values 13-15 are reserved)\n", max_base);
            return 1;
        }
    } else if (max_base + 62 > 252) {
        fprintf(stderr, "ERROR: Base encoding values too high. max(%d) + 62 must be <= 252 "
                        "(bytes 253-255 are reserved for escapes)\n", max_base);
        return 1;
    }

    /* Build phred map */
    uint8_t *phred_map = create_phred_quality_map(33, phred_alphabet_max);

    /* Auto-detect second header unless user explicitly disabled it.
     * scan_second_head() reads only the first record — negligible cost.   */
    if (no_second_head) {
        second_head = 0;
    } else if (second_head == -1) {
        int det = scan_second_head(input_path);
        second_head = (det == 1) ? 1 : 0;
        if (det == 1)
            fprintf(stderr, "Auto-detected duplicate '+' header lines; "
                            "writing #SECOND_HEAD=y (use --no_second_head to strip).\n");
    }
    /* else: second_head was set explicitly — leave it unchanged */

    /* n_qual_char: the ASCII quality byte used at N-base positions.
     * When the encoding scan ran (auto, or explicit nibble), scan_quality_info
     * already populated this in a single pass above.  For the no-scan modes
     * (explicit byte/nonet, --qual_linear, --qual_lookup) we probe the file head
     * now. */
    if (n_qual_char == 0 && bin_write && !keep_bases) {
        n_qual_char = scan_n_quality(input_path);
    }
    if (n_qual_char > 0)
        fprintf(stderr, "N-base quality: '%c' (Phred %d) — writing #N_QUALITY=%c.\n",
                        (char)n_qual_char, n_qual_char - 33, (char)n_qual_char);

    /* Timing */
    clock_t t_start = clock();

    convert_fastq_to_fastr(
        input_path, base_map, output_path, phred_map,
        quality_lookup_table, quality_map_header, quality_decode_header, bin_write,
        compress_hdr, seq_type, NULL,   /* sra_accession removed (no CLI flag) */
        keep_bases, keep_qual,
        0,            /* multiple_flowcells */
        rm_repeat_hdr, phred_alphabet_max,
        paired, paired_mode,
        (size_t)chunk_size_mb * 1024 * 1024,
        threads, adaptive_sample,
        mode, mode3_headers,
        second_head, n_qual_char, verbose_flag, enc_nibble, enc_9bit,
        gzip_level, gzip_comment);

    clock_t t_end = clock();
    fprintf(stderr, "Conversion completed in %.4f seconds\n",
            (double)(t_end - t_start) / CLOCKS_PER_SEC);
    fprintf(stderr, "Output saved to %s\n", output_path);

    free(phred_map);
    free(quality_lookup_table);
    free(quality_map_header);
    free(quality_decode_header);
    fprintf(stderr, "toFASTR version %s\n", VERSION);
    return 0;
}
