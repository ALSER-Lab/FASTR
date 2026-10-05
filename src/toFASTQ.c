/*
 * toFASTQ.c — Reconstruct FASTQ files from FASTR.
 */
#define _FILE_OFFSET_BITS 64  /* large-file support: off_t / fseeko are 64-bit */
#include "toFASTQ_base_mapping.h"
#include "toFASTQ_header_indexing.h"
#include "toFASTQ_metadata_parser.h"
#include "toFASTQ_quality_reconstruction.h"
#include "toFASTQ_reconstruction_worker.h"
#include "toFASTR_quality_processing.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <stdint.h>

#ifdef _WIN32
#include <windows.h>
#else
#include <unistd.h>
#include <pthread.h>
#endif

#include "ordered_pool.h"
#include <errno.h>
#include <zlib.h>

/* -------------------------------------------------------------------------
 * Transparent gunzip on read.
 *
 * toFASTR --gzip writes a standard gzip stream whose payload is FASTR. If the
 * input begins with the gzip magic (1F 8B), inflate it to a temporary FASTR
 * file and reconstruct from that (the reconstructor needs a seekable file).
 * Returns 1 and fills `tmp` (caller unlinks) when it inflated; 0 when the input
 * is plain FASTR (use it directly); -1 on error.
 * ------------------------------------------------------------------------- */
static int gunzip_to_temp_if_needed(const char *in, char *tmp, size_t tmpsz)
{
    FILE *f = fopen(in, "rb");
    if (!f) return 0;                 /* let the normal path report the error */
    unsigned char magic[2] = { 0, 0 };
    size_t got = fread(magic, 1, 2, f);
    fclose(f);
    if (got < 2 || magic[0] != 0x1F || magic[1] != 0x8B)
        return 0;                     /* not gzip — plain FASTR */

    snprintf(tmp, tmpsz, "%s.ungz_tmp_%d", in, (int)getpid());
    gzFile gz = gzopen(in, "rb");
    if (!gz) { fprintf(stderr, "toFASTQ: gzopen failed for %s\n", in); return -1; }
    FILE *out = fopen(tmp, "wb");
    if (!out) {
        fprintf(stderr, "toFASTQ: cannot create temp %s: %s\n", tmp, strerror(errno));
        gzclose(gz); return -1;
    }
    char buf[1 << 16];
    int n, err = 0;
    while ((n = gzread(gz, buf, (unsigned)sizeof buf)) > 0) {
        if (fwrite(buf, 1, (size_t)n, out) != (size_t)n) { err = 1; break; }
    }
    if (n < 0) {
        int ze; const char *msg = gzerror(gz, &ze);
        fprintf(stderr, "toFASTQ: gunzip error: %s\n", msg ? msg : "(unknown)");
        err = 1;
    }
    gzclose(gz);
    if (fclose(out) != 0) err = 1;
    if (err) { unlink(tmp); return -1; }
    return 1;
}

/* -------------------------------------------------------------------------
 * Adapters plugging FASTR->FASTQ reconstruction into ordered_pool.
 * Producer streams precomputed chunk descriptors, workers reconstruct in
 * parallel (each reads its own file slice), the writer emits in chunk order.
 * -------------------------------------------------------------------------*/
typedef struct {
    ChunkData *arr;
    int        n;
    int        i;
    FILE      *rf;      /* sequential file handle; NULL = let worker do its own I/O */
} DecProducerCtx;

typedef struct {
    FILE *outfile;
    int  *total;
} DecWriteCtx;

static void *dec_next_job(void *ctx)
{
    DecProducerCtx *p = (DecProducerCtx *)ctx;
    if (p->i >= p->n) return NULL;
    ChunkData *cd = &p->arr[p->i++];

    /* Read this chunk's data now, sequentially from the shared file handle.
     * Only one thread calls dec_next_job at a time (ordered_pool serialises
     * producers), so no locking is needed on p->rf.                        */
    if (p->rf && cd->data == NULL) {
        size_t clen = (size_t)(cd->abs_end - cd->abs_start);
        uint8_t *buf = (uint8_t *)malloc(clen);
        if (buf) {
            size_t total = 0;
            while (total < clen) {
                size_t got = fread(buf + total, 1, clen - total, p->rf);
                if (got == 0) break;
                total += got;
            }
            cd->data     = buf;
            cd->data_len = total;
        }
        /* If malloc failed: cd->data stays NULL and the worker falls back to
         * its own fopen/fseeko path — graceful degradation, no crash.      */
    }
    return cd;
}

static void *dec_process(void *job, void *pctx)
{
    return process_chunk_worker_reconstruction(
        (const ChunkData *)job, (const ReconstructionParams *)pctx);
}

static void dec_free_result(void *res)
{
    if (!res) return;
    ChunkResult *r = (ChunkResult *)res;
    /* Free the input data buffer now that the worker is done with it.
     * This is the key to bounded memory use: each chunk's read buffer is
     * released as soon as its result is consumed by the writer.           */
    if (r->source_chunk) {
        free(r->source_chunk->data);
        r->source_chunk->data     = NULL;
        r->source_chunk->data_len = 0;
    }
    chunk_result_free(r);
}

static void dec_write_result(void *res_, void *wctx_)
{
    ChunkResult *res = (ChunkResult *)res_;
    DecWriteCtx *w   = (DecWriteCtx *)wctx_;
    if (!res) return;
    if (res->output_bytes)
        fwrite(res->output_bytes, 1, res->output_len, w->outfile);
    *w->total += res->sequences_processed;
}

/* -------------------------------------------------------------------------
 * get_file_size
 * -------------------------------------------------------------------------*/
static int64_t get_file_size(const char *path)
{
    FILE *f = fopen(path, "rb");
    if (!f) return -1;
    fseeko(f, 0, SEEK_END);
    int64_t sz = (int64_t)ftello(f);
    fclose(f);
    return sz;
}

/* -------------------------------------------------------------------------
 * ChunkStreamer — incremental chunk boundary discovery for modes 1/2/3.
 *
 * The previous design scanned the ENTIRE input once up front just to compute
 * chunk boundaries + per-chunk start_seq, then read the whole file a SECOND
 * time to decode.  That doubled I/O and — worse — delayed the very first byte
 * of output until the full file had been scanned (high "time to first output"
 * on large files).
 *
 * This streamer fuses boundary detection with the chunk read: it reads the file
 * exactly once and yields one ChunkData at a time.  The first chunk becomes
 * available after reading only ~chunk_size bytes, so the worker pool starts
 * decoding (and the writer starts emitting) almost immediately.
 *
 * The boundary + record-counting state machine reproduces the original scan
 * byte-for-byte, so chunk ranges and start_seq_idx — and therefore the decoded
 * FASTQ — are identical to the previous build.  Marker rules:
 *   mode 1/2 : a record starts at '@' immediately following '\n' (or at the
 *              very first payload byte).  A chunk closes at such an '@' once the
 *              chunk has reached chunk_size; that '@' belongs to the NEXT chunk.
 *   mode 3   : every '\n' ends a record; a chunk closes after a '\n' once the
 *              chunk has reached chunk_size.
 * Mode 0 keeps its original plain-text pre-scan (cheap, multi-line records).
 * ------------------------------------------------------------------------- */
typedef struct {
    FILE    *f;
    int      mode;
    int64_t  file_size;
    int64_t  chunk_size_bytes;

    uint8_t *buf;            /* refill buffer                                  */
    size_t   buf_cap;
    size_t   buf_len;
    size_t   buf_pos;
    int      eof;

    int64_t  cur_abs;        /* abs offset of buf[buf_pos] (next unconsumed)   */
    int64_t  chunk_start;    /* abs offset where the current chunk begins      */
    int64_t  total_records;  /* cumulative records in all CLOSED chunks        */
    int      chunk_records;  /* records counted so far in the current chunk    */
    int      prev_nl;        /* previous consumed byte was '\n'                */
    int      carry_at;       /* 1 => buf[buf_pos] is the '@' that opens this
                                chunk (mode 1/2), already counted, not consumed */
    int      done;
    int      next_id;
} ChunkStreamer;

static int chunk_streamer_init(ChunkStreamer *s, const char *path, int mode,
                               int64_t file_size, int64_t chunk_size_bytes,
                               int64_t data_start_byte)
{
    memset(s, 0, sizeof(*s));
    s->f = fopen(path, "rb");
    if (!s->f) return -1;
    if (data_start_byte > 0) fseeko(s->f, (off_t)data_start_byte, SEEK_SET);
    s->mode             = mode;
    s->file_size        = file_size;
    s->chunk_size_bytes = chunk_size_bytes > 0 ? chunk_size_bytes : 1;
    s->buf_cap          = 1u << 20;            /* 1 MB refill buffer */
    s->buf              = (uint8_t *)malloc(s->buf_cap);
    s->cur_abs          = data_start_byte;
    s->chunk_start      = data_start_byte;
    s->prev_nl          = 1;                   /* file start acts as after-'\n' */
    if (!s->buf) { fclose(s->f); s->f = NULL; return -1; }
    return 0;
}

static void chunk_streamer_free(ChunkStreamer *s)
{
    if (!s) return;
    if (s->f) fclose(s->f);
    free(s->buf);
    s->f = NULL; s->buf = NULL;
}

/* Refill the buffer if exhausted.  Returns 1 if at least one byte is available. */
static int cs_have(ChunkStreamer *s)
{
    if (s->buf_pos < s->buf_len) return 1;
    if (s->eof) return 0;
    s->buf_len = fread(s->buf, 1, s->buf_cap, s->f);
    s->buf_pos = 0;
    if (s->buf_len == 0) { s->eof = 1; return 0; }
    return 1;
}

/* Produce the next chunk, or NULL when the stream is exhausted. */
static ChunkData *chunk_streamer_next(ChunkStreamer *s)
{
    if (s->done) return NULL;

    size_t   out_cap = (size_t)s->chunk_size_bytes + (64u << 10);
    uint8_t *out     = (uint8_t *)malloc(out_cap);
    size_t   out_len = 0;
    if (!out) { s->done = 1; return NULL; }

    int64_t this_start     = s->chunk_start;
    int     this_start_seq = (int)s->total_records;

#define CS_APPEND_RUN(src, n) do {                                   \
        size_t _n = (n);                                             \
        if (out_len + _n > out_cap) {                                \
            while (out_len + _n > out_cap) out_cap <<= 1;            \
            out = (uint8_t *)realloc(out, out_cap);                  \
        }                                                            \
        memcpy(out + out_len, (src), _n);                            \
        out_len += _n;                                               \
    } while (0)

    /* mode 1/2: prepend the carried '@' that opens this chunk (already counted). */
    if (s->carry_at && cs_have(s)) {
        uint8_t c = s->buf[s->buf_pos];
        CS_APPEND_RUN(&c, 1);
        s->buf_pos++; s->cur_abs++;
        s->prev_nl  = (c == '\n');   /* '@' => 0 */
        s->carry_at = 0;
    }

    if (s->mode == 3) {
        while (cs_have(s)) {
            uint8_t *base = s->buf + s->buf_pos;
            size_t   avail = s->buf_len - s->buf_pos;
            uint8_t *nl = (uint8_t *)memchr(base, '\n', avail);
            if (!nl) {                       /* no record end in this fill */
                CS_APPEND_RUN(base, avail);
                s->buf_pos += avail; s->cur_abs += (int64_t)avail;
                continue;
            }
            size_t run = (size_t)(nl - base) + 1;     /* include the '\n' */
            int64_t nl_abs = s->cur_abs + (int64_t)run - 1;
            s->chunk_records++;                       /* this '\n' ends a record */
            CS_APPEND_RUN(base, run);
            s->buf_pos += run; s->cur_abs += (int64_t)run;
            if (nl_abs - s->chunk_start + 1 >= s->chunk_size_bytes) {
                s->total_records += s->chunk_records;
                s->chunk_records  = 0;
                s->chunk_start    = s->cur_abs;       /* = nl_abs + 1 (boundary) */
                goto emit;
            }
        }
    } else {
        /* modes 1/2 */
        while (cs_have(s)) {
            if (s->prev_nl) {
                uint8_t c = s->buf[s->buf_pos];
                if (c == '@') {
                    int64_t abs_pos = s->cur_abs;
                    if (abs_pos - s->chunk_start + 1 >= s->chunk_size_bytes) {
                        /* boundary: this '@' opens the NEXT chunk. */
                        s->total_records += s->chunk_records;
                        s->chunk_records  = 1;        /* '@' counts for next chunk */
                        s->chunk_start    = abs_pos;
                        s->carry_at       = 1;        /* leave '@' unconsumed */
                        goto emit;
                    }
                    s->chunk_records++;
                    CS_APPEND_RUN(&c, 1);
                    s->buf_pos++; s->cur_abs++;
                    s->prev_nl = 0;
                    continue;
                }
                /* prev_nl but not '@': copy one byte, clear prev_nl */
                CS_APPEND_RUN(&c, 1);
                s->buf_pos++; s->cur_abs++;
                s->prev_nl = 0;
                continue;
            }
            /* prev_nl == 0: bulk-copy through the next '\n'. */
            uint8_t *base = s->buf + s->buf_pos;
            size_t   avail = s->buf_len - s->buf_pos;
            uint8_t *nl = (uint8_t *)memchr(base, '\n', avail);
            size_t   run = nl ? (size_t)(nl - base) + 1 : avail;
            CS_APPEND_RUN(base, run);
            s->buf_pos += run; s->cur_abs += (int64_t)run;
            s->prev_nl = (nl != NULL);
        }
    }

    /* EOF: flush the final (possibly partial) chunk. */
    s->done = 1;
    if (out_len == 0) { free(out); return NULL; }
    {
        ChunkData *cd = (ChunkData *)malloc(sizeof(ChunkData));
        if (!cd) { free(out); return NULL; }
        cd->chunk_id      = s->next_id++;
        cd->abs_start     = this_start;
        cd->abs_end       = s->file_size;
        cd->start_seq_idx = this_start_seq;
        cd->data          = out;
        cd->data_len      = out_len;
        return cd;
    }

emit:
    {
        ChunkData *cd = (ChunkData *)malloc(sizeof(ChunkData));
        if (!cd) { free(out); s->done = 1; return NULL; }
        cd->chunk_id      = s->next_id++;
        cd->abs_start     = this_start;
        cd->abs_end       = s->chunk_start;   /* boundary just set */
        cd->start_seq_idx = this_start_seq;
        cd->data          = out;
        cd->data_len      = out_len;
        return cd;
    }
#undef CS_APPEND_RUN
}

/* Producer ctx + callback for the ordered pool (streaming variant). */
typedef struct { ChunkStreamer *s; } DecStreamCtx;

static void *dec_stream_next_job(void *ctx)
{
    DecStreamCtx *p = (DecStreamCtx *)ctx;
    return chunk_streamer_next(p->s);   /* pool serialises producer calls */
}

/* Free callback for streaming results: also release the heap ChunkData. */
static void dec_stream_free_result(void *res)
{
    if (!res) return;
    ChunkResult *r = (ChunkResult *)res;
    if (r->source_chunk) {
        free(r->source_chunk->data);
        free(r->source_chunk);          /* ChunkData itself is heap-allocated */
    }
    chunk_result_free(r);
}

/* -------------------------------------------------------------------------
 * reconstruct_fastq
 * -------------------------------------------------------------------------*/
static void reconstruct_fastq(const char *input_path, const char *output_path,
                               int chunk_size_mb, int num_workers,
                               const char *mode3_headers_file,
                               int verbose, int no_second_head)
{
    size_t chunk_size_bytes = (size_t)chunk_size_mb * 1024 * 1024;
    int64_t file_size = get_file_size(input_path);
    if (file_size < 0) { fprintf(stderr, "Cannot open %s\n", input_path); return; }

    /* Read header for metadata parsing (up to 1MB) */
    size_t header_read = (size_t)file_size < 1024*1024 ? (size_t)file_size : 1024*1024;
    uint8_t *header_data = (uint8_t *)malloc(header_read);
    FILE *f = fopen(input_path, "rb");
    if (!f) { free(header_data); return; }
    size_t got = fread(header_data, 1, header_read, f);
    fclose(f);
    if (got < header_read) header_read = got;   /* parse only what was read */

    /* Parse metadata */
    ParsedMetadata *pm = parse_metadata_header(header_data, header_read);
    free(header_data);
    if (!pm) { fprintf(stderr, "Failed to parse metadata\n"); return; }

    /* Resolve grayscale values */
    int gray_N = 0, gray_A = 1, gray_C = 64, gray_G = 127, gray_T = 190;
    if (pm->has_grayscale_vals) {
        gray_N = pm->grayscale_vals[0];
        gray_A = pm->grayscale_vals[1];
        gray_C = pm->grayscale_vals[2];
        gray_G = pm->grayscale_vals[3];
        gray_T = pm->grayscale_vals[4];
        fprintf(stderr, "Using grayscale values from metadata: N=%d A=%d C=%d G=%d T=%d\n",
                gray_N, gray_A, gray_C, gray_G, gray_T);
    } else {
        fprintf(stderr, "Using default grayscale values\n");
    }

    int mode             = pm->detected_mode;
    int encoding_nibble  = pm->encoding_nibble;
    int encoding_9bit    = pm->encoding_9bit;
    int phred_alphabet_max = (pm->phred_alphabet_max >= 0) ? pm->phred_alphabet_max : 93;
    int phred_offset     = 33;
    int length_flag      = pm->length_flag;
    int second_head_flag = pm->second_head_flag;
    /* --no_second_head overrides the stored value: always output bare '+' */
    if (no_second_head) second_head_flag = 0;
    const char *sra_acc  = pm->sra_accession;
    MetadataBlockArray *metadata_blocks = pm->metadata_blocks;
    int64_t data_start_byte = (int64_t)pm->data_start_byte;

    /* Create base maps */
    int32_t *subtract_table = create_base_map(gray_N, gray_A, gray_C, gray_G, gray_T);
    uint8_t *reverse_map    = reverse_base_map(gray_N, gray_A, gray_C, gray_G, gray_T);

    /* Build inverse quality table from #QUALITY_MAP stored in .fastr header. */
    int n_meta = (int)(metadata_blocks ? metadata_blocks->count : 0);
    int32_t **inverse_tables = (int32_t **)calloc(n_meta > 0 ? n_meta : 1, sizeof(int32_t *));
    int n_quality = pm->n_quality_phred;   /* Phred for N-base quality (0 if absent/default) */

    uint8_t *forward_lut = NULL;

    if (pm->quality_map && pm->quality_map[0]) {
        /* Self-describing: use the map stored in the .fastr header. */
        forward_lut = lut_from_header_string(pm->quality_map);
        if (forward_lut)
            fprintf(stderr, "Using quality map from .fastr header (#QUALITY_MAP).\n");
        else
            fprintf(stderr, "WARNING: #QUALITY_MAP in header is malformed; "
                            "quality will not be reconstructed.\n");
    }

    if (forward_lut) {
        size_t inv_len = 0;
        int32_t *inv = build_inverse_lut(forward_lut, 256, &inv_len);
        free(forward_lut);
        /* If the encoder recorded exact per-slot representatives, apply them
         * (fixes nibble's gapped middle values that the sweep can't recover). */
        if (inv && pm->quality_decode && pm->quality_decode[0]) {
            apply_decode_representatives(inv, inv_len, pm->quality_decode);
            fprintf(stderr, "Using exact decode representatives (#QUALITY_DECODE).\n");
        }
        int slots = n_meta > 0 ? n_meta : 1;
        for (int mi = 0; mi < slots; mi++)
            inverse_tables[mi] = inv;
        if (n_meta == 0) n_meta = 1;
    }

    /* Build header index for mode 3 */
    HeaderIndex *header_idx = NULL;
    if (mode == 3 && mode3_headers_file) {
        header_idx = build_header_index(mode3_headers_file);
    } else if (mode == 3) {
        fprintf(stderr, "WARNING: No header file specified for mode 3, using fallback @seq structure\n");
    }

    /* ---- Build chunk list ---- */
    /* -----------------------------------------------------------------------
     * Build chunk list + start_seq_idx in ONE sequential forward pass.
     *
     * For modes 1/2/3 the FASTR payload uses escaped binary so '\n' and '@'
     * are unambiguous structural markers.  We read the file once with a
     * streaming buffer, simultaneously:
     *   - identifying chunk boundaries (every ~chunk_size_bytes bytes, snapped
     *     to the next record start so records are never split across chunks)
     *   - counting records per chunk so start_seq_idx requires zero extra I/O
     *
     * Record-start markers:
     *   Mode 0: '@' after '\n' (plain FASTQ headers in the FASTR file)
     *   Mode 1/2: '@' after '\n' (compressed/original headers)
     *   Mode 3: '\n' boundaries only (no '@' in payload; 1 line per record)
     *
     * For mode 0 we keep the existing rpos[] record-position scan unchanged
     * because mode 0 is plain text with variable-length multi-line records.
     * ----------------------------------------------------------------------- */
    typedef struct {
        int64_t abs_start;
        int64_t abs_end;
        int64_t start_seq;   /* cumulative record count before this chunk */
    } ChunkBounds;
    int chunks_cap = 256, n_chunks = 0;
    ChunkBounds *cbounds = (ChunkBounds *)malloc(chunks_cap * sizeof(ChunkBounds));

    if (mode == 0) {
        /* Mode 0: FASTR stores plain FASTQ text (header + seq + '+' + qual).
         * Each record is exactly 4 newline-terminated lines.
         * We scan with a fixed 1 MB buffer and count newlines; every 4th newline
         * ends a complete record.  No unbounded buffer accumulation — this works
         * correctly for any read length including very long ONT/PacBio reads.   */
        FILE *sf = fopen(input_path, "rb");
        if (!sf) { fprintf(stderr, "toFASTQ: cannot open %s\n", input_path); goto cleanup; }
        fseeko(sf, (off_t)data_start_byte, SEEK_SET);

        const size_t SCAN_BUF = 1u << 20;   /* 1 MB fixed buffer */
        uint8_t *sbuf = (uint8_t *)malloc(SCAN_BUF);
        int64_t *rpos = (int64_t *)malloc(256 * sizeof(int64_t));
        int rpos_cap = 256, n_rpos = 0;

        rpos[n_rpos++] = data_start_byte;   /* first record starts here */

        int64_t file_pos  = data_start_byte;
        int     nl_count  = 0;              /* newlines seen since last record start */
        size_t  nr;

        while ((nr = fread(sbuf, 1, SCAN_BUF, sf)) > 0) {
            for (size_t i = 0; i < nr; i++) {
                if (sbuf[i] == '\n') {
                    nl_count++;
                    if (nl_count == 4) {
                        /* End of a complete FASTQ record.  Next byte = new record. */
                        nl_count = 0;
                        int64_t next_rec_pos = file_pos + (int64_t)i + 1;
                        if (next_rec_pos < file_size) {
                            if (n_rpos >= rpos_cap) {
                                rpos_cap *= 2;
                                rpos = (int64_t *)realloc(rpos, rpos_cap * sizeof(int64_t));
                            }
                            rpos[n_rpos++] = next_rec_pos;
                        }
                    }
                }
            }
            file_pos += (int64_t)nr;
        }
        fclose(sf);
        free(sbuf);

        /* Build ChunkBounds from rpos[].
         * Each entry in rpos is the absolute file offset of a record start.
         * Group consecutive records into chunks of ~chunk_size_bytes.          */
        int64_t target = (int64_t)chunk_size_bytes;
        int chunk_start_ri = 0;
        int64_t chunk_bytes = 0;
        for (int ri = 1; ri < n_rpos; ri++) {
            int64_t rec_sz = rpos[ri] - rpos[ri - 1];
            if (chunk_bytes + rec_sz > target && chunk_bytes > 0) {
                if (n_chunks >= chunks_cap) {
                    chunks_cap *= 2;
                    cbounds = (ChunkBounds *)realloc(cbounds, chunks_cap * sizeof(ChunkBounds));
                }
                cbounds[n_chunks].abs_start = rpos[chunk_start_ri];
                cbounds[n_chunks].abs_end   = rpos[ri];
                cbounds[n_chunks].start_seq = (int64_t)chunk_start_ri;
                n_chunks++;
                chunk_start_ri = ri;
                chunk_bytes    = rec_sz;
            } else {
                chunk_bytes += rec_sz;
            }
        }
        /* Flush last chunk */
        if (chunk_start_ri < n_rpos) {
            if (n_chunks >= chunks_cap) {
                chunks_cap *= 2;
                cbounds = (ChunkBounds *)realloc(cbounds, chunks_cap * sizeof(ChunkBounds));
            }
            cbounds[n_chunks].abs_start = rpos[chunk_start_ri];
            cbounds[n_chunks].abs_end   = file_size;
            cbounds[n_chunks].start_seq = (int64_t)chunk_start_ri;
            n_chunks++;
        }
        free(rpos);
    }   /* end mode-0 pre-scan; modes 1/2/3 are streamed during decode */

    fprintf(stderr, "Reconstructing FASTQ...\n");

    /* Build ChunkData array (mode 0 only — modes 1/2/3 stream chunks below). */
    int lines_per_record = (mode == 3) ? 1 : 2;   /* kept for reference */
    (void)lines_per_record;

    ChunkData *chunk_data_arr = NULL;
    if (mode == 0) {
        chunk_data_arr = (ChunkData *)malloc((size_t)n_chunks * sizeof(ChunkData));
        for (int ci = 0; ci < n_chunks; ci++) {
            chunk_data_arr[ci].chunk_id      = ci;
            chunk_data_arr[ci].abs_start     = cbounds[ci].abs_start;
            chunk_data_arr[ci].abs_end       = cbounds[ci].abs_end;
            chunk_data_arr[ci].start_seq_idx = (int)cbounds[ci].start_seq;
            chunk_data_arr[ci].data          = NULL;   /* filled lazily per chunk */
            chunk_data_arr[ci].data_len      = 0;
        }
    }
    free(cbounds);

    /* -----------------------------------------------------------------------
     * Lazy per-chunk I/O: open a single sequential file handle and read each
     * chunk's data just before it is submitted to the worker pool.
     *
     * This keeps at most (pool_capacity) chunks in memory at once instead of
     * loading the entire file upfront.  For a 140 GB file with 17917 chunks,
     * bulk pre-read would require ~140 GB of RAM; lazy reading needs only
     * ~(n_workers * 2) * chunk_size bytes — a few hundred MB at most.
     *
     * The file handle is stored in DecProducerCtx and advanced sequentially;
     * dec_next_job reads the next chunk's bytes before handing it to the pool.
     * ----------------------------------------------------------------------- */
    FILE *chunk_rf = NULL;
    if (mode == 0) {
        chunk_rf = fopen(input_path, "rb");
        if (chunk_rf && n_chunks > 0)
            fseeko(chunk_rf, (off_t)chunk_data_arr[0].abs_start, SEEK_SET);
    }

    /* Build reconstruction params */

    /* Pre-computed 256-byte decode tables: eliminates per-byte arithmetic in the
     * decode hot loop. Built once here; all chunks and threads share them read-only. */
    static uint8_t unescape_tbl[256];
    static uint8_t decode_qual_tbl[256];
    int32_t *inv0 = (inverse_tables && (n_meta > 0)) ? inverse_tables[0] : NULL;
    build_decode_tables(subtract_table, inv0,
                        phred_alphabet_max, phred_offset, n_quality,
                        unescape_tbl, decode_qual_tbl);

    ReconstructionParams rparams = {0};
    rparams.mmap_path          = input_path;
    rparams.reverse_map        = reverse_map;
    rparams.subtract_table     = subtract_table;
    rparams.metadata_blocks    = metadata_blocks;
    rparams.inverse_tables     = inverse_tables;
    rparams.n_inverse_tables   = (metadata_blocks ? (int)metadata_blocks->count : 0) > n_meta
                                  ? (int)metadata_blocks->count : n_meta;
    rparams.phred_alphabet_max = phred_alphabet_max;
    rparams.phred_offset       = phred_offset;
    rparams.n_quality          = n_quality;
    rparams.encoding_nibble    = encoding_nibble;
    rparams.encoding_9bit      = encoding_9bit;
    rparams.sra_acc            = sra_acc;
    rparams.mode               = mode;
    rparams.headers_file_path  = mode3_headers_file;
    rparams.header_offsets     = header_idx ? header_idx->offsets : NULL;
    rparams.header_count       = header_idx ? header_idx->count   : 0;
    rparams.data_start_byte    = data_start_byte;
    rparams.length_flag        = length_flag;
    rparams.second_head_flag   = second_head_flag;
    rparams.unescape           = unescape_tbl;
    rparams.decode_qual        = (!encoding_nibble && inv0) ? decode_qual_tbl : NULL;

    /* Open output */
    FILE *outfile = (strcmp(output_path, "-") == 0)
                    ? stdout
                    : fopen(output_path, "wb");
    if (!outfile) { perror("fopen output"); goto cleanup; }

    int total_sequences = 0;

    /* Streamer for modes 1/2/3 (chunks discovered + read in a single pass). */
    ChunkStreamer streamer;
    int use_stream = (mode != 0);
    if (use_stream) {
        if (chunk_streamer_init(&streamer, input_path, mode, file_size,
                                (int64_t)chunk_size_bytes, data_start_byte) != 0) {
            fprintf(stderr, "toFASTQ: cannot open %s for streaming\n", input_path);
            fclose(outfile);
            goto cleanup;
        }
    }

    if (num_workers <= 1) {
        if (use_stream) {
            /* Single-threaded streaming: read+decode+write one chunk at a time,
             * so output begins after the first ~chunk_size bytes are read. */
            ChunkData *cd;
            while ((cd = chunk_streamer_next(&streamer)) != NULL) {
                ChunkResult *res = process_chunk_worker_reconstruction(cd, &rparams);
                if (res) {
                    if (res->output_bytes)
                        fwrite(res->output_bytes, 1, res->output_len, outfile);
                    total_sequences += res->sequences_processed;
                    chunk_result_free(res);
                }
                free(cd->data);
                free(cd);
            }
            chunk_streamer_free(&streamer);
        } else {
        for (int ci = 0; ci < n_chunks; ci++) {
            /* Read this chunk sequentially. */
            if (chunk_rf && chunk_data_arr[ci].data == NULL) {
                size_t clen = (size_t)(chunk_data_arr[ci].abs_end -
                                       chunk_data_arr[ci].abs_start);
                uint8_t *buf = (uint8_t *)malloc(clen);
                if (buf) {
                    size_t total = 0;
                    while (total < clen) {
                        size_t got = fread(buf + total, 1, clen - total, chunk_rf);
                        if (got == 0) break;
                        total += got;
                    }
                    chunk_data_arr[ci].data     = buf;
                    chunk_data_arr[ci].data_len = total;
                }
            }
            ChunkResult *res = process_chunk_worker_reconstruction(&chunk_data_arr[ci], &rparams);
            if (res) {
                if (res->output_bytes)
                    fwrite(res->output_bytes, 1, res->output_len, outfile);
                total_sequences += res->sequences_processed;
                chunk_result_free(res);
            }
            /* Free the read buffer immediately after processing. */
            free(chunk_data_arr[ci].data);
            chunk_data_arr[ci].data     = NULL;
            chunk_data_arr[ci].data_len = 0;
        }
        if (chunk_rf) fclose(chunk_rf);
        }
    } else {
        /* Persistent, order-preserving pipeline: workers reconstruct chunks in
         * parallel while a single writer thread emits them in chunk order, so
         * the output is byte-for-byte identical to the sequential path.  This
         * replaces the previous per-batch spawn/join barrier. */
        DecWriteCtx    wc = { outfile, &total_sequences };
        if (use_stream) {
            DecStreamCtx sc = { &streamer };
            ordered_pool_run(num_workers,
                             dec_stream_next_job, dec_process, dec_write_result,
                             NULL, dec_stream_free_result,
                             &sc, &rparams, &wc);
            chunk_streamer_free(&streamer);
        } else {
            DecProducerCtx pc = { chunk_data_arr, n_chunks, 0, chunk_rf };
            ordered_pool_run(num_workers,
                             dec_next_job, dec_process, dec_write_result,
                             NULL, dec_free_result,
                             &pc, &rparams, &wc);
            if (chunk_rf) fclose(chunk_rf);
        }
    }

    fclose(outfile);
    fprintf(stderr, "\nTotal sequences reconstructed: %d\n", total_sequences);
    fprintf(stderr, "Output saved to: %s\n", output_path);

cleanup:
    free(chunk_data_arr);
    free(subtract_table);
    free(reverse_map);
    if (inverse_tables) free(inverse_tables[0]); /* all slots share same pointer */
    free(inverse_tables);
    header_index_free(header_idx);
    parsed_metadata_free(pm);
    (void)verbose;
}

/* -------------------------------------------------------------------------
 * main
 * -------------------------------------------------------------------------*/
static void print_usage(const char *prog)
{
    fprintf(stderr,
        "Usage: %s [options] input.fastr output.fastq\n"
        "\n"
        "Decompress FASTR back to FASTQ. Encoding, mode, sequencer type, quality\n"
        "mapping and base bands are all read from the .fastr header, so no matching\n"
        "flags are required -- the options below only cover decode-time choices.\n"
        "\n"
        "The input may be a plain .fastr or a gzip-compressed .fastr.gz (e.g. from\n"
        "`toFASTR --gzip`, or any standard gzip): gzip input is detected and inflated\n"
        "automatically, so `toFASTR --gzip` and `toFASTQ` round-trip directly.\n"
        "\n"
        "OPTIONS:\n"
        "  --headers_file FILE  External headers file (required for mode-3 inputs, which\n"
        "                       stored their headers separately as <name>_headers.txt).\n"
        "  --no_second_head     Emit bare '+' separator lines even if the .fastr records\n"
        "                       #SECOND_HEAD=y; strips the duplicated header on decode.\n"
        "  --threads INT        Worker threads [auto = CPU cores]\n"
        "  --chunk_size_mb INT  Processing chunk size in MB [8]\n"
        "  --verbose 0|1        Per-chunk progress [0]\n"
        "\n"
        "EXAMPLE:\n"
        "  %s reads.fastr reads.fastq\n"
        "  %s reads.fastr reads.fastq --headers_file reads_headers.txt   # mode-3 input\n",
        prog, prog, prog);
}

int main(int argc, char *argv[])
{
    if (argc < 3) { print_usage(argv[0]); return 1; }

    const char *input_path    = NULL;
    const char *output_path   = NULL;
    const char *headers_file  = NULL;
    int chunk_size_mb         = 8;
    int threads               = 0;   /* 0 = auto-detect online CPUs */
    int verbose               = 0;
    int no_second_head        = 0;   /* --no_second_head: strip duplicate headers on decode */

#define NEXTVAL2(name) (i+1 < argc ? argv[++i] : (fprintf(stderr,"Missing value for " name "\n"), exit(1), ""))
    for (int i = 1; i < argc; i++) {
        if      (strcmp(argv[i], "--headers_file")  == 0) headers_file  = NEXTVAL2("--headers_file");
        else if (strcmp(argv[i], "--chunk_size_mb") == 0) chunk_size_mb = atoi(NEXTVAL2("--chunk_size_mb"));
        else if (strcmp(argv[i], "--threads")       == 0) threads       = atoi(NEXTVAL2("--threads"));
        else if (strcmp(argv[i], "--verbose")       == 0) verbose       = atoi(NEXTVAL2("--verbose"));
        else if (strcmp(argv[i], "--no_second_head")== 0) no_second_head = 1;
        else if (argv[i][0] == '-' && argv[i][1] == '-') {
            fprintf(stderr, "ERROR: Unknown option '%s'\n", argv[i]);
            return 1;
        }
        else if (!input_path)  input_path  = argv[i];
        else if (!output_path) output_path = argv[i];
    }

    if (!input_path || !output_path) { print_usage(argv[0]); return 1; }

    if (threads <= 0) {
        threads = ordered_pool_default_threads();
        if (threads > 16) threads = 16;
    }

    /* Transparent gunzip: if the input is a gzip stream (e.g. produced by
     * `toFASTR --gzip`), inflate it to a temporary FASTR file first. */
    char ungz_tmp[4096];
    int created_tmp = 0;
    {
        int r = gunzip_to_temp_if_needed(input_path, ungz_tmp, sizeof ungz_tmp);
        if (r < 0) return 1;
        if (r == 1) {
            if (verbose)
                fprintf(stderr, "toFASTQ: input is gzip-compressed; inflated to a temporary FASTR.\n");
            input_path = ungz_tmp;
            created_tmp = 1;
        }
    }

    clock_t t_start = clock();
    reconstruct_fastq(input_path, output_path,
                      chunk_size_mb, threads, headers_file, verbose, no_second_head);
    clock_t t_end = clock();
    if (created_tmp) unlink(ungz_tmp);
    fprintf(stderr, "\nReconstruction completed in %.4f seconds\n",
            (double)(t_end - t_start) / CLOCKS_PER_SEC);
    return 0;
}
