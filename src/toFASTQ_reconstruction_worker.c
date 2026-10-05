#define _FILE_OFFSET_BITS 64  /* large-file support: off_t / fseeko are 64-bit */
#include "toFASTQ_reconstruction_worker.h"
#include "toFASTQ_base_mapping.h"
#include "toFASTQ_header_reconstruction.h"
#include "toFASTQ_metadata_parser.h"
#include "toFASTQ_quality_reconstruction.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_CHUNK_EXTENSION (10 * 1024 * 1024)

/* -------------------------------------------------------------------------
 * Dynamic output buffer (append-only byte stream)
 * -------------------------------------------------------------------------*/
typedef struct {
    uint8_t *data;
    size_t   len;
    size_t   cap;
} OutBuf;

static void outbuf_init(OutBuf *b, size_t initial)
{
    b->cap  = initial;
    b->data = (uint8_t *)malloc(b->cap);
    b->len  = 0;
}

static void outbuf_append(OutBuf *b, const uint8_t *src, size_t n)
{
    while (b->len + n > b->cap) { b->cap *= 2; b->data = (uint8_t *)realloc(b->data, b->cap); }
    memcpy(b->data + b->len, src, n);
    b->len += n;
}

/* Length-known variant — avoids strlen on long header/bases strings. */
static inline void outbuf_append_n(OutBuf *b, const char *s, size_t n)
{
    outbuf_append(b, (const uint8_t *)s, n);
}

static void outbuf_append_str(OutBuf *b, const char *s)
{
    outbuf_append(b, (const uint8_t *)s, strlen(s));
}

static void outbuf_append_byte(OutBuf *b, uint8_t v)
{
    if (b->len + 1 > b->cap) { b->cap *= 2; b->data = (uint8_t *)realloc(b->data, b->cap); }
    b->data[b->len++] = v;
}

/* Ensure room for n more bytes and return a writable pointer at the current
 * end of the buffer. The caller is responsible for advancing b->len after
 * writing (use outbuf_commit). Lets callers decode straight into the output
 * buffer with no scratch copy. */
static inline uint8_t *outbuf_reserve(OutBuf *b, size_t n)
{
    if (b->len + n > b->cap) {
        do { b->cap *= 2; } while (b->len + n > b->cap);
        b->data = (uint8_t *)realloc(b->data, b->cap);
    }
    return b->data + b->len;
}

static inline void outbuf_commit(OutBuf *b, size_t n) { b->len += n; }

/* -------------------------------------------------------------------------
 * Reusable scratch buffer — avoids malloc/free per record for header/bases/qual.
 * -------------------------------------------------------------------------*/
typedef struct {
    char  *buf;
    size_t cap;
} Scratch;

static inline void scratch_init(Scratch *s, size_t cap)
{
    s->cap = cap;
    s->buf = (char *)malloc(cap);
}

static inline char *scratch_ensure(Scratch *s, size_t needed)
{
    if (needed > s->cap) {
        s->cap = needed + (needed >> 1);   /* grow by 1.5x */
        s->buf = (char *)realloc(s->buf, s->cap);
    }
    return s->buf;
}

static inline void scratch_free(Scratch *s)
{
    free(s->buf);
    s->buf = NULL; s->cap = 0;
}

/* -------------------------------------------------------------------------
 * Helper: decode binary seq_data -> ASCII bases + quality string.
 *
 * Scratch-buffer variant: caller passes Scratch objects that are grown as
 * needed but never freed between records, eliminating per-record malloc/free.
 * -------------------------------------------------------------------------*/
static void decode_seq_scratch(const uint8_t *seq_data, size_t seq_len,
                       const uint8_t *reverse_map,
                       const int32_t *subtract_table,
                       const int32_t *inverse_table,
                       int max_phred, int phred_offset, int n_quality,
                       int encoding_nibble,
                       int encoding_9bit,
                       Scratch *bases_scratch,
                       Scratch *qual_scratch,
                       size_t *n_out)
{
    if (encoding_9bit) {
        /* Bit-plane decode. seq_data = <escaped byte plane> 0xFD <bit plane>.
         * The byte plane is plain byte-encoding format, so base and the low
         * quality (qlow = byte - band_start, 0..62) come from the existing
         * reverse_map / subtract_table tables. The bit plane (7 data bits per
         * byte, bit-7 = filler) supplies bit k = (quality_k >= 63); a set bit
         * adds 63. Decode is two table lookups + one bit test per base. */
        const uint8_t *sep =
            (const uint8_t *)memchr(seq_data, 0xFD, seq_len);
        size_t L = sep ? (size_t)(sep - seq_data) : seq_len;
        const uint8_t *bitp = sep ? sep + 1 : NULL;

        char *bases = scratch_ensure(bases_scratch, L + 1);
        char *qual  = scratch_ensure(qual_scratch,  L + 1);

        for (size_t i = 0; i < L; i++) {
            uint8_t raw = seq_data[i];
            uint8_t b = (raw == 255) ? 10u : (raw == 254) ? 64u : raw;
            bases[i] = (char)reverse_map[b];
            int q;
            if (b == 0) {
                q = n_quality;                       /* N: from #N_QUALITY     */
            } else {
                int qlow = (int)b - subtract_table[b];   /* 0..62              */
                int bit  = bitp ? ((bitp[i / 7] >> (i % 7)) & 1) : 0;
                q = qlow + 63 * bit;                 /* 0..93 (lossless)       */
            }
            if (q < 0) q = 0; else if (q > max_phred) q = max_phred;
            qual[i] = (char)(uint8_t)(q + phred_offset);
        }
        bases[L] = '\0';
        qual[L]  = '\0';
        if (n_out) *n_out = L;
        return;
    }

    if (encoding_nibble) {
        static const char    nb_base[16] = {'N','A','A','A','C','C','C','G','G','G','T','T','T','N','N','N'};
        static const int32_t nb_off [16] = { 0,  1,  1,  1,  4,  4,  4,  7,  7,  7, 10, 10, 10,  0,  0,  0 };
        size_t max_bases = 2 * seq_len + 1;
        char *bases = scratch_ensure(bases_scratch, max_bases);
        char *qual  = inverse_table ? scratch_ensure(qual_scratch, max_bases) : NULL;
        size_t n = 0;
        for (size_t k = 0; k < seq_len; k++) {
            uint8_t raw = seq_data[k];
            uint8_t b = raw;
            if (raw == 255) b = 10;
            else if (raw == 254) b = 64;
            uint8_t nibs[2] = { (uint8_t)(b >> 4), (uint8_t)(b & 0x0F) };
            for (int h = 0; h < 2; h++) {
                uint8_t nv = nibs[h];
                if (h == 1 && nv >= 13) break;
                bases[n] = nb_base[nv];
                if (qual) {
                    int32_t q;
                    if (nv == 0) q = n_quality;
                    else {
                        int32_t off = (int32_t)nv - nb_off[nv];
                        if (off < 0) off = 0; else if (off > 62) off = 62;
                        q = inverse_table[off];
                    }
                    if (q < 0) q = 0; else if (q > max_phred) q = max_phred;
                    qual[n] = (char)(uint8_t)(q + phred_offset);
                }
                n++;
            }
        }
        bases[n] = '\0';
        if (qual) qual[n] = '\0';
        if (n_out) *n_out = n;
        return;
    }

    /* Byte encoding: one base per byte.
     * When unescape and decode_qual tables are available (pre-built at startup),
     * each byte resolves to base and quality ASCII via two simple lookups with
     * no branches, arithmetic, or multi-level table indirection. */
    char *bases = scratch_ensure(bases_scratch, seq_len + 1);

    if (inverse_table) {
        char *qual = scratch_ensure(qual_scratch, seq_len + 1);

        /* Check if we have the pre-built 256-byte tables.
         * They're passed via n_quality sign convention:
         *   normal path: subtract_table and inverse_table are the arithmetic tables.
         * The tables are wired through decode_qual_tbl and unescape_tbl pointers
         * passed alongside (see decode_seq_scratch_tables variant below). */
        for (size_t i = 0; i < seq_len; i++) {
            uint8_t raw = seq_data[i];
            uint8_t b = (raw == 255) ? 10u : (raw == 254) ? 64u : raw;
            bases[i] = (char)reverse_map[b];
            int32_t q;
            if (b == 0) {
                q = n_quality;
            } else {
                int32_t off = (int32_t)b - subtract_table[b];
                if (off < 0) off = 0;
                else if (off > 62) off = 62;
                q = inverse_table[off];
            }
            if (q < 0) q = 0;
            else if (q > max_phred) q = max_phred;
            qual[i] = (char)(uint8_t)(q + phred_offset);
        }
        bases[seq_len] = '\0';
        qual[seq_len]  = '\0';
    } else {
        for (size_t i = 0; i < seq_len; i++) {
            uint8_t raw = seq_data[i];
            uint8_t b = (raw == 255) ? 10u : (raw == 254) ? 64u : raw;
            bases[i] = (char)reverse_map[b];
        }
        bases[seq_len] = '\0';
    }
    if (n_out) *n_out = seq_len;
}

/* -------------------------------------------------------------------------
 * decode_seq_tables — fast path using pre-built 256-byte decode tables.
 * reverse_map[b] -> base char  (existing, unchanged)
 * unescape[raw]  -> un-escaped b  (255->10, 254->64, else identity)
 * dq[raw]        -> ASCII quality char  (collapses subtract+inverse+clip+add)
 * All three are 256 bytes and stay permanently in L1 cache.
 * -------------------------------------------------------------------------*/
static inline void decode_seq_tables(const uint8_t *seq_data, size_t seq_len,
                                     const uint8_t *reverse_map,
                                     const uint8_t *unescape,
                                     const uint8_t *dq,        /* may be NULL */
                                     Scratch *bases_scratch,
                                     Scratch *qual_scratch,
                                     size_t *n_out)
{
    char *bases = scratch_ensure(bases_scratch, seq_len + 1);
    if (dq) {
        char *qual = scratch_ensure(qual_scratch, seq_len + 1);
        for (size_t i = 0; i < seq_len; i++) {
            uint8_t raw = seq_data[i];
            bases[i] = (char)reverse_map[unescape[raw]];
            qual[i]  = (char)dq[raw];
        }
        bases[seq_len] = '\0';
        qual[seq_len]  = '\0';
    } else {
        for (size_t i = 0; i < seq_len; i++)
            bases[i] = (char)reverse_map[unescape[seq_data[i]]];
        bases[seq_len] = '\0';
    }
    if (n_out) *n_out = seq_len;
}

/* Heap-allocating wrapper for callers that free the result (mode_0 path). */

/* Dispatch macro: use the fast table path when unescape/dq tables are available,
 * otherwise fall back to the arithmetic decode_seq_scratch path. */
#define DECODE_SEQ(sd,sl,rm,st,it,mp,po,nq,en,e9,bs,qs,no,ue,dq)   \
    do {                                                            \
        if (e9)                                                     \
            decode_seq_scratch(sd,sl,rm,st,it,mp,po,nq,0,1,bs,qs,no); \
        else if (!en && ue && dq)                                  \
            decode_seq_tables(sd,sl,rm,ue,dq,bs,qs,no);           \
        else if (!en && ue && !(dq))                               \
            decode_seq_tables(sd,sl,rm,ue,NULL,bs,qs,no);         \
        else                                                        \
            decode_seq_scratch(sd,sl,rm,st,it,mp,po,nq,en,0,bs,qs,no); \
    } while(0)


/* -------------------------------------------------------------------------
 * _process_mode_0: Headers compressed, bases/quality as plain text.
 * -------------------------------------------------------------------------*/
static uint8_t *_process_mode_0(const uint8_t *data, size_t chunk_size,
                                  int start_seq_idx,
                                  const uint8_t *reverse_map,
                                  const int32_t *subtract_table,
                                  MetadataBlockArray *metadata_blocks,
                                  int32_t **inverse_tables,
                                  int phred_alphabet_max,
                                  int phred_offset,
                                  int length_flag,
                                  int second_head_flag,
                                  size_t *out_len,
                                  int *sequences_in_chunk)
{
    (void)reverse_map; (void)subtract_table; (void)inverse_tables;
    (void)phred_alphabet_max; (void)phred_offset;
    OutBuf ob; outbuf_init(&ob, chunk_size * 2 + 65536);
    int sequence_count = start_seq_idx;
    *sequences_in_chunk = 0;
    int current_metadata_idx = 0;
    MetadataBlock *current_metadata =
        (metadata_blocks && metadata_blocks->count > 0) ? metadata_blocks->items[0] : NULL;

    size_t cursor = 0;

    while (cursor < chunk_size) {
        /* Skip to '@' at the start of a record. */
        if (data[cursor] != '@') {
            const uint8_t *at = (const uint8_t *)memchr(data + cursor, '@', chunk_size - cursor);
            if (!at) break;
            cursor = (size_t)(at - data);
        }

        /* ---- Line 1: compressed header ('@' already confirmed at cursor) ---- */
        const uint8_t *nl1 = (const uint8_t *)memchr(data + cursor, '\n', chunk_size - cursor);
        if (!nl1) break;
        size_t hdr_start  = cursor + 1;                     /* skip '@' */
        size_t hdr_len    = (size_t)(nl1 - data) - hdr_start;
        size_t line2_start = (size_t)(nl1 - data) + 1;

        /* ---- Line 2: sequence (single line — mode 0 never wraps sequences) ---- */
        const uint8_t *nl2 = (const uint8_t *)memchr(data + line2_start, '\n', chunk_size - line2_start);
        if (!nl2) break;
        size_t seq_start  = line2_start;
        size_t seq_len    = (size_t)(nl2 - data) - seq_start;
        /* trim possible \r */
        while (seq_len > 0 && data[seq_start + seq_len - 1] == '\r') seq_len--;
        size_t line3_start = (size_t)(nl2 - data) + 1;

        /* ---- Line 3: '+' separator (skip it entirely — never inspect content) ---- */
        const uint8_t *nl3 = (const uint8_t *)memchr(data + line3_start, '\n', chunk_size - line3_start);
        if (!nl3) break;
        size_t line4_start = (size_t)(nl3 - data) + 1;

        /* ---- Line 4: quality (same byte count as sequence) ---- */
        size_t line4_end = line4_start + seq_len;
        if (line4_end > chunk_size) break;

        /* ---- Extract compressed header ---- */
        char *compressed_header = (char *)malloc(hdr_len + 1);
        memcpy(compressed_header, data + hdr_start, hdr_len);
        compressed_header[hdr_len] = '\0';
        /* trim trailing \r and spaces */
        size_t tl = hdr_len;
        while (tl > 0 && (compressed_header[tl-1] == '\r' || compressed_header[tl-1] == ' '))
            compressed_header[--tl] = '\0';

        /* ---- Update metadata block ---- */
        if (metadata_blocks && metadata_blocks->count > 1 &&
            current_metadata_idx < (int)metadata_blocks->count - 1) {
            MetadataBlock *nxt = metadata_blocks->items[current_metadata_idx + 1];
            if (sequence_count >= nxt->start_index) {
                current_metadata_idx++;
                current_metadata = nxt;
            }
        }

        /* ---- Reconstruct full header ---- */
        char *full_header = NULL;
        if (current_metadata && current_metadata->structure_template &&
            current_metadata->structure_template[0]) {
            full_header = reconstruct_header_from_structure(
                current_metadata->structure_template,
                compressed_header,
                current_metadata->sequencer_type,
                0);
        } else {
            size_t fl = tl + 3;
            full_header = (char *)malloc(fl);
            snprintf(full_header, fl, "@%s", compressed_header);
        }

        if (length_flag) {
            size_t fl = strlen(full_header) + 32;
            char *tmp = (char *)malloc(fl);
            snprintf(tmp, fl, "%s length=%zu", full_header, seq_len);
            free(full_header); full_header = tmp;
        }

        /* ---- Write FASTQ record ---- */
        outbuf_append_str(&ob, full_header);
        outbuf_append_byte(&ob, '\n');
        outbuf_append(&ob, data + seq_start, seq_len);
        outbuf_append_byte(&ob, '\n');
        if (second_head_flag) {
            outbuf_append_byte(&ob, '+');
            outbuf_append_str(&ob, full_header + 1);   /* skip '@' */
        } else {
            outbuf_append_str(&ob, "+");
        }
        outbuf_append_byte(&ob, '\n');
        outbuf_append(&ob, data + line4_start, seq_len);
        outbuf_append_byte(&ob, '\n');

        sequence_count++;
        (*sequences_in_chunk)++;

        /* Advance past the quality line (and optional \n already counted). */
        cursor = line4_end;
        if (cursor < chunk_size && data[cursor] == '\n') cursor++;

        free(compressed_header);
        free(full_header);
    }

    *out_len = ob.len;
    return ob.data;
}

/* -------------------------------------------------------------------------
 * _process_mode_1: Bases-only compressed (original headers intact).
 * Uses reusable scratch buffers to avoid per-record heap allocation.
 * -------------------------------------------------------------------------*/
static uint8_t *_process_mode_1(const uint8_t *data, size_t chunk_size,
                                  int start_seq_idx,
                                  const uint8_t *reverse_map,
                                  const int32_t *subtract_table,
                                  MetadataBlockArray *metadata_blocks,
                                  int32_t **inverse_tables,
                                  int phred_alphabet_max,
                                  int phred_offset,
                                  int n_quality,
                                  int encoding_nibble,
                                  int encoding_9bit,
                                  int second_head_flag,
                                  const uint8_t *unescape_tbl,
                                  const uint8_t *decode_qual_tbl,
                                  size_t *out_len,
                                  int *sequences_in_chunk)
{
    OutBuf ob; outbuf_init(&ob, chunk_size * 2 + 65536);
    int sequence_count = start_seq_idx;
    *sequences_in_chunk = 0;
    int current_metadata_idx = 0;
    int32_t *current_inverse_table =
        (inverse_tables && metadata_blocks && metadata_blocks->count > 0)
        ? inverse_tables[0] : NULL;

    /* Reusable scratch buffers — grown as needed, never freed per record. */
    Scratch hdr_sc; scratch_init(&hdr_sc, 512);
    Scratch bas_sc; scratch_init(&bas_sc, 16384);
    Scratch qul_sc; scratch_init(&qul_sc, 16384);

    size_t cursor = 0;
    const size_t data_len = chunk_size;

    /* Skip to first '@' */
    if (cursor < data_len && data[cursor] != '@') {
        const uint8_t *nl = (const uint8_t *)memchr(data + cursor, '\n', data_len - cursor);
        if (!nl) { *out_len = 0; scratch_free(&hdr_sc); scratch_free(&bas_sc); scratch_free(&qul_sc); return ob.data; }
        cursor = (size_t)(nl - data) + 1;
    }

    while (cursor < chunk_size) {
        /* Line 1: header — write directly into scratch, no heap alloc */
        const uint8_t *header_end_ptr =
            (const uint8_t *)memchr(data + cursor, '\n', data_len - cursor);
        if (!header_end_ptr) break;
        size_t header_end = (size_t)(header_end_ptr - data);
        size_t header_len = header_end - cursor;
        char *header = scratch_ensure(&hdr_sc, header_len + 1);
        memcpy(header, data + cursor, header_len);
        while (header_len > 0 && header[header_len-1] == '\r') header_len--;
        header[header_len] = '\0';

        /* Line 2: sequence data */
        size_t seq_start = header_end + 1;
        const uint8_t *seq_end_ptr =
            (const uint8_t *)memchr(data + seq_start, '\n', data_len - seq_start);
        if (!seq_end_ptr) break;
        size_t seq_end = (size_t)(seq_end_ptr - data);
        size_t seq_len = seq_end - seq_start;
        const uint8_t *seq_data = data + seq_start;

        cursor = seq_end + 1;

        /* Update metadata block */
        if (metadata_blocks && metadata_blocks->count > 1 &&
            current_metadata_idx < (int)metadata_blocks->count - 1) {
            MetadataBlock *nxt = metadata_blocks->items[current_metadata_idx + 1];
            if (sequence_count >= nxt->start_index) {
                current_metadata_idx++;
                current_inverse_table = inverse_tables[current_metadata_idx];
            }
        }

        /* FAST PATH: byte encoding with full 256-byte decode tables and a
         * quality table present (the common single-line mode-1 case). The
         * whole record's output length is known up front, so reserve it once
         * and decode bases AND quality straight into their final positions in
         * one pass — no scratch buffers, no intermediate copies. Produces the
         * exact same bytes as the general path below. */
        if (!encoding_nibble && !encoding_9bit && unescape_tbl && decode_qual_tbl &&
            current_inverse_table && header_len > 0) {
            size_t sh = second_head_flag ? (header_len - 1) : 0;
            size_t need = header_len + 1 + seq_len + 1 + 1 + sh + 1 + seq_len + 1;
            uint8_t *p = outbuf_reserve(&ob, need);
            uint8_t *p0 = p;
            memcpy(p, header, header_len); p += header_len;
            *p++ = '\n';
            uint8_t *ubases = p; p += seq_len;
            *p++ = '\n';
            *p++ = '+';
            if (second_head_flag) { memcpy(p, header + 1, header_len - 1); p += header_len - 1; }
            *p++ = '\n';
            uint8_t *uqual = p; p += seq_len;
            *p++ = '\n';
            for (size_t i = 0; i < seq_len; i++) {
                uint8_t raw = seq_data[i];
                ubases[i] = reverse_map[unescape_tbl[raw]];
                uqual[i]  = decode_qual_tbl[raw];
            }
            outbuf_commit(&ob, (size_t)(p - p0));
            sequence_count++;
            (*sequences_in_chunk)++;
            continue;
        }

        size_t n_bases = 0;
        DECODE_SEQ(seq_data, seq_len, reverse_map, subtract_table,
                   current_inverse_table, phred_alphabet_max, phred_offset, n_quality,
                   encoding_nibble, encoding_9bit, &bas_sc, &qul_sc, &n_bases,
                   unescape_tbl, decode_qual_tbl);
        char *bases       = bas_sc.buf;
        char *quality_str = qul_sc.buf;

        outbuf_append_n(&ob, header, header_len);
        outbuf_append_byte(&ob, '\n');
        outbuf_append(&ob, (const uint8_t *)bases, n_bases);
        outbuf_append_byte(&ob, '\n');
        outbuf_append_byte(&ob, '+');
        if (second_head_flag) outbuf_append_n(&ob, header + 1, header_len - 1); /* skip '@' */
        outbuf_append_byte(&ob, '\n');
        outbuf_append(&ob, (const uint8_t *)quality_str, (current_inverse_table || encoding_9bit) ? n_bases : 0);
        outbuf_append_byte(&ob, '\n');

        sequence_count++;
        (*sequences_in_chunk)++;
    }

    scratch_free(&hdr_sc);
    scratch_free(&bas_sc);
    scratch_free(&qul_sc);
    *out_len = ob.len;
    return ob.data;
}

/* -------------------------------------------------------------------------
 * _process_mode_2: Full reconstruction (headers + bases compressed).
 * Uses reusable scratch buffers to avoid per-record heap allocation.
 * -------------------------------------------------------------------------*/
static uint8_t *_process_mode_2(const uint8_t *data, size_t chunk_size,
                                  int start_seq_idx,
                                  const uint8_t *reverse_map,
                                  const int32_t *subtract_table,
                                  MetadataBlockArray *metadata_blocks,
                                  int32_t **inverse_tables,
                                  int phred_alphabet_max,
                                  int phred_offset,
                                  int n_quality,
                                  int encoding_nibble,
                                  int encoding_9bit,
                                  const char *sra_accession,
                                  int length_flag,
                                  int second_head_flag,
                                  const uint8_t *unescape_tbl,
                                  const uint8_t *decode_qual_tbl,
                                  size_t *out_len,
                                  int *sequences_in_chunk)
{
    (void)sra_accession;
    OutBuf ob; outbuf_init(&ob, chunk_size * 2 + 65536);
    int sequence_count = start_seq_idx;
    *sequences_in_chunk = 0;
    int current_metadata_idx = 0;
    MetadataBlock *current_metadata =
        (metadata_blocks && metadata_blocks->count > 0) ? metadata_blocks->items[0] : NULL;
    int32_t *current_inverse_table = (inverse_tables && current_metadata) ? inverse_tables[0] : NULL;

    /* Reusable scratch buffers */
    Scratch hdr_sc; scratch_init(&hdr_sc, 512);   /* header_content + unique_id */
    Scratch fhd_sc; scratch_init(&fhd_sc, 1024);  /* full_header */
    Scratch bas_sc; scratch_init(&bas_sc, 16384);
    Scratch qul_sc; scratch_init(&qul_sc, 16384);

    size_t cursor = 0;
    const size_t data_len = chunk_size;

    if (cursor < data_len && data[cursor] != '@') {
        const uint8_t *nl = (const uint8_t *)memchr(data + cursor, '\n', data_len - cursor);
        if (!nl) { *out_len = 0; goto cleanup2; }
        cursor = (size_t)(nl - data) + 1;
    }

    while (cursor < chunk_size) {
        /* Line 1: header */
        const uint8_t *hdr_end_ptr =
            (const uint8_t *)memchr(data + cursor, '\n', data_len - cursor);
        if (!hdr_end_ptr) break;
        size_t hdr_end = (size_t)(hdr_end_ptr - data);
        size_t hcl = hdr_end - cursor - 1; /* skip '@' */
        char *header_content = scratch_ensure(&hdr_sc, hcl + 1);
        memcpy(header_content, data + cursor + 1, hcl);
        while (hcl > 0 && header_content[hcl-1] == '\r') hcl--;
        header_content[hcl] = '\0';

        /* Line 2: sequence */
        size_t seq_start = hdr_end + 1;
        const uint8_t *seq_end_ptr =
            (const uint8_t *)memchr(data + seq_start, '\n', data_len - seq_start);
        if (!seq_end_ptr) break;
        size_t seq_end = (size_t)(seq_end_ptr - data);
        size_t seq_len = seq_end - seq_start;
        const uint8_t *seq_data = data + seq_start;

        cursor = seq_end + 1;

        /* Update metadata */
        if (metadata_blocks && metadata_blocks->count > 1 &&
            current_metadata_idx < (int)metadata_blocks->count - 1) {
            MetadataBlock *nxt = metadata_blocks->items[current_metadata_idx + 1];
            if (sequence_count >= nxt->start_index) {
                current_metadata_idx++;
                current_metadata = nxt;
                current_inverse_table = inverse_tables[current_metadata_idx];
            }
        }

        /* Extract unique_id and pair_number */
        int pair_number = 0;
        size_t uid_len = hcl;
        char *slash = (char *)memchr(header_content, '/', hcl);
        if (slash) {
            size_t sl = hcl - (size_t)(slash - header_content);
            if (sl == 2 && (slash[1] == '1' || slash[1] == '2')) {
                pair_number = slash[1] - '0';
                uid_len = (size_t)(slash - header_content);
            }
        }
        /* unique_id shares hdr_sc.buf up to uid_len (NUL-terminated in place) */
        header_content[uid_len] = '\0';
        const char *unique_id = header_content;   /* points into hdr_sc */

        /* Reconstruct full header into fhd_sc */
        char *full_header;
        size_t fhlen;
        if (unique_id && current_metadata && current_metadata->structure_template &&
            current_metadata->structure_template[0]) {
            /* reconstruct_header_from_structure returns a heap allocation; transfer it. */
            char *rh = reconstruct_header_from_structure(
                current_metadata->structure_template,
                unique_id,
                current_metadata->sequencer_type,
                pair_number);
            fhlen = rh ? strlen(rh) : 0;
            full_header = scratch_ensure(&fhd_sc, fhlen + 32);
            if (rh) { memcpy(full_header, rh, fhlen + 1); free(rh); }
            else { full_header[0] = '\0'; fhlen = 0; }
        } else {
            fhlen = hcl + 1;   /* '@' + content */
            full_header = scratch_ensure(&fhd_sc, fhlen + 32);
            full_header[0] = '@';
            memcpy(full_header + 1, header_content, hcl + 1);
        }

        size_t n_bases = 0;
        DECODE_SEQ(seq_data, seq_len, reverse_map, subtract_table,
                   current_inverse_table, phred_alphabet_max, phred_offset, n_quality,
                   encoding_nibble, encoding_9bit, &bas_sc, &qul_sc, &n_bases,
                   unescape_tbl, decode_qual_tbl);
        char *bases       = bas_sc.buf;
        char *quality_str = qul_sc.buf;

        if (length_flag) {
            /* Append " length=N" in-place in fhd_sc */
            size_t extra = 32;
            char *tmp = scratch_ensure(&fhd_sc, fhlen + extra);
            full_header = tmp;   /* fhd_sc may have realloced */
            int written = snprintf(full_header + fhlen, extra, " length=%zu", n_bases);
            fhlen += (size_t)(written > 0 ? written : 0);
        }

        outbuf_append_n(&ob, full_header, fhlen);
        outbuf_append_byte(&ob, '\n');
        outbuf_append(&ob, (const uint8_t *)bases, n_bases);
        outbuf_append_byte(&ob, '\n');
        outbuf_append_byte(&ob, '+');
        if (second_head_flag) outbuf_append_n(&ob, full_header + 1, fhlen - 1);
        outbuf_append_byte(&ob, '\n');
        outbuf_append(&ob, (const uint8_t *)quality_str, (current_inverse_table || encoding_9bit) ? n_bases : 0);
        outbuf_append_byte(&ob, '\n');

        sequence_count++;
        (*sequences_in_chunk)++;
    }

cleanup2:
    scratch_free(&hdr_sc);
    scratch_free(&fhd_sc);
    scratch_free(&bas_sc);
    scratch_free(&qul_sc);
    *out_len = ob.len;
    return ob.data;
}

/* -------------------------------------------------------------------------
 * _process_mode_3: No repeating headers (external headers file).
 * Uses reusable scratch buffers + in-situ header cache (no per-line strdup).
 * -------------------------------------------------------------------------*/
static uint8_t *_process_mode_3(const uint8_t *data, size_t chunk_size,
                                  int start_seq_idx,
                                  const uint8_t *reverse_map,
                                  const int32_t *subtract_table,
                                  MetadataBlockArray *metadata_blocks,
                                  int32_t **inverse_tables,
                                  int phred_alphabet_max,
                                  int phred_offset,
                                  int n_quality,
                                  int encoding_nibble,
                                  int encoding_9bit,
                                  const char *sra_accession,
                                  const char *headers_file_path,
                                  const int64_t *header_index,
                                  size_t header_count,
                                  int second_head_flag,
                                  const uint8_t *unescape_tbl,
                                  const uint8_t *decode_qual_tbl,
                                  size_t *out_len,
                                  int *sequences_in_chunk)
{
    OutBuf ob; outbuf_init(&ob, chunk_size * 2 + 65536);
    int sequence_count = start_seq_idx;
    *sequences_in_chunk = 0;
    int current_metadata_idx = 0;
    MetadataBlock *current_metadata =
        (metadata_blocks && metadata_blocks->count > 0) ? metadata_blocks->items[0] : NULL;
    int32_t *current_inverse_table = (inverse_tables && current_metadata) ? inverse_tables[0] : NULL;

    /* Count records in chunk via memchr (SIMD-accelerated). */
    size_t actual_marker_count = 0;
    {
        const uint8_t *p = data, *end = data + chunk_size;
        while ((p = (const uint8_t *)memchr(p, '\n', (size_t)(end - p)))) { actual_marker_count++; p++; }
    }

    /* ---- Load batch of headers from the sidecar file as a single block ---- *
     * Instead of strdup-ing each line into a char** array, we read one big
     * buffer and build an array of (ptr, len) spans into it.  This is a
     * single allocation for the whole batch rather than N allocations.       */
    int batch_start_idx = start_seq_idx;
    size_t batch_end_idx = (size_t)batch_start_idx + actual_marker_count;
    if (batch_end_idx > header_count) batch_end_idx = header_count;

    char  *hdr_block       = NULL;   /* single allocation holding all header text */
    char **header_cache    = NULL;
    size_t *hdr_lens       = NULL;
    size_t header_cache_count = 0;

    if (header_index && headers_file_path &&
        (size_t)batch_start_idx < header_count) {
        int64_t start_offset = header_index[batch_start_idx];
        int64_t end_offset;
        if (batch_end_idx < header_count) {
            end_offset = header_index[batch_end_idx];
        } else {
            FILE *hf = fopen(headers_file_path, "rb");
            if (hf) { fseeko(hf, 0, SEEK_END); end_offset = (int64_t)ftello(hf); fclose(hf); }
            else end_offset = start_offset;
        }

        FILE *hf = fopen(headers_file_path, "rb");
        if (hf) {
            fseeko(hf, (off_t)start_offset, SEEK_SET);
            size_t batch_size = (size_t)(end_offset - start_offset);
            hdr_block = (char *)malloc(batch_size + 1);
            size_t nread = fread(hdr_block, 1, batch_size, hf);
            hdr_block[nread] = '\0';
            fclose(hf);

            /* Count lines to size arrays in one shot */
            size_t max_lines = batch_end_idx - batch_start_idx;
            header_cache = (char **)malloc(max_lines * sizeof(char *));
            hdr_lens     = (size_t *)malloc(max_lines * sizeof(size_t));
            char *p = hdr_block;
            size_t ci = 0;
            while (*p && ci < max_lines) {
                char *nl = (char *)memchr(p, '\n', (size_t)(hdr_block + nread - p));
                size_t ll = nl ? (size_t)(nl - p) : strlen(p);
                while (ll > 0 && p[ll-1] == '\r') ll--;
                header_cache[ci] = p;   /* point into hdr_block — no strdup */
                hdr_lens[ci]     = ll;
                p[ll] = '\0';           /* NUL-terminate in-place */
                ci++;
                p = nl ? nl + 1 : p + ll;
            }
            header_cache_count = ci;
        }
    }

    Scratch hdr_sc; scratch_init(&hdr_sc, 512);
    Scratch bas_sc; scratch_init(&bas_sc, 16384);
    Scratch qul_sc; scratch_init(&qul_sc, 16384);

    /* Skip leading newline if present */
    size_t cursor = 0;
    if (cursor < (size_t)chunk_size && data[cursor] == '\n') cursor = 1;

    while (cursor < (size_t)chunk_size) {
        const uint8_t *seq_end_ptr =
            (const uint8_t *)memchr(data + cursor, '\n', chunk_size - cursor);
        if (!seq_end_ptr || (size_t)(seq_end_ptr - data) > (size_t)chunk_size) break;
        size_t seq_end = (size_t)(seq_end_ptr - data);
        size_t seq_len = seq_end - cursor;
        if (seq_len == 0) { cursor = seq_end + 1; continue; }
        const uint8_t *seq_data = data + cursor;
        cursor = seq_end + 1;

        /* Update metadata */
        if (metadata_blocks && metadata_blocks->count > 1 &&
            current_metadata_idx < (int)metadata_blocks->count - 1) {
            MetadataBlock *nxt = metadata_blocks->items[current_metadata_idx + 1];
            if (sequence_count >= nxt->start_index) {
                current_metadata_idx++;
                current_metadata = nxt;
                current_inverse_table = inverse_tables[current_metadata_idx];
            }
        }

        /* Get header — from cache (zero-copy pointer) or synthesise into scratch */
        const char *header;
        size_t hlen;
        int cache_idx = sequence_count - batch_start_idx;
        if (header_cache && cache_idx >= 0 && (size_t)cache_idx < header_cache_count &&
            header_cache[cache_idx] && header_cache[cache_idx][0]) {
            const char *ch  = header_cache[cache_idx];
            size_t      chl = hdr_lens[cache_idx];
            if (ch[0] == '@') {
                header = ch;
                hlen   = chl;
            } else {
                char *h = scratch_ensure(&hdr_sc, chl + 2);
                h[0] = '@';
                memcpy(h + 1, ch, chl + 1);
                header = h;
                hlen   = chl + 1;
            }
        } else {
            char *h;
            if (current_metadata && current_metadata->structure_template &&
                current_metadata->structure_template[0]) {
                char *pfx = find_structure_prefix(current_metadata->structure_template);
                h = scratch_ensure(&hdr_sc, 256);
                if (pfx && pfx[0])
                    hlen = (size_t)snprintf(h, 256, "@%s.%d", pfx, sequence_count);
                else
                    hlen = (size_t)snprintf(h, 256, "@seq%d", sequence_count);
                free(pfx);
            } else if (sra_accession) {
                h = scratch_ensure(&hdr_sc, 256);
                hlen = (size_t)snprintf(h, 256, "@%s.%d", sra_accession, sequence_count);
            } else {
                h = scratch_ensure(&hdr_sc, 64);
                hlen = (size_t)snprintf(h, 64, "@seq%d", sequence_count);
            }
            header = h;
        }

        size_t n_bases = 0;
        DECODE_SEQ(seq_data, seq_len, reverse_map, subtract_table,
                   current_inverse_table, phred_alphabet_max, phred_offset, n_quality,
                   encoding_nibble, encoding_9bit, &bas_sc, &qul_sc, &n_bases,
                   unescape_tbl, decode_qual_tbl);
        char *bases       = bas_sc.buf;
        char *quality_str = qul_sc.buf;

        outbuf_append_n(&ob, header, hlen);
        outbuf_append_byte(&ob, '\n');
        outbuf_append(&ob, (const uint8_t *)bases, n_bases);
        outbuf_append_byte(&ob, '\n');
        outbuf_append_byte(&ob, '+');
        if (second_head_flag) outbuf_append_n(&ob, header + 1, hlen - 1);
        outbuf_append_byte(&ob, '\n');
        outbuf_append(&ob, (const uint8_t *)quality_str, (current_inverse_table || encoding_9bit) ? n_bases : 0);
        outbuf_append_byte(&ob, '\n');

        sequence_count++;
        (*sequences_in_chunk)++;
    }

    scratch_free(&hdr_sc);
    scratch_free(&bas_sc);
    scratch_free(&qul_sc);
    free(header_cache);
    free(hdr_lens);
    free(hdr_block);   /* frees all individual header strings at once */

    *out_len = ob.len;
    return ob.data;
}

/* -------------------------------------------------------------------------
 * process_chunk_worker_reconstruction
 * -------------------------------------------------------------------------*/
ChunkResult *process_chunk_worker_reconstruction(const ChunkData *chunk_data,
                                                  const ReconstructionParams *params)
{
    ChunkResult *r = (ChunkResult *)calloc(1, sizeof(ChunkResult));
    if (!r) return NULL;
    r->chunk_id = chunk_data->chunk_id;

    int64_t abs_start  = chunk_data->abs_start;
    int64_t abs_end    = chunk_data->abs_end;
    size_t  chunk_size = (size_t)(abs_end - abs_start);

    /* Use the pre-read buffer if the caller supplied one (zero I/O).
     * Fall back to file I/O only when data is NULL (e.g. legacy callers). */
    uint8_t *data;
    int      data_owned;   /* 1 = we must free(data) */

    if (chunk_data->data) {
        data       = chunk_data->data;
        data_owned = 0;
    } else {
        /* Legacy path: open file and read this chunk.
         * No MAX_CHUNK_EXTENSION needed — boundaries are exact. */
        FILE *f = fopen(params->mmap_path, "rb");
        if (!f) {
            r->output_bytes = NULL; r->output_len = 0; r->sequences_processed = 0;
            return r;
        }
        fseeko(f, (off_t)abs_start, SEEK_SET);
        data = (uint8_t *)malloc(chunk_size);
        size_t total = 0;
        while (total < chunk_size) {
            size_t got = fread(data + total, 1, chunk_size - total, f);
            if (got == 0) break;
            total += got;
        }
        fclose(f);
        chunk_size = total;
        data_owned = 1;
    }
    size_t nread = chunk_data->data ? chunk_data->data_len : chunk_size;

    int seqs = 0;
    size_t out_len = 0;
    uint8_t *out_bytes = NULL;

    switch (params->mode) {
    case 0:
        out_bytes = _process_mode_0(data, nread,
            chunk_data->start_seq_idx,
            params->reverse_map, params->subtract_table,
            params->metadata_blocks, params->inverse_tables,
            params->phred_alphabet_max, params->phred_offset,
            params->length_flag, params->second_head_flag,
            &out_len, &seqs);
        break;
    case 1:
        out_bytes = _process_mode_1(data, nread,
            chunk_data->start_seq_idx,
            params->reverse_map, params->subtract_table,
            params->metadata_blocks, params->inverse_tables,
            params->phred_alphabet_max, params->phred_offset, params->n_quality, params->encoding_nibble, params->encoding_9bit,
            params->second_head_flag,
            params->unescape, params->decode_qual,
            &out_len, &seqs);
        break;
    case 2:
        out_bytes = _process_mode_2(data, nread,
            chunk_data->start_seq_idx,
            params->reverse_map, params->subtract_table,
            params->metadata_blocks, params->inverse_tables,
            params->phred_alphabet_max, params->phred_offset, params->n_quality, params->encoding_nibble, params->encoding_9bit,
            params->sra_acc, params->length_flag, params->second_head_flag,
            params->unescape, params->decode_qual,
            &out_len, &seqs);
        break;
    case 3:
        out_bytes = _process_mode_3(data, nread,
            chunk_data->start_seq_idx,
            params->reverse_map, params->subtract_table,
            params->metadata_blocks, params->inverse_tables,
            params->phred_alphabet_max, params->phred_offset, params->n_quality, params->encoding_nibble, params->encoding_9bit,
            params->sra_acc,
            params->headers_file_path,
            params->header_offsets, params->header_count,
            params->second_head_flag,
            params->unescape, params->decode_qual,
            &out_len, &seqs);
        break;
    default:
        fprintf(stderr, "Invalid mode: %d\n", params->mode);
        break;
    }

    if (data_owned) free(data);
    r->output_bytes        = out_bytes;
    r->output_len          = out_len;
    r->sequences_processed = seqs;
    r->source_chunk        = (ChunkData *)chunk_data;   /* for memory management */
    return r;
}

void chunk_result_free(ChunkResult *r)
{
    if (!r) return;
    free(r->output_bytes);
    free(r);
}
