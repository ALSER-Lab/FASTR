#include "toFASTR_fastq_parser.h"
#include "toFASTR_header_compression.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* -------------------------------------------------------------------------
 * parse_result_free
 * -------------------------------------------------------------------------*/
void parse_result_free(ParseResult *pr)
{
    if (!pr) return;
    record_array_free(pr->records);
    common_metadata_free(pr->current_flowcell_metadata);
    free(pr->structure_template);
    free(pr->delimiter);
    free(pr);
}

/* -------------------------------------------------------------------------
 * Internal: split buffer into lines (zero-copy — points into buffer).
 * Returns array of (start, len) pairs.
 * -------------------------------------------------------------------------*/
typedef struct { const uint8_t *start; size_t len; } LineSpan;

static LineSpan *split_buffer_lines(const uint8_t *buf, size_t buf_len, int *n_out)
{
    /* Pre-count newlines so we can allocate exactly once. */
    size_t n_nl = 0;
    {
        const uint8_t *p = buf, *end = buf + buf_len;
        while ((p = (const uint8_t *)memchr(p, '\n', (size_t)(end - p)))) { n_nl++; p++; }
    }
    /* +1 for possible trailing non-newline-terminated line */
    LineSpan *spans = (LineSpan *)malloc((n_nl + 2) * sizeof(LineSpan));
    int cnt = 0;
    size_t pos = 0;
    while (pos < buf_len) {
        const uint8_t *nl = (const uint8_t *)memchr(buf + pos, '\n', buf_len - pos);
        size_t end = nl ? (size_t)(nl - buf) : buf_len;
        size_t l = end - pos;
        /* strip trailing \r */
        while (l > 0 && buf[pos + l - 1] == '\r') l--;
        spans[cnt].start = buf + pos;
        spans[cnt].len   = l;
        cnt++;
        pos = nl ? end + 1 : buf_len;
    }
    *n_out = cnt;
    return spans;
}

/* -------------------------------------------------------------------------
 * Record boundary detection
 * -------------------------------------------------------------------------*/
typedef struct { int header; int seq_start; int plus; int qual_start; int qual_end; } RecBounds;

static RecBounds *find_record_boundaries(const LineSpan *lines, int n_lines,
                                          int *n_bounds_out)
{
    /* Pre-estimate record count (n_lines / 4) to size in one shot. */
    int cap = (n_lines / 4) + 16;
    RecBounds *bounds = (RecBounds *)malloc(cap * sizeof(RecBounds));
    int cnt = 0;
    int i = 0;
    while (i < n_lines) {
        if (lines[i].len == 0 || lines[i].start[0] != '@') { i++; continue; }
        int header_idx   = i++;
        int seq_start    = i;

        /* advance until '+' line */
        while (i < n_lines && !(lines[i].len > 0 && lines[i].start[0] == '+')) i++;
        if (i >= n_lines) break;
        int plus_idx = i++;
        int qual_start = i;

        /* seq_length = sum of seq lines */
        size_t seq_len = 0;
        for (int j = seq_start; j < plus_idx; j++) seq_len += lines[j].len;
        size_t qual_len = 0;
        while (i < n_lines && qual_len < seq_len) { qual_len += lines[i].len; i++; }
        if (qual_len < seq_len) break;

        if (cnt >= cap) { cap = cap * 2; bounds = (RecBounds *)realloc(bounds, cap * sizeof(RecBounds)); }
        bounds[cnt].header    = header_idx;
        bounds[cnt].seq_start = seq_start;
        bounds[cnt].plus      = plus_idx;
        bounds[cnt].qual_start = qual_start;
        bounds[cnt].qual_end   = i;
        cnt++;
    }
    *n_bounds_out = cnt;
    return bounds;
}

/* -------------------------------------------------------------------------
 * parse_fastq_records_from_buffer
 * -------------------------------------------------------------------------*/
ParseResult *parse_fastq_records_from_buffer(const uint8_t *buffer, size_t buffer_len,
                                              int start_index,
                                              const uint8_t *base_map,
                                              const uint8_t *phred_map,
                                              const uint8_t *encode_table,
                                              int compress_headers,
                                              const char *sequencer_type,
                                              int keep_bases,
                                              int keep_quality,
                                              const char *adaptive_structure,
                                              const char *adaptive_delimiter,
                                              int adaptive_sample_size)
{
    ParseResult *pr = (ParseResult *)calloc(1, sizeof(ParseResult));
    if (!pr) return NULL;
    pr->records = record_array_create();

    int n_lines = 0;
    LineSpan *lines = split_buffer_lines(buffer, buffer_len, &n_lines);

    int n_bounds = 0;
    RecBounds *bounds = find_record_boundaries(lines, n_lines, &n_bounds);

    if (n_bounds == 0) {
        free(lines); free(bounds); return pr;
    }

    /* Pre-size record array to avoid reallocs. */
    if (pr->records->capacity < (size_t)n_bounds) {
        pr->records->capacity = (size_t)n_bounds;
        pr->records->items = (FASTQRecord **)realloc(pr->records->items,
                                                      pr->records->capacity * sizeof(FASTQRecord *));
    }

    /* ---- Adaptive pattern detection ---- */
    char *structure_template = adaptive_structure ? strdup(adaptive_structure) : NULL;
    char *delimiter          = adaptive_delimiter ? strdup(adaptive_delimiter) : NULL;
    CommonMetadata *current_flowcell_metadata = NULL;

    if (compress_headers && strcmp(sequencer_type, "adaptive") == 0 && structure_template == NULL) {
        int max_samples = n_bounds < adaptive_sample_size ? n_bounds : adaptive_sample_size;
        const char **sample_headers = (const char **)malloc(max_samples * sizeof(const char *));
        char **tmp_strs = (char **)malloc(max_samples * sizeof(char *));
        for (int i = 0; i < max_samples; i++) {
            /* strip '@' in-place on a temp copy */
            const LineSpan *s = &lines[bounds[i].header];
            const uint8_t *src = (s->len > 0 && s->start[0] == '@') ? s->start + 1 : s->start;
            size_t slen = (s->len > 0 && s->start[0] == '@') ? s->len - 1 : s->len;
            char *hs = (char *)malloc(slen + 1);
            memcpy(hs, src, slen);
            hs[slen] = '\0';
            tmp_strs[i]    = hs;
            sample_headers[i] = hs;
        }
        current_flowcell_metadata = analyze_headers_for_pattern(
            sample_headers, max_samples, adaptive_sample_size,
            &structure_template, &delimiter);
        for (int i = 0; i < max_samples; i++) free(tmp_strs[i]);
        free(tmp_strs); free(sample_headers);
    }

    /* ---- Process records ---- */
    /* Reusable scratch buffers — shared across all records, grown as needed. */
    size_t  hdr_scratch_cap  = 256;
    char   *hdr_scratch      = (char *)malloc(hdr_scratch_cap);

    for (int ri = 0; ri < n_bounds; ri++) {
        const RecBounds *rb = &bounds[ri];
        int record_index = start_index + ri;

        /* ---- Sequence ---- */
        size_t seq_total = 0;
        for (int j = rb->seq_start; j < rb->plus; j++) seq_total += lines[j].len;
        uint8_t *seq_mapped = (uint8_t *)malloc(seq_total ? seq_total : 1);
        if (rb->plus == rb->seq_start + 1) {
            /* Common case: single sequence line. */
            const uint8_t *src = lines[rb->seq_start].start;
            if (keep_bases) {
                memcpy(seq_mapped, src, seq_total);
            } else if (encode_table && phred_map) {
                /* Fused single-pass: base+quality -> disk byte in one lookup.
                 * Requires the quality line to also be single-line (common). */
                if (rb->qual_end == rb->qual_start + 1) {
                    const uint8_t *qsrc = lines[rb->qual_start].start;
                    for (size_t k = 0; k < seq_total; k++)
                        seq_mapped[k] = encode_table[(size_t)src[k] * 256 + qsrc[k]];
                } else {
                    /* Multi-line quality: fall back to base_map only here;
                     * apply_quality_to_bases runs later from the writer. */
                    for (size_t k = 0; k < seq_total; k++)
                        seq_mapped[k] = base_map[src[k]];
                }
            } else {
                for (size_t k = 0; k < seq_total; k++) seq_mapped[k] = base_map[src[k]];
            }
        } else {
            /* Multi-line sequence: gather then map. */
            size_t sp = 0;
            if (keep_bases) {
                for (int j = rb->seq_start; j < rb->plus; j++) {
                    memcpy(seq_mapped + sp, lines[j].start, lines[j].len);
                    sp += lines[j].len;
                }
            } else {
                for (int j = rb->seq_start; j < rb->plus; j++) {
                    const uint8_t *src = lines[j].start;
                    size_t len = lines[j].len;
                    for (size_t k = 0; k < len; k++) seq_mapped[sp + k] = base_map[src[k]];
                    sp += len;
                }
            }
        }

        /* ---- Quality ---- */
        size_t qual_total = 0;
        for (int j = rb->qual_start; j < rb->qual_end; j++) qual_total += lines[j].len;
        uint8_t *qual_bytes  = NULL;
        uint8_t *qual_mapped = NULL;

        /* When the encode_table fused base+quality in one pass above (single-line
         * seq AND single-line qual), seq_mapped already holds the final disk bytes
         * and we don't need a separate qual_mapped. */
        int fused = (encode_table && phred_map && !keep_bases &&
                     rb->plus  == rb->seq_start + 1 &&
                     rb->qual_end == rb->qual_start + 1);

        if (!fused) {
            if (rb->qual_end == rb->qual_start + 1 && !keep_quality) {
                /* Single quality line, phred-map only. */
                const uint8_t *src = lines[rb->qual_start].start;
                if (phred_map) {
                    qual_mapped = (uint8_t *)malloc(qual_total ? qual_total : 1);
                    for (size_t k = 0; k < qual_total; k++)
                        qual_mapped[k] = phred_map[src[k]];
                }
            } else {
                qual_bytes = (uint8_t *)malloc(qual_total ? qual_total : 1);
                size_t qp = 0;
                for (int j = rb->qual_start; j < rb->qual_end; j++) {
                    memcpy(qual_bytes + qp, lines[j].start, lines[j].len);
                    qp += lines[j].len;
                }
                if (phred_map) {
                    qual_mapped = (uint8_t *)malloc(qual_total ? qual_total : 1);
                    for (size_t k = 0; k < qual_total; k++)
                        qual_mapped[k] = phred_map[qual_bytes[k]];
                }
            }
            if (!keep_quality) free(qual_bytes);
        }

        /* ---- Header — use scratch buffer to avoid per-record malloc for temp ---- */
        const LineSpan *hls = &lines[rb->header];
        if (hls->len + 2 > hdr_scratch_cap) {
            hdr_scratch_cap = hls->len + 128;
            hdr_scratch = (char *)realloc(hdr_scratch, hdr_scratch_cap);
        }
        memcpy(hdr_scratch, hls->start, hls->len);
        hdr_scratch[hls->len] = '\0';
        const char *header_str = hdr_scratch;   /* temp, not heap-owned */

        /* original_header = header line + newline */
        size_t oh_len = hls->len + 1;
        uint8_t *original_header = (uint8_t *)malloc(oh_len + 1);
        memcpy(original_header, hls->start, hls->len);
        original_header[hls->len] = '\n';
        original_header[oh_len] = '\0';

        /* ---- Compress header ---- */
        uint8_t *comp_header = NULL;
        size_t comp_header_len = 0;
        if (compress_headers && strcmp(sequencer_type, "none") != 0) {
            if (strcmp(sequencer_type, "adaptive") == 0) {
                const char *hc = (header_str[0] == '@') ? header_str + 1 : header_str;
                CompressedHeader *ch = adaptive_compress_header(
                    hc, structure_template, delimiter,
                    current_flowcell_metadata);
                if (ch) {
                    size_t l = strlen(ch->unique_id) + 4;
                    comp_header = (uint8_t *)malloc(l);
                    comp_header_len = (size_t)snprintf((char *)comp_header, l,
                        "@%s\n", ch->unique_id);
                    if (!structure_template && ch->structure)
                        structure_template = strdup(ch->structure);
                    if (!current_flowcell_metadata && ch->common) {
                        current_flowcell_metadata = ch->common;
                        ch->common = NULL;
                    }
                    compressed_header_free(ch);
                }
            } else {
                /* strip '@' */
                const char *hc = (header_str[0] == '@') ? header_str + 1 : header_str;
                CompressedHeader *ch = compress_header(hc, sequencer_type);
                if (ch) {
                    if (ch->common && !current_flowcell_metadata) {
                        current_flowcell_metadata = ch->common;
                        ch->common = NULL;
                    }
                    if (ch->structure && ch->structure[0] && !structure_template)
                        structure_template = strdup(ch->structure);
                    size_t l = strlen(ch->unique_id) + 4;
                    comp_header = (uint8_t *)malloc(l);
                    comp_header_len = (size_t)snprintf((char *)comp_header, l,
                        "@%s\n", ch->unique_id);
                    compressed_header_free(ch);
                }
            }
        }
        if (!comp_header) {
            comp_header = (uint8_t *)malloc(oh_len + 1);
            memcpy(comp_header, original_header, oh_len);
            comp_header[oh_len] = '\0';
            comp_header_len = oh_len;
        }

        /* ---- Build FASTQRecord (direct assign, no calloc zero-clear waste) ---- */
        FASTQRecord *rec = fastq_record_create(record_index);
        rec->header         = comp_header;
        rec->header_len     = comp_header_len;
        rec->sequence       = seq_mapped;
        rec->sequence_len   = seq_total;
        rec->quality        = qual_mapped;
        rec->quality_len    = qual_mapped ? qual_total : 0;
        rec->quality_string = keep_quality ? qual_bytes : NULL;
        rec->quality_string_len = keep_quality ? qual_total : 0;
        if (!keep_quality) free(qual_bytes);
        rec->original_header     = original_header;
        rec->original_header_len = oh_len;

        record_array_push(pr->records, rec);
    }

    free(hdr_scratch);
    pr->current_flowcell_metadata = current_flowcell_metadata;
    pr->structure_template        = structure_template;
    pr->delimiter                 = delimiter;
    pr->num_records               = n_bounds;

    free(lines);
    free(bounds);
    return pr;
}
