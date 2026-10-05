#include "toFASTR_chunk_processor.h"
#include "toFASTR_fastq_parser.h"
#include "toFASTR_fastr_writer.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* -------------------------------------------------------------------------
 * worker_result_free
 * -------------------------------------------------------------------------*/
void worker_result_free(WorkerResult *r)
{
    if (!r) return;
    free(r->processed_bytes);
    common_metadata_free(r->metadata);
    free(r->structure);
    free(r->delimiter);
    free(r->headers_data);
    free(r->gz_bytes);
    free(r);
}

/* -------------------------------------------------------------------------
 * process_chunk_worker
 * -------------------------------------------------------------------------*/
WorkerResult *process_chunk_worker(const ChunkDesc *chunk_data,
                                    const WorkerParams *params)
{
    if (!chunk_data || !params) return NULL;

    WorkerResult *result = (WorkerResult *)calloc(1, sizeof(WorkerResult));
    result->chunk_id = chunk_data->chunk_id;

    if (params->verbose)
        fprintf(stderr, "Worker processing chunk %d with %zu bytes\n",
                chunk_data->chunk_id, chunk_data->buffer_len);

    /* Parse records */
    ParseResult *pr = parse_fastq_records_from_buffer(
        chunk_data->buffer, chunk_data->buffer_len,
        chunk_data->start_index,
        params->base_map,
        params->phred_map,
        params->encode_table,
        params->compress_headers,
        params->sequencer_type,
        params->keep_bases,
        params->keep_quality,
        params->adaptive_structure,
        params->adaptive_delimiter,
        params->adaptive_sample_size);

    if (!pr) return result;

    result->count     = pr->num_records;
    result->structure = pr->structure_template ? strdup(pr->structure_template) : NULL;
    result->delimiter = pr->delimiter ? strdup(pr->delimiter) : NULL;
    if (pr->current_flowcell_metadata) {
        result->metadata = pr->current_flowcell_metadata;
        pr->current_flowcell_metadata = NULL;
    }

    if (params->verbose)
        fprintf(stderr, "Worker parsed %d records from chunk %d\n",
                result->count, chunk_data->chunk_id);

    /* Write directly into heap buffers — no tmpfile, no disk I/O */
    MemBuf outbuf;
    membuf_init(&outbuf, chunk_data->buffer_len);

    MemBuf hdrbuf;
    MemBuf *hdr_ptr = NULL;
    if (params->extract_headers) {
        membuf_init(&hdrbuf, 4096);
        hdr_ptr = &hdrbuf;
    }

    if (pr->records && pr->records->count > 0) {
        process_and_write_records(
            pr->records,
            &outbuf,
            params->base_map,
            params->quality_lookup_table,
            params->keep_bases,
            params->binary,
            params->keep_quality,
            params->remove_repeating_header,
            params->compress_headers,
            params->BYTE_LOOKUP,
            hdr_ptr,
            params->mode,
            params->encoding_nibble,
            params->encoding_9bit);
    }

    /* Transfer ownership of outbuf to result — no copy needed */
    result->processed_bytes = outbuf.buf;
    result->processed_len   = outbuf.len;

    /* Transfer header buffer ownership (mode 3) */
    if (hdr_ptr) {
        size_t content_len = hdrbuf.len;
        membuf_putc(&hdrbuf, '\0');
        result->headers_data     = hdrbuf.buf;
        result->headers_data_len = content_len;
    }

    parse_result_free(pr);
    return result;
}

/* -------------------------------------------------------------------------
 * find_last_fastq_record_boundary — fast circular-buffer scan.
 *
 * Replaces the O(chunk_size) forward scan (which iterated ~149k lines in an
 * 8MB short-read chunk just to read the last 4) with a single forward
 * memchr pass that keeps only the last NL_CAP newline positions in a
 * circular buffer, then validates the final complete FASTQ record.
 *
 * A FASTQ record occupies 4 lines delimited by 4 newlines.  Given the last
 * 5 newlines nl[k-4]..nl[k] (ascending positions), the record layout is:
 *   hdr_start  = nl[k-4]+1   buf[hdr_start] must be '@'
 *   header-nl  = nl[k-3]
 *   seq-nl     = nl[k-2]     seq_len = nl[k-2] - nl[k-3] - 1
 *   plus-nl    = nl[k-1]     buf[nl[k-2]+1] must be '+'
 *   qual-nl    = nl[k]       qual_len = nl[k] - nl[k-1] - 1
 *   seq_len must equal qual_len
 * We iterate k from have-1 downward until we find a match.
 *
 * Caller arrays kept in signature for ABI compatibility but are unused.
 * -------------------------------------------------------------------------*/
static int64_t find_last_fastq_record_boundary(const uint8_t *buf, size_t buf_len,
                                                size_t **plstart, size_t **pllen,
                                                size_t *pcap)
{
    (void)plstart; (void)pllen; (void)pcap;
    if (buf_len == 0) return -1;

    /* Collect last NL_CAP newline offsets in a circular buffer. */
    enum { NL_CAP = 32 };
    size_t nl[NL_CAP];
    int    nl_n  = 0;
    int    nl_wr = 0;

    const uint8_t *p = buf, *end = buf + buf_len;
    while ((p = (const uint8_t *)memchr(p, '\n', (size_t)(end - p)))) {
        nl[nl_wr] = (size_t)(p - buf);
        nl_wr = (nl_wr + 1) % NL_CAP;
        nl_n++;
        p++;
    }

    if (nl_n < 5) return -1;   /* need 5 newlines to validate one record */

    /* Reconstruct last have = min(nl_n,NL_CAP) entries in ascending order. */
    int have = nl_n < NL_CAP ? nl_n : NL_CAP;
    size_t sorted[NL_CAP];
    int si = (nl_n >= NL_CAP) ? nl_wr : 0;
    for (int j = 0; j < have; j++)
        sorted[j] = nl[(si + j) % NL_CAP];

    /* Walk backward through candidate complete records.
     * For record ending at sorted[k]: need indices k-4..k (5 newlines). */
    for (int k = have - 1; k >= 4; k--) {
        size_t nl_prev_qual = sorted[k - 4];  /* last nl of previous record */
        size_t nl_hdr       = sorted[k - 3];  /* end of '@...' header line  */
        size_t nl_seq       = sorted[k - 2];  /* end of sequence line       */
        size_t nl_plus      = sorted[k - 1];  /* end of '+' line            */
        size_t nl_qual      = sorted[k];      /* end of quality line        */

        size_t hdr_start  = nl_prev_qual + 1; /* first byte of this header  */
        size_t plus_start = nl_seq       + 1; /* first byte of the '+' line */

        if (hdr_start  >= buf_len || buf[hdr_start]  != '@') continue;
        if (plus_start >= buf_len || buf[plus_start] != '+') continue;

        size_t seq_len  = nl_seq  - nl_hdr  - 1;
        size_t qual_len = nl_qual - nl_plus - 1;
        if (seq_len == 0 || seq_len != qual_len) continue;

        return (int64_t)(nl_qual + 1);
    }

    /* Special case: k==4 means sorted[0] is the very first newline in buf,
     * which could be at position 0.  Handle the case where the first record
     * starts at buf[0] (no preceding record). */
    if (have >= 4 && sorted[0] == 0) {
        /* Empty header line at position 0 — not a valid '@' header. */
    } else if (have >= 4) {
        /* Try interpreting sorted[0] as the end of a header that started at
         * buf[0] (i.e. no preceding newline). */
        size_t nl_hdr  = sorted[0];
        size_t nl_seq  = sorted[1];
        size_t nl_plus = sorted[2];
        size_t nl_qual = sorted[3];

        if (buf[0] == '@') {
            size_t plus_start = nl_seq + 1;
            if (plus_start < buf_len && buf[plus_start] == '+') {
                size_t seq_len  = nl_seq  - nl_hdr  - 1;
                size_t qual_len = nl_qual - nl_plus - 1;
                if (seq_len > 0 && seq_len == qual_len) {
                    /* But we want the LAST complete record, not the first.
                     * Keep scanning — fall through to return -1 if nothing
                     * better found (this is the only record in the buffer). */
                    return (int64_t)(nl_qual + 1);
                }
            }
        }
    }

    return -1;
}

/* -------------------------------------------------------------------------
 * ChunkGenerator
 * -------------------------------------------------------------------------*/
ChunkGenerator *chunk_generator_create(const char *fastq_path, size_t chunk_size_bytes)
{
    FILE *f = fopen(fastq_path, "rb");
    if (!f) { perror("chunk_generator_create"); return NULL; }

    ChunkGenerator *gen = (ChunkGenerator *)calloc(1, sizeof(ChunkGenerator));
    gen->file             = f;
    gen->chunk_size_bytes = chunk_size_bytes;
    gen->buffer_cap       = chunk_size_bytes * 2 + 65536;
    gen->buffer           = (uint8_t *)malloc(gen->buffer_cap);
    gen->buffer_len       = 0;
    gen->chunk_id         = 0;
    gen->start_index      = 0;
    gen->done             = 0;

    gen->line_cap    = 4096;
    gen->line_starts = (size_t *)malloc(gen->line_cap * sizeof(size_t));
    gen->line_lens   = (size_t *)malloc(gen->line_cap * sizeof(size_t));

    return gen;
}

ChunkDesc *chunk_generator_next(ChunkGenerator *gen)
{
    if (!gen || gen->done) return NULL;

    while (1) {
        if (!feof(gen->file)) {
            size_t space = gen->buffer_cap - gen->buffer_len;
            if (space < gen->chunk_size_bytes) {
                gen->buffer_cap *= 2;
                gen->buffer = (uint8_t *)realloc(gen->buffer, gen->buffer_cap);
            }
            size_t nread = fread(gen->buffer + gen->buffer_len, 1,
                                 gen->chunk_size_bytes, gen->file);
            gen->buffer_len += nread;
        }

        if (gen->buffer_len == 0) { gen->done = 1; return NULL; }

        size_t split_at;

        if (feof(gen->file)) {
            split_at = gen->buffer_len;
        } else {
            int64_t boundary = find_last_fastq_record_boundary(
                gen->buffer, gen->buffer_len,
                &gen->line_starts, &gen->line_lens, &gen->line_cap);
            if (boundary <= 0) continue;
            split_at = (size_t)boundary;
        }

        if (split_at == 0) { gen->done = 1; return NULL; }

        ChunkDesc *desc = (ChunkDesc *)calloc(1, sizeof(ChunkDesc));
        desc->chunk_id    = gen->chunk_id;
        desc->start_index = gen->start_index;
        desc->buffer_len  = split_at;
        desc->buffer      = gen->buffer;   /* zero-copy: point into generator buffer */
        desc->owns_buffer = 0;             /* generator owns this memory             */

        /* Count newlines via memchr (SIMD-accelerated in libc) */
        int nl_count = 0;
        {
            const uint8_t *p = gen->buffer, *end = gen->buffer + split_at;
            while ((p = (const uint8_t *)memchr(p, '\n', (size_t)(end - p)))) { nl_count++; p++; }
        }
        int estimated = nl_count / 4;

        gen->start_index += estimated;
        gen->chunk_id++;

        /* Shift the leftover bytes to a NEW buffer so desc->buffer stays valid
         * until the caller frees the ChunkDesc.  Only allocate when there is
         * actually a leftover (avoids alloc on the last chunk). */
        size_t remaining = gen->buffer_len - split_at;
        if (remaining > 0) {
            uint8_t *new_buf = (uint8_t *)malloc(gen->buffer_cap);
            memcpy(new_buf, gen->buffer + split_at, remaining);
            /* desc->buffer still points to the OLD gen->buffer; we hand ownership
             * of that buffer to the ChunkDesc so it gets freed when desc is freed. */
            desc->owns_buffer = 1;
            gen->buffer     = new_buf;
            gen->buffer_len = remaining;
        } else {
            /* No leftover: the current gen->buffer will be refilled from the top
             * next iteration.  ChunkDesc borrows it but the generator will not
             * touch it again until after the caller frees the ChunkDesc.
             * Since we process chunks sequentially (or via ordered_pool which
             * ensures the generator doesn't call next() until workers consume
             * earlier chunks), this is safe.  But to be conservative, hand
             * ownership to the ChunkDesc and allocate a fresh buffer. */
            desc->owns_buffer = 1;
            gen->buffer     = (uint8_t *)malloc(gen->buffer_cap);
            gen->buffer_len = 0;
        }

        if (remaining == 0 && feof(gen->file)) gen->done = 1;
        return desc;
    }
}

void chunk_generator_free(ChunkGenerator *gen)
{
    if (!gen) return;
    if (gen->file) fclose(gen->file);
    free(gen->buffer);
    free(gen->line_starts);
    free(gen->line_lens);
    free(gen);
}

void chunk_desc_free(ChunkDesc *desc)
{
    if (!desc) return;
    if (desc->owns_buffer) free(desc->buffer);
    free(desc);
}
