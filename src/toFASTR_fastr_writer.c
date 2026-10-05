#include "toFASTR_fastr_writer.h"
#include "toFASTR_quality_processing.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* -------------------------------------------------------------------------
 * process_and_write_records
 *
 * Optimisations vs. original:
 *  1. flat_mapped / flat_quals skip the gather step — sequences are already
 *     mapped by the parser; we copy them once into contiguous scratch then
 *     apply quality and escaping in a single pass over flat_mapped.
 *  2. Nibble packing: reuses a single stack-allocated scratch block
 *     (stack_packed) for short reads; falls back to a heap allocation only
 *     when the packed length exceeds the stack limit.
 *  3. Text-mode (non-binary) BYTE_LOOKUP loop uses a small inline store to
 *     avoid repeated strlen calls.
 *  4. min_quality loop and escape loop are fused when possible.
 * -------------------------------------------------------------------------*/
void process_and_write_records(const FASTQRecordArray *records,
                                MemBuf *outbuf,
                                const uint8_t *base_map,
                                const uint8_t *quality_lookup_table,
                                int keep_bases,
                                int binary,
                                int keep_quality,
                                int remove_repeating_header,
                                int compress_headers,
                                const char **BYTE_LOOKUP,
                                MemBuf *headers_buf,
                                int mode,
                                int encoding_nibble,
                                int encoding_9bit)
{
    (void)compress_headers;
    if (!records || records->count == 0) return;

    size_t n_records = records->count;

    /* ---- Build flat_quals (needed only when a separate quality combine runs) ---- */
    size_t total_qual_len = 0;
    for (size_t i = 0; i < n_records; i++)
        total_qual_len += records->items[i]->quality_len;

    uint8_t *flat_quals = NULL;
    if (total_qual_len > 0) {
        flat_quals = (uint8_t *)malloc(total_qual_len);
        size_t qpos = 0;
        for (size_t i = 0; i < n_records; i++) {
            if (records->items[i]->quality_len > 0) {
                memcpy(flat_quals + qpos,
                       records->items[i]->quality,
                       records->items[i]->quality_len);
                qpos += records->items[i]->quality_len;
            }
        }
    }

    /* FAST PATH selector: plain binary byte encoding with no separate quality
     * combine. In that case each record's sequence already holds the final
     * disk bytes, so we skip the flat_mapped gather, the global escape pass,
     * and the redundant per-record copy — instead we escape+write straight
     * from record->sequence into the output buffer in a single pass.
     * Text mode (BYTE_LOOKUP) and nibble/9-bit still need the escaped flat
     * buffer, and quality-combine cases still need flat_mapped. */
    int fast_byte = (binary && !encoding_nibble && !encoding_9bit && flat_quals == NULL);

    /* ---- Build flat_mapped + seq_starts (only when needed) ---- */
    size_t total_seq_len = 0;
    uint8_t *flat_mapped = NULL;
    size_t  *seq_starts  = NULL;
    if (!fast_byte) {
        for (size_t i = 0; i < n_records; i++)
            total_seq_len += records->items[i]->sequence_len;
        flat_mapped = (uint8_t *)malloc(total_seq_len ? total_seq_len : 1);
        seq_starts  = (size_t  *)malloc((n_records + 1) * sizeof(size_t));
        seq_starts[0] = 0;
        for (size_t i = 0; i < n_records; i++) {
            memcpy(flat_mapped + seq_starts[i],
                   records->items[i]->sequence,
                   records->items[i]->sequence_len);
            seq_starts[i + 1] = seq_starts[i] + records->items[i]->sequence_len;
        }
    }

    /* ---- Apply quality scaling ---- */
    /* 9-bit (bit-plane) encoding keeps the byte-mode band start (flat_mapped)
     * and the raw Phred (flat_quals = 0..93) separate and combines them
     * losslessly in its own branch below (byte plane = band + qlow, bit plane =
     * the +63 high bit), so it must NOT run the LUT-quantising combine here. */
    if (flat_quals && !keep_bases && !encoding_9bit) {
        apply_quality_to_bases(flat_mapped, flat_quals, total_seq_len,
                               base_map, quality_lookup_table);
    }

    /* ---- Escape structural bytes (byte encoding only) ----
     * Nibble escapes its own packed bytes; 9-bit (bit-plane) escapes the byte
     * plane per-record inside its own branch. */
    if (!fast_byte && !encoding_nibble && !encoding_9bit) {
        for (size_t i = 0; i < total_seq_len; i++) {
            uint8_t b = flat_mapped[i];
            if      (b == 10) flat_mapped[i] = 255;
            else if (b == 64) flat_mapped[i] = 254;
        }
    }

    /* ---- Nibble packing scratch (stack for short reads, heap for long) ---- */
#define NIBBLE_STACK_CAP 65536
    uint8_t  nibble_stack[NIBBLE_STACK_CAP];
    uint8_t *nibble_heap = NULL;

    /* ---- Bit-plane (nonet) scratch: reused heap buffers, grown as needed ---- */
    uint8_t *plane_byte = NULL;   size_t plane_byte_cap = 0;   /* escaped byte plane */
    uint8_t *plane_bit  = NULL;   size_t plane_bit_cap  = 0;   /* 7-bits/byte bit plane */

    /* ---- Write each record ---- */
    for (size_t idx = 0; idx < n_records; idx++) {
        const FASTQRecord *record = records->items[idx];
        size_t seq_len    = record->sequence_len;
        size_t seq_offset = fast_byte ? 0 : seq_starts[idx];
        const uint8_t *seq_data = fast_byte ? record->sequence
                                            : (flat_mapped + seq_offset);

        /* Write header to sidecar buffer (Mode 3) */
        if (headers_buf && record->original_header) {
            membuf_write(headers_buf, record->original_header,
                         record->original_header_len);
        }

        /* Write header line (modes 0, 1, 2) */
        if (mode == 0 || mode == 1 || mode == 2) {
            if (!remove_repeating_header && record->header) {
                size_t hlen = record->header_len;
                while (hlen > 0 && (record->header[hlen-1] == '\n' ||
                                    record->header[hlen-1] == '\r')) hlen--;
                membuf_write(outbuf, record->header, hlen);
                membuf_putc(outbuf, '\n');
            }
        }

        /* Write sequence data */
        if (binary) {
            if (encoding_nibble) {
                /* Pack two 4-bit base+quality nibbles per byte (high then low).
                 * Reuse stack scratch for typical read lengths; fall back to
                 * a single reused heap buffer for longer reads. */
                size_t packed_len = (seq_len + 1) / 2;
                uint8_t *packed;
                if (packed_len <= NIBBLE_STACK_CAP) {
                    packed = nibble_stack;
                } else {
                    /* Grow the persistent heap scratch as needed. */
                    if (!nibble_heap) {
                        nibble_heap = (uint8_t *)malloc(packed_len);
                    } else {
                        nibble_heap = (uint8_t *)realloc(nibble_heap, packed_len);
                    }
                    packed = nibble_heap;
                }
                for (size_t k = 0; k < packed_len; k++) {
                    uint8_t hi = seq_data[2*k];
                    uint8_t lo = (2*k + 1 < seq_len) ? seq_data[2*k + 1] : 15;
                    uint8_t b  = (uint8_t)((hi << 4) | (lo & 0x0F));
                    if      (b == 10) b = 255;
                    else if (b == 64) b = 254;
                    packed[k] = b;
                }
                membuf_write(outbuf, packed, packed_len);
                /* Note: no free — stack or reused heap */
            } else if (encoding_9bit) {
                /* Bit-plane encoding (efficient, gzip-friendly). One record =
                 *
                 *   <escaped byte plane>  0xFD  <bit plane>
                 *
                 * Byte plane: identical to byte encoding — band_start + qlow,
                 *   where qlow = q (0..62) or q-63 (63..93), escaped \n->255,
                 *   @->254. Stays in 0..252, so the existing decode tables,
                 *   reverse_map and the @-after-\n chunk splitter all apply.
                 * Separator 0xFD (253): never produced by the escaped byte
                 *   plane (only 254/255 are used as escapes), so the decoder
                 *   recovers the read length L as the offset of the first 0xFD.
                 * Bit plane: bit k = (quality_k >= 63). Packed 7 data bits per
                 *   byte with bit-7 forced to 1, so every byte is 0x80..0xFF —
                 *   never \n or @ — keeping line framing and the splitter valid.
                 *   ceil(L/7) bytes; nearly all-0x80 when qualities are low, so
                 *   it compresses away under gzip. The trailing '\n' that ends
                 *   the line is emitted by the shared code just below. */
                size_t L = seq_len;
                size_t bit_len = (L + 6) / 7;
                if (plane_byte_cap < L)      { plane_byte = (uint8_t *)realloc(plane_byte, L ? L : 1);             plane_byte_cap = L; }
                if (plane_bit_cap  < bit_len){ plane_bit  = (uint8_t *)realloc(plane_bit,  bit_len ? bit_len : 1); plane_bit_cap  = bit_len; }
                for (size_t b = 0; b < bit_len; b++) plane_bit[b] = 0x80; /* filler high bit */

                const uint8_t *qd = flat_quals ? (flat_quals + seq_offset) : NULL;
                for (size_t k = 0; k < L; k++) {
                    uint8_t bs = seq_data[k];        /* band_start (0 for N)   */
                    uint8_t bp;
                    if (bs == 0) {
                        bp = 0;                       /* N: byte 0, bit 0       */
                    } else {
                        int q = qd ? (int)qd[k] : 0;
                        if (q < 0) q = 0; else if (q > 93) q = 93;
                        if (q >= 63) {
                            bp = (uint8_t)(bs + (q - 63));
                            plane_bit[k / 7] |= (uint8_t)(1u << (k % 7));
                        } else {
                            bp = (uint8_t)(bs + q);
                        }
                    }
                    if      (bp == 10) bp = 255;      /* same escapes as byte   */
                    else if (bp == 64) bp = 254;
                    plane_byte[k] = bp;
                }
                membuf_write(outbuf, plane_byte, L);
                membuf_putc(outbuf, 0xFD);            /* byte/bit separator     */
                membuf_write(outbuf, plane_bit, bit_len);
            } else {
                if (fast_byte) {
                    /* seq_data is the un-escaped mapped sequence straight from
                     * the record; escape (\n->255, @->254) while copying into
                     * the output buffer in a single pass. */
                    uint8_t *dst = membuf_reserve(outbuf, seq_len);
                    for (size_t k = 0; k < seq_len; k++) {
                        uint8_t b = seq_data[k];
                        dst[k] = (b == 10) ? 255u : (b == 64) ? 254u : b;
                    }
                    membuf_commit(outbuf, seq_len);
                } else {
                    membuf_write(outbuf, seq_data, seq_len);
                }
            }
        } else {
            if (keep_bases) {
                membuf_write(outbuf, seq_data, seq_len);
            } else {
                if (BYTE_LOOKUP) {
                    /* Reserve space for all 3-char values at once to minimise reallocs */
                    size_t need = seq_len * 3;
                    if (outbuf->len + need > outbuf->cap) {
                        while (outbuf->len + need > outbuf->cap) outbuf->cap *= 2;
                        outbuf->buf = (uint8_t *)realloc(outbuf->buf, outbuf->cap);
                    }
                    uint8_t *dst = outbuf->buf + outbuf->len;
                    for (size_t k = 0; k < seq_len; k++) {
                        const char *s = BYTE_LOOKUP[seq_data[k]];
                        dst[0] = (uint8_t)s[0]; dst[1] = (uint8_t)s[1]; dst[2] = (uint8_t)s[2];
                        dst += 3;
                    }
                    outbuf->len += need;
                } else {
                    for (size_t k = 0; k < seq_len; k++) {
                        char tmp[8];
                        snprintf(tmp, sizeof(tmp), "%03u", (unsigned)seq_data[k]);
                        membuf_puts(outbuf, tmp);
                    }
                }
            }
        }
        membuf_putc(outbuf, '\n');

        /* Write quality scores if keep_quality */
        if (keep_quality && record->quality_string_len > 0) {
            membuf_puts(outbuf, "+\n");
            membuf_write(outbuf, record->quality_string,
                         record->quality_string_len);
            membuf_putc(outbuf, '\n');
        }
    }

    free(nibble_heap);
    free(plane_byte);
    free(plane_bit);
    free(flat_mapped);
    free(flat_quals);
    free(seq_starts);
}
