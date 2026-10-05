#ifndef TOFASTR_FASTR_WRITER_H
#define TOFASTR_FASTR_WRITER_H

#include "data_structures.h"
#include <stdint.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>

/* -------------------------------------------------------------------------
 * MemBuf — growable in-memory write buffer (replaces tmpfile per chunk)
 * -------------------------------------------------------------------------*/
typedef struct {
    uint8_t *buf;
    size_t   len;
    size_t   cap;
} MemBuf;

static inline void membuf_init(MemBuf *mb, size_t initial_cap) {
    if (initial_cap == 0) initial_cap = 4096;
    mb->buf = (uint8_t *)malloc(initial_cap);
    mb->len = 0;
    mb->cap = initial_cap;
}

static inline void membuf_free_contents(MemBuf *mb) {
    free(mb->buf);
    mb->buf = NULL;
    mb->len = mb->cap = 0;
}

static inline void membuf_write(MemBuf *mb, const void *data, size_t n) {
    if (!n) return;
    if (mb->len + n > mb->cap) {
        while (mb->len + n > mb->cap) mb->cap *= 2;
        mb->buf = (uint8_t *)realloc(mb->buf, mb->cap);
    }
    memcpy(mb->buf + mb->len, data, n);
    mb->len += n;
}

static inline void membuf_putc(MemBuf *mb, uint8_t c) {
    membuf_write(mb, &c, 1);
}

/* Ensure room for n more bytes; return a writable pointer at the current end.
 * Caller advances len via membuf_commit after writing. Enables single-pass
 * copy+transform straight into the output buffer. */
static inline uint8_t *membuf_reserve(MemBuf *mb, size_t n) {
    if (mb->len + n > mb->cap) {
        while (mb->len + n > mb->cap) mb->cap *= 2;
        mb->buf = (uint8_t *)realloc(mb->buf, mb->cap);
    }
    return mb->buf + mb->len;
}

static inline void membuf_commit(MemBuf *mb, size_t n) { mb->len += n; }

static inline void membuf_puts(MemBuf *mb, const char *s) {
    membuf_write(mb, s, strlen(s));
}

/* -------------------------------------------------------------------------
 * process_and_write_records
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
                                int encoding_9bit);

#endif /* TOFASTR_FASTR_WRITER_H */
