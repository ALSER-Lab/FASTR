#include "toFASTQ_header_indexing.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef _WIN32
#include <process.h>
#define getpid _getpid
#else
#include <unistd.h>
#endif

HeaderIndex *build_header_index(const char *headers_file_path)
{
    if (!headers_file_path) return NULL;

    fprintf(stderr, "Building header index for %s...\n", headers_file_path);

    FILE *hf = fopen(headers_file_path, "rb");
    if (!hf) { perror("build_header_index: fopen"); return NULL; }

    HeaderIndex *idx = (HeaderIndex *)calloc(1, sizeof(HeaderIndex));
    if (!idx) { fclose(hf); return NULL; }

    /* Single block-buffered pass.  offsets[i] = byte offset of the start of the
     * i-th '\n'-terminated line (offsets[0] = 0).  This reproduces exactly the
     * offsets the previous two fgetc()-per-byte passes produced, but reads the
     * file in 64 KB blocks instead of one byte at a time. */
    size_t cap = 1024;
    int64_t *offs = (int64_t *)malloc(cap * sizeof(int64_t));
    if (!offs) { free(idx); fclose(hf); return NULL; }
    offs[0] = 0;                 /* first line starts at byte 0 */
    size_t n_offs = 1;           /* candidate starts recorded so far */
    size_t line_count = 0;       /* number of '\n' seen */

    const size_t BUF = 1u << 16;
    uint8_t *buf = (uint8_t *)malloc(BUF);
    if (!buf) { free(offs); free(idx); fclose(hf); return NULL; }

    int64_t base = 0;            /* file offset of buf[0] */
    size_t got;
    while ((got = fread(buf, 1, BUF, hf)) > 0) {
        const uint8_t *p = buf;
        const uint8_t *end = buf + got;
        while ((p = (const uint8_t *)memchr(p, '\n', (size_t)(end - p)))) {
            line_count++;
            int64_t next_start = base + (int64_t)(p - buf) + 1;
            if (n_offs >= cap) { cap *= 2; offs = (int64_t *)realloc(offs, cap * sizeof(int64_t)); }
            offs[n_offs++] = next_start;   /* start of the following line */
            p++;
        }
        base += (int64_t)got;
    }
    fclose(hf);
    free(buf);

    /* Keep exactly `line_count` line-start offsets (the candidate recorded after
     * the final '\n' — an empty trailing line — is dropped, matching the old
     * loop which stopped after line_count iterations). */
    idx->count   = line_count;
    idx->offsets = offs;         /* first line_count entries are the valid starts */

    fprintf(stderr, "Found %zu headers, creating index...\n", line_count);

    /* Build temp path (mirrors Python memmap side-file) */
    char tmp_path[512];
    snprintf(tmp_path, sizeof(tmp_path), "%s/header_index_%d.bin",
#ifdef _WIN32
             getenv("TEMP") ? getenv("TEMP") : ".",
#else
             "/tmp",
#endif
             (int)getpid());
    idx->mmap_path = strdup(tmp_path);

    FILE *mf = fopen(tmp_path, "wb");
    if (mf) {
        fwrite(idx->offsets, sizeof(int64_t), idx->count, mf);
        fclose(mf);
    }

    fprintf(stderr, "Header index built: %zu headers\n", idx->count);
    return idx;
}

void header_index_free(HeaderIndex *idx)
{
    if (!idx) return;
    free(idx->offsets);
    free(idx->mmap_path);
    free(idx);
}
