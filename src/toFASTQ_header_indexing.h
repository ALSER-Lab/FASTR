#ifndef TOFASTQ_HEADER_INDEXING_H
#define TOFASTQ_HEADER_INDEXING_H

#include <stdint.h>
#include <stddef.h>

/*
 * HeaderIndex: result of build_header_index.
 * offsets[i] = byte offset in the headers file for line i.
 * count       = total number of header lines indexed.
 * mmap_path   = path of the temporary on-disk index file (caller must free & unlink).
 */
typedef struct {
    int64_t *offsets;
    size_t   count;
    char    *mmap_path;
} HeaderIndex;

/*
 * build_header_index: Build an array of byte offsets into headers_file_path
 * for fast random access to individual header lines.
 * Returns: heap-allocated HeaderIndex — caller must call header_index_free().
 */
HeaderIndex *build_header_index(const char *headers_file_path);

void header_index_free(HeaderIndex *idx);

#endif /* TOFASTQ_HEADER_INDEXING_H */
