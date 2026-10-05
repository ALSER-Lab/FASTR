#ifndef TOFASTR_HEADER_COMPRESSION_H
#define TOFASTR_HEADER_COMPRESSION_H

#include <stddef.h>

/*
 * CommonMetadata: key/value store for per-flowcell/movie constant fields.
 */
#define MAX_META_FIELDS 16
typedef struct {
    char *keys[MAX_META_FIELDS];
    char *vals[MAX_META_FIELDS];
    int   count;
} CommonMetadata;

/*
 * CompressedHeader: result of compress_header / adaptive_compress_header.
 */
typedef struct {
    CommonMetadata *common;         /* heap-allocated, caller must free */
    char           *unique_id;      /* heap-allocated, caller must free */
    char           *structure;      /* heap-allocated, caller must free */
} CompressedHeader;

/* ---- helpers ---- */
const char *get_delimiter_for_sequencer_comp(const char *sequencer_type);

CommonMetadata *common_metadata_create(void);
void            common_metadata_free(CommonMetadata *m);
void            common_metadata_set(CommonMetadata *m, const char *key, const char *val);
const char     *common_metadata_get(const CommonMetadata *m, const char *key);
int             common_metadata_equals(const CommonMetadata *a, const CommonMetadata *b);

void compressed_header_free(CompressedHeader *ch);

/*
 * compress_header: Compress a single header string based on sequencer_type.
 * Returns heap-allocated CompressedHeader — caller must call compressed_header_free().
 */
CompressedHeader *compress_header(const char *header, const char *sequencer_type);

/*
 * adaptive_compress_header: Compress using adaptive structure.
 */
CompressedHeader *adaptive_compress_header(const char *header,
                                            const char *structure,
                                            const char *delimiter,
                                            const CommonMetadata *common_metadata);

/*
 * analyze_headers_for_pattern: Detect common pattern in a sample of headers.
 * headers[]: array of n_headers strings.
 * structure_out, delimiter_out: heap-allocated strings — caller frees.
 * Returns: heap CommonMetadata — caller must call common_metadata_free().
 */
CommonMetadata *analyze_headers_for_pattern(const char **headers, int n_headers,
                                             int sample_size,
                                             char **structure_out,
                                             char **delimiter_out);

#endif /* TOFASTR_HEADER_COMPRESSION_H */
