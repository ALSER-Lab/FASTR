#ifndef TOFASTR_FASTQ_PARSER_H
#define TOFASTR_FASTQ_PARSER_H

#include "data_structures.h"
#include "toFASTR_header_compression.h"
#include <stdint.h>
#include <stddef.h>

/*
 * ParseResult: output from parse_fastq_records_from_buffer.
 */
typedef struct {
    FASTQRecordArray *records;
    CommonMetadata   *current_flowcell_metadata;  /* may be NULL */
    char             *structure_template;          /* heap-allocated, may be NULL */
    char             *delimiter;                   /* heap-allocated, may be NULL */
    int               num_records;
} ParseResult;

/*
 * parse_fastq_records_from_buffer: Parse FASTQ records from a raw byte buffer.
 * base_map:        uint8_t[256] mapping ASCII base → encoded value
 * phred_map:       uint8_t[256] mapping ASCII quality char → numeric score (NULL = skip quality)
 * encode_table:    optional uint8_t[65536] precomputed table from build_encode_table().
 *                  When non-NULL, the per-base encode loop uses a single array lookup
 *                  instead of two separate table lookups + arithmetic.  May be NULL.
 * compress_headers: 1 = compress header fields, 0 = keep as-is
 * sequencer_type:  e.g. "illumina", "adaptive", "none"
 * Returns: heap-allocated ParseResult — caller must call parse_result_free().
 */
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
                                              int adaptive_sample_size);

void parse_result_free(ParseResult *pr);

#endif /* TOFASTR_FASTQ_PARSER_H */
