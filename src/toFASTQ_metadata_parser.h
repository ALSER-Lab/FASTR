#ifndef TOFASTQ_METADATA_PARSER_H
#define TOFASTQ_METADATA_PARSER_H

#include "data_structures.h"
#include <stddef.h>

/*
 * ParsedMetadata: full result of parse_metadata_header.
 */
typedef struct {
    MetadataBlockArray *metadata_blocks;
    size_t              data_start_byte;
    char               *sra_accession;       /* heap-allocated, may be NULL */
    char               *quality_map;         /* heap-allocated #QUALITY_MAP value, may be NULL */
    char               *quality_decode;      /* heap-allocated #QUALITY_DECODE value, may be NULL */
    int                 phred_alphabet_max;  /* -1 if not found */
    int                 n_quality_phred;    /* Phred for N-base quality; 0 = default */
    int                 detected_mode;
    int                 length_flag;
    int                 second_head_flag;
    int                 grayscale_vals[5];   /* N,A,C,G,T — all -1 if not found */
    int                 has_grayscale_vals;
    int                 encoding_nibble;     /* 1 if #ENCODING=nibble, else 0 (byte) */
    int                 encoding_9bit;       /* 1 if #ENCODING=nonet (bit-plane, Phred94) */
} ParsedMetadata;

/*
 * find_structure_prefix: Find constant prefix from structure template before
 * the first {REPEATING_X} placeholder.
 * Returns: heap-allocated string — caller must free().
 */
char *find_structure_prefix(const char *structure_template);

/*
 * parse_metadata_header: Parse FASTR metadata headers.
 * data:     raw bytes from the beginning of the file
 * data_len: number of bytes available in `data`
 * Returns:  heap-allocated ParsedMetadata — caller must call parsed_metadata_free().
 */
ParsedMetadata *parse_metadata_header(const uint8_t *data, size_t data_len);

void parsed_metadata_free(ParsedMetadata *pm);

#endif /* TOFASTQ_METADATA_PARSER_H */
