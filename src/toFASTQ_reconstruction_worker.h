#ifndef TOFASTQ_RECONSTRUCTION_WORKER_H
#define TOFASTQ_RECONSTRUCTION_WORKER_H

#include "data_structures.h"
#include <stdint.h>
#include <stddef.h>

/*
 * ChunkData: input descriptor for one chunk to reconstruct.
 */
typedef struct {
    int      chunk_id;
    int64_t  abs_start;
    int64_t  abs_end;
    int      start_seq_idx;
    uint8_t *data;        /* pre-read chunk bytes (owned by this struct), or NULL */
    size_t   data_len;    /* number of valid bytes in data                        */
} ChunkData;

/*
 * ChunkResult: output from process_chunk_worker_reconstruction.
 */
typedef struct {
    int        chunk_id;
    uint8_t   *output_bytes;
    size_t     output_len;
    int        sequences_processed;
    ChunkData *source_chunk;   /* back-pointer so dec_free_result can release the read buffer */
} ChunkResult;

/*
 * ReconstructionParams: parameters shared across all chunks.
 */
typedef struct {
    const char          *mmap_path;           /* path to FASTR file */
    const uint8_t       *reverse_map;         /* [256] grayscale→ASCII */
    const int32_t       *subtract_table;      /* [256] base subtraction */
    MetadataBlockArray  *metadata_blocks;
    int32_t            **inverse_tables;       /* one per metadata block */
    int                  n_inverse_tables;
    int                  phred_alphabet_max;
    int                  phred_offset;
    int                  n_quality;            /* Phred quality assigned to N on decode */
    int                  encoding_nibble;      /* 1 = 2 bases/byte (nibble), 0 = byte */
    int                  encoding_9bit;        /* 1 = 9-bit lossless bit-plane (Phred94) */
    const char          *sra_acc;
    int                  mode;
    const char          *headers_file_path;
    int64_t             *header_offsets;      /* for mode 3 */
    size_t               header_count;
    int64_t              data_start_byte;
    int                  length_flag;
    int                  second_head_flag;
    /* Pre-computed 256-byte decode tables (built once, eliminate per-byte arithmetic) */
    const uint8_t       *unescape;            /* [256]: un-escapes 255->10, 254->64 */
    const uint8_t       *decode_qual;         /* [256]: disk_byte -> ASCII qual char  */
} ReconstructionParams;

/*
 * process_chunk_worker_reconstruction: Dispatch to per-mode handler.
 * Returns heap-allocated ChunkResult — caller must call chunk_result_free().
 */
ChunkResult *process_chunk_worker_reconstruction(const ChunkData *chunk_data,
                                                  const ReconstructionParams *params);

void chunk_result_free(ChunkResult *r);

#endif /* TOFASTQ_RECONSTRUCTION_WORKER_H */
