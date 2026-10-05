#ifndef TOFASTR_CHUNK_PROCESSOR_H
#define TOFASTR_CHUNK_PROCESSOR_H

#include "data_structures.h"
#include "toFASTR_header_compression.h"
#include <stdint.h>
#include <stddef.h>
#include <stdio.h>

/*
 * WorkerParams: all per-chunk fixed parameters.
 */
typedef struct {
    const uint8_t     *base_map;
    const uint8_t     *phred_map;
    const uint8_t     *encode_table;      /* uint8_t[65536]: (base_ascii*256+qual_ascii)->disk_byte, or NULL */
    int                compress_headers;
    const char        *sequencer_type;
    int                keep_bases;
    int                keep_quality;
    const uint8_t     *quality_lookup_table;
    const char       **BYTE_LOOKUP;       /* [256] */
    int                binary;
    int                remove_repeating_header;
    const char        *adaptive_structure;
    const char        *adaptive_delimiter;
    int                adaptive_sample_size;
    int                extract_headers;
    int                mode;
    int                encoding_nibble;   /* 0 = byte (1 base/byte), 1 = nibble (2/byte) */
    int                encoding_9bit;     /* 1 = 9-bit lossless bit-plane (base + full Phred94) */
    int                verbose;
    int                gzip_level;        /* 0 = no gzip; >0 = worker deflates its chunk */
} WorkerParams;

/*
 * WorkerResult: output of process_chunk_worker.
 */
typedef struct {
    int             chunk_id;
    uint8_t        *processed_bytes;
    size_t          processed_len;
    CommonMetadata *metadata;
    char           *structure;
    char           *delimiter;
    int             count;
    uint8_t        *headers_data;
    size_t          headers_data_len;
    /* Inline-gzip output (filled by the worker when WorkerParams.gzip_level>0):
     * gz_bytes is the SYNC_FLUSH-terminated raw-deflate of this chunk's FASTR
     * bytes; gz_crc/gz_orig_len describe the uncompressed chunk. */
    uint8_t        *gz_bytes;
    size_t          gz_len;
    uint32_t        gz_crc;
    size_t          gz_orig_len;
} WorkerResult;

/*
 * ChunkDesc: describes one chunk (input to process_chunk_worker).
 */
typedef struct {
    int     chunk_id;
    uint8_t *buffer;
    size_t   buffer_len;
    int      start_index;
    int      owns_buffer;  /* 1 = chunk_desc_free should free(buffer); 0 = borrowed */
} ChunkDesc;

WorkerResult *process_chunk_worker(const ChunkDesc *chunk_data,
                                    const WorkerParams *params);
void worker_result_free(WorkerResult *r);

/*
 * ChunkGenerator: streaming chunk iterator over a FASTQ file.
 * line_starts/line_lens/line_cap are reused across chunks to avoid
 * per-chunk heap allocations in find_last_fastq_record_boundary.
 */
typedef struct {
    FILE   *file;
    size_t  chunk_size_bytes;
    uint8_t *buffer;
    size_t   buffer_len;
    size_t   buffer_cap;
    int      chunk_id;
    int      start_index;
    int      done;
    /* reusable line index for find_last_fastq_record_boundary */
    size_t  *line_starts;
    size_t  *line_lens;
    size_t   line_cap;
} ChunkGenerator;

ChunkGenerator *chunk_generator_create(const char *fastq_path, size_t chunk_size_bytes);
ChunkDesc      *chunk_generator_next(ChunkGenerator *gen);
void            chunk_generator_free(ChunkGenerator *gen);
void            chunk_desc_free(ChunkDesc *desc);

#endif /* TOFASTR_CHUNK_PROCESSOR_H */
