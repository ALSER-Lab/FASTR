#ifndef DATA_STRUCTURES_H
#define DATA_STRUCTURES_H

#include <stdint.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>

/* FASTQRecord: stores FASTQ record information */
typedef struct {
    int index;
    uint8_t *header;
    size_t   header_len;
    uint8_t *sequence;
    size_t   sequence_len;
    uint8_t *quality;
    size_t   quality_len;
    uint8_t *quality_string;
    size_t   quality_string_len;
    uint8_t *original_header;
    size_t   original_header_len;
} FASTQRecord;

/* MetadataBlock: stores metadata for a flowcell/run at top of file */
typedef struct {
    char *structure_template;
    char *sequencer_type;
    int   start_index;
    int   end_index;
} MetadataBlock;

/* Dynamic array of FASTQRecord pointers */
typedef struct {
    FASTQRecord **items;
    size_t        count;
    size_t        capacity;
} FASTQRecordArray;

/* Dynamic array of MetadataBlock pointers */
typedef struct {
    MetadataBlock **items;
    size_t          count;
    size_t          capacity;
} MetadataBlockArray;

/* FASTQRecord helpers */
FASTQRecord *fastq_record_create(int index);
void         fastq_record_free(FASTQRecord *r);

/* MetadataBlock helpers */
MetadataBlock *metadata_block_create(const char *structure_template,
                                     const char *sequencer_type,
                                     int start_index, int end_index);
void metadata_block_free(MetadataBlock *b);

/* Dynamic array helpers */
FASTQRecordArray *record_array_create(void);
void              record_array_push(FASTQRecordArray *arr, FASTQRecord *r);
void              record_array_free(FASTQRecordArray *arr);

MetadataBlockArray *metadata_block_array_create(void);
void                metadata_block_array_push(MetadataBlockArray *arr, MetadataBlock *b);
void                metadata_block_array_free(MetadataBlockArray *arr);

#endif /* DATA_STRUCTURES_H */
