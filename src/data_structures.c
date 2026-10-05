#include "data_structures.h"
#include <stdio.h>

FASTQRecord *fastq_record_create(int index)
{
    FASTQRecord *r = (FASTQRecord *)calloc(1, sizeof(FASTQRecord));
    if (!r) return NULL;
    r->index = index;
    return r;
}

void fastq_record_free(FASTQRecord *r)
{
    if (!r) return;
    free(r->header);
    free(r->sequence);
    free(r->quality);
    free(r->quality_string);
    free(r->original_header);
    free(r);
}

MetadataBlock *metadata_block_create(const char *structure_template,
                                     const char *sequencer_type,
                                     int start_index, int end_index)
{
    MetadataBlock *b = (MetadataBlock *)calloc(1, sizeof(MetadataBlock));
    if (!b) return NULL;
    b->structure_template = structure_template ? strdup(structure_template) : NULL;
    b->sequencer_type     = sequencer_type     ? strdup(sequencer_type)     : NULL;
    b->start_index = start_index;
    b->end_index   = end_index;
    return b;
}

void metadata_block_free(MetadataBlock *b)
{
    if (!b) return;
    free(b->structure_template);
    free(b->sequencer_type);
    free(b);
}

FASTQRecordArray *record_array_create(void)
{
    FASTQRecordArray *arr = (FASTQRecordArray *)calloc(1, sizeof(FASTQRecordArray));
    if (!arr) return NULL;
    arr->capacity = 64;
    arr->items    = (FASTQRecord **)malloc(arr->capacity * sizeof(FASTQRecord *));
    arr->count    = 0;
    return arr;
}

void record_array_push(FASTQRecordArray *arr, FASTQRecord *r)
{
    if (arr->count >= arr->capacity) {
        arr->capacity *= 2;
        arr->items = (FASTQRecord **)realloc(arr->items, arr->capacity * sizeof(FASTQRecord *));
    }
    arr->items[arr->count++] = r;
}

void record_array_free(FASTQRecordArray *arr)
{
    if (!arr) return;
    for (size_t i = 0; i < arr->count; i++)
        fastq_record_free(arr->items[i]);
    free(arr->items);
    free(arr);
}

MetadataBlockArray *metadata_block_array_create(void)
{
    MetadataBlockArray *arr = (MetadataBlockArray *)calloc(1, sizeof(MetadataBlockArray));
    if (!arr) return NULL;
    arr->capacity = 16;
    arr->items    = (MetadataBlock **)malloc(arr->capacity * sizeof(MetadataBlock *));
    arr->count    = 0;
    return arr;
}

void metadata_block_array_push(MetadataBlockArray *arr, MetadataBlock *b)
{
    if (arr->count >= arr->capacity) {
        arr->capacity *= 2;
        arr->items = (MetadataBlock **)realloc(arr->items, arr->capacity * sizeof(MetadataBlock *));
    }
    arr->items[arr->count++] = b;
}

void metadata_block_array_free(MetadataBlockArray *arr)
{
    if (!arr) return;
    for (size_t i = 0; i < arr->count; i++)
        metadata_block_free(arr->items[i]);
    free(arr->items);
    free(arr);
}
