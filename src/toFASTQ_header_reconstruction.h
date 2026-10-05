#ifndef TOFASTQ_HEADER_RECONSTRUCTION_H
#define TOFASTQ_HEADER_RECONSTRUCTION_H

/*
 * get_delimiter_for_sequencer:
 * Returns ':' for Illumina/ONT, '/' for PacBio, ' ' for SRA.
 * The returned pointer is a string literal — do not free.
 */
const char *get_delimiter_for_sequencer(const char *sequencer_type);

/*
 * reconstruct_header_from_structure:
 * Reconstruct full FASTQ header from structure template and shortened unique_id.
 * Supports Illumina, PacBio, ONT, SRA, adaptive formats.
 * pair_number: 0 = no pair suffix, 1 or 2 appends "/1" or "/2".
 * Returns: heap-allocated string starting with '@' — caller must free().
 */
char *reconstruct_header_from_structure(const char *structure,
                                        const char *unique_id,
                                        const char *sequencer_type,
                                        int pair_number);

#endif /* TOFASTQ_HEADER_RECONSTRUCTION_H */
