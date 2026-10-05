#ifndef TOFASTR_QUALITY_PROCESSING_H
#define TOFASTR_QUALITY_PROCESSING_H

#include <stdint.h>
#include <stddef.h>

/*
 * load_quality_lookup_table: Load LUT from a two-column file.
 *   Regular rows:  <phred 0-93>  <offset 0-62>   (whitespace separated)
 *   One N row:     N  <phred 0-93>   (quality assigned to N bases on decode)
 * Column 2 is the on-disk band offset, 0 .. max_scaled-1 (63 distinct values
 * for byte encoding, 3 for nibble).  Returns uint8_t[256] where arr[phred] is
 * the internal 1-based slot (offset+1), 0 = unmapped, and, via n_quality_out
 * (nullable), the N base's decode quality (0 if no N row).
 * `max_scaled` bounds the slot count (63 for byte encoding, 3 for nibble).
 * Caller must free(). NULL on error.
 */
uint8_t *load_quality_lookup_table(const char *filepath, int max_scaled, int *n_quality_out);

/*
 * create_phred_quality_map: Create mapping from ASCII quality characters
 * to numeric quality scores (0..phred_alphabet_max).
 * Returns: uint8_t[256] — caller must free().
 */
uint8_t *create_phred_quality_map(int phred_offset, int phred_alphabet_max);

/*
 * apply_quality_to_bases: Apply quality scaling to base-encoded values.
 * base_values: uint8_t[n] of encoded base grayscale values (modified in-place).
 * quality_scores: uint8_t[n] of numeric quality scores (after phred offset subtraction).
 * quality_lookup_table: if non-NULL, scale_factors = lut[quality_score];
 *                       if NULL, scale_factors = clip(quality_score, 0, 62).
 */
void apply_quality_to_bases(uint8_t *base_values, const uint8_t *quality_scores,
                              size_t n,
                              const uint8_t *base_map,
                              const uint8_t *quality_lookup_table);

/*
 * build_encode_table: Build a 256×256 precomputed table mapping
 * (base_ascii, qual_ascii) -> disk_byte, collapsing the base_map lookup,
 * phred_map subtraction, LUT scaling, and base-offset addition into a single
 * array index.  The inner encoding loop becomes one load per base.
 *
 * encode_table[base_ascii * 256 + qual_ascii] = disk_byte
 *
 * phred_map: uint8_t[256] mapping ASCII qual char -> numeric phred (from create_phred_quality_map)
 * base_map:  uint8_t[256] mapping ASCII base char -> base offset (N=0,A=1,C=64,G=127,T=190)
 * quality_lookup_table: optional LUT (may be NULL for direct phred->offset)
 * lut_max_q: highest phred with a non-zero LUT entry (pass -1 if no LUT)
 *
 * Returns: uint8_t[65536] — caller must free().
 */
uint8_t *build_encode_table(const uint8_t *base_map,
                             const uint8_t *phred_map,
                             const uint8_t *quality_lookup_table,
                             int lut_max_q);

/*
 * build_decode_tables: Build two 256-byte tables for the decode hot path.
 *
 *   unescape[256]:    un-escapes 255->10 ('\n') and 254->64 ('@'), identity elsewhere.
 *   decode_qual[256]: disk_byte -> ASCII quality character (phred + phred_offset).
 *                     N-band (byte==0) maps to n_quality + phred_offset.
 *
 * Both tables are 256 bytes each, fitting in a single cache line cluster and
 * eliminating the subtract_table lookup, subtract, clip, inverse_table lookup,
 * clip, and add that the original per-byte decode performed.
 *
 * reverse_map: existing uint8_t[256] disk_byte->base_char (used directly; not rebuilt).
 * subtract_table: int32_t[256] giving the base offset for each disk byte.
 * inverse_table: int32_t[63] mapping in-band offset (0..62) -> phred.
 * max_phred, phred_offset, n_quality: decoder parameters.
 *
 * unescape_out and decode_qual_out must each point to a uint8_t[256] buffer.
 */
void build_decode_tables(const int32_t *subtract_table,
                         const int32_t *inverse_table,
                         int max_phred, int phred_offset, int n_quality,
                         uint8_t *unescape_out,
                         uint8_t *decode_qual_out);

/*
 * scan_phred_info: Single-pass scan of a FASTQ file to collect the full
 * quality distribution needed for build_auto_lut.
 *
 * Outputs (all via non-NULL pointers):
 *   min_out:      lowest Phred value observed
 *   max_out:      highest Phred value observed
 *   n_distinct:   number of distinct Phred values present
 *   present[256]: present[p] = 1 if Phred p was observed, 0 otherwise
 *
 * Returns 0 on success, -1 on error.
 * phred_offset: ASCII offset (typically 33 for Phred+33 encoding).
 */
int scan_phred_info(const char *fastq_path, int phred_offset,
                    int *min_out, int *max_out, int *n_distinct_out,
                    uint8_t present[256]);

/*
 * scan_quality_info: Single sequential pass over the FASTQ file.
 *
 * Collects simultaneously:
 *   present[256]    — Phred presence bitmap for non-N base positions
 *   n_qual_char_out — most-common ASCII quality byte at N-base positions
 *                     (e.g. '#'=35); 0 if no N bases found
 *   min_out, max_out, n_distinct_out — from non-N quality values
 *
 * EARLY STOP: if early_stop_over > 0, the scan halts as soon as the number of
 * distinct non-N quality values exceeds early_stop_over (checked once per read
 * buffer, so the overhead is negligible).  This lets the caller pick an
 * encoding whose correctness does not depend on the full distribution (e.g.
 * nonet, lossless for any input) without reading the rest of the file.  When
 * the scan stops early, n_distinct_out reports a value > early_stop_over (not
 * necessarily the true total) and present[]/min/max/n_qual_char reflect only
 * the prefix scanned — all the caller needs for the >threshold decision.  Pass
 * early_stop_over = 0 to always scan the whole file (exact distribution).
 *
 * Returns 0 on success, -1 on I/O error.
 * Supersedes the separate scan_phred_info + scan_n_quality calls.
 */
int scan_quality_info(const char *fastq_path, int phred_offset,
                      uint8_t present[256],
                      int *n_qual_char_out,
                      int *min_out, int *max_out, int *n_distinct_out,
                      int early_stop_over);

/*
 * scan_second_head: Read the first FASTQ record and return 1 if the '+' line
 * contains a duplicate of the header (i.e. is '+header' not bare '+'), 0 if
 * not, or -1 on error.
 */
int scan_second_head(const char *fastq_path);

/*
 * scan_n_quality: Scan for quality at N-base positions (legacy; prefer
 * scan_quality_info which does everything in one pass).
 */
int scan_n_quality(const char *fastq_path);

/*
 * print_quality_histogram: Scan a FASTQ file and print two quality-score
 * histograms to stdout — one for non-N base positions and one for N base
 * positions — each showing the Phred value, ASCII character, count
 * (frequency), percentage, and a proportional bar.
 * phred_offset is the ASCII offset of Phred 0 (typically 33).
 * display_name (nullable) is shown in the title instead of fastq_path (used
 * when scanning a temp file reconstructed from a .fastr).
 * Returns 0 on success, -1 if the file cannot be opened.
 */
int print_quality_histogram(const char *fastq_path, const char *display_name,
                            int phred_offset);

/*
 * build_decode_representatives: compute exact per-slot decode representatives
 * from observed values (present[]) + the forward LUT, so the decoder can
 * reproduce middle values that the largest/smallest sweep cannot recover
 * (notably the nibble 3-slot case). Writes reps[0..max_slot-1], returns
 * max_slot (0 if no slots used).
 */
int build_decode_representatives(const uint8_t present[256],
                                 const uint8_t *forward_lut,
                                 int32_t reps[63]);

/* Serialize reps[0..n_slots-1] as "p0,p1,...". Caller frees. NULL on error. */
char *decode_reps_to_header_string(const int32_t *reps, int n_slots);

/*
 * build_auto_lut: Build a quality LUT from the observed Phred distribution.
 *
 * present[256]: presence flags (non-N positions) from scan_quality_info.
 * n_distinct, min_q, max_q: kept for API compatibility (derived from present[]).
 * n_slots:      63 for byte encoding, 3 for nibble encoding.
 *
 * BYTE MODE (n_slots=63):
 *   2 lowest + 2 highest observed values anchored losslessly (slots 1,2 and
 *   62,63); the 59 middle slots (3..61) hold the remaining values anchored
 *   toward the HIGH end.  Fully lossless when n_distinct <= 63 (the only
 *   exception being exactly 63 distinct values whose top pair is non-adjacent,
 *   which is impossible to represent losslessly under the decoder).  Above 63
 *   distinct values the high-quality region stays lossless and the lowest
 *   values are quantized.
 *
 * NIBBLE MODE (n_slots=3):
 *   n_distinct <= 3: observed values used directly (min and max exact).
 *   n_distinct >  3: fixed tiers Low[0..19] / Medium[20..29] / High[30..93].
 *
 * seq_type is no longer consulted (kept for API compatibility).
 * Returns uint8_t[256] — caller must free().
 */
uint8_t *build_auto_lut(const uint8_t present[256], int n_distinct,
                         int min_q, int max_q, int n_slots,
                         const char *seq_type);

/*
 * build_explicit_lut: Fixed per-encoding quality scaling used when the user
 * selects an encoding EXPLICITLY (--encoding byte/nibble) without an explicit
 * --qual_lookup / --qual_linear override.  No file or input scan is required;
 * the mapping is reproducible across all datasets.
 *
 *   BYTE   (n_slots = 63): slot(p) = min(p, 62) + 1 — a 1-to-1 map starting at
 *                          Phred 0.  Phred 0..62 round-trip losslessly; Phred
 *                          >= 63 is capped down to the top slot (decodes to 62).
 *   NIBBLE (n_slots = 3):  fixed semantic tiers
 *                            Low    (slot 1): Phred  0-19
 *                            Medium (slot 2): Phred 20-29
 *                            High   (slot 3): Phred 30-93   (lossy 3-bin).
 *
 * Returns uint8_t[256] — caller must free().  NULL on allocation failure.
 */
uint8_t *build_explicit_lut(int n_slots);

/*
 * build_linear_lut: Build a fixed linear LUT covering the full 0..93 range.
 * n_slots=63 (byte): slot(p) = round(p * 62/93) + 1, <=1 Phred unit error.
 * n_slots=3  (nibble): slot(p) = floor(p * 3/93) + 1, capped to 3.
 * No scan or file required; reproducible across all datasets.
 * Returns uint8_t[256] — caller must free().
 */
uint8_t *build_linear_lut(int n_slots);

/*
 * lut_to_header_string: Serialise a uint8_t[94] forward LUT to the compact
 * comma-separated string stored in the .fastr #QUALITY_MAP header field.
 * Returns heap-allocated string — caller must free(). NULL on error.
 */
char *lut_to_header_string(const uint8_t *lut);

/*
 * lut_from_header_string: Parse a #QUALITY_MAP header value back into a
 * uint8_t[256] forward LUT (same layout as load_quality_lookup_table).
 * Returns heap-allocated uint8_t[256] — caller must free(). NULL on error.
 */
uint8_t *lut_from_header_string(const char *s);

#endif /* TOFASTR_QUALITY_PROCESSING_H */
