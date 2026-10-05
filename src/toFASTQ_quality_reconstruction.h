#ifndef TOFASTQ_QUALITY_RECONSTRUCTION_H
#define TOFASTQ_QUALITY_RECONSTRUCTION_H

#include <stdint.h>
#include <stddef.h>

/*
 * build_inverse_lut: Invert a forward LUT (phred -> scaled_value) into a
 * reverse LUT (scaled_value -> phred).
 * forward_lut: uint8_t[lut_len] where index=phred, value=scaled_value.
 * out_len: if non-NULL, set to size of returned array.
 * Returns: int32_t[max_scaled+1] — caller must free(). NULL on error.
 */
int32_t *build_inverse_lut(const uint8_t *forward_lut, size_t lut_len,
                            size_t *out_len);

/*
 * apply_decode_representatives: override inverse[] with explicit per-slot
 * representative Phred values parsed from a "#QUALITY_DECODE" header string
 * ("p0,p1,..."). Values clamped to 0..93; stops at end of string or inv_len.
 */
void apply_decode_representatives(int32_t *inverse, size_t inv_len, const char *s);

/*
 * reverse_scaling_to_quality: Convert binary-encoded values back to PHRED
 * quality scores.  Mirrors the @njit function of the same name.
 * Writes results into result[] (caller allocates, length = n).
 */
void reverse_scaling_to_quality(const uint8_t *binary_values, size_t n,
                                 const int32_t *subtract_table,
                                 const int32_t *inverse_table,
                                 int max_phred,
                                 int32_t *result);

/*
 * quality_to_ascii: Convert numeric quality scores to ASCII bytes.
 * out must be pre-allocated with n bytes; a NUL is written at out[n].
 */
void quality_to_ascii(const int32_t *quality_scores, size_t n,
                      int phred_offset, uint8_t *out);

#endif /* TOFASTQ_QUALITY_RECONSTRUCTION_H */
