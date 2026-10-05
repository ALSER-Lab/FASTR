#ifndef TOFASTQ_BASE_MAPPING_H
#define TOFASTQ_BASE_MAPPING_H

#include <stdint.h>

/*
 * create_base_map: Create lookup table for subtracting base grayscale values
 * during quality reconstruction.
 * Returns: int32_t[256] — caller must free()
 */
int32_t *create_base_map(int gray_N, int gray_A, int gray_C, int gray_G, int gray_T);

/*
 * reverse_base_map: Create lookup table mapping grayscale values to ASCII
 * base characters (N/A/C/G/T).
 * Returns: uint8_t[256] — caller must free()
 */
uint8_t *reverse_base_map(int gray_N, int gray_A, int gray_C, int gray_G, int gray_T);

#endif /* TOFASTQ_BASE_MAPPING_H */
