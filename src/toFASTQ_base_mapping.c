#include "toFASTQ_base_mapping.h"
#include <stdlib.h>
#include <string.h>

int32_t *create_base_map(int gray_N, int gray_A, int gray_C, int gray_G, int gray_T)
{
    int32_t *base_table = (int32_t *)calloc(256, sizeof(int32_t));
    if (!base_table) return NULL;

    for (int i = gray_N; i < gray_A && i < 256; i++) base_table[i] = gray_N;
    for (int i = gray_A; i < gray_C && i < 256; i++) base_table[i] = gray_A;
    for (int i = gray_C; i < gray_G && i < 256; i++) base_table[i] = gray_C;
    for (int i = gray_G; i < gray_T && i < 256; i++) base_table[i] = gray_G;
    for (int i = gray_T; i < 255;      i++)           base_table[i] = gray_T;

    return base_table;
}

uint8_t *reverse_base_map(int gray_N, int gray_A, int gray_C, int gray_G, int gray_T)
{
    uint8_t *reverse_map = (uint8_t *)malloc(256 * sizeof(uint8_t));
    if (!reverse_map) return NULL;

    for (int i = 0; i < 256; i++) reverse_map[i] = (uint8_t)'N';

    for (int i = gray_N; i < gray_A && i < 256; i++) reverse_map[i] = (uint8_t)'N';
    for (int i = gray_A; i < gray_C && i < 256; i++) reverse_map[i] = (uint8_t)'A';
    for (int i = gray_C; i < gray_G && i < 256; i++) reverse_map[i] = (uint8_t)'C';
    for (int i = gray_G; i < gray_T && i < 256; i++) reverse_map[i] = (uint8_t)'G';
    for (int i = gray_T; i < 255;      i++)           reverse_map[i] = (uint8_t)'T';

    return reverse_map;
}
