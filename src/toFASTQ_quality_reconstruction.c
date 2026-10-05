#include "toFASTQ_quality_reconstruction.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* -------------------------------------------------------------------------
 * build_inverse_lut
 *
 * Decode table: inverse[scaled-1] = representative phred for that slot.
 *
 * TWO-ZONE rule
 * =============
 * The LUT partitions the Phred range into quality bins.  The topmost bin —
 * the one whose scaled value equals the highest slot number actually used —
 * is the "saturating" bin: all over-range values that exceed the lossless
 * limit are capped into it.  Every other bin is a "normal" bin used for
 * lossy upward quantization.
 *
 * The representative (decode) value for each bin is chosen as follows:
 *
 *   Saturating bin (slot == max_slot_used):
 *       representative = SMALLEST phred in the bin
 *       Rationale: the bin exists to cap over-range inputs.  The meaningful
 *       boundary is where saturation starts, not the highest value fed in.
 *       e.g. Phred 62,63,...,93 -> slot 63 -> decodes as 62.
 *
 *   All other bins (lower tail, middle):
 *       representative = LARGEST phred in the bin
 *       Rationale: bins exist for upward quantization — a group of low
 *       qualities is bumped up to the best quality in the bin.
 *       e.g. Phred 0,1,2,3 -> slot 4 -> decodes as 3.
 *       e.g. Phred 10,11,12 -> slot 5 -> decodes as 12.
 *
 * The saturating slot is identified by the highest slot number present in
 * the forward LUT (not by the highest Phred value), so the rule works
 * correctly for LUTs that saturate at any Phred threshold.
 *
 * Always 63 slots so any offset 0..62 is in-bounds.
 * -------------------------------------------------------------------------*/
int32_t *build_inverse_lut(const uint8_t *forward_lut, size_t lut_len,
                            size_t *out_len)
{
    if (!forward_lut || lut_len == 0) return NULL;

    const size_t inv_len = 63;
    int32_t *inverse = (int32_t *)calloc(inv_len, sizeof(int32_t));
    if (!inverse) return NULL;

    /* ---- Pass 1: find the highest slot actually used (the saturating slot). ---- */
    uint8_t max_slot = 0;
    for (size_t k = 0; k < lut_len; k++) {
        if (forward_lut[k] > max_slot) max_slot = forward_lut[k];
    }

    /* ---- Pass 2: fill inverse table. ----
     *
     * Two sweeps over the VALID Phred range (0..93) only.  Limiting to 93
     * prevents the overflow-fill entries in lut[94..255] from contaminating
     * the representative of the top slot.
     *
     * Sweep A (low→high, Phred 0..93): largest Phred wins for every slot.
     * Non-top slots decode as their maximum — upward rounding.
     *
     * Sweep B (low→high, find FIRST in top slot): the top slot's entry is
     * then overwritten with the SMALLEST Phred that maps to it.  Because
     * build_auto_lut fills lut[vals[nv-1]+1..93] = top_slot as overflow, the
     * "smallest in top slot" equals vals[nv-1] — the actual top anchor value.
     * This makes every anchor losslessly round-trip through the top slot,
     * regardless of how many overflow entries follow it.                     */

    size_t sweep_end = lut_len < 94 ? lut_len : 94;

    /* Sweep A: largest phred wins (non-top slots get their max). */
    for (size_t k = 0; k < sweep_end; k++) {
        uint8_t scaled = forward_lut[k];
        if (scaled >= 1 && scaled <= 63)
            inverse[scaled - 1] = (int32_t)k;
    }

    /* Sweep B: overwrite top slot with the smallest (first) phred in it. */
    if (max_slot >= 1 && max_slot <= 63) {
        int32_t sat_idx = (int32_t)(max_slot - 1);
        inverse[sat_idx] = -1;
        for (size_t k = 0; k < sweep_end; k++) {
            if (forward_lut[k] == max_slot) {
                inverse[sat_idx] = (int32_t)k;
                break;
            }
        }
        if (inverse[sat_idx] < 0) inverse[sat_idx] = 0;
    }

    if (out_len) *out_len = inv_len;
    return inverse;
}

/* -------------------------------------------------------------------------
 * apply_decode_representatives
 *
 * Overrides inverse[0..] with explicit per-slot representative Phred values
 * parsed from a "#QUALITY_DECODE" header string ("p0,p1,p2,...").  Used when
 * the encoder recorded exact representatives that the largest/smallest sweep
 * in build_inverse_lut cannot reproduce (the nibble lossless case).  Values
 * are clamped to 0..93; parsing stops at the end of the string or inv_len.
 * -------------------------------------------------------------------------*/
void apply_decode_representatives(int32_t *inverse, size_t inv_len, const char *s)
{
    if (!inverse || !s) return;
    size_t i = 0;
    const char *p = s;
    while (*p && i < inv_len) {
        while (*p == ' ' || *p == '\t' || *p == ',') p++;
        if (!*p) break;
        char *end = NULL;
        long v = strtol(p, &end, 10);
        if (end == p) break;             /* no number parsed */
        if (v < 0)  v = 0;
        if (v > 93) v = 93;
        inverse[i++] = (int32_t)v;
        p = end;
    }
}

/* -------------------------------------------------------------------------
 * reverse_scaling_to_quality
 * Mirrors the @njit function of the same name in Python.
 * -------------------------------------------------------------------------*/
void reverse_scaling_to_quality(const uint8_t *binary_values, size_t n,
                                 const int32_t *subtract_table,
                                 const int32_t *inverse_table,
                                 int max_phred,
                                 int32_t *result)
{
    int32_t *remapped = (int32_t *)malloc(n * sizeof(int32_t));
    if (!remapped) return;

    /* Replace byte value 255 with 10 (newline) and value 254 with 64 (@ sign) */
    for (size_t i = 0; i < n; i++) {
        remapped[i] = (binary_values[i] == 255) ? 10 : (int32_t)binary_values[i];
        remapped[i] = (binary_values[i] == 254) ? 64 : (int32_t)binary_values[i];
    }

    /* Subtract table, clip to [0,63], map through inverse table */
    for (size_t i = 0; i < n; i++) {
        int32_t r = remapped[i];
        int32_t y = r - subtract_table[r];

        if (y < 0)  y = 0;
        if (y > 63) y = 63;

        int32_t v = inverse_table[y];
        if (v < 0)         v = 0;
        if (v > max_phred) v = max_phred;
        result[i] = v;
    }
    free(remapped);
}

/* -------------------------------------------------------------------------
 * quality_to_ascii
 * -------------------------------------------------------------------------*/
void quality_to_ascii(const int32_t *quality_scores, size_t n,
                      int phred_offset, uint8_t *out)
{
    for (size_t i = 0; i < n; i++)
        out[i] = (uint8_t)(quality_scores[i] + phred_offset);
    out[n] = '\0';
}
