#include "toFASTR_quality_processing.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <ctype.h>
#include <limits.h>

/* -------------------------------------------------------------------------
 * load_quality_lookup_table
 * -------------------------------------------------------------------------*/
uint8_t *load_quality_lookup_table(const char *filepath, int max_scaled, int *n_quality_out)
{
    if (max_scaled < 1)  max_scaled = 1;
    if (max_scaled > 63) max_scaled = 63;
    uint8_t *arr = (uint8_t *)calloc(256, sizeof(uint8_t));
    if (!arr) return NULL;

    FILE *f = fopen(filepath, "r");
    if (!f) {
        fprintf(stderr, "Cannot open LUT file: %s\n", filepath);
        free(arr);
        return NULL;
    }

    int n_quality = -1;          /* N base decode quality; -1 = not set yet */
    char line[256];
    int lineno = 0;
    while (fgets(line, sizeof(line), f)) {
        lineno++;
        char *p = line;
        while (*p == ' ' || *p == '\t') p++;
        if (*p == '\0' || *p == '\n' || *p == '\r' || *p == '#') continue;

        /* Dedicated N row: "N  <phred>" — the quality given to N on decode. */
        if (*p == 'N' || *p == 'n') {
            int nq;
            if (sscanf(p + 1, " %d", &nq) != 1) {
                fprintf(stderr, "Line %d: expected 'N  <phred 0-93>', got: '%s'\n", lineno, line);
                fclose(f); free(arr); return NULL;
            }
            if (nq < 0 || nq > 93) {
                fprintf(stderr, "Line %d: N quality %d out of range (0-93)\n", lineno, nq);
                fclose(f); free(arr); return NULL;
            }
            n_quality = nq;
            continue;
        }

        int q, v;
        if (sscanf(p, "%d %d", &q, &v) != 2) {
            fprintf(stderr, "Line %d: expected '<phred 0-93>  <scaled 0-%d>', got: '%s'\n",
                    lineno, max_scaled - 1, line);
            fclose(f); free(arr); return NULL;
        }
        if (q < 0 || q > 93) {
            fprintf(stderr, "Line %d: quality score %d out of range (0-93)\n", lineno, q);
            fclose(f); free(arr); return NULL;
        }
        /* Column 2 is the on-disk band offset, 0 .. max_scaled-1 (63 distinct
         * values for byte, 3 for nibble).  Stored internally as (offset+1) so
         * that 0 remains the "unmapped" sentinel used by the completeness
         * check; the disk byte written later is exactly this column-2 value. */
        if (v < 0 || v > max_scaled - 1) {
            fprintf(stderr, "Line %d: scaled value %d out of range (0-%d)\n",
                    lineno, v, max_scaled - 1);
            fclose(f); free(arr); return NULL;
        }
        arr[q] = (uint8_t)(v + 1);
    }
    fclose(f);

    /* The LUT must be COMPLETE: every Phred 0-93 must appear in column 1, each
     * with a column-2 value in 0..max_scaled-1 (repeats allowed).  A missing row
     * would leave that quality unmapped (internal sentinel 0), so reject the
     * file with a clear error instead of silently degrading. */
    int missing = -1, missing_count = 0;
    for (int q = 0; q <= 93; q++) {
        if (arr[q] == 0) { if (missing < 0) missing = q; missing_count++; }
    }
    if (missing_count > 0) {
        fprintf(stderr,
            "ERROR: LUT '%s' is incomplete: %d of the 94 required rows are "
            "missing (first missing: Phred %d). Column 1 must list every value "
            "0-93; column 2 must be 0-%d (repeats allowed).\n",
            filepath, missing_count, missing, max_scaled - 1);
        free(arr);
        return NULL;
    }

    if (n_quality < 0) {
        fprintf(stderr,
            "WARNING: LUT '%s' has no 'N  <phred>' row; N bases will decode to "
            "Phred 0.\n", filepath);
        n_quality = 0;
    }
    if (n_quality_out) *n_quality_out = n_quality;

    int mapped = 0;
    uint8_t min_v = 255, max_v = 0;
    for (int i = 0; i < 256; i++) {
        if (arr[i] > 0) {
            mapped++;
            if (arr[i] < min_v) min_v = arr[i];
            if (arr[i] > max_v) max_v = arr[i];
        }
    }
    /* arr[] holds 1-based slots internally; report the user-facing column-2
     * range (0-based on-disk offset = slot - 1). */
    fprintf(stderr,
        "Loaded quality lookup table from '%s': %d entries mapped, column-2 range "
        "%d-%d, N->Phred %d\n",
        filepath, mapped, mapped > 0 ? (int)min_v - 1 : 0,
        mapped > 0 ? (int)max_v - 1 : 0, n_quality);

    /* Scaled values are 1-63 and are stored on disk as (scaled-1) = 0-62, which
     * fits exactly inside each base's 63-wide band (A:1-63, C:64-126, G:127-189,
     * T:190-252), leaving 253-255 reserved for escapes. No base-corruption is
     * possible, so no spacing warning is needed here. */
    return arr;
}

/* -------------------------------------------------------------------------
 * create_phred_quality_map
 * -------------------------------------------------------------------------*/
uint8_t *create_phred_quality_map(int phred_offset, int phred_alphabet_max)
{
    uint8_t *phred_map = (uint8_t *)malloc(256 * sizeof(uint8_t));
    if (!phred_map) return NULL;

    for (int ascii_val = 0; ascii_val < 256; ascii_val++) {
        int quality_score = ascii_val - phred_offset;
        if (quality_score < 0)                   quality_score = 0;
        else if (quality_score > phred_alphabet_max) quality_score = phred_alphabet_max;
        phred_map[ascii_val] = (uint8_t)quality_score;
    }

    fprintf(stderr,
        "Created Phred quality map: offset=%d, max_quality=%d\n",
        phred_offset, phred_alphabet_max);
    return phred_map;
}

/* -------------------------------------------------------------------------
 * apply_quality_to_bases
 *
 * New byte layout (per base, before newline/'@' escaping):
 *   N            -> 0                         (quality discarded; always 0)
 *   A/C/G/T(U)   -> base_offset + (scaled-1)  where scaled = lut[phred] in 1..63
 *                                             (no LUT: offset = clip(phred,0,62))
 * With base offsets N=0, A=1, C=64, G=127, T=190 this fills the bands
 *   A:1-63  C:64-126  G:127-189  T:190-252, leaving 253-255 reserved.
 * `base_values` already holds the base offset (from base_map); we add the
 * in-band quality offset (0..62).
 * -------------------------------------------------------------------------*/
void apply_quality_to_bases(uint8_t *base_values, const uint8_t *quality_scores,
                              size_t n,
                              const uint8_t *base_map,
                              const uint8_t *quality_lookup_table)
{
    if (!base_values || !quality_scores || n == 0) return;

    uint8_t n_enc = base_map[(uint8_t)'N'];

    /* quality_scores[i] already holds Phred values (0..93) — the parser applied
     * phred_map (ASCII→Phred) before storing them here.
     * The LUT is also indexed by Phred (0..93), so no offset subtraction needed.
     * Search only 0..93 for lut_max_q to avoid falsely capping to 0.           */
    int lut_max_q = -1;
    if (quality_lookup_table) {
        for (int q = 93; q >= 0; q--) {
            if (quality_lookup_table[q] > 0) { lut_max_q = q; break; }
        }
    }

    for (size_t i = 0; i < n; i++) {
        if (base_values[i] == n_enc) {
            base_values[i] = n_enc;
            continue;
        }

        uint8_t offset;
        if (quality_lookup_table) {
            int q = (int)quality_scores[i];   /* already Phred */
            if (lut_max_q >= 0 && q > lut_max_q) q = lut_max_q;
            uint8_t scaled = quality_lookup_table[q];
            if (scaled == 0) scaled = 1;
            offset = (uint8_t)(scaled - 1);
        } else {
            /* No LUT: clip Phred to 0..62 directly. */
            int q = (int)quality_scores[i];
            offset = (uint8_t)(q > 62 ? 62 : q);
        }
        base_values[i] = (uint8_t)(base_values[i] + offset);
    }
}

/* -------------------------------------------------------------------------
 * build_encode_table
 *
 * 256×256 flat table: encode_table[base_ascii*256 + qual_ascii] = disk_byte.
 * Collapses base_map lookup + phred subtraction + LUT scaling + base-offset
 * addition into a single array index in the encode inner loop.
 * -------------------------------------------------------------------------*/
uint8_t *build_encode_table(const uint8_t *base_map,
                             const uint8_t *phred_map,
                             const uint8_t *quality_lookup_table,
                             int lut_max_q)
{
    uint8_t *tbl = (uint8_t *)malloc(256 * 256);
    if (!tbl) return NULL;

    uint8_t n_enc = base_map[(uint8_t)'N'];

    for (int b = 0; b < 256; b++) {
        uint8_t base_val = base_map[b];
        for (int q = 0; q < 256; q++) {
            if (base_val == n_enc) {
                /* N base: always encodes to 0 regardless of quality. */
                tbl[b * 256 + q] = 0;
                continue;
            }
            int phred = phred_map[q];
            uint8_t offset;
            if (quality_lookup_table) {
                if (lut_max_q >= 0 && phred > lut_max_q) phred = lut_max_q;
                uint8_t scaled = quality_lookup_table[phred];
                if (scaled == 0) scaled = 1;
                offset = scaled - 1;
            } else {
                offset = (phred > 62) ? 62 : (uint8_t)phred;
            }
            uint8_t disk = base_val + offset;
            /* Escape structural bytes: newline (10) -> 255, '@' (64) -> 254. */
            if (disk == 10) disk = 255;
            else if (disk == 64) disk = 254;
            tbl[b * 256 + q] = disk;
        }
    }
    return tbl;
}

/* -------------------------------------------------------------------------
 * build_decode_tables
 *
 * Builds two 256-byte arrays for the decode hot path:
 *   unescape_out[raw]    : un-escapes 255->10 and 254->64, else identity.
 *   decode_qual_out[b]   : disk_byte b -> ASCII quality char.
 *
 * Both fit together in 512 bytes, easily within L1 cache.
 * -------------------------------------------------------------------------*/
void build_decode_tables(const int32_t *subtract_table,
                         const int32_t *inverse_table,
                         int max_phred, int phred_offset, int n_quality,
                         uint8_t *unescape_out,
                         uint8_t *decode_qual_out)
{
    /* Unescape table. */
    for (int i = 0; i < 256; i++) unescape_out[i] = (uint8_t)i;
    unescape_out[255] = 10;   /* escaped newline */
    unescape_out[254] = 64;   /* escaped '@'     */

    /* Decode-quality table. */
    for (int raw = 0; raw < 256; raw++) {
        /* Apply unescape first. */
        int b = (raw == 255) ? 10 : (raw == 254) ? 64 : raw;

        int phred;
        if (b == 0) {
            /* N-band: use the configured N quality. */
            phred = n_quality;
        } else if (subtract_table && inverse_table) {
            int off = b - subtract_table[b];
            if (off < 0)  off = 0;
            if (off > 62) off = 62;
            phred = inverse_table[off];
        } else {
            phred = 0;
        }
        if (phred < 0)         phred = 0;
        if (phred > max_phred) phred = max_phred;
        decode_qual_out[raw] = (uint8_t)(phred + phred_offset);
    }
}

/* -------------------------------------------------------------------------
 * scan_phred_info
 *
 * Single sequential pass over the FASTQ file to collect the full Phred
 * distribution: min, max, distinct count, and a 256-byte presence bitmap.
 * Quality lines are the 4th line of every record; we identify them by
 * tracking line position modulo 4 and use memchr for speed.
 * -------------------------------------------------------------------------*/
int scan_phred_info(const char *fastq_path, int phred_offset,
                    int *min_out, int *max_out, int *n_distinct_out,
                    uint8_t present[256])
{
    FILE *f = fopen(fastq_path, "rb");
    if (!f) return -1;

    const size_t BUF = 1024 * 1024;
    uint8_t *buf = (uint8_t *)malloc(BUF);
    if (!buf) { fclose(f); return -1; }

    memset(present, 0, 256);
    int min_q = 255, max_q = 0;
    int line_in_rec = 0;
    int in_qual = 0;

    size_t nread;
    while ((nread = fread(buf, 1, BUF, f)) > 0) {
        const uint8_t *p = buf, *end = buf + nread;
        while (p < end) {
            if (!in_qual) {
                const uint8_t *nl = (const uint8_t *)memchr(p, '\n', (size_t)(end - p));
                if (!nl) { p = end; break; }
                line_in_rec = (line_in_rec + 1) & 3;
                in_qual     = (line_in_rec == 3);
                p = nl + 1;
            } else {
                const uint8_t *nl = (const uint8_t *)memchr(p, '\n', (size_t)(end - p));
                const uint8_t *stop = nl ? nl : end;
                while (p < stop) {
                    int q = (int)*p - phred_offset;
                    if (q >= 0 && q < 256) {
                        present[q] = 1;
                        if (q < min_q) min_q = q;
                        if (q > max_q) max_q = q;
                    }
                    p++;
                }
                if (nl) {
                    line_in_rec = (line_in_rec + 1) & 3;
                    in_qual     = 0;
                    p = nl + 1;
                }
            }
        }
    }

    free(buf);
    fclose(f);

    if (min_q > max_q) { min_q = 0; max_q = 0; }   /* empty file */

    int n_distinct = 0;
    for (int i = 0; i < 256; i++) if (present[i]) n_distinct++;

    if (min_out)       *min_out       = min_q;
    if (max_out)       *max_out       = max_q;
    if (n_distinct_out) *n_distinct_out = n_distinct;
    return 0;
}

/* -------------------------------------------------------------------------
 * build_auto_lut
 *
 * Unified quality-mapping table for both byte mode (n_slots=63) and nibble
 * mode (n_slots=3).  Reads the observed distinct Phred values from present[]
 * and produces a forward LUT (phred -> slot) consumed by build_inverse_lut.
 *
 * DECODE RULE it is built against (see build_inverse_lut):
 *   - every NON-top slot decodes to the LARGEST Phred mapped to it,
 *   - the TOP slot (highest slot number used) decodes to the SMALLEST Phred
 *     mapped to it.
 * The mappings below are arranged so observed values round-trip exactly.
 *
 * NIBBLE MODE (n_slots = 3)
 * -------------------------
 *   <= 3 distinct values : use the observed values directly.  The minimum and
 *                          maximum always round-trip exactly; when the three
 *                          values are gapped the single middle value rounds up
 *                          to the maximum (three slots cannot do better).
 *   >  3 distinct values : fixed semantic tiers
 *                            Low    (slot 1): Phred  0-19
 *                            Medium (slot 2): Phred 20-29
 *                            High   (slot 3): Phred 30-93
 *                          (platform-independent; seq_type is not consulted).
 *
 * BYTE MODE (n_slots = 63)
 * ------------------------
 *   slots 1, 2   = two lowest observed values   (lossless)
 *   slots 62, 63 = two highest observed values  (lossless; slot 63 via Sweep B)
 *   slots 3..61  = middle values, anchored toward the HIGH end so high-quality
 *                  values keep individual slots; on overflow the LOWEST middle
 *                  values collapse into slot 3.
 *
 *   Upward rounding (each inter-anchor gap rounds up into the next anchor's
 *   slot) makes every non-top anchor the maximum of its slot.  The single gap
 *   between the two top anchors cannot be absorbed that way and needs a pure
 *   buffer slot: when the top pair is adjacent none is needed (all 59 middle
 *   slots are anchors -> lossless up to nv = 63); when the top pair is gapped,
 *   slot 61 is reserved as the buffer (58 middle anchor slots -> lossless up to
 *   nv = 62).  The only non-lossless case at nv <= 63 is exactly 63 distinct
 *   values whose top pair is gapped, which is information-theoretically
 *   impossible under this decoder and costs <=1 Phred on one low value.
 * -------------------------------------------------------------------------*/
uint8_t *build_auto_lut(const uint8_t present[256], int n_distinct,
                         int min_q, int max_q, int n_slots,
                         const char *seq_type)
{
    (void)seq_type;     /* nibble tiers are fixed; byte mode never used it     */
    (void)n_distinct;   /* derived from present[]                              */
    (void)min_q;        /* bounds derived from the observed vals[] array       */
    (void)max_q;
    if (n_slots < 1)  n_slots = 1;
    if (n_slots > 63) n_slots = 63;

    uint8_t *lut = (uint8_t *)calloc(256, 1);
    if (!lut) return NULL;

    /* Sorted distinct Phred values observed at non-N positions. */
    int vals[256];
    int nv = 0;
    for (int p = 0; p < 256; p++) if (present[p]) vals[nv++] = p;

    if (nv == 0) { for (int p = 0; p < 256; p++) lut[p] = 1; return lut; }

    /* ============================ NIBBLE ============================ */
    if (n_slots == 3) {
        if (nv <= 3) {
            for (int p = 0; p < 256; p++) {
                int slot;
                if (nv == 1) {
                    slot = (p < vals[0]) ? 2 : 3;
                } else if (nv == 2) {
                    slot = (p <= vals[0]) ? 1 : (p < vals[1]) ? 2 : 3;
                } else { /* nv == 3: min/max exact, middle (+gap) -> slot 2 */
                    if      (p <= vals[0]) slot = 1;
                    else if (p <  vals[2]) slot = 2;
                    else                   slot = 3;
                }
                lut[p] = (uint8_t)slot;
            }
            return lut;
        }
        /* nv > 3: fixed Low / Medium / High tiers. */
        for (int p = 0; p < 256; p++)
            lut[p] = (p <= 19) ? 1 : (p <= 29) ? 2 : 3;
        return lut;
    }

    /* ============================= BYTE ============================= */
    if (n_slots == 63) {
        if (nv == 1) {
            for (int p = 0;       p < vals[0]; p++) lut[p] = 1;    /* buffer */
            for (int p = vals[0]; p < 256;     p++) lut[p] = 63;   /* top    */
            return lut;
        }
        if (nv == 2) {
            for (int p = 0;          p <= vals[0]; p++) lut[p] = 1;
            for (int p = vals[0]+1;  p <  vals[1]; p++) lut[p] = 61; /* buffer */
            for (int p = vals[1];    p <  256;     p++) lut[p] = 63;
            return lut;
        }
        if (nv == 3) {
            for (int p = 0;          p <= vals[0]; p++) lut[p] = 1;
            for (int p = vals[0]+1;  p <= vals[1]; p++) lut[p] = 2;
            for (int p = vals[1]+1;  p <  vals[2]; p++) lut[p] = 61; /* buffer */
            for (int p = vals[2];    p <  256;     p++) lut[p] = 63;
            return lut;
        }

        /* General case nv >= 4. */
        int m       = nv - 4;                       /* middle vals[2..nv-3]   */
        int top_gap = (vals[nv-1] > vals[nv-2] + 1);
        int MID_LO  = 3;
        int MID_HI  = top_gap ? 60 : 61;            /* reserve 61 iff gapped  */

        /* Two lowest anchors (gaps below them round up into their slot). */
        for (int p = 0;         p <= vals[0]; p++) lut[p] = 1;
        for (int p = vals[0]+1; p <= vals[1]; p++) lut[p] = 2;

        /* Middle values, anchored toward the high end. */
        int prev = vals[1];
        for (int j = 0; j < m; j++) {
            int v = vals[2 + j];
            int s = MID_HI - (m - 1 - j);           /* highest middle -> MID_HI */
            if (s < MID_LO) s = MID_LO;             /* overflow -> slot 3       */
            for (int p = prev + 1; p <= v; p++) lut[p] = (uint8_t)s;
            prev = v;
        }

        /* Second-highest anchor (slot 62); gap below it rounds up into it. */
        for (int p = prev + 1; p < vals[nv-2]; p++) lut[p] = 62;
        lut[vals[nv-2]] = 62;

        /* Gap between the two top anchors -> buffer slot 61 (slot 63 stays pure). */
        for (int p = vals[nv-2]+1; p < vals[nv-1]; p++) lut[p] = 61;

        /* Top anchor + overflow -> slot 63 (Sweep B returns vals[nv-1]). */
        for (int p = vals[nv-1]; p < 256; p++) lut[p] = 63;

        return lut;
    }

    return lut;   /* n_slots other than 3 or 63: zero-filled (caller handles) */
}

/* -------------------------------------------------------------------------
 * build_explicit_lut
 *
 * Fixed per-encoding quality scaling for an EXPLICITLY chosen --encoding
 * (byte/nibble) when no --qual_lookup / --qual_linear override is given.
 * Requires no scan and no input data — fully reproducible.
 *
 * BYTE   (n_slots = 63): slot(p) = min(p,62) + 1.  A 1-to-1 map anchored at
 *                        Phred 0: 0->1, 1->2, ..., 62->63, and every Phred
 *                        >= 63 collapses into the top slot 63.  Decoding (the
 *                        build_inverse_lut "smallest Phred in top slot" rule)
 *                        recovers Phred 62 for the top slot, so Phred 0..62 is
 *                        lossless and Phred 63..93 caps down to 62.
 * NIBBLE (n_slots = 3):  fixed Low[0..19] / Medium[20..29] / High[30..93]
 *                        semantic tiers (lossy 3-bin), identical to the
 *                        >3-distinct branch of build_auto_lut.
 * ------------------------------------------------------------------------- */
uint8_t *build_explicit_lut(int n_slots)
{
    uint8_t *lut = (uint8_t *)calloc(256, 1);
    if (!lut) return NULL;

    if (n_slots == 3) {
        /* Nibble: fixed Low / Medium / High tiers. */
        for (int p = 0; p < 256; p++)
            lut[p] = (p <= 19) ? 1 : (p <= 29) ? 2 : 3;
        return lut;
    }

    /* Byte (n_slots == 63, the default): 1-to-1 from Phred 0, cap above. */
    for (int p = 0; p < 256; p++)
        lut[p] = (uint8_t)((p <= 62) ? (p + 1) : 63);
    return lut;
}

/* -------------------------------------------------------------------------
 * build_linear_lut
 *
 * Uniform mapping of the full 0..93 Phred range onto n_slots slots.
 *
 * Byte mode   (n_slots=63): slot(p) = round(p * 62/93) + 1   (max 1 Phred error)
 * Nibble mode (n_slots=3):  slot(p) = floor(p * 3/93) + 1, capped to 3
 *                           bins at approx Phred 0-30, 31-61, 62-93
 * -------------------------------------------------------------------------*/
uint8_t *build_linear_lut(int n_slots)
{
    if (n_slots < 1)  n_slots = 1;
    if (n_slots > 63) n_slots = 63;

    uint8_t *lut = (uint8_t *)calloc(256, 1);
    if (!lut) return NULL;

    for (int p = 0; p < 94; p++) {
        int slot;
        if (n_slots == 1) {
            slot = 1;
        } else {
            /* round(p * (n_slots-1) / 93.0) + 1 */
            slot = (int)((p * (double)(n_slots - 1) / 93.0) + 0.5) + 1;
            if (slot < 1)       slot = 1;
            if (slot > n_slots) slot = n_slots;
        }
        lut[p] = (uint8_t)slot;
    }
    /* Phred 94-255: saturate to n_slots. */
    for (int p = 94; p < 256; p++) lut[p] = (uint8_t)n_slots;

    return lut;
}

/* -------------------------------------------------------------------------
 * lut_to_header_string
 *
 * Serialise lut[0..93] as "s0,s1,...,s93" for the #QUALITY_MAP header field.
 * -------------------------------------------------------------------------*/
char *lut_to_header_string(const uint8_t *lut)
{
    if (!lut) return NULL;
    /* Worst case: 94 values × 3 digits + 93 commas + NUL = 376 bytes */
    char *s = (char *)malloc(512);
    if (!s) return NULL;
    int pos = 0;
    for (int i = 0; i < 94; i++) {
        if (i > 0) s[pos++] = ',';
        pos += snprintf(s + pos, 512 - pos, "%d", (int)lut[i]);
    }
    s[pos] = '\0';
    return s;
}

/* -------------------------------------------------------------------------
 * lut_from_header_string
 *
 * Parse "s0,s1,...,s93" back into a uint8_t[256] LUT (indices 0..93 filled,
 * 94..255 set to the last valid slot for safety).
 * -------------------------------------------------------------------------*/
uint8_t *lut_from_header_string(const char *s)
{
    if (!s || !*s) return NULL;
    uint8_t *lut = (uint8_t *)calloc(256, 1);
    if (!lut) return NULL;

    const char *p = s;
    int idx = 0;
    while (*p && idx < 94) {
        char *end;
        long v = strtol(p, &end, 10);
        if (end == p) break;            /* parse error */
        if (v < 0)  v = 0;
        if (v > 63) v = 63;
        lut[idx++] = (uint8_t)v;
        p = end;
        if (*p == ',') p++;
    }
    if (idx < 94) { free(lut); return NULL; }   /* incomplete */

    /* Fill Phred 94-255 with the last valid slot (saturation). */
    uint8_t top = lut[93];
    for (int i = 94; i < 256; i++) lut[i] = top;

    return lut;
}

/* -------------------------------------------------------------------------
 * scan_second_head
 *
 * Reads the first complete FASTQ record and checks whether the '+' separator
 * line contains a duplicate of the header (i.e. has content beyond the '+').
 *
 * Returns:
 *   1  if the '+' line is longer than a bare '+\n'  (duplicate header present)
 *   0  if the '+' line is bare '+\n'
 *  -1  on I/O error or if no complete record found
 * -------------------------------------------------------------------------*/

/* -------------------------------------------------------------------------
 * scan_quality_info
 *
 * Single sequential pass over the entire FASTQ file.  Collects:
 *   present[256]    — Phred presence bitmap for non-N base positions
 *   n_qual_char_out — most-common ASCII quality byte at N-base positions
 *                     (e.g. '#'=35); 0 if no N bases found in the file
 *   min_out, max_out, n_distinct_out — stats from non-N quality values
 *
 * Line counting: line_in_rec tracks position mod 4 within each record.
 *   mod 4 == 0 -> header (@...)
 *   mod 4 == 1 -> sequence
 *   mod 4 == 2 -> separator (+...)
 *   mod 4 == 3 -> quality  <-- we process this line
 * We scan the sequence line in parallel to identify N positions.
 * -------------------------------------------------------------------------*/

/* Mark one quality-line chunk against its sequence bases, for reads that
 * contain at least one N.  Non-N positions set seen[qbyte]; N positions
 * increment n_qual_count[qbyte].  N bases are sparse, so the chunk is split
 * into non-N runs (bulk-marked) separated by individual N positions — far
 * cheaper than a per-byte base test.  q[0] pairs with seq[qual_pos]. */
static inline void scan_mark_qual_chunk(const uint8_t *q, size_t len,
                                        const uint8_t *seq, size_t seq_len,
                                        size_t qual_pos,
                                        uint8_t seen[256],
                                        size_t n_qual_count[256])
{
    size_t paired = 0;
    if (qual_pos < seq_len) {
        size_t avail = seq_len - qual_pos;
        paired = len < avail ? len : avail;
    }
    const uint8_t *sbase = seq + qual_pos;   /* base paired with q[0] */
    size_t i = 0;
    while (i < paired) {
        size_t rem = paired - i;
        const uint8_t *a = (const uint8_t *)memchr(sbase + i, 'N', rem);
        const uint8_t *b = (const uint8_t *)memchr(sbase + i, 'n', rem);
        const uint8_t *np = a;
        if (b && (!np || b < np)) np = b;
        size_t npos = np ? (size_t)(np - sbase) : paired;
        for (size_t k = i; k < npos; k++) seen[q[k]] = 1;   /* non-N run */
        if (npos < paired) { n_qual_count[q[npos]]++; i = npos + 1; }
        else                 i = paired;
    }
    /* Tail with no paired base (malformed FASTQ): treat as non-N. */
    for (size_t k = paired; k < len; k++) seen[q[k]] = 1;
}

int scan_quality_info(const char *fastq_path, int phred_offset,
                      uint8_t present[256],
                      int *n_qual_char_out,
                      int *min_out, int *max_out, int *n_distinct_out,
                      int early_stop_over)
{
    FILE *f = fopen(fastq_path, "rb");
    if (!f) return -1;

    const size_t BUF = 1024 * 1024;    /* 1 MB read buffer */
    uint8_t *buf = (uint8_t *)malloc(BUF);
    if (!buf) { fclose(f); return -1; }

    memset(present, 0, 256);

    /* We keep the current sequence line in a heap buffer so we can pair each
     * quality byte with its corresponding base — but only for the rare reads
     * that actually contain an N.  Reads with no N take a tight fast path. */
    size_t seq_cap = 4096;
    uint8_t *seq_buf = (uint8_t *)malloc(seq_cap);
    if (!seq_buf) { free(buf); fclose(f); return -1; }
    size_t seq_len = 0;

    /* seen[ascii] = raw quality-byte presence at NON-N positions.  Indexing by
     * raw byte avoids a per-byte subtraction in the hot loop; converted to the
     * phred-indexed present[] once at the end. */
    uint8_t seen[256];
    memset(seen, 0, sizeof(seen));

    /* N-quality: count occurrences of each ASCII quality char at N positions. */
    size_t n_qual_count[256];
    memset(n_qual_count, 0, sizeof(n_qual_count));

    int line_in_rec = 0;   /* 0=header, 1=seq, 2=sep, 3=qual */
    size_t qual_pos = 0;   /* byte index within current quality line */
    int rec_has_n  = 0;    /* does the current record's sequence contain N/n? */

    size_t nread;
    while ((nread = fread(buf, 1, BUF, f)) > 0) {
        const uint8_t *p   = buf;
        const uint8_t *end = buf + nread;

        while (p < end) {
            const uint8_t *nl = (const uint8_t *)memchr(p, '\n', (size_t)(end - p));
            const uint8_t *stop = nl ? nl : end;

            if (line_in_rec == 1) {
                /* Sequence line: accumulate, and note whether it contains N. */
                size_t chunk = (size_t)(stop - p);
                if (!rec_has_n &&
                    (memchr(p, 'N', chunk) || memchr(p, 'n', chunk)))
                    rec_has_n = 1;
                if (seq_len + chunk + 1 > seq_cap) {
                    seq_cap = (seq_len + chunk + 1) * 2;
                    uint8_t *tmp = (uint8_t *)realloc(seq_buf, seq_cap);
                    if (!tmp) goto done;
                    seq_buf = tmp;
                }
                memcpy(seq_buf + seq_len, p, chunk);
                seq_len += chunk;
            } else if (line_in_rec == 3) {
                const uint8_t *q = p;
                size_t qlen = (size_t)(stop - p);
                if (!rec_has_n) {
                    /* Fast path: no N in this read — tight scatter-store. */
                    while (q < stop) { seen[*q] = 1; q++; }
                } else {
                    /* N present: bulk-mark non-N runs, count N positions. */
                    scan_mark_qual_chunk(q, qlen, seq_buf, seq_len, qual_pos,
                                         seen, n_qual_count);
                }
                qual_pos += qlen;
            }

            if (nl) {
                line_in_rec = (line_in_rec + 1) & 3;
                if (line_in_rec == 1) {        /* start of next record's seq */
                    seq_len = 0; qual_pos = 0; rec_has_n = 0;
                } else if (line_in_rec == 0) { /* finished quality line */
                    seq_len = 0; qual_pos = 0;
                }
                p = nl + 1;
            } else {
                p = end;
            }
        }

        /* Early stop: once more than early_stop_over distinct non-N quality
         * values have appeared, the encoding decision is already settled (the
         * caller will pick an encoding — e.g. nonet — whose correctness does
         * not depend on the rest of the distribution), so the remainder of the
         * file need not be read.  Counting seen[] once per ~1 MB buffer keeps
         * the per-byte hot loop branch-free. */
        if (early_stop_over > 0) {
            int distinct = 0;
            for (int a = 0; a < 256; a++) distinct += seen[a];
            if (distinct > early_stop_over) break;
        }
    }

done:
    free(buf);
    free(seq_buf);
    fclose(f);

    /* Pick the most common N-base quality char. */
    int best_nq = 0;
    size_t best_count = 0;
    for (int i = 33; i < 127; i++) {
        if (n_qual_count[i] > best_count) {
            best_count = n_qual_count[i];
            best_nq    = i;
        }
    }
    if (n_qual_char_out) *n_qual_char_out = best_nq;

    /* Convert raw seen[] -> phred-indexed present[], and derive min/max. */
    int min_q = 255, max_q = 0;
    for (int a = 0; a < 256; a++) {
        if (seen[a]) {
            int phred = a - phred_offset;
            if (phred >= 0 && phred < 256) {
                present[phred] = 1;
                if (phred < min_q) min_q = phred;
                if (phred > max_q) max_q = phred;
            }
        }
    }
    if (min_q > max_q) { min_q = 0; max_q = 0; }   /* empty file */

    int n_distinct = 0;
    for (int i = 0; i < 256; i++) if (present[i]) n_distinct++;

    if (min_out)        *min_out        = min_q;
    if (max_out)        *max_out        = max_q;
    if (n_distinct_out) *n_distinct_out = n_distinct;
    return 0;
}

int scan_second_head(const char *fastq_path)
{
    FILE *f = fopen(fastq_path, "rb");
    if (!f) return -1;

    const size_t BUF = 64 * 1024;   /* 64 KB — more than enough for 1 record */
    uint8_t *buf = (uint8_t *)malloc(BUF);
    if (!buf) { fclose(f); return -1; }

    size_t nread = fread(buf, 1, BUF - 1, f);
    fclose(f);
    buf[nread] = '\0';

    /* Find the 3rd newline (= end of the '+' line in the first record).
     * Lines:  0=header, 1=sequence, 2='+' separator, 3=quality          */
    int result = -1;
    const uint8_t *p = buf;
    const uint8_t *end = buf + nread;
    int nl_count = 0;

    while (p < end) {
        const uint8_t *nl = (const uint8_t *)memchr(p, '\n', (size_t)(end - p));
        if (!nl) break;
        nl_count++;
        if (nl_count == 3) {
            /* p now points to the start of the '+' line.
             * The line runs from p to nl (exclusive).
             * It must start with '+'. If it has anything after '+' the
             * original file had duplicate headers.                        */
            size_t plus_len = (size_t)(nl - p);
            /* Trim '\r' if present (Windows line endings) */
            while (plus_len > 0 && p[plus_len - 1] == '\r') plus_len--;
            result = (plus_len > 1) ? 1 : 0;
            break;
        }
        p = nl + 1;
    }

    free(buf);
    return result;
}

/* -------------------------------------------------------------------------
 * scan_n_quality
 *
 * Reads the first FASTQ records (up to 256 KB) and returns the ASCII quality
 * byte used at N-base positions.  In practice every sequencer assigns a fixed
 * quality to all N calls, so the first N encountered is representative.
 *
 * Returns the ASCII quality byte (e.g. 35 = '#', 33 = '!') or 0 if no N
 * base is found in the scanned region.
 * -------------------------------------------------------------------------*/
int scan_n_quality(const char *fastq_path)
{
    FILE *f = fopen(fastq_path, "rb");
    if (!f) return 0;

    const size_t BUF = 256 * 1024;
    uint8_t *buf = (uint8_t *)malloc(BUF);
    if (!buf) { fclose(f); return 0; }

    size_t nread = fread(buf, 1, BUF - 1, f);
    fclose(f);
    buf[nread] = '\0';

    int result = 0;
    const uint8_t *p   = buf;
    const uint8_t *end = buf + nread;
    int nl_count = 0;

    /* Walk through records counting newlines.
     * nl 1 = end of header, nl 2 = end of sequence, nl 3 = end of '+' line,
     * nl 4 = end of quality.  We want lines 2 (seq) and 4 (qual) together.  */
    const uint8_t *seq_start  = NULL;
    const uint8_t *seq_end    = NULL;
    const uint8_t *qual_start = NULL;

    while (p < end && result == 0) {
        const uint8_t *nl = (const uint8_t *)memchr(p, '\n', (size_t)(end - p));
        if (!nl) break;
        nl_count++;
        switch (nl_count & 3) {   /* position within 4-line record (1-based mod 4) */
        case 2:  /* just passed the sequence line */
            seq_start = p;
            seq_end   = nl;
            break;
        case 0:  /* just passed the quality line (nl_count divisible by 4) */
            qual_start = p;
            if (seq_start && qual_start) {
                /* Scan sequence for N, match with quality at same offset. */
                size_t seq_len  = (size_t)(seq_end  - seq_start);
                size_t qual_len = (size_t)(nl       - qual_start);
                size_t scan_len = seq_len < qual_len ? seq_len : qual_len;
                for (size_t i = 0; i < scan_len; i++) {
                    uint8_t base = seq_start[i];
                    if (base == 'N' || base == 'n') {
                        result = (int)qual_start[i];
                        break;
                    }
                }
            }
            seq_start = seq_end = qual_start = NULL;
            break;
        default:
            break;
        }
        p = nl + 1;
    }

    free(buf);
    return result;
}

/* -------------------------------------------------------------------------
 * print_quality_histogram
 *
 * Scans an entire FASTQ file and prints two quality-score histograms to
 * stdout: one for qualities observed at non-N base positions, and one for
 * qualities observed at N base positions.  Each row reports the Phred value,
 * the ASCII quality character, the absolute count (frequency), the percentage
 * within that histogram, and a proportional bar.
 *
 * phred_offset is the ASCII offset of Phred 0 (33 for Sanger/Illumina 1.8+).
 * Returns 0 on success, -1 if the file cannot be opened.
 * -------------------------------------------------------------------------*/
static void print_one_histogram(const char *title,
                                const uint64_t count[256], int phred_offset)
{
    uint64_t total = 0, maxc = 0;
    int lo = -1, hi = -1;
    for (int a = 0; a < 256; a++) {
        if (count[a]) {
            total += count[a];
            if (count[a] > maxc) maxc = count[a];
            if (lo < 0) lo = a;
            hi = a;
        }
    }
    printf("\n%s\n", title);
    if (total == 0) { printf("  (none observed)\n"); return; }

    printf("  %-6s %-4s %16s  %7s  %s\n",
           "Phred", "Char", "Count", "Pct", "Histogram");
    const int BARW = 50;
    for (int a = lo; a <= hi; a++) {
        if (!count[a]) continue;
        int  phred = a - phred_offset;
        char ch    = (a >= 32 && a < 127) ? (char)a : '?';
        double pct = 100.0 * (double)count[a] / (double)total;
        int bar = (int)((double)count[a] / (double)maxc * BARW + 0.5);
        if (bar < 1) bar = 1;
        printf("  %-6d %-4c %16llu  %6.2f%%  ",
               phred, ch, (unsigned long long)count[a], pct);
        for (int b = 0; b < bar; b++) putchar('#');
        putchar('\n');
    }
    printf("  %-6s %-4s %16llu  %6.2f%%\n",
           "TOTAL", "", (unsigned long long)total, 100.0);
}

int print_quality_histogram(const char *fastq_path, const char *display_name,
                            int phred_offset)
{
    FILE *f = fopen(fastq_path, "rb");
    if (!f) { fprintf(stderr, "Cannot open file: %s\n", fastq_path); return -1; }

    const size_t BUF = 1u << 20;   /* 1 MB read buffer */
    uint8_t *buf = (uint8_t *)malloc(BUF);
    if (!buf) { fclose(f); return -1; }

    size_t   seq_cap = 4096;
    uint8_t *seq_buf = (uint8_t *)malloc(seq_cap);
    if (!seq_buf) { free(buf); fclose(f); return -1; }
    size_t   seq_len = 0;

    uint64_t nonN_count[256];  memset(nonN_count,  0, sizeof(nonN_count));
    uint64_t nbase_count[256]; memset(nbase_count, 0, sizeof(nbase_count));

    int    line_in_rec = 0;    /* 0=header, 1=seq, 2=sep, 3=qual */
    size_t qual_pos    = 0;    /* base index within current record */

    size_t nread;
    while ((nread = fread(buf, 1, BUF, f)) > 0) {
        const uint8_t *p = buf, *end = buf + nread;
        while (p < end) {
            const uint8_t *nl   = (const uint8_t *)memchr(p, '\n', (size_t)(end - p));
            const uint8_t *stop = nl ? nl : end;

            if (line_in_rec == 1) {
                /* Sequence line: accumulate (may span buffers / wrap lines). */
                size_t chunk = (size_t)(stop - p);
                if (seq_len + chunk + 1 > seq_cap) {
                    seq_cap = (seq_len + chunk + 1) * 2;
                    uint8_t *tmp = (uint8_t *)realloc(seq_buf, seq_cap);
                    if (!tmp) goto done;
                    seq_buf = tmp;
                }
                memcpy(seq_buf + seq_len, p, chunk);
                seq_len += chunk;
            } else if (line_in_rec == 3) {
                /* Quality line: pair each byte with its base. */
                const uint8_t *q = p;
                while (q < stop) {
                    uint8_t qbyte = *q;
                    if (qual_pos < seq_len) {
                        uint8_t base = seq_buf[qual_pos];
                        if (base == 'N' || base == 'n') nbase_count[qbyte]++;
                        else                            nonN_count[qbyte]++;
                    } else {
                        nonN_count[qbyte]++;   /* unpaired (malformed) -> non-N */
                    }
                    qual_pos++;
                    q++;
                }
            }

            if (nl) {
                line_in_rec = (line_in_rec + 1) & 3;
                if (line_in_rec == 1)      { seq_len = 0; qual_pos = 0; }
                else if (line_in_rec == 0) { seq_len = 0; qual_pos = 0; }
                p = nl + 1;
            } else {
                p = end;
            }
        }
    }

done:
    free(buf);
    free(seq_buf);
    fclose(f);

    printf("Quality histogram for: %s  (Phred offset %d)\n",
           display_name ? display_name : fastq_path, phred_offset);
    print_one_histogram("Non-N base qualities", nonN_count,  phred_offset);
    print_one_histogram("N base qualities",     nbase_count, phred_offset);
    return 0;
}

/* -------------------------------------------------------------------------
 * build_decode_representatives
 *
 * Computes the EXACT per-slot decode representative for each quality slot
 * from the observed Phred values (present[]) and the forward LUT.  This is
 * needed because the decoder otherwise derives representatives from the
 * forward LUT alone (largest/smallest phred in a slot), which cannot recover
 * a middle observed value when a slot also spans an unobserved gap above it
 * (the nibble 3-slot case: e.g. observed {12,24,40} would decode 24 -> 39).
 *
 *   non-top slot : representative = largest  OBSERVED phred mapping to it
 *   top slot     : representative = smallest OBSERVED phred mapping to it
 *
 * Slots with no observed value keep the forward-LUT-derived value (encoded
 * data never references them).  Writes reps[0..max_slot-1] and returns
 * max_slot (0 if the LUT uses no slots).
 * -------------------------------------------------------------------------*/
int build_decode_representatives(const uint8_t present[256],
                                 const uint8_t *forward_lut,
                                 int32_t reps[63])
{
    int max_slot = 0;
    for (int p = 0; p <= 93; p++) {
        int s = forward_lut[p];
        if (s > max_slot) max_slot = s;
    }
    if (max_slot < 1) return 0;
    if (max_slot > 63) max_slot = 63;

    /* Derived baseline (matches build_inverse_lut): largest phred wins; the
     * top slot is then set to the smallest phred mapping to it. */
    for (int i = 0; i < max_slot; i++) reps[i] = 0;
    for (int p = 0; p <= 93; p++) {
        int s = forward_lut[p];
        if (s >= 1 && s <= max_slot) reps[s - 1] = p;
    }
    for (int p = 0; p <= 93; p++) {
        if (forward_lut[p] == max_slot) { reps[max_slot - 1] = p; break; }
    }

    /* Override anchor slots with observed-based representatives. */
    for (int s = 1; s <= max_slot; s++) {
        int lo = -1, hi = -1;
        for (int p = 0; p <= 93; p++) {
            if (present[p] && forward_lut[p] == s) {
                if (lo < 0) lo = p;
                hi = p;
            }
        }
        if (hi >= 0) reps[s - 1] = (s == max_slot) ? lo : hi;
    }
    return max_slot;
}

/* -------------------------------------------------------------------------
 * decode_reps_to_header_string
 * Serialize reps[0..n_slots-1] as "p0,p1,...".  Caller frees.  NULL on error.
 * -------------------------------------------------------------------------*/
char *decode_reps_to_header_string(const int32_t *reps, int n_slots)
{
    if (!reps || n_slots < 1) return NULL;
    char *s = (char *)malloc((size_t)n_slots * 5 + 1);
    if (!s) return NULL;
    int off = 0;
    for (int i = 0; i < n_slots; i++)
        off += sprintf(s + off, (i ? ",%d" : "%d"), (int)reps[i]);
    return s;
}
