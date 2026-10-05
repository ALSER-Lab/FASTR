#include "toFASTQ_header_reconstruction.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* -------------------------------------------------------------------------
 * Helpers
 * -------------------------------------------------------------------------*/

/* Replace all occurrences of `needle` in `haystack` with `replacement`.
 * Returns heap-allocated result — caller must free(). */
static char *str_replace_all(const char *haystack, const char *needle, const char *replacement)
{
    size_t nlen = strlen(needle);
    size_t rlen = strlen(replacement);
    size_t hlen = strlen(haystack);

    /* Count occurrences */
    int count = 0;
    const char *pos = haystack;
    while ((pos = strstr(pos, needle)) != NULL) { count++; pos += nlen; }

    size_t out_len = hlen + (rlen - nlen) * count + 1;
    char *out = (char *)malloc(out_len);
    if (!out) return NULL;

    char *dst = out;
    pos = haystack;
    const char *scan;
    while ((scan = strstr(pos, needle)) != NULL) {
        size_t prefix = scan - pos;
        memcpy(dst, pos, prefix);
        dst += prefix;
        memcpy(dst, replacement, rlen);
        dst += rlen;
        pos = scan + nlen;
    }
    strcpy(dst, pos);
    return out;
}

/* Replace first occurrence of `needle` in haystack with `replacement`.
 * Returns heap-allocated result — caller must free(). */
static char *str_replace_first(const char *haystack, const char *needle, const char *replacement)
{
    const char *p = strstr(haystack, needle);
    if (!p) return strdup(haystack);
    size_t prefix = p - haystack;
    size_t nlen   = strlen(needle);
    size_t rlen   = strlen(replacement);
    size_t out_len = prefix + rlen + strlen(p + nlen) + 1;
    char *out = (char *)malloc(out_len);
    if (!out) return NULL;
    memcpy(out, haystack, prefix);
    memcpy(out + prefix, replacement, rlen);
    strcpy(out + prefix + rlen, p + nlen);
    return out;
}

/* -------------------------------------------------------------------------
 * get_delimiter_for_sequencer
 * -------------------------------------------------------------------------*/
const char *get_delimiter_for_sequencer(const char *sequencer_type)
{
    if (!sequencer_type) return ":";
    if (strcmp(sequencer_type, "illumina") == 0 ||
        strcmp(sequencer_type, "old_illumina") == 0) return ":";
    if (strncmp(sequencer_type, "pacbio", 6) == 0 &&
        strstr(sequencer_type, "_sra") == NULL) return "/";
    if (strcmp(sequencer_type, "ont") == 0) return ":";
    if (strcmp(sequencer_type, "sra") == 0 ||
        strstr(sequencer_type, "_sra") != NULL) return " ";
    return ":";
}

/* -------------------------------------------------------------------------
 * split helper: split `src` by `delim` into parts array.
 * Returns part count; caller owns each part[] string — free each then array.
 * -------------------------------------------------------------------------*/
static int split_string(const char *src, const char *delim, char ***parts_out)
{
    if (!src || !delim || strlen(delim) == 0) {
        *parts_out = NULL;
        return 0;
    }
    size_t dlen = strlen(delim);
    /* count parts */
    int count = 1;
    const char *p = src;
    while ((p = strstr(p, delim)) != NULL) { count++; p += dlen; }

    char **parts = (char **)malloc(count * sizeof(char *));
    if (!parts) { *parts_out = NULL; return 0; }

    p = src;
    for (int i = 0; i < count; i++) {
        const char *next = strstr(p, delim);
        size_t len = next ? (size_t)(next - p) : strlen(p);
        parts[i] = (char *)malloc(len + 1);
        memcpy(parts[i], p, len);
        parts[i][len] = '\0';
        p = next ? next + dlen : p + len;
    }
    *parts_out = parts;
    return count;
}

static void free_parts(char **parts, int count)
{
    if (!parts) return;
    for (int i = 0; i < count; i++) free(parts[i]);
    free(parts);
}

/* Single-pass replacement of every "{REPEATING_<k>}" token in `structure`
 * with parts[k-1] (1-based), used by the non-adaptive/non-SRA path.  This is
 * functionally identical to running str_replace_all() once per part (the old
 * O(n_parts * |result|) loop with a fresh malloc each iteration) for all real
 * sequencer headers: tokens with k outside [1,n_parts] are left verbatim, and
 * field values never themselves contain "{REPEATING_n}" literals.  One scan,
 * one output buffer. */
static char *subst_repeating_all(const char *structure, char **parts, int n_parts)
{
    size_t cap = strlen(structure) + 64, len = 0;
    char *out = (char *)malloc(cap);
    if (!out) return NULL;
    const char *p = structure;
    while (*p) {
        if (p[0] == '{' && strncmp(p, "{REPEATING_", 11) == 0) {
            const char *q = p + 11;
            int k = 0, digits = 0;
            while (*q >= '0' && *q <= '9') { k = k * 10 + (*q - '0'); q++; digits++; }
            if (digits > 0 && *q == '}') {
                const char *rep; size_t rlen;
                if (k >= 1 && k <= n_parts) { rep = parts[k-1]; rlen = strlen(rep); }
                else { rep = p; rlen = (size_t)(q + 1 - p); }  /* leave token literal */
                if (len + rlen + 1 > cap) { while (len + rlen + 1 > cap) cap *= 2; out = (char *)realloc(out, cap); }
                memcpy(out + len, rep, rlen); len += rlen;
                p = q + 1;
                continue;
            }
        }
        if (len + 2 > cap) { cap *= 2; out = (char *)realloc(out, cap); }
        out[len++] = *p++;
    }
    out[len] = '\0';
    return out;
}

/* -------------------------------------------------------------------------
 * reconstruct_header_from_structure
 * -------------------------------------------------------------------------*/
char *reconstruct_header_from_structure(const char *structure,
                                        const char *unique_id,
                                        const char *sequencer_type,
                                        int pair_number)
{
    char *result = NULL;
    char placeholder[64];

    /* ---- adaptive ---- */
    if (strcmp(sequencer_type, "adaptive") == 0) {
        /* Detect primary delimiter from structure */
        const char *primary_delimiter;
        if (strstr(structure, " "))       primary_delimiter = " ";
        else if (strstr(structure, "/"))  primary_delimiter = "/";
        else if (strstr(structure, ":"))  primary_delimiter = ":";
        else                              primary_delimiter = " ";

        char **unique_parts = NULL;
        int n_unique = split_string(unique_id, primary_delimiter, &unique_parts);

        /* Check for space+dot secondary delimiter */
        if (strcmp(primary_delimiter, " ") == 0) {
            char **struct_parts0 = NULL;
            int ns0 = split_string(structure, " ", &struct_parts0);
            int has_dot = (ns0 > 0 && strchr(struct_parts0[0], '.') != NULL);
            free_parts(struct_parts0, ns0);

            if (has_dot) {
                /* Replace '.' with ' ' in structure, then split on ' ' */
                char *structure_temp = str_replace_all(structure, ".", " ");
                char **structure_parts = NULL;
                int ns = split_string(structure_temp, " ", &structure_parts);
                free(structure_temp);

                char **result_parts = (char **)malloc((ns + 1) * sizeof(char *));
                int rp_count = 0;
                int ui = 0;
                for (int i = 0; i < ns; i++) {
                    if (strncmp(structure_parts[i], "{REPEATING_", 11) == 0) {
                        if (ui < n_unique)
                            result_parts[rp_count++] = strdup(unique_parts[ui++]);
                        else
                            result_parts[rp_count++] = strdup("");
                    } else {
                        result_parts[rp_count++] = strdup(structure_parts[i]);
                    }
                }
                free_parts(structure_parts, ns);

                /* Join with '.' for first then ' ' for rest */
                if (rp_count >= 2) {
                    size_t total = strlen(result_parts[0]) + 1; /* '.' */
                    for (int i = 1; i < rp_count; i++) total += strlen(result_parts[i]) + 1;
                    result = (char *)malloc(total + 2);
                    strcpy(result, result_parts[0]);
                    strcat(result, ".");
                    for (int i = 1; i < rp_count; i++) {
                        if (i > 1) strcat(result, " ");
                        strcat(result, result_parts[i]);
                    }
                } else if (rp_count == 1) {
                    result = strdup(result_parts[0]);
                } else {
                    result = strdup("");
                }
                for (int i = 0; i < rp_count; i++) free(result_parts[i]);
                free(result_parts);
                free_parts(unique_parts, n_unique);
                goto add_pair;
            }
        }

        /* Normal single delimiter case */
        result = strdup(structure);
        for (int i = 0; i < n_unique; i++) {
            snprintf(placeholder, sizeof(placeholder), "{REPEATING_%d}", i + 1);
            char *new_result = str_replace_first(result, placeholder, unique_parts[i]);
            free(result);
            result = new_result;
        }
        free_parts(unique_parts, n_unique);
        goto add_pair;
    }

    /* ---- ont ---- */
    if (strcmp(sequencer_type, "ont") == 0) {
        if (pair_number > 0) {
            size_t len = strlen(unique_id) + 16;
            result = (char *)malloc(len);
            snprintf(result, len, "@%s/%d", unique_id, pair_number);
        } else {
            size_t len = strlen(unique_id) + 3;
            result = (char *)malloc(len);
            snprintf(result, len, "@%s", unique_id);
        }
        return result;
    }

    /* ---- ont_sra ---- */
    if (strcmp(sequencer_type, "ont_sra") == 0) {
        result = str_replace_first(structure, "{REPEATING_1}", unique_id);
        if (pair_number > 0) {
            size_t len = strlen(result) + 16;
            char *tmp = (char *)malloc(len);
            snprintf(tmp, len, "%s/%d", result, pair_number);
            free(result);
            result = tmp;
        }
        char *final = (char *)malloc(strlen(result) + 3);
        snprintf(final, strlen(result) + 3, "@%s", result);
        free(result);
        return final;
    }

    /* ---- illumina_sra ---- */
    if (strcmp(sequencer_type, "illumina_sra") == 0) {
        char **by_space = NULL;
        int ns = split_string(unique_id, " ", &by_space);

        if (ns < 2) {
            result = str_replace_first(structure, "{REPEATING_1}", unique_id);
        } else {
            result = str_replace_first(structure, "{REPEATING_1}", by_space[0]);
            char **coord_parts = NULL;
            int nc = split_string(by_space[1], ":", &coord_parts);
            for (int i = 0; i < nc; i++) {
                snprintf(placeholder, sizeof(placeholder), "{REPEATING_%d}", i + 2);
                char *tmp = str_replace_first(result, placeholder, coord_parts[i]);
                free(result); result = tmp;
            }
            free_parts(coord_parts, nc);

            if (ns > 2) {
                /* join remaining fields */
                size_t extra_len = 0;
                for (int i = 2; i < ns; i++) extra_len += strlen(by_space[i]) + 1;
                char *extra = (char *)malloc(extra_len + 1);
                extra[0] = '\0';
                for (int i = 2; i < ns; i++) {
                    if (i > 2) strcat(extra, " ");
                    strcat(extra, by_space[i]);
                }
                char *tmp = str_replace_first(result, "{REPEATING_5}", extra);
                free(result); result = tmp;
                free(extra);
            }
        }
        free_parts(by_space, ns);
        goto add_pair;
    }

    /* ---- pacbio_hifi_sra / pacbio_clr_sra ---- */
    if (strcmp(sequencer_type, "pacbio_hifi_sra") == 0 ||
        strcmp(sequencer_type, "pacbio_clr_sra")  == 0) {
        char **by_space = NULL;
        int ns = split_string(unique_id, " ", &by_space);

        if (ns < 2) {
            result = strdup(structure);
            for (int i = 0; i < ns; i++) {
                snprintf(placeholder, sizeof(placeholder), "{REPEATING_%d}", i + 1);
                char *tmp = str_replace_first(result, placeholder, by_space[i]);
                free(result); result = tmp;
            }
        } else {
            result = str_replace_first(structure, "{REPEATING_1}", by_space[0]);
            char *pacbio_path = by_space[1];
            char **path_parts = NULL;
            int np = split_string(pacbio_path, "/", &path_parts);

            if (strcmp(sequencer_type, "pacbio_clr_sra") == 0 && np == 2) {
                char *tmp = str_replace_first(result, "{REPEATING_2}", path_parts[0]);
                free(result); result = tmp;
                if (strchr(path_parts[1], '_')) {
                    char **cparts = NULL;
                    int nc = split_string(path_parts[1], "_", &cparts);
                    tmp = str_replace_first(result, "{REPEATING_3}", cparts[0]);
                    free(result); result = tmp;
                    if (nc > 1) {
                        tmp = str_replace_first(result, "{REPEATING_4}", cparts[1]);
                        free(result); result = tmp;
                    }
                    free_parts(cparts, nc);
                } else {
                    tmp = str_replace_first(result, "{REPEATING_3}", path_parts[1]);
                    free(result); result = tmp;
                }
            } else if (strcmp(sequencer_type, "pacbio_hifi_sra") == 0 && np >= 1) {
                char *tmp = str_replace_first(result, "{REPEATING_2}", path_parts[0]);
                free(result); result = tmp;
            }
            free_parts(path_parts, np);

            if (ns > 2) {
                size_t extra_len = 0;
                for (int i = 2; i < ns; i++) extra_len += strlen(by_space[i]) + 1;
                char *extra = (char *)malloc(extra_len + 1);
                extra[0] = '\0';
                for (int i = 2; i < ns; i++) {
                    if (i > 2) strcat(extra, " ");
                    strcat(extra, by_space[i]);
                }
                char *tmp = str_replace_first(result, "{REPEATING_5}", extra);
                free(result); result = tmp;
                tmp = str_replace_first(result, "{REPEATING_3}", extra);
                free(result); result = tmp;
                free(extra);
            }
        }
        free_parts(by_space, ns);
        goto add_pair;
    }

    /* ---- sra ---- */
    if (strcmp(sequencer_type, "sra") == 0) {
        char **unique_parts = NULL;
        int n = split_string(unique_id, " ", &unique_parts);
        result = strdup(structure);
        for (int i = 0; i < n; i++) {
            snprintf(placeholder, sizeof(placeholder), "{REPEATING_%d}", i + 1);
            char *tmp = str_replace_first(result, placeholder, unique_parts[i]);
            free(result); result = tmp;
        }
        free_parts(unique_parts, n);
        goto add_pair;
    }

    /* ---- Non-adaptive, non-SRA (illumina, pacbio_*, old_illumina, ont via default) ---- */
    {
        const char *delimiter = get_delimiter_for_sequencer(sequencer_type);
        char **unique_parts = NULL;
        int n_parts = 0;

        /* Special handling for pacbio_clr and pacbio_subread: underscore sub-delimiter */
        if (strcmp(sequencer_type, "pacbio_clr")     == 0 ||
            strcmp(sequencer_type, "pacbio_subread")  == 0) {
            char **primary_parts = NULL;
            int np = split_string(unique_id, delimiter, &primary_parts);
            /* expand each part by underscore */
            char **expanded = (char **)malloc((np * 4 + 4) * sizeof(char *));
            int ne = 0;
            for (int i = 0; i < np; i++) {
                if (strchr(primary_parts[i], '_')) {
                    char **sub = NULL;
                    int ns2 = split_string(primary_parts[i], "_", &sub);
                    for (int j = 0; j < ns2; j++) expanded[ne++] = strdup(sub[j]);
                    free_parts(sub, ns2);
                } else {
                    expanded[ne++] = strdup(primary_parts[i]);
                }
            }
            free_parts(primary_parts, np);
            unique_parts = expanded;
            n_parts = ne;
        } else {
            n_parts = split_string(unique_id, delimiter, &unique_parts);
        }

        result = subst_repeating_all(structure, unique_parts, n_parts);
        free_parts(unique_parts, n_parts);
    }

add_pair:
    /* Add pair number suffix if present (applies to all formats) */
    if (pair_number > 0 && result) {
        size_t len = strlen(result) + 16;
        char *tmp  = (char *)malloc(len);
        snprintf(tmp, len, "%s/%d", result, pair_number);
        free(result); result = tmp;
    }

    /* Prepend '@' */
    if (result) {
        size_t len = strlen(result) + 3;
        char *final = (char *)malloc(len);
        snprintf(final, len, "@%s", result);
        free(result);
        return final;
    }
    return strdup("@unknown");
}
