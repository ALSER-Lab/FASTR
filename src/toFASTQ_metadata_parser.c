#include "toFASTQ_metadata_parser.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <ctype.h>

/* -------------------------------------------------------------------------
 * find_structure_prefix
 * -------------------------------------------------------------------------*/
char *find_structure_prefix(const char *structure_template)
{
    if (!structure_template || structure_template[0] == '\0')
        return strdup("");

    const char *p = strstr(structure_template, "{REPEATING_");
    if (!p) return strdup(structure_template);

    size_t prefix_len = (size_t)(p - structure_template);
    char *prefix = (char *)malloc(prefix_len + 1);
    memcpy(prefix, structure_template, prefix_len);
    prefix[prefix_len] = '\0';

    /* Remove trailing delimiter ':' or '/' */
    size_t l = strlen(prefix);
    if (l > 0 && (prefix[l-1] == ':' || prefix[l-1] == '/'))
        prefix[l-1] = '\0';

    return prefix;
}

/* -------------------------------------------------------------------------
 * Helpers for line parsing
 * -------------------------------------------------------------------------*/

static char *trim(char *s)
{
    while (*s == ' ' || *s == '\t' || *s == '\r' || *s == '\n') s++;
    char *end = s + strlen(s) - 1;
    while (end > s && (*end == ' ' || *end == '\t' || *end == '\r' || *end == '\n'))
        *end-- = '\0';
    return s;
}

/* Parse "#GRAY_VALS=[0,3,66,129,192]" style line */
static int parse_gray_vals(const char *line, int vals[5])
{
    const char *p = strchr(line, '=');
    if (!p) return 0;
    p++;
    int idx = 0;
    while (*p && idx < 5) {
        while (*p && !isdigit((unsigned char)*p)) p++;
        if (!*p) break;
        vals[idx++] = atoi(p);
        while (*p && isdigit((unsigned char)*p)) p++;
    }
    return (idx == 5) ? 1 : 0;
}

/* -------------------------------------------------------------------------
 * Common metadata line parser (shared between mode 1 and other modes)
 * -------------------------------------------------------------------------*/
static void parse_metadata_lines(char **lines, int n_lines,
                                  ParsedMetadata *pm,
                                  int *line_idx_out)
{
    int line_idx           = *line_idx_out;
    char *current_seq_type = NULL;
    char *current_structure = NULL;

    while (line_idx < n_lines) {
        char *line = lines[line_idx];

        if (line[0] == '@' || line[0] == '<') break;

        if (strncmp(line, "#MODE=", 6) == 0) {
            pm->detected_mode = atoi(line + 6);
            line_idx++; continue;
        }
        if (strncmp(line, "#SEQ-TYPE=", 10) == 0) {
            free(current_seq_type);
            current_seq_type = strdup(trim(line + 10));
            line_idx++; continue;
        }
        if (strncmp(line, "#PHRED-ALPHABET=", 16) == 0) {
            char *val = trim(line + 16);
            if (strncmp(val, "PHRED_", 6) == 0) {
                pm->phred_alphabet_max = atoi(val + 6) - 1;
            }
            line_idx++; continue;
        }
        if (strncmp(line, "#QUALITY_MAP=", 13) == 0) {
            free(pm->quality_map);
            pm->quality_map = strdup(trim(line + 13));
            line_idx++; continue;
        }
        if (strncmp(line, "#QUALITY_DECODE=", 16) == 0) {
            free(pm->quality_decode);
            pm->quality_decode = strdup(trim(line + 16));
            line_idx++; continue;
        }
        if (strncmp(line, "#VERSION=", 9) == 0) {
            /* Informational only — no action needed for current version. */
            line_idx++; continue;
        }
        if (strncmp(line, "#FILE-TYPE=", 11) == 0) {
            /* Informational file-type marker — no action needed. */
            line_idx++; continue;
        }
        if (strncmp(line, "#PAD=", 5) == 0) {
            /* Reserved no-op line: exists purely to keep the header's line
             * count (and, for modes 0/1/2, the whole file's line count)
             * even. No action needed. */
            line_idx++; continue;
        }
        if (strncmp(line, "#GRAY_VALS=", 11) == 0) {
            if (parse_gray_vals(line, pm->grayscale_vals))
                pm->has_grayscale_vals = 1;
            line_idx++; continue;
        }
        if (strncmp(line, "#ENCODING=", 10) == 0) {
            char *val = trim(line + 10);
            pm->encoding_nibble = (strcmp(val, "nibble") == 0) ? 1 : 0;
            pm->encoding_9bit   = (strcmp(val, "nonet") == 0) ? 1 : 0;
            line_idx++; continue;
        }
        if (strncmp(line, "#LENGTH=", 8) == 0) {
            char *val = trim(line + 8);
            if (val[0] == 'y' || val[0] == 'Y') pm->length_flag = 1;
            line_idx++; continue;
        }
        if (strncmp(line, "#SECOND_HEAD=", 13) == 0) {
            char *val = trim(line + 13);
            if (val[0] == 'y' || val[0] == 'Y') pm->second_head_flag = 1;
            line_idx++; continue;
        }
        if (strncmp(line, "#N_QUALITY=", 11) == 0) {
            char *val = trim(line + 11);
            /* val is an ASCII quality char (e.g. '#') or empty.
             * Store as Phred value (ASCII - 33).  Only set if valid. */
            if (val[0] >= 33 && val[0] <= 126)
                pm->n_quality_phred = (int)(val[0] - 33);
            line_idx++; continue;
        }
        if (strncmp(line, "#STRUCTURE=", 11) == 0) {
            free(current_structure);
            current_structure = strdup(trim(line + 11));
            line_idx++; continue;
        }
        if (strncmp(line, "#STRUCTURE:", 11) == 0) {
            free(current_structure);
            current_structure = strdup(trim(line + 11));
            line_idx++; continue;
        }
        line_idx++;
    }
    *line_idx_out = line_idx;
    /* Flush final metadata block after all lines processed */
    if (current_seq_type) {
        MetadataBlock *mb = metadata_block_create(
            current_structure ? current_structure : "",
            current_seq_type,
            0, -1);
        metadata_block_array_push(pm->metadata_blocks, mb);
    }
    free(current_seq_type);
    free(current_structure);
}

/* -------------------------------------------------------------------------
 * Split a text block into lines (modifies in-place).
 * Returns array of pointers into `text`; caller frees the array only.
 * -------------------------------------------------------------------------*/
static char **split_lines(char *text, int *count_out)
{
    int cap = 256, count = 0;
    char **lines = (char **)malloc(cap * sizeof(char *));
    char *p = text;
    while (*p) {
        /* trim leading space */
        while (*p == '\r') p++;
        if (*p == '\0') break;
        char *start = p;
        while (*p && *p != '\n') p++;
        if (*p == '\n') *p++ = '\0';
        /* trim trailing \r */
        size_t l = strlen(start);
        while (l > 0 && start[l-1] == '\r') start[--l] = '\0';
        if (l == 0) continue; /* skip empty */
        if (count >= cap) { cap *= 2; lines = (char **)realloc(lines, cap * sizeof(char *)); }
        lines[count++] = start;
    }
    *count_out = count;
    return lines;
}

/* -------------------------------------------------------------------------
 * parse_metadata_header
 * -------------------------------------------------------------------------*/
ParsedMetadata *parse_metadata_header(const uint8_t *data, size_t data_len)
{
    ParsedMetadata *pm = (ParsedMetadata *)calloc(1, sizeof(ParsedMetadata));
    if (!pm) return NULL;
    pm->metadata_blocks     = metadata_block_array_create();
    pm->phred_alphabet_max  = -1;
    pm->detected_mode       = 2; /* default */
    for (int i = 0; i < 5; i++) pm->grayscale_vals[i] = -1;

    if (!data || data_len == 0) return pm;

    /* Detect mode from first 100 bytes */
    char preview[128] = {0};
    size_t plen = data_len < 100 ? data_len : 100;
    memcpy(preview, data, plen);
    preview[plen] = '\0';

    char *mode_line = strstr(preview, "#MODE=");
    if (mode_line) pm->detected_mode = atoi(mode_line + 6);

    /* ---- Mode 1 ---- */
    if (pm->detected_mode == 1) {
        /* Find first @header */
        size_t first_header = data_len;
        /* search for \n@ */
        for (size_t i = 0; i + 1 < data_len; i++) {
            if (data[i] == '\n' && data[i+1] == '@') { first_header = i + 1; break; }
        }
        if (first_header == data_len) {
            /* check data[0] == '@' */
            if (data[0] == '@') first_header = 0;
        }

        if (first_header > 0) {
            char *header_section = (char *)malloc(first_header + 1);
            memcpy(header_section, data, first_header);
            header_section[first_header] = '\0';

            int n_lines = 0;
            char **lines = split_lines(header_section, &n_lines);

            int line_idx = 0;
            /* Check for SRA accession on first line */
            if (n_lines > 0 && lines[0][0] == '#' && strchr(lines[0], '=') == NULL) {
                pm->sra_accession = strdup(lines[0] + 1);
                line_idx = 1;
            }
            parse_metadata_lines(lines, n_lines, pm, &line_idx);
            free(lines);
            free(header_section);
        }
        pm->data_start_byte = first_header;
        return pm;
    }

    /* ---- Mode 3 ---- */
    size_t first_seq_marker = 0;
    if (pm->detected_mode == 3) {
        size_t pos = 0, last_meta_end = 0;
        while (pos < data_len) {
            const uint8_t *nl = (const uint8_t *)memchr(data + pos, '\n', data_len - pos);
            if (!nl) break;
            size_t line_end = (size_t)(nl - data);
            if (data[pos] == '#') {
                last_meta_end = line_end + 1;   /* this is a header comment line */
            } else {
                break;   /* first non-# line = start of binary payload; stop here */
            }
            pos = line_end + 1;
        }
        first_seq_marker = last_meta_end;
    } else {
        /* Modes 0 and 2: find first \n@ */
        for (size_t i = 0; i + 1 < data_len; i++) {
            if (data[i] == '\n' && data[i+1] == '@') { first_seq_marker = i; break; }
        }
        if (first_seq_marker == 0 && data[0] != '@') first_seq_marker = data_len;
    }

    if (first_seq_marker == 0 && pm->detected_mode != 3) {
        /* No metadata, data starts at byte 0 */
        pm->data_start_byte = 0;
        return pm;
    }

    /* Determine actual_data_start */
    size_t actual_data_start;
    if (pm->detected_mode == 3) {
        actual_data_start = first_seq_marker;
    } else {
        size_t search_start = (first_seq_marker > 1000) ? first_seq_marker - 1000 : 0;
        /* Find last \n@ before first_seq_marker */
        actual_data_start = first_seq_marker;
        for (size_t i = search_start; i + 1 < first_seq_marker; i++) {
            if (data[i] == '\n' && data[i+1] == '@')
                actual_data_start = i + 1;
        }
        if (actual_data_start == first_seq_marker) {
            /* first_seq_marker is the '\n' immediately before the first '@'.
             * The actual data starts at the '@' itself, one byte later.    */
            if (data[0] == '@')
                actual_data_start = 0;
            else if (first_seq_marker + 1 < data_len && data[first_seq_marker + 1] == '@')
                actual_data_start = first_seq_marker + 1;
        }
    }

    pm->data_start_byte = actual_data_start;

    /* Parse header section */
    if (actual_data_start > 0) {
        char *header_section = (char *)malloc(actual_data_start + 1);
        memcpy(header_section, data, actual_data_start);
        header_section[actual_data_start] = '\0';

        int n_lines = 0;
        char **lines = split_lines(header_section, &n_lines);

        int line_idx = 0;
        if (n_lines > 0 && lines[0][0] == '#' && strchr(lines[0], '=') == NULL) {
            pm->sra_accession = strdup(lines[0] + 1);
            line_idx = 1;
        }
        parse_metadata_lines(lines, n_lines, pm, &line_idx);

        /* If no block was flushed via QUAL_SCALE in mode 0/2/3, collect it now */
        /* (handled within parse_metadata_lines already) */

        free(lines);
        free(header_section);
    }

    return pm;
}

void parsed_metadata_free(ParsedMetadata *pm)
{
    if (!pm) return;
    metadata_block_array_free(pm->metadata_blocks);
    free(pm->sra_accession);
    free(pm->quality_map);
    free(pm->quality_decode);
    free(pm);
}
