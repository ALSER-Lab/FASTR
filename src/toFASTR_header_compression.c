#include "toFASTR_header_compression.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <ctype.h>

/* strndup is POSIX.1-2008, not C11; MinGW/Windows lacks it */
#ifdef _WIN32
static char *strndup(const char *s, size_t n) {
    size_t len = strnlen(s, n);
    char *r = (char *)malloc(len + 1);
    if (r) { memcpy(r, s, len); r[len] = '\0'; }
    return r;
}
#endif

/* -------------------------------------------------------------------------
 * CommonMetadata
 * -------------------------------------------------------------------------*/
CommonMetadata *common_metadata_create(void)
{
    return (CommonMetadata *)calloc(1, sizeof(CommonMetadata));
}

void common_metadata_free(CommonMetadata *m)
{
    if (!m) return;
    for (int i = 0; i < m->count; i++) { free(m->keys[i]); free(m->vals[i]); }
    free(m);
}

void common_metadata_set(CommonMetadata *m, const char *key, const char *val)
{
    for (int i = 0; i < m->count; i++) {
        if (strcmp(m->keys[i], key) == 0) { free(m->vals[i]); m->vals[i] = strdup(val); return; }
    }
    if (m->count < MAX_META_FIELDS) {
        m->keys[m->count] = strdup(key);
        m->vals[m->count] = strdup(val);
        m->count++;
    }
}

const char *common_metadata_get(const CommonMetadata *m, const char *key)
{
    if (!m) return NULL;
    for (int i = 0; i < m->count; i++)
        if (strcmp(m->keys[i], key) == 0) return m->vals[i];
    return NULL;
}

int common_metadata_equals(const CommonMetadata *a, const CommonMetadata *b)
{
    if (!a && !b) return 1;
    if (!a || !b) return 0;
    if (a->count != b->count) return 0;
    for (int i = 0; i < a->count; i++) {
        const char *bv = common_metadata_get(b, a->keys[i]);
        if (!bv || strcmp(a->vals[i], bv) != 0) return 0;
    }
    return 1;
}

void compressed_header_free(CompressedHeader *ch)
{
    if (!ch) return;
    common_metadata_free(ch->common);
    free(ch->unique_id);
    free(ch->structure);
    free(ch);
}

/* -------------------------------------------------------------------------
 * Delimiter helper
 * -------------------------------------------------------------------------*/
const char *get_delimiter_for_sequencer_comp(const char *sequencer_type)
{
    if (!sequencer_type) return ":";
    if (strcmp(sequencer_type, "illumina")    == 0 ||
        strcmp(sequencer_type, "old_illumina") == 0) return ":";
    if (strncmp(sequencer_type, "pacbio", 6)  == 0) return "/";
    if (strcmp(sequencer_type, "ont")          == 0) return ":";
    if (strcmp(sequencer_type, "sra")          == 0) return ".";
    return ":";
}

/* -------------------------------------------------------------------------
 * String split helper (returns newly allocated parts; caller frees each + array)
 * -------------------------------------------------------------------------*/
static int split_str(const char *src, const char *delim, char ***out)
{
    if (!src || !delim || !delim[0]) { *out = NULL; return 0; }
    size_t dlen = strlen(delim);
    int cnt = 1;
    const char *p = src;
    while ((p = strstr(p, delim))) { cnt++; p += dlen; }
    char **parts = (char **)malloc(cnt * sizeof(char *));
    p = src;
    for (int i = 0; i < cnt; i++) {
        const char *nx = strstr(p, delim);
        size_t l = nx ? (size_t)(nx - p) : strlen(p);
        parts[i] = (char *)malloc(l + 1);
        memcpy(parts[i], p, l); parts[i][l] = '\0';
        p = nx ? nx + dlen : p + l;
    }
    *out = parts; return cnt;
}
static void free_parts(char **parts, int n)
{ if (!parts) return; for (int i = 0; i < n; i++) free(parts[i]); free(parts); }

/* -------------------------------------------------------------------------
 * parse_illumina_header
 * Format: @instrument:run_id:flowcell:lane:tile:x:y read:flag:qs:index
 * -------------------------------------------------------------------------*/
static CompressedHeader *parse_illumina_header(const char *header)
{
    /* Skip leading '@' */
    const char *h = (header[0] == '@') ? header + 1 : header;

    /* Sanity gate: the illumina format has 10 colon-separated fields.  The old
     * code performed a full split_str() here (allocating every part) purely to
     * test the part count, then threw it away.  Counting ':' is allocation-free
     * and equivalent (parts == colons + 1, so "n < 10" == "colons < 9"). */
    int colons = 0;
    for (const char *c = h; *c; c++) if (*c == ':') colons++;
    if (colons < 9) return NULL;

    /* parts[7] is actually "tile x y read:flag:qs:index" after space in parts[6] */
    /* Illumina format: inst:run:fc:lane:tile:x:y[_space_read:flag:qs:index] */
    /* The space is between y and the second field group */
    /* We need to find where the space is */
    /* parts[0..3] = instrument:run_id:flowcell:lane (constant)
       parts[4..6] = tile:x:y (unique - no space split needed)
       After a space: read:flag:qs:index as parts[7..10] */

    /* Reconstruct checking for space within the split */
    /* Because we split on ':', part[6] may be "y read" if joined at space */
    /* Let's handle by re-joining then splitting properly */
    /* First join all back and then split on space */
    size_t total_len = strlen(h) + 1;
    char *full = (char *)malloc(total_len);
    strcpy(full, h);

    char *space_pos = strchr(full, ' ');
    if (!space_pos) { free(full); return NULL; }
    *space_pos = '\0';
    char *first_half  = full;           /* before space */
    char *second_half = space_pos + 1;  /* after space */

    char **fp = NULL; int nf = split_str(first_half, ":", &fp);
    char **sp = NULL; int ns = split_str(second_half, ":", &sp);

    if (nf < 7 || ns < 4) {
        free_parts(fp, nf); free_parts(sp, ns);
        free(full); return NULL;
    }

    CompressedHeader *ch = (CompressedHeader *)calloc(1, sizeof(CompressedHeader));
    ch->common = common_metadata_create();
    common_metadata_set(ch->common, "instrument", fp[0]);
    common_metadata_set(ch->common, "run_id",     fp[1]);
    common_metadata_set(ch->common, "flowcell",   fp[2]);
    common_metadata_set(ch->common, "lane",       fp[3]);

    /* structure */
    size_t slen = strlen(fp[0]) + strlen(fp[1]) + strlen(fp[2]) + strlen(fp[3]) + 256;
    ch->structure = (char *)malloc(slen);
    snprintf(ch->structure, slen,
        "%s:%s:%s:%s:{REPEATING_1}:{REPEATING_2}:{REPEATING_3} "
        "{REPEATING_4}:{REPEATING_5}:{REPEATING_6}:{REPEATING_7}",
        fp[0], fp[1], fp[2], fp[3]);

    /* unique_id: tile:x:y:read:flag:qs:index — all colons, no space.
     * The space in the original header is encoded in the structure template. */
    size_t ulen = strlen(fp[4]) + strlen(fp[5]) + strlen(fp[6]) +
                  strlen(sp[0]) + strlen(sp[1]) + strlen(sp[2]) + strlen(sp[3]) + 16;
    ch->unique_id = (char *)malloc(ulen);
    snprintf(ch->unique_id, ulen, "%s:%s:%s:%s:%s:%s:%s",
             fp[4], fp[5], fp[6], sp[0], sp[1], sp[2], sp[3]);

    free_parts(fp, nf); free_parts(sp, ns);
    free(full);
    return ch;
}

/* -------------------------------------------------------------------------
 * parse_pacbio_hifi_header
 * Format: @movie/hole/ccs[/strand]
 * -------------------------------------------------------------------------*/
static CompressedHeader *parse_pacbio_hifi_header(const char *header)
{
    const char *h = (header[0] == '@') ? header + 1 : header;
    /* skip extra '@' */
    while (*h == '@') h++;
    char **parts = NULL;
    int n = split_str(h, "/", &parts);
    if (n < 3 || strcmp(parts[2], "ccs") != 0) { free_parts(parts, n); return NULL; }

    CompressedHeader *ch = (CompressedHeader *)calloc(1, sizeof(CompressedHeader));
    ch->common = common_metadata_create();
    common_metadata_set(ch->common, "movie",     parts[0]);
    common_metadata_set(ch->common, "read_type", "hifi");

    size_t mlen = strlen(parts[0]) + 64;
    if (n >= 4 && parts[3][0]) {
        ch->structure = (char *)malloc(mlen);
        snprintf(ch->structure, mlen, "%s/{REPEATING_1}/ccs/{REPEATING_2}", parts[0]);
        size_t ulen = strlen(parts[1]) + strlen(parts[3]) + 4;
        ch->unique_id = (char *)malloc(ulen);
        snprintf(ch->unique_id, ulen, "%s/%s", parts[1], parts[3]);
    } else {
        ch->structure = (char *)malloc(mlen);
        snprintf(ch->structure, mlen, "%s/{REPEATING_1}/ccs", parts[0]);
        ch->unique_id = strdup(parts[1]);
    }
    free_parts(parts, n);
    return ch;
}

/* -------------------------------------------------------------------------
 * parse_pacbio_subread_header / parse_pacbio_clr_header
 * Format: @movie/hole/start_end
 * -------------------------------------------------------------------------*/
static CompressedHeader *parse_pacbio_subread_or_clr_header(const char *header,
                                                              const char *read_type)
{
    const char *h = (header[0] == '@') ? header + 1 : header;
    while (*h == '@') h++;
    char **parts = NULL;
    int n = split_str(h, "/", &parts);
    if (n < 3) { free_parts(parts, n); return NULL; }

    /* parts[2] may be "start_end [RQ=...]" */
    char *coords = strdup(parts[2]);
    char *space_p = strchr(coords, ' ');
    if (space_p) *space_p = '\0';

    char **cpairs = NULL;
    int nc = split_str(coords, "_", &cpairs);
    if (nc < 2) { free(coords); free_parts(cpairs, nc); free_parts(parts, n); return NULL; }

    CompressedHeader *ch = (CompressedHeader *)calloc(1, sizeof(CompressedHeader));
    ch->common = common_metadata_create();
    common_metadata_set(ch->common, "movie",     parts[0]);
    common_metadata_set(ch->common, "read_type", read_type);

    size_t mlen = strlen(parts[0]) + 64;
    ch->structure = (char *)malloc(mlen);
    snprintf(ch->structure, mlen, "%s/{REPEATING_1}/{REPEATING_2}_{REPEATING_3}", parts[0]);

    size_t ulen = strlen(parts[1]) + strlen(cpairs[0]) + strlen(cpairs[1]) + 8;
    ch->unique_id = (char *)malloc(ulen);
    snprintf(ch->unique_id, ulen, "%s/%s_%s", parts[1], cpairs[0], cpairs[1]);

    free(coords); free_parts(cpairs, nc); free_parts(parts, n);
    return ch;
}

/* -------------------------------------------------------------------------
 * parse_ont_header
 * Format: @unique_id (entire header content is the unique id)
 * -------------------------------------------------------------------------*/
static CompressedHeader *parse_ont_header(const char *header)
{
    const char *h = (header[0] == '@') ? header + 1 : header;
    CompressedHeader *ch = (CompressedHeader *)calloc(1, sizeof(CompressedHeader));
    ch->common    = common_metadata_create();
    ch->structure = strdup("{REPEATING_1}");
    ch->unique_id = strdup(h);
    return ch;
}

/* -------------------------------------------------------------------------
 * parse_old_illumina_header
 * Format: @instrument:lane:tile:x:y#index/read_num
 * -------------------------------------------------------------------------*/
static CompressedHeader *parse_old_illumina_header(const char *header)
{
    const char *h = (header[0] == '@') ? header + 1 : header;
    /* split on '#' first */
    const char *hash = strchr(h, '#');
    if (!hash) return NULL;
    size_t pre_len = (size_t)(hash - h);
    char *pre = (char *)malloc(pre_len + 1);
    memcpy(pre, h, pre_len); pre[pre_len] = '\0';

    char **fp = NULL; int nf = split_str(pre, ":", &fp);
    if (nf < 5) { free(pre); free_parts(fp, nf); return NULL; }

    const char *post = hash + 1;
    const char *slash = strchr(post, '/');
    if (!slash) { free(pre); free_parts(fp, nf); return NULL; }
    size_t idx_len = (size_t)(slash - post);
    char *idx = (char *)malloc(idx_len + 1);
    memcpy(idx, post, idx_len); idx[idx_len] = '\0';
    const char *read_num = slash + 1;

    CompressedHeader *ch = (CompressedHeader *)calloc(1, sizeof(CompressedHeader));
    ch->common = common_metadata_create();
    common_metadata_set(ch->common, "instrument", fp[0]);
    common_metadata_set(ch->common, "lane",        fp[1]);

    size_t slen = strlen(fp[0]) + strlen(fp[1]) + 128;
    ch->structure = (char *)malloc(slen);
    snprintf(ch->structure, slen,
        "%s:%s:{REPEATING_1}:{REPEATING_2}:{REPEATING_3}#{REPEATING_4}/{REPEATING_5}",
        fp[0], fp[1]);

    size_t ulen = strlen(fp[2]) + strlen(fp[3]) + strlen(fp[4]) + strlen(idx) + strlen(read_num) + 16;
    ch->unique_id = (char *)malloc(ulen);
    snprintf(ch->unique_id, ulen, "%s:%s:%s#%s/%s", fp[2], fp[3], fp[4], idx, read_num);

    free(pre); free_parts(fp, nf); free(idx);
    return ch;
}

/* -------------------------------------------------------------------------
 * parse_sra_header
 * Format: @PREFIX_NUM.read_index spot [extra...]
 * -------------------------------------------------------------------------*/
static CompressedHeader *parse_sra_header(const char *header)
{
    const char *h = (header[0] == '@') ? header + 1 : header;
    /* split on space */
    char **sp = NULL; int ns = split_str(h, " ", &sp);
    if (ns < 2) { free_parts(sp, ns); return NULL; }

    /* sp[0] = PREFIX_NUM.read_index */
    const char *dot = strrchr(sp[0], '.');
    if (!dot) { free_parts(sp, ns); return NULL; }
    size_t prefix_len = (size_t)(dot - sp[0]);
    char *prefix_acc = (char *)malloc(prefix_len + 1);
    memcpy(prefix_acc, sp[0], prefix_len); prefix_acc[prefix_len] = '\0';
    const char *read_index = dot + 1;

    /* Collect extra fields, filtering out "length=..." */
    size_t extra_len = 0;
    for (int i = 2; i < ns; i++) {
        if (strncasecmp(sp[i], "length=", 7) != 0)
            extra_len += strlen(sp[i]) + 1;
    }
    char *extra = (char *)malloc(extra_len + 1); extra[0] = '\0';
    int has_length = 0;
    for (int i = 1; i < ns; i++) {
        if (strncasecmp(sp[i], "length=", 7) == 0) { has_length = 1; continue; }
        if (i > 2) strcat(extra, " ");
        if (i >= 2) strcat(extra, sp[i]);
    }

    CompressedHeader *ch = (CompressedHeader *)calloc(1, sizeof(CompressedHeader));
    ch->common = common_metadata_create();
    common_metadata_set(ch->common, "prefix",    prefix_acc);
    common_metadata_set(ch->common, "accession", prefix_acc); /* e.g. "SRR12345" */
    if (has_length) common_metadata_set(ch->common, "has_length", "1");

    size_t slen = strlen(prefix_acc) + 128;
    if (extra_len > 0) {
        ch->structure = (char *)malloc(slen);
        snprintf(ch->structure, slen,
            "%s.{REPEATING_1} {REPEATING_2} {REPEATING_3}", prefix_acc);
        size_t ulen = strlen(read_index) + strlen(sp[1]) + extra_len + 8;
        ch->unique_id = (char *)malloc(ulen);
        snprintf(ch->unique_id, ulen, "%s %s %s", read_index, sp[1], extra);
    } else {
        ch->structure = (char *)malloc(slen);
        snprintf(ch->structure, slen, "%s.{REPEATING_1} {REPEATING_2}", prefix_acc);
        size_t ulen = strlen(read_index) + strlen(sp[1]) + 4;
        ch->unique_id = (char *)malloc(ulen);
        snprintf(ch->unique_id, ulen, "%s %s", read_index, sp[1]);
    }

    free(prefix_acc); free(extra); free_parts(sp, ns);
    return ch;
}

/* -------------------------------------------------------------------------
 * parse_pacbio_hifi_sra_header
 * Format: @ACC.spot movie/hole/ccs [extra]
 * -------------------------------------------------------------------------*/
static CompressedHeader *parse_pacbio_hifi_sra_header(const char *header)
{
    const char *h = (header[0] == '@') ? header + 1 : header;
    char **sp = NULL; int ns = split_str(h, " ", &sp);
    if (ns < 2) { free_parts(sp, ns); return NULL; }

    /* sp[0] = ACC.spot */
    const char *dot = strchr(sp[0], '.');
    char *accession  = dot ? (char *)strndup(sp[0], (size_t)(dot - sp[0])) : strdup(sp[0]);
    const char *spot = dot ? dot + 1 : sp[0];

    /* sp[1] = movie/hole/ccs */
    char **pp = NULL; int np = split_str(sp[1], "/", &pp);
    if (np < 3) { free(accession); free_parts(pp, np); free_parts(sp, ns); return NULL; }
    const char *movie = pp[0];
    const char *hole  = pp[1];

    int has_length = 0;
    size_t extra_len = 0;
    for (int i = 2; i < ns; i++)
        if (strncasecmp(sp[i], "length=", 7) == 0) has_length = 1;
        else extra_len += strlen(sp[i]) + 1;
    char *extra = (char *)malloc(extra_len + 1); extra[0] = '\0';
    for (int i = 2; i < ns; i++) {
        if (strncasecmp(sp[i], "length=", 7) == 0) continue;
        if (extra[0]) strcat(extra, " ");
        strcat(extra, sp[i]);
    }

    CompressedHeader *ch = (CompressedHeader *)calloc(1, sizeof(CompressedHeader));
    ch->common = common_metadata_create();
    common_metadata_set(ch->common, "sra",   accession);
    common_metadata_set(ch->common, "movie", movie);
    if (has_length) common_metadata_set(ch->common, "has_length", "1");

    size_t slen = strlen(accession) + strlen(movie) + 128;
    if (extra_len > 0) {
        ch->structure = (char *)malloc(slen);
        snprintf(ch->structure, slen,
            "%s.{REPEATING_1} %s/{REPEATING_2}/ccs {REPEATING_3}", accession, movie);
        size_t ulen = strlen(spot) + strlen(hole) + extra_len + 16;
        ch->unique_id = (char *)malloc(ulen);
        snprintf(ch->unique_id, ulen, "%s %s/ccs %s", spot, hole, extra);
    } else {
        ch->structure = (char *)malloc(slen);
        snprintf(ch->structure, slen,
            "%s.{REPEATING_1} %s/{REPEATING_2}/ccs", accession, movie);
        size_t ulen = strlen(spot) + strlen(hole) + 16;
        ch->unique_id = (char *)malloc(ulen);
        snprintf(ch->unique_id, ulen, "%s %s/ccs", spot, hole);
    }

    free(accession); free(extra); free_parts(pp, np); free_parts(sp, ns);
    return ch;
}

/* -------------------------------------------------------------------------
 * parse_pacbio_clr_sra_header
 * Format: @ACC.spot movie/hole/start_end [extra]
 * -------------------------------------------------------------------------*/
static CompressedHeader *parse_pacbio_clr_sra_header(const char *header)
{
    const char *h = (header[0] == '@') ? header + 1 : header;
    char **sp = NULL; int ns = split_str(h, " ", &sp);
    if (ns < 2) { free_parts(sp, ns); return NULL; }

    const char *dot = strchr(sp[0], '.');
    char *accession  = dot ? (char *)strndup(sp[0], (size_t)(dot - sp[0])) : strdup(sp[0]);
    const char *spot = dot ? dot + 1 : sp[0];

    char **pp = NULL; int np = split_str(sp[1], "/", &pp);
    if (np < 3) { free(accession); free_parts(pp, np); free_parts(sp, ns); return NULL; }
    const char *movie = pp[0];
    const char *hole  = pp[1];

    char **cpairs = NULL; int nc = split_str(pp[2], "_", &cpairs);
    if (nc < 2) { free(accession); free_parts(cpairs, nc); free_parts(pp, np); free_parts(sp, ns); return NULL; }
    const char *start_pos = cpairs[0];
    const char *end_pos   = cpairs[1];

    int has_length = 0;
    size_t extra_len = 0;
    for (int i = 2; i < ns; i++)
        if (strncasecmp(sp[i], "length=", 7) == 0) has_length = 1;
        else extra_len += strlen(sp[i]) + 1;
    char *extra = (char *)malloc(extra_len + 1); extra[0] = '\0';
    for (int i = 2; i < ns; i++) {
        if (strncasecmp(sp[i], "length=", 7) == 0) continue;
        if (extra[0]) strcat(extra, " ");
        strcat(extra, sp[i]);
    }

    CompressedHeader *ch = (CompressedHeader *)calloc(1, sizeof(CompressedHeader));
    ch->common = common_metadata_create();
    common_metadata_set(ch->common, "sra",   accession);
    common_metadata_set(ch->common, "movie", movie);
    if (has_length) common_metadata_set(ch->common, "has_length", "1");

    size_t slen = strlen(accession) + strlen(movie) + 128;
    if (extra_len > 0) {
        ch->structure = (char *)malloc(slen);
        snprintf(ch->structure, slen,
            "%s.{REPEATING_1} %s/{REPEATING_2}/{REPEATING_3}_{REPEATING_4} {REPEATING_5}",
            accession, movie);
        size_t ulen = strlen(spot)+strlen(hole)+strlen(start_pos)+strlen(end_pos)+extra_len+16;
        ch->unique_id = (char *)malloc(ulen);
        snprintf(ch->unique_id, ulen, "%s %s/%s_%s %s", spot, hole, start_pos, end_pos, extra);
    } else {
        ch->structure = (char *)malloc(slen);
        snprintf(ch->structure, slen,
            "%s.{REPEATING_1} %s/{REPEATING_2}/{REPEATING_3}_{REPEATING_4}", accession, movie);
        size_t ulen = strlen(spot)+strlen(hole)+strlen(start_pos)+strlen(end_pos)+16;
        ch->unique_id = (char *)malloc(ulen);
        snprintf(ch->unique_id, ulen, "%s %s/%s_%s", spot, hole, start_pos, end_pos);
    }

    free(accession); free(extra); free_parts(cpairs, nc); free_parts(pp, np); free_parts(sp, ns);
    return ch;
}

/* -------------------------------------------------------------------------
 * parse_ont_sra_header
 * Format: @ACC.read_index [rest...] (length= filtered)
 * -------------------------------------------------------------------------*/
static CompressedHeader *parse_ont_sra_header(const char *header)
{
    const char *h = (header[0] == '@') ? header + 1 : header;
    char **sp = NULL; int ns = split_str(h, " ", &sp);
    if (ns < 2) { free_parts(sp, ns); return NULL; }

    /* sp[0] = ACC.read_index */
    const char *dot = strchr(sp[0], '.');
    char *accession  = dot ? (char *)strndup(sp[0], (size_t)(dot - sp[0])) : strdup(sp[0]);
    const char *read_index = dot ? dot + 1 : sp[0];

    /* Filter length= fields */
    size_t rest_len = 0;
    for (int i = 1; i < ns; i++)
        if (strncasecmp(sp[i], "length=", 7) != 0) rest_len += strlen(sp[i]) + 1;
    char *rest = (char *)malloc(rest_len + 1); rest[0] = '\0';
    for (int i = 1; i < ns; i++) {
        if (strncasecmp(sp[i], "length=", 7) == 0) continue;
        if (rest[0]) strcat(rest, " ");
        strcat(rest, sp[i]);
    }

    CompressedHeader *ch = (CompressedHeader *)calloc(1, sizeof(CompressedHeader));
    ch->common = common_metadata_create();
    common_metadata_set(ch->common, "sra",        accession);
    common_metadata_set(ch->common, "has_length", "1");

    size_t slen = strlen(accession) + 32;
    ch->structure = (char *)malloc(slen);
    snprintf(ch->structure, slen, "%s.{REPEATING_1}", accession);

    size_t ulen = strlen(read_index) + rest_len + 4;
    ch->unique_id = (char *)malloc(ulen);
    snprintf(ch->unique_id, ulen, "%s %s", read_index, rest);

    free(accession); free(rest); free_parts(sp, ns);
    return ch;
}

/* -------------------------------------------------------------------------
 * parse_illumina_sra_header
 * Format: @ACC.spot[/1|/2] instrument:run_id:flowcell:lane:tile:x:y [extra]
 * -------------------------------------------------------------------------*/
static CompressedHeader *parse_illumina_sra_header(const char *header)
{
    const char *h = (header[0] == '@') ? header + 1 : header;
    char **sp = NULL; int ns = split_str(h, " ", &sp);
    if (ns < 2) { free_parts(sp, ns); return NULL; }

    /* sp[0] = ACC.spot or ACC.spot/1 */
    char *sra_part = strdup(sp[0]);
    /* strip /1 or /2 */
    char *slash = strrchr(sra_part, '/');
    if (slash && (slash[1] == '1' || slash[1] == '2')) *slash = '\0';

    const char *dot = strchr(sra_part, '.');
    char *accession  = dot ? (char *)strndup(sra_part, (size_t)(dot - sra_part)) : strdup(sra_part);
    const char *spot = dot ? dot + 1 : sra_part;

    /* sp[1] = illumina coords */
    char **cp = NULL; int nc = split_str(sp[1], ":", &cp);
    if (nc < 7) {
        free(sra_part); free(accession); free_parts(cp, nc); free_parts(sp, ns); return NULL;
    }
    const char *instrument = cp[0];
    const char *run_id     = cp[1];
    const char *flowcell   = cp[2];
    const char *lane       = cp[3];
    const char *tile       = cp[4];
    const char *x_pos      = cp[5];
    const char *y_pos      = cp[6];

    int has_length = 0;
    size_t extra_len = 0;
    for (int i = 2; i < ns; i++)
        if (strncasecmp(sp[i], "length=", 7) == 0) has_length = 1;
        else extra_len += strlen(sp[i]) + 1;
    char *extra = (char *)malloc(extra_len + 1); extra[0] = '\0';
    for (int i = 2; i < ns; i++) {
        if (strncasecmp(sp[i], "length=", 7) == 0) continue;
        if (extra[0]) strcat(extra, " ");
        strcat(extra, sp[i]);
    }

    CompressedHeader *ch = (CompressedHeader *)calloc(1, sizeof(CompressedHeader));
    ch->common = common_metadata_create();
    common_metadata_set(ch->common, "sra",        accession);
    common_metadata_set(ch->common, "instrument", instrument);
    common_metadata_set(ch->common, "run_id",     run_id);
    common_metadata_set(ch->common, "flowcell",   flowcell);
    common_metadata_set(ch->common, "lane",       lane);
    if (has_length) common_metadata_set(ch->common, "has_length", "1");

    size_t slen = strlen(accession)+strlen(instrument)+strlen(run_id)+strlen(flowcell)+strlen(lane)+128;
    if (extra_len > 0) {
        ch->structure = (char *)malloc(slen);
        snprintf(ch->structure, slen,
            "%s.{REPEATING_1} %s:%s:%s:%s:{REPEATING_2}:{REPEATING_3}:{REPEATING_4} {REPEATING_5}",
            accession, instrument, run_id, flowcell, lane);
        size_t ulen = strlen(spot)+strlen(tile)+strlen(x_pos)+strlen(y_pos)+extra_len+16;
        ch->unique_id = (char *)malloc(ulen);
        snprintf(ch->unique_id, ulen, "%s %s:%s:%s %s", spot, tile, x_pos, y_pos, extra);
    } else {
        ch->structure = (char *)malloc(slen);
        snprintf(ch->structure, slen,
            "%s.{REPEATING_1} %s:%s:%s:%s:{REPEATING_2}:{REPEATING_3}:{REPEATING_4}",
            accession, instrument, run_id, flowcell, lane);
        size_t ulen = strlen(spot)+strlen(tile)+strlen(x_pos)+strlen(y_pos)+16;
        ch->unique_id = (char *)malloc(ulen);
        snprintf(ch->unique_id, ulen, "%s %s:%s:%s", spot, tile, x_pos, y_pos);
    }

    free(sra_part); free(accession); free(extra); free_parts(cp, nc); free_parts(sp, ns);
    return ch;
}

/* -------------------------------------------------------------------------
 * compress_header
 * -------------------------------------------------------------------------*/
CompressedHeader *compress_header(const char *header, const char *sequencer_type)
{
    if (strcmp(sequencer_type, "illumina")       == 0) return parse_illumina_header(header);
    if (strcmp(sequencer_type, "old_illumina")   == 0) return parse_old_illumina_header(header);
    if (strcmp(sequencer_type, "pacbio_hifi")    == 0) return parse_pacbio_hifi_header(header);
    if (strcmp(sequencer_type, "pacbio_clr")     == 0) return parse_pacbio_subread_or_clr_header(header, "clr");
    if (strcmp(sequencer_type, "pacbio_subread") == 0) return parse_pacbio_subread_or_clr_header(header, "subread");
    if (strcmp(sequencer_type, "ont")            == 0) return parse_ont_header(header);
    if (strcmp(sequencer_type, "sra")            == 0) return parse_sra_header(header);
    if (strcmp(sequencer_type, "pacbio_hifi_sra")== 0) return parse_pacbio_hifi_sra_header(header);
    if (strcmp(sequencer_type, "pacbio_clr_sra") == 0) return parse_pacbio_clr_sra_header(header);
    if (strcmp(sequencer_type, "ont_sra")        == 0) return parse_ont_sra_header(header);
    if (strcmp(sequencer_type, "illumina_sra")   == 0) return parse_illumina_sra_header(header);

    /* fallback: return as-is */
    CompressedHeader *ch = (CompressedHeader *)calloc(1, sizeof(CompressedHeader));
    ch->common    = common_metadata_create();
    ch->unique_id = strdup(header);
    ch->structure = strdup("");
    return ch;
}

/* -------------------------------------------------------------------------
 * detect_delimiter
 * -------------------------------------------------------------------------*/
static const char *detect_delimiter(const char **headers, int n)
{
    /* If any header has '=', it's likely ONT (key=val pairs) */
    for (int i = 0; i < (n < 5 ? n : 5); i++)
        if (strchr(headers[i], '=')) return " ";
    /* Count most common delimiter */
    int cnt_colon = 0, cnt_slash = 0, cnt_dot = 0, cnt_space = 0;
    for (int i = 0; i < n; i++) {
        const char *h = headers[i];
        for (; *h; h++) {
            switch(*h) {
            case ':': cnt_colon++; break;
            case '/': cnt_slash++; break;
            case '.': cnt_dot++;   break;
            case ' ': cnt_space++; break;
            }
        }
    }
    int best = cnt_colon;
    const char *delim = ":";
    if (cnt_slash > best) { best = cnt_slash; delim = "/"; }
    if (cnt_dot   > best) { best = cnt_dot;   delim = "."; }
    if (cnt_space > best) {                   delim = " "; }
    return delim;
}

/* -------------------------------------------------------------------------
 * analyze_headers_for_pattern
 * -------------------------------------------------------------------------*/
CommonMetadata *analyze_headers_for_pattern(const char **headers, int n_headers,
                                             int sample_size,
                                             char **structure_out,
                                             char **delimiter_out)
{
    *structure_out = NULL;
    *delimiter_out = NULL;
    if (!headers || n_headers <= 0 || sample_size <= 0) return NULL;

    int nsample = n_headers < sample_size ? n_headers : sample_size;
    if (nsample <= 0) return NULL;          /* proven > 0 for the allocations below */
    size_t ns = (size_t)nsample;            /* non-negative size for malloc/calloc */
    const char *delim = detect_delimiter(headers, nsample);

    /* Split all sample headers */
    char ***split = (char ***)malloc(ns * sizeof(char **));
    int   *counts = (int *)calloc(ns, sizeof(int));
    for (int i = 0; i < nsample; i++)
        counts[i] = split_str(headers[i], delim, &split[i]);

    /* Check for secondary dot delimiter when primary is space and first field has '.' */
    int secondary_dot = 0;
    if (strcmp(delim, " ") == 0 && counts[0] > 0 && strchr(split[0][0], '.')) {
        secondary_dot = 1;
        /* Re-split: expand first field by '.' */
        for (int i = 0; i < nsample; i++) {
            char **old = split[i];
            int oc = counts[i];
            char **extra = NULL;
            int ne = split_str(old[0], ".", &extra);
            int total = ne + oc - 1;
            char **newsp = (char **)malloc(total * sizeof(char *));
            for (int j = 0; j < ne; j++) newsp[j] = strdup(extra[j]);
            for (int j = 1; j < oc; j++) newsp[ne + j - 1] = strdup(old[j]);
            free_parts(extra, ne);
            free_parts(old, oc);
            split[i] = newsp;
            counts[i] = total;
        }
    }

    int num_fields = counts[0];
    /* Verify all splits have the same number of fields */
    for (int i = 1; i < nsample; i++) {
        if (counts[i] != num_fields) {
            for (int j = 0; j < nsample; j++) free_parts(split[j], counts[j]);
            free(split); free(counts);
            return NULL;
        }
    }

    /* Compute variance per field */
    char **structure_parts = (char **)malloc(num_fields * sizeof(char *));
    CommonMetadata *common = common_metadata_create();
    int repeating_counter = 1;

    for (int pos = 0; pos < num_fields; pos++) {
        /* Count unique values */
        const char *first_val = split[0][pos];
        int all_same = 1;
        for (int i = 1; i < nsample; i++)
            if (strcmp(split[i][pos], first_val) != 0) { all_same = 0; break; }

        if (all_same) {
            char key[32]; snprintf(key, sizeof(key), "field_%d", pos);
            common_metadata_set(common, key, first_val);
            structure_parts[pos] = strdup(first_val);
        } else {
            char ph[32]; snprintf(ph, sizeof(ph), "{REPEATING_%d}", repeating_counter++);
            structure_parts[pos] = strdup(ph);
        }
    }

    /* Build structure string */
    size_t total_len = 0;
    for (int i = 0; i < num_fields; i++) total_len += strlen(structure_parts[i]) + 2;
    char *structure = (char *)malloc(total_len + 1);
    structure[0] = '\0';

    if (secondary_dot) {
        /* first field uses '.', rest use space */
        if (num_fields > 0) {
            strcpy(structure, structure_parts[0]);
            if (num_fields > 1) {
                strcat(structure, ".");
                for (int i = 1; i < num_fields; i++) {
                    if (i > 1) strcat(structure, " ");
                    strcat(structure, structure_parts[i]);
                }
            }
        }
    } else {
        for (int i = 0; i < num_fields; i++) {
            if (i > 0) strcat(structure, delim);
            strcat(structure, structure_parts[i]);
        }
    }

    *structure_out = structure;
    *delimiter_out = strdup(delim);

    for (int i = 0; i < num_fields; i++) free(structure_parts[i]);
    free(structure_parts);
    for (int i = 0; i < nsample; i++) free_parts(split[i], counts[i]);
    free(split); free(counts);
    return common;
}

/* -------------------------------------------------------------------------
 * adaptive_compress_header
 * -------------------------------------------------------------------------*/
CompressedHeader *adaptive_compress_header(const char *header,
                                            const char *structure,
                                            const char *delimiter,
                                            const CommonMetadata *common_metadata)
{
    if (!structure || !delimiter) {
        CompressedHeader *ch = (CompressedHeader *)calloc(1, sizeof(CompressedHeader));
        ch->common    = common_metadata_create();
        ch->unique_id = strdup(header);
        ch->structure = strdup("");
        return ch;
    }

    /* extract_unique_id_from_header */
    const char *h = (header[0] == '@') ? header + 1 : header;

    char **all_parts      = NULL;
    char **structure_parts = NULL;
    int n_all = 0, n_struct = 0;

    /* Handle secondary dot delimiter */
    if (strcmp(delimiter, " ") == 0) {
        char **struct_sp = NULL; int nss = split_str(structure, " ", &struct_sp);
        int has_dot_in_first = (nss > 0 && strchr(struct_sp[0], '.') != NULL);
        free_parts(struct_sp, nss);

        if (has_dot_in_first) {
            char **hp = NULL; int nhp = split_str(h, " ", &hp);
            if (nhp > 0 && strchr(hp[0], '.')) {
                char **fp = NULL; int nfp = split_str(hp[0], ".", &fp);
                all_parts = (char **)malloc((nfp + nhp) * sizeof(char *));
                for (int i = 0; i < nfp; i++) all_parts[n_all++] = strdup(fp[i]);
                for (int i = 1; i < nhp; i++) all_parts[n_all++] = strdup(hp[i]);
                free_parts(fp, nfp); free_parts(hp, nhp);
            } else {
                n_all = nhp; all_parts = hp; hp = NULL;
                if (hp) free_parts(hp, nhp);
            }
            /* structure parts: replace '.' with ' ' then split */
            char *struct_temp = (char *)malloc(strlen(structure) * 2 + 2);
            strcpy(struct_temp, structure);
            for (char *p = struct_temp; *p; p++) if (*p == '.') *p = ' ';
            n_struct = split_str(struct_temp, " ", &structure_parts);
            free(struct_temp);
        } else {
            n_all    = split_str(h, delimiter, &all_parts);
            n_struct = split_str(structure, delimiter, &structure_parts);
        }
    } else {
        n_all    = split_str(h, delimiter, &all_parts);
        n_struct = split_str(structure, delimiter, &structure_parts);
    }

    if (n_all != n_struct) {
        /* fallback: return full header as unique_id */
        free_parts(all_parts, n_all);
        free_parts(structure_parts, n_struct);
        CompressedHeader *ch = (CompressedHeader *)calloc(1, sizeof(CompressedHeader));
        ch->common    = common_metadata ? (CommonMetadata *)common_metadata : common_metadata_create();
        ch->unique_id = strdup(h);
        ch->structure = strdup(structure);
        return ch;
    }

    /* Collect unique parts */
    size_t uid_len = 0;
    for (int i = 0; i < n_struct; i++)
        if (strncmp(structure_parts[i], "{REPEATING_", 11) == 0)
            uid_len += strlen(all_parts[i]) + 2;
    char *unique_id = (char *)malloc(uid_len + 2);
    unique_id[0] = '\0';
    int first = 1;
    for (int i = 0; i < n_struct; i++) {
        if (strncmp(structure_parts[i], "{REPEATING_", 11) == 0) {
            if (!first) strcat(unique_id, delimiter);
            strcat(unique_id, all_parts[i]);
            first = 0;
        }
    }

    CompressedHeader *ch = (CompressedHeader *)calloc(1, sizeof(CompressedHeader));
    ch->common    = common_metadata_create();
    ch->unique_id = unique_id;
    ch->structure = strdup(structure);

    free_parts(all_parts, n_all);
    free_parts(structure_parts, n_struct);
    return ch;
}
