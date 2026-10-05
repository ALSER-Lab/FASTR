#ifndef AC_KSEQ_FASTR_H
#define AC_KSEQ_FASTR_H

#include <string.h>
#include <stdlib.h>

#define __KS_TYPE(type_t) \
	typedef struct __kstream_t { \
		unsigned char *buf; \
		int begin, end, is_eof; \
		type_t f; \
	} kstream_t;

#define __KS_BASIC(type_t, __bufsize) \
	static inline kstream_t *ks_init(type_t f) { \
		kstream_t *ks = (kstream_t*)calloc(1, sizeof(kstream_t)); \
		ks->f = f; ks->buf = (unsigned char*)malloc(__bufsize); \
		return ks; \
	} \
	static inline void ks_destroy(kstream_t *ks) { \
		if (ks) { free(ks->buf); free(ks); } \
	}

#ifndef KSTRING_T
#define KSTRING_T kstring_t
typedef struct __kstring_t { size_t l, m; char *s; } kstring_t;
#endif

#ifndef kroundup32
#define kroundup32(x) (--(x), (x)|=(x)>>1, (x)|=(x)>>2, (x)|=(x)>>4, (x)|=(x)>>8, (x)|=(x)>>16, ++(x))
#endif

/* High-speed line extraction using memchr */
#define __KS_GETLINE(__read, __bufsize) \
	static int ks_getline(kstream_t *ks, kstring_t *str) \
	{ \
		str->l = 0; \
		for (;;) { \
			if (ks->begin >= ks->end) { \
				if (ks->is_eof) break; \
				ks->begin = 0; \
				ks->end = __read(ks->f, ks->buf, __bufsize); \
				if (ks->end <= 0) { ks->is_eof = 1; break; } \
			} \
			unsigned char *sep = (unsigned char*)memchr(ks->buf + ks->begin, '\n', ks->end - ks->begin); \
			int i = (sep != 0) ? (int)(sep - ks->buf) : ks->end; \
			int len = i - ks->begin; \
			if (str->m - str->l < (size_t)len + 1) { \
				str->m = str->l + len + 1; \
				kroundup32(str->m); \
				str->s = (char*)realloc(str->s, str->m); \
			} \
			memcpy(str->s + str->l, ks->buf + ks->begin, len); \
			str->l += len; \
			ks->begin = i + 1; \
			if (sep != 0) break; \
		} \
		if (str->l == 0 && ks->is_eof) return -1; \
		if (str->s) str->s[str->l] = '\0'; \
		return (int)str->l; \
	}

#define __KSEQ_TYPE(type_t) \
	typedef struct { \
		kstring_t name, seq; \
		kstream_t *f; \
	} kseq_t;

/* Skip the 18-line FASTR header */
#define __KSEQ_FASTR_SKIP(SCOPE) \
	SCOPE void kseq_fastr_skip_header(kseq_t *seq) { \
		kstring_t dummy = {0, 0, 0}; \
		for (int i = 0; i < 18; ++i) { \
			ks_getline(seq->f, &dummy); \
		} \
		if (dummy.s) free(dummy.s); \
	}

/* Simplified 2-line record reader (Header then Sequence) */
#define __KSEQ_READ(SCOPE) \
	SCOPE int fastr_read(kseq_t *seq) \
	{ \
		int r = ks_getline(seq->f, &seq->name); \
		if (r < 0) return r; \
		return ks_getline(seq->f, &seq->seq); \
	}

#define KSEQ_FASTR_INIT(type_t, __read) \
	__KS_TYPE(type_t) \
	__KS_BASIC(type_t, 65536) \
	__KS_GETLINE(__read, 65536) \
	__KSEQ_TYPE(type_t) \
	static kseq_t *fastr_init(type_t fd) { \
		kseq_t *s = (kseq_t*)calloc(1, sizeof(kseq_t)); \
		s->f = ks_init(fd); return s; \
	} \
	static void fastr_destroy(kseq_t *ks) { \
		if (!ks) return; \
		free(ks->name.s); free(ks->seq.s); ks_destroy(ks->f); free(ks); \
	} \
	__KSEQ_FASTR_SKIP(static) \
	__KSEQ_READ(static)

#endif
