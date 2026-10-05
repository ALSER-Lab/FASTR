#include <zlib.h>
#include <stdio.h>
#include "kseq_FASTR.h"
#include <stdint.h>
KSEQ_FASTR_INIT(gzFile, gzread)

int main(int argc, char *argv[])
{
	gzFile fp;
	kseq_t *seq;
	long long r, n = 0, slen = 0;


	if (argc == 1) {
		printf("Usage: fqcnt <in.fq.gz>");
		return 0;
	}
	fp = gzopen(argv[1], "r");
	seq = fastr_init(fp);

	// past the 18 header lines before starting the loop.
    kseq_fastr_skip_header(seq);
	while ((r = fastr_read(seq)) >= 0) {
		/*
		printf("OLD: \n%s\n", seq->seq.s);
		for (int i = 0; i < seq->seq.l; ++i) {
			// Direct index lookup:
			seq->seq.s[i] = map_table[(uint8_t)seq->seq.s[i]];
		}
		printf("NEW: %s\n", seq->seq.s);
		*/
		++n;
		slen += seq->seq.l;
	}

	printf("%lld\t%lld\n", n, slen);
	if (r != -1) fprintf(stderr, "ERROR: malformated FASTX\n");
	fastr_destroy(seq);
	gzclose(fp);
	return 0;
}
