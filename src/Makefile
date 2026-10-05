CC      = gcc
# Architecture / optimisation flags shared by compile and link. Keeping them in
# one place means the LTO link (where final codegen happens) uses the same ISA
# and tuning as the per-file compiles.
ARCHFLAGS = -march=x86-64-v3 -mtune=generic
# -MMD -MP: emit per-object .d files so header edits trigger correct rebuilds.
# -flto=auto: parallelise the link-time-optimisation codegen across cores.
CFLAGS  = -O3 $(ARCHFLAGS) -funroll-loops -fomit-frame-pointer -flto=auto \
          -MMD -MP -Wall -Wextra -std=c11 -D_GNU_SOURCE -D_FILE_OFFSET_BITS=64
LDFLAGS = -flto=auto -O3 $(ARCHFLAGS) -lm -lpthread

# ---- Source groups ----
COMMON_SRCS = data_structures.c ordered_pool.c

ENCODER_SRCS = \
	toFASTR.c \
	toFASTR_chunk_processor.c \
	toFASTR_fastq_parser.c \
	toFASTR_fastr_writer.c \
	toFASTR_header_compression.c \
	toFASTR_quality_processing.c \
	toFASTQ_quality_reconstruction.c \
	$(COMMON_SRCS)

DECODER_SRCS = \
	toFASTQ.c \
	toFASTQ_reconstruction_worker.c \
	toFASTQ_base_mapping.c \
	toFASTQ_header_indexing.c \
	toFASTQ_header_reconstruction.c \
	toFASTQ_metadata_parser.c \
	toFASTQ_quality_reconstruction.c \
	toFASTR_quality_processing.c \
	$(COMMON_SRCS)


# ---- Object groups ----
ENCODER_OBJS = $(ENCODER_SRCS:.c=.o)
DECODER_OBJS = $(DECODER_SRCS:.c=.o)

# ---- Targets ----
.PHONY: all clean test help

all: toFASTR toFASTQ gzip2

toFASTR: $(ENCODER_OBJS)
	$(CC) -o $@ $^ $(LDFLAGS) -lz

toFASTQ: $(DECODER_OBJS)
	$(CC) -o $@ $^ $(LDFLAGS) -lz

gzip2: gzip2.c
	$(CC) $(CFLAGS) -o $@ $< -lz $(LDFLAGS)

%.o: %.c
	$(CC) $(CFLAGS) -c -o $@ $<

# Auto-generated header dependencies (.d files produced by -MMD -MP). Pulls in
# rules like `foo.o: foo.c bar.h ...` so editing any header rebuilds exactly the
# objects that include it — no more stale binaries after a header change.
-include $(ENCODER_OBJS:.o=.d) $(DECODER_OBJS:.o=.d) gzip2.d

clean:
	rm -f *.o *.d toFASTR toFASTQ gzip2 toFASTR.exe toFASTQ.exe

# ---- Quick verification test ----
# Usage: make test SEQ=illumina LUT=../luts/lut_illumina.txt
SEQ  ?= illumina
LUT  ?= ../luts/dummy_lut.txt
DATA ?= ../data

test: all
	@echo "=== Compressing $(SEQ) ==="
	./toFASTR $(DATA)/$(SEQ).fastq /tmp/$(SEQ)_test.fastr \
		--mode 2 --seq_type $(SEQ) --qual_lookup $(LUT)
	@echo "=== Decompressing ==="
	./toFASTQ /tmp/$(SEQ)_test.fastr /tmp/$(SEQ)_recon.fastq \
		--qual_lookup $(LUT)
	@echo "=== Verifying (no output = PASS) ==="
	@diff $(DATA)/$(SEQ).fastq /tmp/$(SEQ)_recon.fastq && \
		echo "PASS: $(SEQ) round-trip correct" || echo "FAIL: $(SEQ) mismatch"

test-all: all
	@for seq in illumina ont pacbio_hifi pacbio_clr; do \
		lut=../luts/dummy_lut.txt; \
		echo "--- $$seq ---"; \
		./toFASTR $(DATA)/$$seq.fastq /tmp/$$seq.fastr --mode 2 --seq_type $$seq --qual_lookup $$lut; \
		./toFASTQ /tmp/$$seq.fastr /tmp/$$seq_recon.fastq --qual_lookup $$lut; \
		diff $(DATA)/$$seq.fastq /tmp/$${seq}_recon.fastq && echo "PASS: $$seq" || echo "FAIL: $$seq"; \
	done

help:
	@echo ""
	@echo "FASTR C Implementation"
	@echo "======================"
	@echo "Build:      make all"
	@echo "Test:       make test [SEQ=illumina] [LUT=../luts/lut_illumina.txt]"
	@echo "Test all:   make test-all"
	@echo "Clean:      make clean"
	@echo ""
	@echo "Compress:   ./toFASTR input.fastq out.fastr --mode 2 --seq_type illumina --qual_lookup ../luts/lut_illumina.txt"
	@echo "Decompress: ./toFASTQ out.fastr recon.fastq --qual_lookup ../luts/lut_illumina.txt"
	@echo ""
	@echo "LUT files in ../luts/:"
	@echo "  dummy_lut.txt      - identity/baseline (any sequencer)"
	@echo "  lut_illumina.txt   - Illumina / PacBio HiFi (Q35-Q42)"
	@echo "  lut_ont.txt        - ONT (Q0-Q41, logarithmic)"
	@echo "  lut_pacbio_clr.txt - PacBio CLR (Q0-Q34, linear)"
