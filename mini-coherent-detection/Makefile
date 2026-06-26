# Mini-Coherent-Detection Makefile
# Coherent optical receiver DSP library
#
# Reference: Kikuchi (2016), Agrawal (2021), Savory (2008)

CC       := gcc
CFLAGS   := -Wall -Wextra -std=c11 -O2 -g
LDFLAGS  := -lm
AR       := ar
ARFLAGS  := rcs

INCDIR   := include
SRCDIR   := src
TESTDIR  := tests
EXAMDIR  := examples
BENCHDIR := benches
BUILDDIR := build
LIBDIR   := build/lib

# Library sources (all .c files in src/)
LIB_SRCS := $(wildcard $(SRCDIR)/*.c)
LIB_OBJS := $(patsubst $(SRCDIR)/%.c,$(BUILDDIR)/%.o,$(LIB_SRCS))
LIB_NAME := libcoherent.a

# Test sources
TEST_SRCS := $(wildcard $(TESTDIR)/*.c)
TEST_BINS := $(patsubst $(TESTDIR)/%.c,$(BUILDDIR)/test_%,$(TEST_SRCS))

# Example sources
EXAM_SRCS := $(wildcard $(EXAMDIR)/*.c)
EXAM_BINS := $(patsubst $(EXAMDIR)/%.c,$(BUILDDIR)/example_%,$(EXAM_SRCS))

# Bench sources
BENCH_SRCS := $(wildcard $(BENCHDIR)/*.c)
BENCH_BINS := $(patsubst $(BENCHDIR)/%.c,$(BUILDDIR)/bench_%,$(BENCH_SRCS))

.PHONY: all clean test examples lib dirs

all: dirs lib test examples

dirs:
	@mkdir -p $(BUILDDIR) $(LIBDIR)

# Static library
lib: dirs $(LIBDIR)/$(LIB_NAME)

$(LIBDIR)/$(LIB_NAME): $(LIB_OBJS)
	$(AR) $(ARFLAGS) $@ $^

$(BUILDDIR)/%.o: $(SRCDIR)/%.c $(INCDIR)/*.h
	$(CC) $(CFLAGS) -I$(INCDIR) -c $< -o $@

# Test binaries
$(BUILDDIR)/test_%: $(TESTDIR)/%.c $(LIBDIR)/$(LIB_NAME)
	$(CC) $(CFLAGS) -I$(INCDIR) $< -L$(LIBDIR) -lcoherent $(LDFLAGS) -o $@

# Example binaries
$(BUILDDIR)/example_%: $(EXAMDIR)/%.c $(LIBDIR)/$(LIB_NAME)
	$(CC) $(CFLAGS) -I$(INCDIR) $< -L$(LIBDIR) -lcoherent $(LDFLAGS) -o $@

# Bench binaries
$(BUILDDIR)/bench_%: $(BENCHDIR)/%.c $(LIBDIR)/$(LIB_NAME)
	$(CC) $(CFLAGS) -I$(INCDIR) $< -L$(LIBDIR) -lcoherent $(LDFLAGS) -o $@

# Run all tests
test: $(TEST_BINS)
	@echo "=== Running Tests ==="
	@failed=0; \
	for t in $(TEST_BINS); do \
		echo "--- $$t ---"; \
		./$$t || failed=1; \
	done; \
	if [ $$failed -eq 0 ]; then \
		echo "=== ALL TESTS PASSED ==="; \
	else \
		echo "=== SOME TESTS FAILED ==="; \
		exit 1; \
	fi

# Build examples
examples: $(EXAM_BINS)
	@echo "=== Examples built ==="

# Run benchmarks
bench: $(BENCH_BINS)
	@echo "=== Running Benchmarks ==="
	@for b in $(BENCH_BINS); do ./$$b; done

# Clean build artifacts
clean:
	rm -rf $(BUILDDIR)

# Show line counts
lines:
	@echo "include/ lines: $$(find $(INCDIR) -name '*.h' -exec cat {} + | wc -l)"
	@echo "src/ lines:     $$(find $(SRCDIR) -name '*.c' -exec cat {} + | wc -l)"
	@echo "tests/ lines:   $$(find $(TESTDIR) -name '*.c' -exec cat {} + | wc -l)"
	@echo "examples/ lines:$$(find $(EXAMDIR) -name '*.c' -exec cat {} + | wc -l)"
	@echo "TOTAL (inc+src):$$(find $(INCDIR) $(SRCDIR) \( -name '*.h' -o -name '*.c' \) -exec cat {} + | wc -l)"
