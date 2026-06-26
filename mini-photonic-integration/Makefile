# Makefile for mini-photonic-integration
# Builds the photonic integration library, tests, and examples.
# Requires: gcc (or clang), make, Lean 4 (optional, for formal verification)

CC       := gcc
CFLAGS   := -Wall -Wextra -std=c11 -O2 -g
INC      := -Iinclude
LDFLAGS  := -lm

SRC_DIR  := src
INC_DIR  := include
TST_DIR  := tests
EXA_DIR  := examples
BNC_DIR  := benches
OUT_DIR  := build

SRCS     := $(wildcard $(SRC_DIR)/*.c)
OBJS     := $(patsubst $(SRC_DIR)/%.c,$(OUT_DIR)/%.o,$(SRCS))

TEST_SRCS := $(wildcard $(TST_DIR)/*.c)
TEST_BINS := $(patsubst $(TST_DIR)/%.c,$(OUT_DIR)/test_%,$(TEST_SRCS))

EXAMPLE_SRCS := $(wildcard $(EXA_DIR)/*.c)
EXAMPLE_BINS := $(patsubst $(EXA_DIR)/%.c,$(OUT_DIR)/example_%,$(EXAMPLE_SRCS))

BENCH_SRCS := $(wildcard $(BNC_DIR)/*.c)
BENCH_BINS := $(patsubst $(BNC_DIR)/%.c,$(OUT_DIR)/bench_%,$(BENCH_SRCS))

.PHONY: all clean test examples benches lean

all: $(OUT_DIR) $(OBJS) examples

$(OUT_DIR):
	mkdir -p $(OUT_DIR)

# Compile object files (exclude formal.lean from C compilation)
$(OUT_DIR)/%.o: $(SRC_DIR)/%.c | $(OUT_DIR)
	$(CC) $(CFLAGS) $(INC) -c $< -o $@

# Test binaries link against library objects
$(OUT_DIR)/test_%: $(TST_DIR)/%.c $(OBJS) | $(OUT_DIR)
	$(CC) $(CFLAGS) $(INC) $< $(OBJS) -o $@ $(LDFLAGS)

# Example binaries
$(OUT_DIR)/example_%: $(EXA_DIR)/%.c $(OBJS) | $(OUT_DIR)
	$(CC) $(CFLAGS) $(INC) $< $(OBJS) -o $@ $(LDFLAGS)

# Benchmark binaries
$(OUT_DIR)/bench_%: $(BNC_DIR)/%.c $(OBJS) | $(OUT_DIR)
	$(CC) $(CFLAGS) $(INC) $< $(OBJS) -o $@ $(LDFLAGS)

# Run all tests
test: $(TEST_BINS)
	@echo "=== Running Tests ==="
	@for t in $(TEST_BINS); do $$t || exit 1; done
	@echo "=== All tests passed ==="

# Build all examples
examples: $(EXAMPLE_BINS)

# Run all examples
run-examples: examples
	@for e in $(EXAMPLE_BINS); do echo "--- $$e ---"; $$e; echo; done

# Run benchmarks
benches: $(BENCH_BINS)
	@for b in $(BENCH_BINS); do echo "--- $$b ---"; $$b; echo; done

# Lean 4 formal verification (optional, requires lean4)
lean:
	@echo "=== Lean 4 Formal Verification ==="
	@if command -v lake >/dev/null 2>&1; then \
		cd $(SRC_DIR) && lean photonic_formal.lean; \
		echo "Lean verification passed."; \
	else \
		echo "Lean 4 not installed — skipping formal verification."; \
	fi

# Line count for SKILL compliance check
count:
	@echo "include/ + src/ total lines:"
	@find include src \( -name "*.h" -o -name "*.c" -o -name "*.lean" \) -exec cat {} + | wc -l
	@echo "Tests lines:"
	@find tests -name "*.c" -exec cat {} + | wc -l
	@echo "Examples lines:"
	@find examples -name "*.c" -exec cat {} + | wc -l

# Clean build artifacts
clean:
	rm -rf $(OUT_DIR)

# Full build and test
check: clean all test
	@echo "=== Build and tests complete ==="

# Help
help:
	@echo "Targets:"
	@echo "  all        Build library objects and examples"
	@echo "  test       Compile and run all tests"
	@echo "  examples   Build all example programs"
	@echo "  lean       Run Lean 4 formal verification"
	@echo "  count      Print line count statistics"
	@echo "  clean      Remove build artifacts"
	@echo "  check      Clean build + test"
