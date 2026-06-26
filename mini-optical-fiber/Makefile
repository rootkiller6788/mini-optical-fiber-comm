# Makefile — mini-optical-fiber
# Optical Fiber Communication Module
# Reference: Agrawal, "Fiber-Optic Communication Systems" (5th Ed, 2021)

CC       = gcc
CFLAGS   = -std=c11 -Wall -Wno-unused-parameter -Wno-unused-variable -Wno-unused-but-set-variable -O2 -g
LDFLAGS  = -lm

# Directories
SRC_DIR  = src
INC_DIR  = include
TST_DIR  = tests
EXM_DIR  = examples
BCH_DIR  = benches
DMO_DIR  = demos

# Source files (all .c in src/)
SRCS     = $(wildcard $(SRC_DIR)/*.c)
# Exclude Lean file
SRCS_C   = $(filter-out $(SRC_DIR)/fiber_formal.lean, $(SRCS))

# Test file
TEST_SRC = $(TST_DIR)/fiber_test.c
TEST_BIN = fiber_test

# Examples
EX1_SRC  = $(EXM_DIR)/ex1_soliton_propagation.c
EX2_SRC  = $(EXM_DIR)/ex2_wdm_link_budget.c
EX3_SRC  = $(EXM_DIR)/ex3_coherent_qpsk.c
EX1_BIN  = ex1_soliton_propagation
EX2_BIN  = ex2_wdm_link_budget
EX3_BIN  = ex3_coherent_qpsk

# Benchmarks
BENCH_SRC = $(BCH_DIR)/fiber_bench.c
BENCH_BIN = fiber_bench

.PHONY: all test examples bench clean check

all: test examples

# --- Compile test ---
$(TEST_BIN): $(TEST_SRC) $(SRCS_C)
	$(CC) $(CFLAGS) -I$(INC_DIR) -o $@ $(TEST_SRC) $(SRCS_C) $(LDFLAGS)

test: $(TEST_BIN)
	@echo "=== Running mini-optical-fiber tests ==="
	./$(TEST_BIN)

# --- Compile examples ---
$(EX1_BIN): $(EX1_SRC) $(SRCS_C)
	$(CC) $(CFLAGS) -I$(INC_DIR) -o $@ $(EX1_SRC) $(SRCS_C) $(LDFLAGS)

$(EX2_BIN): $(EX2_SRC) $(SRCS_C)
	$(CC) $(CFLAGS) -I$(INC_DIR) -o $@ $(EX2_SRC) $(SRCS_C) $(LDFLAGS)

$(EX3_BIN): $(EX3_SRC) $(SRCS_C)
	$(CC) $(CFLAGS) -I$(INC_DIR) -o $@ $(EX3_SRC) $(SRCS_C) $(LDFLAGS)

examples: $(EX1_BIN) $(EX2_BIN) $(EX3_BIN)

# --- Compile benchmarks ---
$(BENCH_BIN): $(BENCH_SRC) $(SRCS_C)
	$(CC) $(CFLAGS) -I$(INC_DIR) -o $@ $(BENCH_SRC) $(SRCS_C) $(LDFLAGS)

bench: $(BENCH_BIN)
	./$(BENCH_BIN)

# --- Quality checks ---
check:
	@echo "=== Safety Review ==="
	@echo "--- Filler detection ---"
	@grep -rn "_fn[0-9]" --include="*.c" --include="*.h" . || echo "  None found (OK)"
	@grep -rn "_aux[0-9]" --include="*.c" --include="*.h" . || echo "  None found (OK)"
	@grep -rn "_ext[0-9][^a-z]" --include="*.c" --include="*.h" . || echo "  None found (OK)"
	@grep -rn "algorithm variant" --include="*.c" . || echo "  None found (OK)"
	@grep -rn "extension point" --include="*.c" . || echo "  None found (OK)"
	@grep -rn "Module extension.*line" --include="*.c" . || echo "  None found (OK)"
	@echo "--- Stub detection ---"
	@grep -rn "TODO\|FIXME\|stub\|placeholder" --include="*.c" --include="*.h" . || echo "  None found (OK)"
	@echo "--- Lean checks ---"
	@grep -rn "SystemMetric" --include="*.lean" . || echo "  None found (OK)"
	@grep -rn "traceability_matrix" --include="*.lean" . || echo "  None found (OK)"
	@grep -rn "sorry" --include="*.lean" . || echo "  None found (OK)"
	@echo "--- Line count check ---"
	@echo "include/ + src/ total lines:"
	@find . \( -path "*/include/*.h" -o -path "*/src/*.c" \) -exec cat {} + | wc -l
	@echo "--- File count check ---"
	@echo "Headers: $$(ls include/*.h 2>/dev/null | wc -l)"
	@echo "Sources: $$(ls src/*.c 2>/dev/null | wc -l)"
	@echo "Tests:   $$(ls tests/*.c 2>/dev/null | wc -l)"
	@echo "Examples: $$(ls examples/*.c 2>/dev/null | wc -l)"
	@echo "Docs:    $$(ls docs/*.md 2>/dev/null | wc -l)"

# --- Run examples ---
run-ex1: $(EX1_BIN)
	./$(EX1_BIN)

run-ex2: $(EX2_BIN)
	./$(EX2_BIN)

run-ex3: $(EX3_BIN)
	./$(EX3_BIN)

run-all: examples
	./$(EX1_BIN)
	./$(EX2_BIN)
	./$(EX3_BIN)

# --- Clean ---
clean:
	rm -f $(TEST_BIN) $(EX1_BIN) $(EX2_BIN) $(EX3_BIN) $(BENCH_BIN)
	rm -f *.o *.exe

# --- Help ---
help:
	@echo "make test       - Compile and run test suite"
	@echo "make examples   - Compile all examples"
	@echo "make run-ex1    - Run soliton propagation example"
	@echo "make run-ex2    - Run WDM link budget example"
	@echo "make run-ex3    - Run coherent QPSK example"
	@echo "make run-all    - Run all examples"
	@echo "make check      - Run safety/quality audit"
	@echo "make clean      - Remove build artifacts"
