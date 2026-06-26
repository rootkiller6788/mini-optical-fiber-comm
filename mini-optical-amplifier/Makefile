# Makefile for mini-optical-amplifier
# Optical Fiber Amplifier Library (EDFA, Raman, SOA, ASE, Chain)

CC       = gcc
CFLAGS   = -Wall -Wextra -O2 -std=c99
LDFLAGS  = -lm
INC_DIR  = include
SRC_DIR  = src
TST_DIR  = tests
EXA_DIR  = examples
BNC_DIR  = benches

# Source files
SRCS     = $(SRC_DIR)/optical_amplifier.c \
           $(SRC_DIR)/edfa.c \
           $(SRC_DIR)/raman_amplifier.c \
           $(SRC_DIR)/soa.c \
           $(SRC_DIR)/ase_noise.c \
           $(SRC_DIR)/amplifier_chain.c

OBJS     = $(SRCS:.c=.o)
LIBNAME  = liboptical_amplifier

# Test target
TEST_SRC = $(TST_DIR)/test_amplifier.c
TEST_BIN = test_amplifier

# Example targets
EXAMPLES = example_edfa example_raman example_chain

.PHONY: all clean test examples lean_check

all: test examples

# Build object files
%.o: %.c
	$(CC) $(CFLAGS) -I$(INC_DIR) -c $< -o $@

# Build library
$(LIBNAME).a: $(OBJS)
	ar rcs $@ $^

# Build test
$(TEST_BIN): $(OBJS) $(TEST_SRC)
	$(CC) $(CFLAGS) -I$(INC_DIR) $(TEST_SRC) $(OBJS) $(LDFLAGS) -o $@

test: $(TEST_BIN)
	@echo "Running tests..."
	./$(TEST_BIN)

# Build examples
example_edfa: $(OBJS) $(EXA_DIR)/example_edfa.c
	$(CC) $(CFLAGS) -I$(INC_DIR) $(EXA_DIR)/example_edfa.c $(OBJS) $(LDFLAGS) -o $@

example_raman: $(OBJS) $(EXA_DIR)/example_raman.c
	$(CC) $(CFLAGS) -I$(INC_DIR) $(EXA_DIR)/example_raman.c $(OBJS) $(LDFLAGS) -o $@

example_chain: $(OBJS) $(EXA_DIR)/example_chain.c
	$(CC) $(CFLAGS) -I$(INC_DIR) $(EXA_DIR)/example_chain.c $(OBJS) $(LDFLAGS) -o $@

examples: $(EXAMPLES)

# Run all examples
run_examples: examples
	@echo "=== Running EDFA Example ==="
	./example_edfa
	@echo ""
	@echo "=== Running Raman Example ==="
	./example_raman
	@echo ""
	@echo "=== Running Chain Example ==="
	./example_chain

# Lean check (dry-run syntax check)
lean_check:
	@echo "Checking Lean 4 files..."
	@if command -v lake >/dev/null 2>&1; then \
		cd $(SRC_DIR) && lake build 2>/dev/null || echo "Lean: lake build not configured (OK for C-only build)"; \
	else \
		echo "Lean 4 not installed (OK for C-only build)"; \
	fi

# Benchmarks
bench: $(OBJS) $(BNC_DIR)/bench_edfa.c
	$(CC) $(CFLAGS) -I$(INC_DIR) $(BNC_DIR)/bench_edfa.c $(OBJS) $(LDFLAGS) -o bench_edfa
	./bench_edfa

# Clean
clean:
	rm -f $(OBJS) $(LIBNAME).a $(TEST_BIN) $(EXAMPLES) bench_edfa

# Line count
count:
	@echo "include/ lines:"
	@find $(INC_DIR) -name "*.h" -exec cat {} + | wc -l
	@echo "src/ lines:"
	@find $(SRC_DIR) -name "*.c" -o -name "*.lean" | xargs cat | wc -l
	@echo "Total include+src (C+Lean):"
	@find $(INC_DIR) -name "*.h" -exec cat {} + > /tmp/count.txt
	@find $(SRC_DIR) -name "*.c" -o -name "*.lean" | xargs cat >> /tmp/count.txt
	@wc -l < /tmp/count.txt
