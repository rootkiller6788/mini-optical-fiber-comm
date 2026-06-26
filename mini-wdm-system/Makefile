# Makefile — mini-wdm-system
# WDM System: Wavelength Division Multiplexing design, analysis, and simulation
#
# Targets:
#   make          — build library and tests
#   make test     — run test suite
#   make examples — build all examples
#   make clean    — remove build artifacts

CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -O2 -g -D_GNU_SOURCE
INCLUDES = -Iinclude
LDFLAGS  = -lm

SRC_DIR  = src
TST_DIR  = tests
EX_DIR   = examples
DM_DIR   = demos
BN_DIR   = benches
BLD_DIR  = build

# Source files
SRCS = $(SRC_DIR)/wdm_types.c \
       $(SRC_DIR)/wdm_mux_demux.c \
       $(SRC_DIR)/wdm_awg.c \
       $(SRC_DIR)/wdm_fbg.c \
       $(SRC_DIR)/wdm_rwa.c \
       $(SRC_DIR)/wdm_link_budget.c

OBJS = $(SRCS:$(SRC_DIR)/%.c=$(BLD_DIR)/%.o)

# Library
LIB = $(BLD_DIR)/libwdm.a

# Tests
TEST_SRC = $(TST_DIR)/test_wdm.c
TEST_BIN = $(BLD_DIR)/test_wdm

# Examples
EX1_SRC = $(EX_DIR)/ex1_cwdm_design.c
EX2_SRC = $(EX_DIR)/ex2_dwdm_cband.c
EX3_SRC = $(EX_DIR)/ex3_awg_router.c
EX4_SRC = $(EX_DIR)/ex4_fbg_adddrop.c
EX1_BIN = $(BLD_DIR)/ex1_cwdm_design
EX2_BIN = $(BLD_DIR)/ex2_dwdm_cband
EX3_BIN = $(BLD_DIR)/ex3_awg_router
EX4_BIN = $(BLD_DIR)/ex4_fbg_adddrop

# Demo and bench
DEMO_SRC = $(DM_DIR)/demo_wdm_spectrum.c
DEMO_BIN = $(BLD_DIR)/demo_wdm_spectrum
BENCH_SRC = $(BN_DIR)/bench_wdm.c
BENCH_BIN = $(BLD_DIR)/bench_wdm

.PHONY: all test examples demo bench clean

all: $(LIB) $(TEST_BIN)

# Build directory
$(BLD_DIR):
	mkdir -p $(BLD_DIR)

# Library
$(LIB): $(BLD_DIR) $(OBJS)
	ar rcs $@ $(OBJS)

# Compile source files
$(BLD_DIR)/%.o: $(SRC_DIR)/%.c
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

# Test binary
$(TEST_BIN): $(LIB) $(TEST_SRC)
	$(CC) $(CFLAGS) $(INCLUDES) $(TEST_SRC) -L$(BLD_DIR) -lwdm $(LDFLAGS) -o $@

# Example binaries
$(EX1_BIN): $(LIB) $(EX1_SRC)
	$(CC) $(CFLAGS) $(INCLUDES) $(EX1_SRC) -L$(BLD_DIR) -lwdm $(LDFLAGS) -o $@

$(EX2_BIN): $(LIB) $(EX2_SRC)
	$(CC) $(CFLAGS) $(INCLUDES) $(EX2_SRC) -L$(BLD_DIR) -lwdm $(LDFLAGS) -o $@

$(EX3_BIN): $(LIB) $(EX3_SRC)
	$(CC) $(CFLAGS) $(INCLUDES) $(EX3_SRC) -L$(BLD_DIR) -lwdm $(LDFLAGS) -o $@

$(EX4_BIN): $(LIB) $(EX4_SRC)
	$(CC) $(CFLAGS) $(INCLUDES) $(EX4_SRC) -L$(BLD_DIR) -lwdm $(LDFLAGS) -o $@

# Demo binary
$(DEMO_BIN): $(LIB) $(DEMO_SRC)
	$(CC) $(CFLAGS) $(INCLUDES) $(DEMO_SRC) -L$(BLD_DIR) -lwdm $(LDFLAGS) -o $@

# Bench binary
$(BENCH_BIN): $(LIB) $(BENCH_SRC)
	$(CC) $(CFLAGS) $(INCLUDES) $(BENCH_SRC) -L$(BLD_DIR) -lwdm $(LDFLAGS) -o $@

# Run test
test: $(TEST_BIN)
	./$(TEST_BIN)

# Build examples
examples: $(EX1_BIN) $(EX2_BIN) $(EX3_BIN) $(EX4_BIN)

# Build demo
demo: $(DEMO_BIN)

# Build bench
bench: $(BENCH_BIN)

# Clean
clean:
	rm -rf $(BLD_DIR)
