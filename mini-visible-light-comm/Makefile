CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -Wno-unused-parameter -Wno-unused-function -Wno-unused-variable -Wno-misleading-indentation -O2 -g
INC      = -Iinclude
LDFLAGS  = -lm
AR       = ar rcs

SRC      = $(wildcard src/*.c)
OBJ      = $(SRC:.c=.o)
LIB      = libvlc.a

TEST_SRC = $(wildcard tests/*.c)
TEST_BIN = $(TEST_SRC:.c=.test)

EXAMPLE_SRC = $(wildcard examples/*.c)
EXAMPLE_BIN = $(EXAMPLE_SRC:.c=.exe)

.PHONY: all clean test examples lib

all: lib test examples

lib: $(OBJ)
	$(AR) $(LIB) $(OBJ)

%.o: %.c
	$(CC) $(CFLAGS) $(INC) -c $< -o $@

%.test: %.c $(LIB)
	$(CC) $(CFLAGS) $(INC) $< -L. -lvlc $(LDFLAGS) -o $@

%.exe: %.c $(LIB)
	$(CC) $(CFLAGS) $(INC) $< -L. -lvlc $(LDFLAGS) -o $@

test: lib $(TEST_BIN)
	@for t in $(TEST_BIN); do echo "Running $$t..."; ./$$t || exit 1; done
	@echo "All tests passed."

examples: lib $(EXAMPLE_BIN)
	@for e in $(EXAMPLE_BIN); do echo "Running $$e..."; ./$$e || exit 1; done
	@echo "All examples completed."

clean:
	rm -f src/*.o tests/*.o examples/*.o
	rm -f $(LIB)
	rm -f $(TEST_BIN) $(EXAMPLE_BIN)
	rm -f *.exe
