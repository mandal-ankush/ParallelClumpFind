CC      = mpicc
CFLAGS  = -std=c99 -O3 -Wall -Wextra
LDFLAGS = -lm

HEADERS = ClumpFind.h globals.h
OBJ     = main.o globals.o initialize.o read_command_line.o find_raw_clumps.o \
          merge_clumps.o mpi_utils.o arrays.o tools.o

ClumpFind: $(OBJ)
	$(CC) $(CFLAGS) $(OBJ) $(LDFLAGS) -o $@

%.o: %.c $(HEADERS)
	$(CC) $(CFLAGS) -c $< -o $@

test: ClumpFind
	python3 tests/test_clumpfind.py

clean:
	rm -f *.o ClumpFind

.PHONY: test clean
