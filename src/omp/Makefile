CC := gcc
CFLAGS := -O2 -Wall -DNDEBUG
CFLAGS_DEBUG := -Wall -g

parsim-omp: parsim-omp.c
	$(CC) $(CFLAGS) -o $@ $^ -fopenmp -lm

.PHONY: debug
debug:
	$(CC) $(CFLAGS_DEBUG) -o parsim-omp-debug parsim-omp.c -fopenmp -lm

.PHONY: debug-prints
debug-prints:
	$(CC) $(CFLAGS_DEBUG) -DDEBUG -o parsim-omp-debug-prints parsim-omp.c -fopenmp -lm

.PHONY: clean
clean:
	rm -f parsim-omp.o
	rm -f parsim-omp
	rm -f parsim-omp-debug
