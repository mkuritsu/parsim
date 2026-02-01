CC := mpicc
CFLAGS := -O2 -Wall -DNDEBUG
CFLAGS_DEBUG := -Wall -g
SOURCES := parsim-mpi.c particles.c

parsim-mpi: $(SOURCES)
	$(CC) $(CFLAGS) -o $@ $^ -fopenmp -lm

.PHONY: debug
debug:
	$(CC) $(CFLAGS_DEBUG) -o parsim-mpi-debug $(SOURCES) -fopenmp -lm

.PHONY: debug-prints
debug-prints:
	$(CC) $(CFLAGS) -DDEBUG -o parsim-mpi-debug-prints $(SOURCES) -fopenmp -lm

.PHONY: clean
clean:
	rm -f parsim-mpi
	rm -f parsim-mpi-debug
	rm -f parsim-mpi-debug-prints
