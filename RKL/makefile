# make                   parallel version (MPI)
# make PARALLEL=FALSE    serial version

PARALLEL = TRUE

ifeq ($(strip $(PARALLEL)), TRUE)
  CC     = mpicc
  CFLAGS = -O3 -std=c99 -Wall -Wno-unknown-pragmas -Wno-unused -DPARALLEL
else
  CC     = gcc
  CFLAGS = -O3 -std=c99 -Wall -Wno-unknown-pragmas -Wno-unused
endif
LDFLAGS  = -lm

OBJ = main.o init.o setup.o parallel.o output.o tools.o arrays.o \
      gravity_utils.o mg_grid.o mpi_utils.o multipole.o lp.o rkl_utils.o \
      singlegrid.o poisson_solvers.o sg_boundary.o

HEADERS = poisson.h gravity.h definitions.h

poisson_rkl: $(OBJ)
	$(CC) $(OBJ) $(LDFLAGS) -o $@

%.o: %.c $(HEADERS)
	$(CC) -c $(CFLAGS) $< -o $@

clean:
	rm -f *.o poisson_rkl

.PHONY: clean
