
FC = gfortran
FFLAGS = -fopenmp
FFLAGS += -O3 -fbounds-check -Wuninitialized -Wall -g -ftrapv -fbacktrace -fimplicit-none -fcheck=all
OBJS = module_constants.o module_files.o module_transfer.o thomson_1D.o

 .PHONY: all clean
all: thomson_1D

module_constants.o: module_constants.f90
	$(FC) $(FFLAGS) -c $< -o $@

module_files.o: module_files.f90 module_constants.o
	$(FC) $(FFLAGS) -c $< -o $@

module_transfer.o: module_transfer.f90 module_files.o module_constants.o
	$(FC) $(FFLAGS) -c $< -o $@

thomson_1D.o: thomson_1D.f90 module_transfer.o module_files.o module_constants.o
	$(FC) $(FFLAGS) -c $< -o $@

thomson_1D: $(OBJS)
	$(FC) $(FFLAGS) -o $@ $(OBJS)

clean:
	rm -f $(OBJS) thomson_1D *.mod