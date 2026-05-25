FC      = gfortran
FFLAGS  = -O2 -Wall

# Object files
OBJS = poisson_mod.o convection_mod.o convection8.o

# Default target
all: convection8

# Link
convection8: $(OBJS)
	$(FC) $(FFLAGS) -o convection8 $(OBJS)

# Compile rules (order matters — modules first)
poisson_mod.o: poisson_mod.f90
	$(FC) $(FFLAGS) -c poisson_mod.f90

convection_mod.o: convection_mod.f90
	$(FC) $(FFLAGS) -c convection_mod.f90

convection8.o: convection8.f90 poisson_mod.o convection_mod.o
	$(FC) $(FFLAGS) -c convection8.f90

# Clean
clean:
	rm -f *.o *.mod convection8 output_conv8.bin

.PHONY: all clean