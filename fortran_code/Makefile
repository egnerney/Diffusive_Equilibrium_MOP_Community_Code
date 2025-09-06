# ------------------------------------------------------------------
# diffusive-equilibrium Makefile
# Optimized for both serial and MPI parallel versions
# ------------------------------------------------------------------

# Choose between serial and parallel compilation
# Comment/uncomment the appropriate lines below

# === SERIAL VERSION ===
# FC      = gfortran
# TARGET  = run_diff_eq
# MAIN    = basic_example_use_of_diffusive_equilibrium_code.f90

# === PARALLEL VERSION (MPI) ===
FC      = mpifort
TARGET  = run_diff_eq_mpi
MAIN    = basic_example_use_of_diffusive_equilibrium_code_mpi.f90

# ------------------------------------------------------------------
# Compiler flags
# ------------------------------------------------------------------

# Safe optimizations (recommended)
FFLAGS  = -O3 -funroll-loops -flto

# Aggressive optimizations (may cause issues with NaN/IEEE compliance)
# WARNING: -ffast-math breaks IEEE floating-point compliance needed for NaN handling
# WARNING: -march=native may not be portable across different CPUs
# FFLAGS  = -O3 -march=native -ffast-math -funroll-loops -flto

# Debug flags (for troubleshooting)
# FFLAGS  = -g -O0 -fbacktrace -fcheck=all -Wall

# Linker flags
LDFLAGS = $(FFLAGS)

# ------------------------------------------------------------------
# Source files
# ------------------------------------------------------------------
# Core modules (same for both serial and parallel)
MODULES = npy_reader.f90 \
          special_functions.f90 \
          hyper_2f1.f90 \
          diffusive_equilibrium_mod.f90

# Object files
OBJ     = $(MODULES:.f90=.o) $(MAIN:.f90=.o)

# ------------------------------------------------------------------
# Targets
# ------------------------------------------------------------------
.PHONY: all serial parallel clean help

# Default target
all: $(TARGET)

# Explicit serial target
serial:
	@echo "Building serial version..."
	$(MAKE) clean
	$(MAKE) FC=gfortran TARGET=run_diff_eq MAIN=basic_example_use_of_diffusive_equilibrium_code.f90 run_diff_eq

# Explicit parallel target  
parallel:
	@echo "Building parallel version..."
	$(MAKE) clean
	$(MAKE) FC=mpifort TARGET=run_diff_eq_mpi MAIN=basic_example_use_of_diffusive_equilibrium_code_mpi.f90 run_diff_eq_mpi

# Main build target
$(TARGET): $(OBJ)
	$(FC) $(LDFLAGS) -o $@ $^
	@echo "Build complete: $(TARGET)"

# Pattern rule for object files
%.o: %.f90
	$(FC) $(FFLAGS) -c $<

# Clean build artifacts
clean:
	rm -f *.o *.mod run_diff_eq run_diff_eq_mpi
	@echo "Clean complete"

# Help target
help:
	@echo "===================== Makefile Help ====================="
	@echo "Available targets:"
	@echo "  make all      - Build current configuration (see FC/TARGET/MAIN)"
	@echo "  make serial   - Build serial version explicitly"
	@echo "  make parallel - Build MPI parallel version explicitly"
	@echo "  make clean    - Remove all build artifacts"
	@echo "  make help     - Show this help message"
	@echo ""
	@echo "To switch versions, either:"
	@echo "  1. Edit Makefile to comment/uncomment FC/TARGET/MAIN lines"
	@echo "  2. Use 'make serial' or 'make parallel' commands"
	@echo ""
	@echo "Examples:"
	@echo "  make clean && make serial   # Build serial version"
	@echo "  make clean && make parallel # Build MPI version"
	@echo "=========================================================="

# ------------------------------------------------------------------
# Performance profiling targets (optional)
# ------------------------------------------------------------------
.PHONY: profile profile-serial profile-parallel

profile-serial: FFLAGS += -pg
profile-serial: serial

profile-parallel: FFLAGS += -pg  
profile-parallel: parallel

# ------------------------------------------------------------------
# Dependency tracking (basic)
# ------------------------------------------------------------------
npy_reader.o: npy_reader.f90
special_functions.o: special_functions.f90
hyper_2f1.o: hyper_2f1.f90 special_functions.o
diffusive_equilibrium_mod.o: diffusive_equilibrium_mod.f90 hyper_2f1.o special_functions.o
basic_example_use_of_diffusive_equilibrium_code.o: basic_example_use_of_diffusive_equilibrium_code.f90 npy_reader.o diffusive_equilibrium_mod.o
basic_example_use_of_diffusive_equilibrium_code_mpi.o: basic_example_use_of_diffusive_equilibrium_code_mpi.f90 npy_reader.o diffusive_equilibrium_mod.o
