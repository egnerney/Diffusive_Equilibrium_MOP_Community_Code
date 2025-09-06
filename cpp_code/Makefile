# ------------------------------------------------------------------
# Unified Makefile for Diffusive Equilibrium (Serial and MPI parallelized version)
# ------------------------------------------------------------------
# For serial: Use CXX = g++ and SRC_MAIN = basic_example_use.cpp
# and then make clean and then make then ./run_diff_eq to run code
# For MPI: Use CXX = mpic++ and SRC_MAIN = basic_example_use_mpi.cpp
# and then then make clean and make then mpirun -np 6 ./run_diff_eq to run code
# where 6 is replaced with number of desired or available processors to run in parallel
# ------------------------------------------------------------------

# CHANGE THESE TWO LINES TO SWITCH BETWEEN SERIAL AND MPI:
CXX      = mpic++                     # Change to mpic++ for MPI version or g++ for serial
SRC_MAIN = basic_example_use_mpi.cpp  # Change to basic_example_use_mpi.cpp for MPI or basic_example_use.cpp for serial

# Common flags for both versions
CXXFLAGS = -O3 -std=c++17 -Wall -Wextra -march=native -ffast-math
LDFLAGS  = -lm

# Source files
SRC_SPEC = diffusive_equilibrium.cpp chgu.cpp hyper_2f1.cpp
SRC      = $(SRC_MAIN) $(SRC_SPEC)
OBJ      = $(SRC:.cpp=.o)

# Headers
HEADERS  = diffusive_equilibrium.h chgu.h hyper_2f1.hpp complex_functions.hpp

# Target executable
TARGET   = run_diff_eq

.PHONY: all clean

all: $(TARGET)

# Link all object files
$(TARGET): $(OBJ)
	$(CXX) -o $@ $^ $(LDFLAGS)

# Compile C++ files with dependencies
%.o: %.cpp $(HEADERS)
	$(CXX) $(CXXFLAGS) -c $< -o $@

# Clean build artifacts
clean:
	rm -f $(OBJ) $(TARGET) *.png __tmp_data.dat __tmp_plot.gp

# Help message
help:
	@echo "============================================"
	@echo "Unified Makefile for Diffusive Equilibrium"
	@echo "============================================"
	@echo ""
	@echo "To build SERIAL version:"
	@echo "  1. Edit Makefile: set CXX = g++"
	@echo "  2. Edit Makefile: set SRC_MAIN = basic_example_use.cpp"
	@echo "  3. Run: make clean && make"
	@echo "  4. Run: ./run_diff_eq"
	@echo ""
	@echo "To build MPI version:"
	@echo "  1. Edit Makefile: set CXX = mpic++"
	@echo "  2. Edit Makefile: set SRC_MAIN = basic_example_use_mpi.cpp"
	@echo "  3. Run: make clean && make"
	@echo "  4. Run: mpirun -np N ./run_diff_eq"
	@echo ""
	@echo "To change distribution type:"
	@echo "  Edit the dist_tag variable in the source file"
	@echo ""
	@echo "Available distribution types:"
	@echo "  - Maxwellian"
	@echo "  - Aniso_Maxwellian"
	@echo "  - Aniso_Maxwellian_Const_Tperp"
	@echo "  - Aniso_Kappa"
	@echo "  - Aniso_Product_Kappa"
	@echo "  - Fried_Egg"
