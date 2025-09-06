```markdown
# Diffusive Equilibrium Code for Plasma Density Calculations (C++ Version)

## Overview

This C++ implementation provides tools for calculating steady-state plasma densities along magnetic field lines using diffusive equilibrium theory. The code extrapolates plasma parameters from a reference location to arbitrary positions along field lines, accounting for gravitational, centrifugal, and electrostatic potential energies in a rotating reference frame. Both serial and MPI-parallelized versions are included.

**Author:** Edward (Eddie) G. Nerney  
**Year:** 2025  
**Publication:** Nerney, E. G. (2025), *Journal of Geophysical Research: Space Physics*, https://doi.org/10.1029/2024JA033582  
**Code DOI:** [10.5281/zenodo.15623974](http://doi.org/10.5281/zenodo.15623974)

## Features

- Multiple distribution function models (Maxwellian, Anisotropic Maxwellian, Kappa distributions)
- **MPI-parallelized version using static block decomposition**
- Support for multi-species plasmas with charge neutrality constraints
- Comprehensive temperature and kappa parameter calculations
- Example implementation for Jupiter's Io-aligned field line
- Publication-quality gnuplot visualization

## Requirements

### Compiler Requirements
- **C++17 compatible compiler**
  - Serial version: g++ (tested with g++ 11 and higher)
  - MPI version: mpic++ (tested with Open MPI)
- **MPI implementation** (for parallel version, e.g., OpenMPI, MPICH)
- **gnuplot** ≥ 6.0 for visualization

### Installation

```bash
# Install MPI (if not already installed)
# macOS with Homebrew:
brew install gcc
brew install open-mpi    # Install after gcc for proper linking
brew install gnuplot

# Ubuntu/Debian:
sudo apt-get install g++ openmpi-bin libopenmpi-dev gnuplot

# Using conda:
conda install -c conda-forge gxx_linux-64 openmpi gnuplot
```

## Quick Start

### Build and Run

The unified Makefile requires editing to switch between serial and MPI versions:

#### Serial Version
Edit the Makefile:
```makefile
CXX      = g++
SRC_MAIN = basic_example_use.cpp
```
Then build and run:
```bash
make clean && make
./run_diff_eq
```

#### MPI Parallel Version
Edit the Makefile:
```makefile
CXX      = mpic++
SRC_MAIN = basic_example_use_mpi.cpp
```
Then build and run:
```bash
make clean && make
mpirun -np 6 ./run_diff_eq  # Use 6 processes
```

### Help Command
```bash
make help    # Shows usage instructions
```

## Available Distribution Functions

Set the distribution type by editing `dist_tag` in the `.cpp` files before compilation:

```cpp
std::string dist_tag = "Aniso_Maxwellian";  // Change as needed
```

Available options:
1. **`"Maxwellian"`** - Isotropic Maxwellian (Bagenal & Sullivan, 1981)
2. **`"Aniso_Maxwellian"`** - Anisotropic Maxwellian (Huang & Birmingham, 1992) [DEFAULT]
3. **`"Aniso_Maxwellian_Const_Tperp"`** - Constant perpendicular temperature (Bagenal, 1994)
4. **`"Aniso_Kappa"`** - Standard anisotropic kappa (Meyer-Vernet et al., 1995)
5. **`"Aniso_Product_Kappa"`** - Product kappa distribution (Nerney, 2025)
6. **`"Fried_Egg"`** - "Fried-Egg" distribution: Maxwellian parallel, kappa perpendicular (Nerney, 2025)

## File Structure

```
cpp_code/
├── Makefile                           # Unified makefile for serial/MPI
├── diffusive_equilibrium.cpp/.h       # Core physics implementation
├── basic_example_use.cpp              # Serial example
├── basic_example_use_mpi.cpp          # MPI parallel example
├── chgu.cpp/.h                        # Confluent hypergeometric functions
├── hyper_2f1.cpp/.hpp                 # Hypergeometric functions
├── complex_functions.hpp              # Complex number utilities
├── *.csv                              # Input data files (field line & reference model)
└── *.png                              # Generated plots
```

## Input Data Format

### Field Line Data (CSV files)
- `s.csv`: Arc length along field line (RJ)
- `x.csv`, `y.csv`, `z.csv`: Cartesian coordinates
- `rho.csv`, `r.csv`: Cylindrical and spherical radii
- `lat.csv`, `wlong.csv`: Latitude and west longitude
- `B.csv`: Magnetic field strength (nT)

### Reference Model (CSV files)
- `n0.csv`: Reference densities (601×10 matrix)
- `T0.csv`: Reference temperatures (601×10 matrix)
- `kappa0.csv`: Reference kappa values (601×10 matrix)
- `kappa_temps_0.csv`: Kappa temperature fits (601×10 matrix)

**Note:** C++ uses 0-based indexing, so the Io field line index is 190 (vs 191 in Fortran).

## Performance

Performance for a single Io-aligned field line (1341 points, 10 species):

| Distribution Type | Serial (Wall Time) | MPI-6 cores (Wall Time) | Points/sec (Serial) | Points/sec (MPI) | Notes |
|------------------|-------------------|------------------------|-------------------|-----------------|-------|
| **Aniso_Maxwellian** | **0.50 sec** | 0.40 sec | 2,702 | 3,335 | Small speedup (1.2×) |
| **Fried_Egg** | 10.20 sec | **5.01 sec** | 131 | 268 | ~2.0× speedup |

**Performance Notes:**
- C++ version is generally faster than Fortran for simple distributions
- MPI provides modest benefits even for lightweight calculations (unlike Fortran)
- For complex distributions (Product Kappa, Fried-Egg), MPI provides ~2× speedup
- MPI benefits increase with: multiple field lines, more processors, larger grids
- Static block decomposition ensures good load balancing

## MPI Implementation Details

The parallel version uses **static block decomposition**:
- Field line points are divided into approximately equal chunks
- Each MPI rank processes its assigned chunk independently
- Results are gathered using `MPI_Gatherv`
- Only rank 0 performs I/O operations (reading input, writing plots)
- Efficient broadcasting of input data from rank 0 to all ranks

Example distribution for 1341 points across 6 processors:
- Ranks 0-2: 224 points each
- Ranks 3-5: 223 points each

### Optimization Features
- I/O optimization: Only rank 0 reads files, then broadcasts to all ranks
- No progress printing during computation (reduces synchronization overhead)
- Pre-calculated displacements for efficient MPI_Gatherv operations
- Minimal inter-process communication during computation

## Example Usage

The example processes 10 plasma species along an Io-aligned field line:
- Ion species: O⁺, O²⁺, S⁺, S²⁺, S³⁺, H⁺, Na⁺, O⁺(hot)
- Electron populations: eh⁻ (hot), e⁻ (core/cold)

**Note:** The last species is always assumed to be core/cold electrons, adjusted for charge neutrality.

### Choosing the Right Version

For optimal performance:
1. **Use serial version for:**
   - Quick exploratory runs
   - Simple distributions with low computational cost
   - Development and debugging
   
2. **Use MPI version for:**
   - Complex distributions (Product Kappa, Fried-Egg)
   - Production runs
   - Multiple field lines (when extended for batch processing)
   - Systems with many available cores

## Output

The code generates PNG plots with publication-quality formatting:
- `deltaU_vs_lat.png`: Centrifugal + gravitational potential
- `[dist_tag]_n_vs_s.png`: Plasma densities vs arc length
- `[dist_tag]_n_vs_lat.png`: Plasma densities vs latitude
- `[dist_tag]_Tpar_vs_lat.png`: Parallel temperatures
- `[dist_tag]_Tperp_vs_lat.png`: Perpendicular temperatures  
- `[dist_tag]_kappa_par_vs_lat.png`: Parallel kappa parameters
- `[dist_tag]_kappa_perp_vs_lat.png`: Perpendicular kappa parameters

Plot features:
- 2500×1875 pixel resolution
- Bold axis labels and titles
- Thick lines (4pt) for visibility
- Log scales where appropriate
- Tab10 color scheme
- Handles NaN values for Maxwellian limits (κ → ∞)

## Compiler Optimization

The Makefile uses aggressive optimization flags:
```makefile
CXXFLAGS = -O3 -std=c++17 -Wall -Wextra -march=native -ffast-math
```

For debugging:
```makefile
CXXFLAGS = -g -O0 -std=c++17 -Wall -Wextra -fbacktrace
```

**Note:** `-march=native` optimizes for your specific CPU but reduces portability. Remove if building for different architectures.

## Physics Background

The code implements diffusive equilibrium theory under the following assumptions:
- Dynamic accessibility to all locations along field line in steady state
- Plasma frozen to field lines (no cross-field drift beyond gyration)
- No significant scattering across field lines (Alfvén's frozen-in flux theorem)
- No collisions, sources, or losses of particles (no loss cone)
- Energy conservation (no dissipation)
- Magnetic moment conservation (adiabatic, timescales >> gyroperiod)
- Charge neutrality (spatial scales >> Debye length)
- Plasma frame same as rotating frame

### Key Physical Parameters

- **T_parallel (T_par)**: Given temperature parameter
- **T_perpendicular (T_perp)**: A × T_par, where A = T_perp/T_par (Anisotropy Factor)
- **κ (kappa)**: Shape parameter for non-Maxwellian distributions
  - For standard kappa: T_par = T_par_c/(1-3/(2κ)), T_perp = T_perp_c/(1-3/(2κ))
  - For product kappa: T_par = T_par_c/(1-1/(2κ_par)), T_perp = T_perp_c/(1-1/κ_perp)
- **λ (lambda)**: κ_perp/κ_par ratio for product kappa distributions

## Citation

If you use this code in published work, please cite:

**Nerney, E. G. (2025)**, *Diffusive Equilibrium: Modeling Anisotropic Maxwellian and Kappa Field Line Distributions in Io's Plasma Torus Using Multi-Fluid and Kinetic Approaches*, Journal of Geophysical Research: Space Physics, https://doi.org/10.1029/2024JA033582

**Code:** http://doi.org/10.5281/zenodo.15623974

## License

MIT License

Copyright (c) 2025 Edward (Eddie) G. Nerney

Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated documentation files (the "Software"), to deal in the Software without restriction, including without limitation the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and to permit persons to whom the Software is furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.

## Acknowledgments

Field line traces generated using MOP Community Code (Wilson et al., 2023) with JRM33 internal field model and Con2020 external magnetodisc/current sheet field model.

## Tips and Troubleshooting

- **On Windows:** Use WSL2 or MSYS2 for Unix-like environment
- **For Intel compilers:** Replace `g++/mpic++` with `icpx/mpiicpc` in Makefile
- **Performance tuning:** Experiment with different numbers of MPI ranks - sometimes fewer is better
- **Debugging MPI:** Run with `mpirun -np 1` to test MPI code in serial mode
- **CSV file issues:** Ensure CSV files have no headers and use comma delimiters
- **Memory usage:** For very large grids, monitor memory usage as each rank stores full input arrays
- **Compiler compatibility:** If using older g++, ensure C++17 support with `-std=c++17`
```
