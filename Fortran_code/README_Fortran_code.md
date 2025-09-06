```markdown
# Diffusive Equilibrium Code for Plasma Density Calculations (Fortran Version)

## Overview

This Fortran package provides tools for calculating steady-state plasma densities along magnetic field lines using diffusive equilibrium theory. The code extrapolates plasma parameters from a reference location to arbitrary positions along field lines, accounting for gravitational, centrifugal, and electrostatic potential energies in a rotating reference frame. Both serial and MPI-parallelized versions are included.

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
- Automated plotting with gnuplot

## Requirements

### Compilers
- **Serial version:** gfortran ≥ 10 (tested with gfortran 15.1)
- **MPI version:** mpifort (tested with Open MPI)
- Any compiler supporting F2003-F2018 standards should work

### Dependencies
- **gnuplot** ≥ 6.0 (for plotting only, tested with gnuplot 6.0)
- **MPI implementation** (for parallel version, e.g., Open MPI)

### Installation (macOS/Linux)

```bash
# Using Homebrew (macOS)
brew install gcc
brew install open-mpi    # Install after gcc for proper linking
brew install gnuplot

# Using conda
conda install -c conda-forge gfortran openmpi gnuplot

# On Linux (Ubuntu/Debian)
sudo apt-get install gfortran openmpi-bin libopenmpi-dev gnuplot
```

## File Structure

```
├── diffusive_equilibrium_mod.f90         # Physics core (densities, temperatures, κ)
├── special_functions.f90                 # Confluent U implementation (Zhang & Jin)
├── hyper_2f1.f90                         # Gauss hypergeometric ₂F₁ (Michel & Stoitsov)
├── npy_reader.f90                        # NPY reader for input files
├── basic_example_use_of_diffusive_equilibrium_code.f90      # Serial version example
├── basic_example_use_of_diffusive_equilibrium_code_mpi.f90  # MPI parallel version
├── Makefile                              # Build configuration
├── *.npy                                 # Input data files (field line, reference model)
└── output/                               # Generated PNG plots
```

## Quick Start

### Compilation

The Makefile supports both serial and parallel versions:

```makefile
# For SERIAL version
FC = gfortran
SRC = ... basic_example_use_of_diffusive_equilibrium_code.f90

# For MPI PARALLEL version
FC = mpifort
SRC = ... basic_example_use_of_diffusive_equilibrium_code_mpi.f90
```

### Build and Run

#### Serial Version
```bash
# Edit Makefile: set FC = gfortran and use serial source file
make all
./run_diff_eq
```

#### MPI Parallel Version
```bash
# Edit Makefile: set FC = mpifort and use MPI source file
make all
mpirun -np 6 ./run_diff_eq    # Use 6 processors
```

### Clean Up
```bash
make clean    # Removes *.o, *.mod, run_diff_eq
```

## Available Distribution Functions

Change `dist_tag` in the source code before compilation. Each species can use different distributions, but the example uses the same for all:

```fortran
!character(len=32) :: dist_tag = 'Maxwellian'               ! Bagenal & Sullivan (1981)
character(len=32) :: dist_tag = 'Aniso_Maxwellian'         ! Huang & Birmingham (1992)
!character(len=32) :: dist_tag = 'Aniso_Maxwellian_Const_Tperp'  ! Bagenal (1994)
!character(len=32) :: dist_tag = 'Aniso_Kappa'              ! Meyer-Vernet et al. (1995)
!character(len=32) :: dist_tag = 'Aniso_Product_Kappa'      ! Nerney (2025)
!character(len=32) :: dist_tag = 'Fried_Egg'                ! Nerney (2025)
```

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

## Performance

Performance on a 6-core 2.6 GHz Intel Core i7 (2019 MacBook Pro, 32 GB RAM) for a single Io-aligned field line (1341 points):

| Distribution Type | Serial Version | MPI Parallel (6 cores) | Notes |
|------------------|----------------|------------------------|-------|
| Aniso_Maxwellian | **0.16 seconds** | 0.33 seconds | MPI overhead exceeds benefit |
| Fried_Egg | 10.5 seconds | **5.4 seconds** | ~2x speedup with parallelization |

**Performance Notes:**
- For simple distributions (Maxwellian, Aniso_Maxwellian), the serial version is faster due to MPI overhead
- For complex distributions (Product Kappa, Fried_Egg) requiring special functions, MPI provides significant speedup
- MPI benefits scale with: more field lines, more processors, complex distributions

## MPI Implementation Details

The parallel version uses **static block decomposition**:
- Field line points are divided into approximately equal chunks
- Each MPI rank processes its assigned chunk independently
- Results are gathered using `MPI_Allreduce` with `MPI_SUM`
- No inter-process communication during computation phase

Example distribution for 1341 points across 6 processors:
- Ranks 0-2: 224 points each
- Ranks 3-5: 223 points each

## Input/Output

### Input Files (NPY format)
- Field line trace data: `s.npy`, `x.npy`, `y.npy`, `z.npy`, `rho.npy`, `r.npy`, `lat.npy`, `wlong.npy`, `B.npy`
- Reference model: `n0.npy`, `T0.npy`, `kappa0.npy`, `kappa_temps_0.npy`

### Output Files (PNG format)
Generated in current directory:
1. `deltaU_vs_lat.png` - Potential energy profile
2. `<dist>_n_vs_s.png` - Density vs arc length
3. `<dist>_n_vs_lat.png` - Density vs latitude
4. `<dist>_Tpar_vs_lat.png` - T_parallel vs latitude
5. `<dist>_Tperp_vs_lat.png` - T_perpendicular vs latitude
6. `<dist>_kappa_par_vs_lat.png` - κ_parallel vs latitude
7. `<dist>_kappa_perp_vs_lat.png` - κ_perpendicular vs latitude

Where `<dist>` is the distribution type (e.g., `Aniso_Maxwellian`)

## Example Usage

The example processes 10 plasma species along an Io-aligned field line:
- Ion species: O⁺, O²⁺, S⁺, S²⁺, S³⁺, H⁺, Na⁺, O⁺(hot)
- Electron populations: eh⁻ (hot), e⁻ (cold)

**Note:** The last species is always assumed to be core/cold electrons, adjusted for charge neutrality.

## Special Functions

External special function implementations included:
- **special_functions.f90**: Confluent hypergeometric U function (Zhang & Jin algorithm)
- **hyper_2f1.f90**: Gauss hypergeometric ₂F₁ function (Michel & Stoitsov implementation)

These carry their original licenses (see file headers).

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

Special function subroutines carry their original licenses (see headers).

## Tips

- On Windows: Use WSL or MSYS2
# Diffusive Equilibrium Code for Plasma Density Calculations (Fortran Version)

## Overview

This Fortran package provides tools for calculating steady-state plasma densities along magnetic field lines using diffusive equilibrium theory. The code extrapolates plasma parameters from a reference location to arbitrary positions along field lines, accounting for gravitational, centrifugal, and electrostatic potential energies in a rotating reference frame. Both serial and MPI-parallelized versions are included.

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
- Automated plotting with gnuplot

## Requirements

### Compilers
- **Serial version:** gfortran ≥ 10 (tested with gfortran 15.1)
- **MPI version:** mpifort (tested with Open MPI)
- Any compiler supporting F2003-F2018 standards should work

### Dependencies
- **gnuplot** ≥ 6.0 (for plotting only, tested with gnuplot 6.0)
- **MPI implementation** (for parallel version, e.g., Open MPI)

### Installation (macOS/Linux)

```bash
# Using Homebrew (macOS)
brew install gcc
brew install open-mpi    # Install after gcc for proper linking
brew install gnuplot

# Using conda
conda install -c conda-forge gfortran openmpi gnuplot

# On Linux (Ubuntu/Debian)
sudo apt-get install gfortran openmpi-bin libopenmpi-dev gnuplot
```

## File Structure

```
├── diffusive_equilibrium_mod.f90         # Physics core (densities, temperatures, κ)
├── special_functions.f90                 # Confluent U implementation (Zhang & Jin)
├── hyper_2f1.f90                         # Gauss hypergeometric ₂F₁ (Michel & Stoitsov)
├── npy_reader.f90                        # NPY reader for input files
├── basic_example_use_of_diffusive_equilibrium_code.f90      # Serial version example
├── basic_example_use_of_diffusive_equilibrium_code_mpi.f90  # MPI parallel version
├── Makefile                              # Build configuration with explicit targets
├── *.npy                                 # Input data files (field line, reference model)
└── output/                               # Generated PNG plots
```

## Quick Start

### Build and Run

The Makefile provides explicit targets for both serial and parallel versions:

#### Serial Version
```bash
make clean && make serial
./run_diff_eq
```

#### MPI Parallel Version
```bash
make clean && make parallel
mpirun -np 6 ./run_diff_eq_mpi    # Use 6 processors
```

#### Alternative: Edit Makefile and Use Default Target
You can also edit the Makefile to comment/uncomment the appropriate FC/TARGET/MAIN lines at the top, then use:
```bash
make clean && make all
```

### Additional Make Targets
```bash
make help       # Show all available targets and usage
make clean      # Remove all build artifacts (*.o, *.mod, executables)
```

## Available Distribution Functions

Change `dist_tag` in the source code before compilation. Each species can use different distributions, but the example uses the same for all:

```fortran
!character(len=32) :: dist_tag = 'Maxwellian'                    ! Bagenal & Sullivan (1981)
character(len=32) :: dist_tag = 'Aniso_Maxwellian'              ! Huang & Birmingham (1992) [DEFAULT]
!character(len=32) :: dist_tag = 'Aniso_Maxwellian_Const_Tperp'  ! Bagenal (1994)
!character(len=32) :: dist_tag = 'Aniso_Kappa'                   ! Meyer-Vernet et al. (1995)
!character(len=32) :: dist_tag = 'Aniso_Product_Kappa'           ! Nerney (2025)
!character(len=32) :: dist_tag = 'Fried_Egg'                     ! Nerney (2025)
```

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

## Performance

Performance for a single Io-aligned field line (1341 points, 10 species):

| Distribution Type | Serial (Wall Time) | MPI-6 cores (Wall Time) | Points/sec (Serial) | Points/sec (MPI) | Notes |
|------------------|-------------------|------------------------|-------------------|-----------------|-------|
| **Aniso_Maxwellian** | **0.19 sec** | 0.67 sec | 7,133 | 1,999 | Serial faster - MPI overhead exceeds benefit |
| **Aniso_Product_Kappa** | 3.53 sec | **1.72 sec** | 379 | 778 | ~2.0× speedup with MPI |
| **Fried_Egg** | 11.24 sec | **5.64 sec** | 119 | 238 | ~2.0× speedup with MPI |

**Performance Notes:**
- For simple distributions (Maxwellian, Aniso_Maxwellian), use the **serial version** - it's faster
- For complex distributions (Product Kappa, Fried_Egg) requiring special functions, **MPI provides ~2× speedup**
- MPI benefits increase with: multiple field lines, more processors, larger grids, complex distributions
- Overhead from MPI communication dominates for lightweight calculations

## MPI Implementation Details

The parallel version uses **static block decomposition** with 1-based Fortran indexing:
- Field line points are divided into approximately equal chunks
- Each MPI rank processes its assigned chunk independently  
- Results are gathered using `MPI_Gatherv`
- Only rank 0 performs I/O operations (reading input, writing plots)

Example distribution for 1341 points across 6 processors:
- Ranks 0-2: 224 points each
- Ranks 3-5: 223 points each

### Optimization Features
- I/O optimization: Only rank 0 reads files, then broadcasts to all ranks
- Minimal inter-process communication during computation
- Efficient gathering with pre-calculated displacements

## Input/Output

### Input Files (NPY format)
- Field line trace data: `s.npy`, `x.npy`, `y.npy`, `z.npy`, `rho.npy`, `r.npy`, `lat.npy`, `wlong.npy`, `B.npy`
- Reference model: `n0.npy`, `T0.npy`, `kappa0.npy`, `kappa_temps_0.npy`

### Output Files (PNG format)
Generated in current directory:
1. `deltaU_vs_lat.png` - Potential energy profile
2. `<dist>_n_vs_s.png` - Density vs arc length
3. `<dist>_n_vs_lat.png` - Density vs latitude
4. `<dist>_Tpar_vs_lat.png` - T_parallel vs latitude
5. `<dist>_Tperp_vs_lat.png` - T_perpendicular vs latitude
6. `<dist>_kappa_par_vs_lat.png` - κ_parallel vs latitude
7. `<dist>_kappa_perp_vs_lat.png` - κ_perpendicular vs latitude

Where `<dist>` is the distribution type (e.g., `Aniso_Maxwellian`)

## Example Usage

The example processes 10 plasma species along an Io-aligned field line:
- Ion species: O⁺, O²⁺, S⁺, S²⁺, S³⁺, H⁺, Na⁺, O⁺(hot)
- Electron populations: eh⁻ (hot), e⁻ (cold)

**Note:** The last species is always assumed to be core/cold electrons, adjusted for charge neutrality.

### Choosing the Right Version

For optimal performance:
1. **Use serial version for:**
   - Maxwellian or Aniso_Maxwellian distributions
   - Single field line calculations
   - Quick exploratory runs
   
2. **Use MPI version for:**
   - Aniso_Product_Kappa or Fried_Egg distributions
   - Multiple field lines (batch processing)
   - Large grids or production runs

## Compiler Optimization

The Makefile includes safe optimizations by default:
```makefile
FFLAGS = -O3 -funroll-loops -flto
```

For debugging:
```makefile
FFLAGS = -g -O0 -fbacktrace -fcheck=all -Wall
```

**Warning:** Avoid `-ffast-math` as it breaks IEEE compliance needed for NaN handling.

## Special Functions

External special function implementations included:
- **special_functions.f90**: Confluent hypergeometric U function (Zhang & Jin algorithm)
- **hyper_2f1.f90**: Gauss hypergeometric ₂F₁ function (Michel & Stoitsov implementation)

These carry their original licenses (see file headers).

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

Special function subroutines carry their original licenses (see headers).

## Tips and Troubleshooting

- **On Windows:** Use WSL or MSYS2 for Unix-like environment
- **For Intel compilers:** Set `FC=ifx` (or `FC=ifort` for older versions) in Makefile
- **Performance profiling:** Use `make profile-serial` or `make profile-parallel` targets
- **Memory issues:** For very large grids, consider chunking the field line processing
- **MPI tuning:** Experiment with different numbers of ranks - sometimes fewer is better due to overhead
- **Debugging MPI:** Use `mpirun -np 1 ./run_diff_eq_mpi` to test MPI code in serial mode
```
