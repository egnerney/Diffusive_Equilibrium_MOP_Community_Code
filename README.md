```markdown
# Diffusive Equilibrium Code for Plasma Density Calculations

## Overview

This repository provides a comprehensive suite of tools for calculating steady-state plasma densities along magnetic field lines using diffusive equilibrium theory. The code extrapolates plasma parameters from a reference location to arbitrary positions along field lines, accounting for gravitational, centrifugal, and electrostatic potential energies in a rotating reference frame. Multiple implementations are provided in different programming languages to serve the diverse needs of the Magnetospheres of the Outer Planets (MOP) community.

**Author:** Edward (Eddie) G. Nerney  
[github](https://github.com/egnerney/Diffusive_Equilibrium_MOP_Community_Code)
**Year:** 2025  
**Publication:** Nerney, E. G. (2025), *Diffusive Equilibrium: Modeling Anisotropic Maxwellian and Kappa Field Line Distributions in Io's Plasma Torus Using Multi-Fluid and Kinetic Approaches*, Journal of Geophysical Research: Space Physics, https://doi.org/10.1029/2024JA033582  
**Code DOI:** [10.5281/zenodo.15623974](http://doi.org/10.5281/zenodo.15623974)

## Key Features

- **Six distribution function models**: Maxwellian, Anisotropic Maxwellian (with constant T_perp variant), Anisotropic Kappa, Product Kappa, and "Fried-Egg" distributions
- **Phase Space Hole (PSH) approximation**: Advanced treatment of trapped particle populations at local potential maxima (Python_code_with_phase_space_holes implementation)
- **Flexible multi-species support**: Works with any number of plasma species; charge neutrality maintained via electrons (must be final species)
- **Parallel computing options**: MPI parallelization (Fortran, C++), CPU parallelization (Python), automatic parallelization (Mathematica)
- **Comprehensive outputs**: Densities, parallel/perpendicular temperatures, kappa parameters, electrostatic potential
- **Example implementation**: Io-aligned field line at Jupiter with empirical reference model (10 species example provided)

## Available Implementations

| Language | Directory | Serial | Parallel | PSH Support | Performance | Best For |
|----------|-----------|--------|----------|-------------|-------------|----------|
| **Python** | `Python_code/` | Y | Y (CPU) | N | Good | General use, flexibility |
| **Python (PSH)** | `Python_code_with_phase_space_holes/` | Y | N | Y | Good | PSH modeling |
| **Fortran** | `Fortran_code/` | Y | Y (MPI) | N | Excellent | High performance, production runs |
| **C++** | `cpp_code/` | Y | Y (MPI) | N | Excellent | High performance, cross-platform |
| **MATLAB** | `MATLAB_code/` | Y | N | N | Good | Interactive analysis, visualization |
| **IDL** | `IDL_code/` | Y | N | N | Moderate | Legacy systems, space physics community |
| **Mathematica** | `Mathematica_code/` | Y | Y (Auto) | N | Moderate | Symbolic computation, exploration |

## Physics Background

The code implements diffusive equilibrium theory for magnetospheric plasmas under these assumptions:
- Plasma frozen to magnetic field lines (ExB drift equilibrium)
- No significant cross-field diffusion (Alfven's frozen-in flux theorem)
- Steady-state conditions with no sources or losses
- Energy and magnetic moment conservation
- Charge neutrality maintained (scales >> Debye length)
- Rotating reference frame (corotation with planet)

### Distribution Functions

1. **Maxwellian** - Isotropic thermal distribution (Bagenal & Sullivan, 1981)
2. **Anisotropic Maxwellian** - Different parallel/perpendicular temperatures (Huang & Birmingham, 1992)
3. **Anisotropic Maxwellian (Const T_perp)** - Constant perpendicular temperature (Bagenal, 1994; Mei et al., 1995)
4. **Anisotropic Kappa** - Standard kappa with power-law tails (Meyer-Vernet et al., 1995; Moncuquet et al., 2002)
5. **Anisotropic Product Kappa** - Decoupled parallel/perpendicular kappa (Nerney, 2025)
6. **"Fried-Egg"** - Maxwellian parallel, kappa perpendicular (Nerney, 2025)

### Phase Space Hole (PSH) Approximation

The PSH approximation (available in Python_code_with_phase_space_holes implementation) accounts for trapped particle populations at local maxima in the combined gravitational and centrifugal potential. This is particularly important for:
- High-latitude regions along Jovian field lines
- Regions where centrifugal confinement creates potential barriers
- Accurate modeling of particle distributions in complex potential landscapes

See `psh_writeup.pdf` for detailed mathematical formulation.

## Quick Start

### Choose Your Implementation

1. **For general use**: Use Python version
   ```bash
   cd Python_code/
   python Basic_Example_use_of_Diffusive_Equilibrium_code.py
   ```

2. **For PSH modeling**: Use Python with phase space holes
   ```bash
   cd Python_code_with_phase_space_holes/
   python Basic_Example_use_of_Diffusive_Equilibrium_code_with_psh.py
   ```

3. **For high-performance computing**: Use Fortran or C++ with MPI
   ```bash
   cd Fortran_code/
   make clean && make parallel
   mpirun -np 6 ./run_diff_eq_mpi
   ```

4. **For interactive analysis**: Use MATLAB
   ```matlab
   cd MATLAB_code/
   Basic_Example_use_of_Diffusive_Equilibrium
   ```

### Example Application

The provided example processes 10 plasma species along an Io-aligned field line:
- **Ions**: O+, O2+, S+, S2+, S3+, H+, Na+, O+(hot)
- **Electrons**: e-(hot), e-(cold)

**Important**: The code works with any number of species. The final species must always be electrons (typically cold/core electrons) to maintain charge neutrality.

Reference conditions at centrifugal equator (5.89 RJ):
- Empirical density and temperature profiles from Voyager, Galileo, and Juno observations
- Field line traced using JRM33 + Con2020 magnetic field models

## Performance Comparison

Execution times for single Io-aligned field line (~1341-1365 points, 10 species):

| Distribution | Python | Python+PSH | Fortran | C++ | MATLAB | IDL | Mathematica |
|-------------|--------|------------|---------|-----|--------|-----|-------------|
| Aniso_Maxwellian | 2.5s | 2.5s | **0.19s** | 0.50s | 0.7s | 4.7s | 4.7s |
| Fried_Egg | 19s | 19s | 11.2s | 10.2s | 54.6s | 104.7s | 199.4s |
| With MPI (6 cores) | 6.9s* | - | **5.6s** | 5.0s | - | - | Auto |

*Python CPU parallelization; bold indicates best performance

## Input Data

### Field Line Trace
- JRM33 (degree 13) internal field model
- Con2020 current sheet model (integral version)
- 0.1 degree latitude resolution interpolation
- Contains: position (x,y,z), magnetic field B, coordinates (r, rho, lat, longitude)

### Reference Model
- 1D radial centrifugal equator model (4-10 RJ)
- Empirical fits to multi-instrument observations
- Kappa fits to isotropic double Maxwellians
- Plasma species parameters (example uses 10 species, but any number supported)

## Output Products

All implementations generate:
- **Plasma densities** n(s) [cm^-3]
- **Temperatures** T_parallel(s), T_perp(s) [eV]
- **Kappa parameters** kappa_parallel(s), kappa_perp(s) 
- **Electrostatic potential** phi(s) [V]
- **Potential energy** Delta_U(s) [J/kg]
- **Visualization plots** (PNG format, publication quality)

Example outputs are provided in the `Example_Test_output/` subdirectory within each implementation folder.

## Installation Requirements

### Minimal (Python)
```bash
pip install numpy scipy matplotlib
```

### Full Installation (all languages)
- Python 3.8+ with numpy, scipy, matplotlib
- Fortran compiler (gfortran 10+) with MPI
- C++ compiler (C++17) with MPI
- MATLAB R2018b+ (no toolboxes required)
- IDL 8.0+
- Mathematica 12.0+
- gnuplot 6.0+ (for Fortran/C++ plotting)

## Repository Structure

```
diffusive-equilibrium/
├── README.md                                # This file
├── LICENSE                                  # MIT License
├── psh_writeup.pdf                         # Phase space hole mathematical details
├── Python_code/                            # Standard Python implementation
│   └── Example_Test_output/                # Example outputs for all distributions
├── Python_code_with_phase_space_holes/     # Python with PSH support
│   └── Example_Test_output/                # Example outputs with PSH
├── Fortran_code/                           # Fortran implementation (serial/MPI)
│   └── Example_Test_output/                # Example outputs for all distributions
├── cpp_code/                               # C++ implementation (serial/MPI)
│   └── Example_Test_output/                # Example outputs for all distributions
├── MATLAB_code/                            # MATLAB implementation
│   └── Example_Test_output/                # Example outputs for all distributions
├── IDL_code/                               # IDL implementation
│   └── Example_Test_output/                # Example outputs for all distributions
└── Mathematica_code/                       # Mathematica implementation
    └── Example_Test_output/                # Example outputs for all distributions
```

## Citation

If you use this code in your research, please cite:

```bibtex
@article{nerney2025diffusive,
  title={Diffusive Equilibrium: Modeling Anisotropic Maxwellian and Kappa Field Line Distributions in Io's Plasma Torus Using Multi-Fluid and Kinetic Approaches},
  author={Nerney, Edward G.},
  journal={Journal of Geophysical Research: Space Physics},
  year={2025},
  doi={10.1029/2024JA033582}
}
```

**Code Archive:** https://doi.org/10.5281/zenodo.15623974

## Contributing

Contributions are welcome! Please:
1. Fork the repository
2. Create a feature branch
3. Submit a pull request with a clear description
4. Include appropriate tests/validation

For bug reports or feature requests, please open an issue on GitHub.

## License

MIT License - see LICENSE file for details

Copyright (c) 2025 Edward (Eddie) G. Nerney

## Acknowledgments

- Field line traces generated using [MOP Community Code](https://lasp.colorado.edu/mop/missions/juno/community-code/) (Wilson et al., 2023)
- JRM33 magnetic field model (Connerney et al., 2022)
- Con2020 current sheet model (Connerney et al., 2020)
- Special function implementations from various open-source libraries (see individual READMEs)

## Contact

For questions or collaborations related to this code:
- Open an issue on GitHub
- Email me at EGNerney@gmail.com

## Related Resources

- [MOP Community Code](https://lasp.colorado.edu/mop/missions/juno/community-code/)
- [Juno Mission](https://www.missionjuno.swri.edu/)
```
