```markdown
# Diffusive Equilibrium Code for Plasma Density Calculations

## Overview

This Python package provides tools for calculating steady-state plasma densities along magnetic field lines using diffusive equilibrium theory. The code extrapolates plasma parameters from a reference location to arbitrary positions along field lines, accounting for gravitational, centrifugal, and electrostatic potential energies in a rotating reference frame.

**Author:** Edward (Eddie) G. Nerney  
**Year:** 2025  
**Publication:** Nerney, E. G. (2025), *Journal of Geophysical Research: Space Physics*, https://doi.org/10.1029/2024JA033582  
**Code DOI:** [10.5281/zenodo.15623974](http://doi.org/10.5281/zenodo.15623974)

## Features

- Multiple distribution function models (Maxwellian, Anisotropic Maxwellian, Kappa distributions)
- Support for multi-species plasmas with charge neutrality constraints
- CPU-parallelized version for improved performance with complex distributions
- Comprehensive temperature and kappa parameter calculations
- Example implementation for Jupiter's Io-aligned field line

## Requirements

### Python Version
- Tested on Python 3.8.20 and 3.12.10
- Should work on any modern Python version

### Dependencies
- **numpy** (tested: 1.24.4, 2.2.6)
- **scipy** (tested: 1.10.1, 1.15.2)
- **matplotlib** (tested: 3.7.3, 3.10.3) - for plotting in example scripts

### Installation

```bash
# Using conda
conda install numpy scipy matplotlib

# Using pip
pip install numpy scipy matplotlib
```

**Note:** If using numpy 1.x to load .npz files created with numpy 2.x, uncomment the compatibility lines at the top of the test scripts:
```python
import sys
if not hasattr(np, '_core') and hasattr(np, 'core'):
    sys.modules['numpy._core'] = np.core
    sys.modules['numpy._core.multiarray'] = np.core.multiarray
```

## Quick Start

### Basic Serial Version

```bash
python Basic_Example_use_of_Diffusive_Equilibrium_code.py
```

This loads helper functions from `diffusive_equilibrium.py` and processes a single Io-aligned field line at Jupiter.

### CPU-Parallelized Version

```bash
python Basic_Example_use_of_Diffusive_Equilibrium_code_cpu_parallelized.py
```

This loads helper functions from `diffusive_equilibrium_cpu_parallelized.py`. The parallelized version provides significant performance benefits for computationally intensive distributions.

## Available Distribution Functions

The code supports six distribution function types, set via `species_type`:

1. **`'Maxwellian'`** - Isotropic Maxwellian (Bagenal & Sullivan, 1981)
2. **`'Aniso_Maxwellian'`** - Anisotropic Maxwellian (Huang & Birmingham, 1992)
3. **`'Aniso_Maxwellian_const_Tperp'`** - Constant perpendicular temperature (Bagenal, 1994; Mei et al., 1995)
4. **`'Aniso_kappa'`** - Standard anisotropic kappa (Meyer-Vernet et al., 1995; Moncuquet et al., 2002)
5. **`'Aniso_product_kappa'`** - Product kappa distribution (Nerney, 2025)
6. **`'Fried_Egg'`** - "Fried-Egg" distribution: Maxwellian parallel, kappa perpendicular (Nerney, 2025)

Different distribution types can be assigned to different species.

## File Structure

```
├── diffusive_equilibrium.py                      # Core functions (serial)
├── diffusive_equilibrium_cpu_parallelized.py     # Parallel implementation
├── Basic_Example_use_of_Diffusive_Equilibrium_code.py           # Serial example
├── Basic_Example_use_of_Diffusive_Equilibrium_code_cpu_parallelized.py  # Parallel example
├── Io_aligned_field_line_trace_JRM33+con2020_dlat=0.1_degree.npz  # Field line data
├── Nerney2025_1D_radial_ceq_reference_model_4-10RJ_601pts_dr=0.01RJ.npz  # Reference model
└── Example_Test_Output/                          # Sample outputs by distribution type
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

## Input Data Format

### Field Line Trace Data (`Io_aligned_field_line_trace_JRM33+con2020_dlat=0.1_degree.npz`)
- Interpolated to 0.1 degree latitude resolution using scipy.interpolate.PchipInterpolator
- JRM33 (13 spherical harmonics) + Con2020 (integral version) field models
- Contains: s, x, y, z, rho, r, lat, elong, wlong, B (1365 points)

### Reference Model (`Nerney2025_1D_radial_ceq_reference_model_4-10RJ_601pts_dr=0.01RJ.npz`)
- 1D radial centrifugal equator empirical model (4-10 RJ, 601 points)
- Contains dictionaries: n_0, T_0, kappa_0, kappa_temps_0
- Kappa fits to isotropic double Maxwellians (see Nerney, 2025)

## Example Usage

The example processes 10 plasma species along an Io-aligned field line:
- Ion species: O⁺, O²⁺, S⁺, S²⁺, S³⁺, H⁺, Na⁺, O⁺(hot)
- Electron populations: eh⁻ (hot), e⁻ (core/cold)

**Note:** The last species is always assumed to be core/cold electrons, adjusted for charge neutrality. Hot species are treated as individual distributions (typically Maxwellian). Proper treatment would include hots with cold core as a single kappa distribution (see Nerney, 2025).

## Output

The code generates:
- Plasma densities n(s) in cm⁻³
- Parallel and perpendicular temperatures in eV
- Kappa parameters (where applicable)
- Electrostatic potential φ in volts
- Centrifugal + gravitational potential difference ΔU in J/kg
- Visualization plots saved as PNG files (600 dpi)

Output can be saved as compressed numpy arrays:
```python
np.savez_compressed(filename, n=n, T_par=T_par, T_perp=T_perp, 
                   kappa_par=kappa_par, kappa_perp=kappa_perp, 
                   phi=phi, deltaU=deltaU)
```

## Performance

Performance on a 6-core 2.6 GHz Intel Core i7 (2019 MacBook Pro, 32 GB RAM) for a single Io-aligned field line (1365 points):

| Distribution Type | Serial Version | Parallel Version | Speedup |
|------------------|----------------|------------------|---------|
| Aniso_Maxwellian | ~2.5 seconds   | ~2.5 seconds     | 1.0x    |
| Fried_Egg        | ~19 seconds    | ~6.85 seconds    | 2.8x    |

The parallelized version shows significant benefits for:
- Computationally intensive distributions (Product Kappa, Fried-Egg)
- Processing multiple field lines simultaneously
- Systems with more CPU cores

**Note:** Most performance gains from parallelization are realized with the slower distribution functions or when processing many field lines.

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
```
