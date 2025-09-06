```markdown
# Diffusive Equilibrium Code with Phase Space Hole (PSH) Approximation

## Overview

This Python package provides tools for calculating steady-state plasma densities along magnetic field lines using diffusive equilibrium theory with phase space hole (PSH) approximation. The code extrapolates plasma parameters from a reference location to arbitrary positions along field lines, accounting for gravitational, centrifugal, and electrostatic potential energies in a rotating reference frame. The PSH approximation is applied at locations above local maxima in the potential energy along field lines.

**Author:** Edward (Eddie) G. Nerney  
**Year:** 2025  
**Publication:** Nerney, E. G. (2025), *Journal of Geophysical Research: Space Physics*, https://doi.org/10.1029/2024JA033582  
**Code DOI:** [10.5281/zenodo.15623974](http://doi.org/10.5281/zenodo.15623974)

## Features

- Multiple distribution function models (Maxwellian, Anisotropic Maxwellian, Kappa distributions)
- **Phase space hole approximation for regions above local maxima**
- Support for multi-species plasmas with charge neutrality constraints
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

```bash
python Basic_Example_use_of_Diffusive_Equilibrium_code_with_psh.py
```

This loads helper functions from `diffusive_equilibrium_psh.py` and processes a single Io-aligned field line at Jupiter, automatically applying the phase space hole approximation where appropriate.

## Phase Space Hole (PSH) Approximation

The PSH approximation is automatically applied at locations along the field line where particles would need to overcome local maxima in the combined gravitational and centrifugal potential. At these locations (s_c), the code:

1. Identifies local maxima in ΔU (potential energy per unit mass)
2. Applies the PSH approximation for positions above these maxima
3. Maintains physical consistency while accounting for trapped particle populations

This feature is particularly important for:
- High-latitude regions along Jovian field lines
- Regions where centrifugal confinement creates potential barriers
- Accurate modeling of particle distributions in complex potential landscapes

## Available Distribution Functions

The code supports six distribution function types, set via `species_type`:

1. **`'Maxwellian'`** - Isotropic Maxwellian (Bagenal & Sullivan, 1981)
2. **`'Aniso_Maxwellian'`** - Anisotropic Maxwellian (Huang & Birmingham, 1992)
3. **`'Aniso_Maxwellian_Const_Tperp'`** - Constant perpendicular temperature (Bagenal, 1994; Mei et al., 1995)
4. **`'Aniso_Kappa'`** - Standard anisotropic kappa (Meyer-Vernet et al., 1995; Moncuquet et al., 2002)
5. **`'Aniso_Product_Kappa'`** - Product kappa distribution (Nerney, 2025)
6. **`'Fried_Egg'`** - "Fried-Egg" distribution: Maxwellian parallel, kappa perpendicular (Nerney, 2025)

Different distribution types can be assigned to different species.

## File Structure

```
├── diffusive_equilibrium_psh.py                  # Core functions with PSH
├── Basic_Example_use_of_Diffusive_Equilibrium_code_with_psh.py  # Example with PSH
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
- **Phase space holes considered at local potential maxima**

### Key Physical Parameters

- **T_parallel (T_par)**: Given temperature parameter
- **T_perpendicular (T_perp)**: A × T_par, where A = T_perp/T_par (Anisotropy Factor)
- **κ (kappa)**: Shape parameter for non-Maxwellian distributions
- **λ (lambda)**: κ_perp/κ_par ratio for product kappa distributions
- **s_c**: Location of local maxima where PSH approximation is applied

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

```python
from diffusive_equilibrium_psh import *

# Define species and distribution type
species_type = ['Aniso_Maxwellian'] * nspec

# Define planet and corotation
planet = 'Jupiter'
fcor = 1.0  # Fraction of corotation (1.0 = perfect corotation)

# Calculate diffusive equilibrium with PSH
result = diff_eq(Pos, Pos0, Bratio, species_0, deltaU, planet, fcor)
# PSH approximation automatically applied at local maxima
```

**Note:** The last species is always assumed to be core/cold electrons, adjusted for charge neutrality. Hot species are treated as individual distributions (typically Maxwellian). Proper treatment would include hots with cold core as a single kappa distribution (see Nerney, 2025).

## Output

The code generates:
- Plasma densities n(s) in cm⁻³ (with PSH corrections where applicable)
- Parallel and perpendicular temperatures in eV
- Kappa parameters (where applicable)
- Electrostatic potential φ in volts
- Centrifugal + gravitational potential difference ΔU in J/kg
- Identification of PSH regions (local maxima locations)
- Visualization plots saved as PNG files (600 dpi)

Output can be saved as compressed numpy arrays:
```python
np.savez_compressed(filename, n=n, T_par=T_par, T_perp=T_perp, 
                   kappa_par=kappa_par, kappa_perp=kappa_perp, 
                   phi=phi, deltaU=deltaU)
```

## PSH Implementation Details

The phase space hole approximation:
1. Automatically identifies local maxima in the potential energy profile
2. Applies appropriate boundary conditions at these "choke points"
3. Maintains charge neutrality while accounting for trapped populations
4. Provides smooth transitions between accessible and inaccessible regions

This is particularly important for:
- Accurate density profiles at high latitudes
- Proper treatment of mirror-trapped populations
- Realistic modeling of Jovian magnetospheric plasma distribution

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

The phase space hole approximation implementation follows established plasma physics principles for treating trapped particle populations in complex potential structures.
```
