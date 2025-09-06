```markdown
# Diffusive Equilibrium Code for Plasma Density Calculations (IDL Version)

## Overview

This IDL package provides tools for calculating steady-state plasma densities along magnetic field lines using diffusive equilibrium theory. The code extrapolates plasma parameters from a reference location to arbitrary positions along field lines, accounting for gravitational, centrifugal, and electrostatic potential energies in a rotating reference frame.

**Author:** Edward (Eddie) G. Nerney  
**Year:** 2025  
**Publication:** Nerney, E. G. (2025), *Journal of Geophysical Research: Space Physics*, https://doi.org/10.1029/2024JA033582  
**Code DOI:** [10.5281/zenodo.15623974](http://doi.org/10.5281/zenodo.15623974)

## Features

- Multiple distribution function models (Maxwellian, Anisotropic Maxwellian, Kappa distributions)
- Support for multi-species plasmas with charge neutrality constraints
- Comprehensive temperature and kappa parameter calculations
- Example implementation for Jupiter's Io-aligned field line
- Special functions (hyp2f1, hyperu) implemented via numerical quadrature

## Requirements

### IDL Version
- Tested on IDL 8.8.3
- Should work on any modern IDL version

### Dependencies
- Standard IDL installation (no additional libraries required)
- Numerical integration routines included (qpint1d.pro)

## File Structure

```
├── diffusive_equilibrium.pro                     # Core functions
├── basic_example_use_of_diffusive_equilibrium_code.pro  # Test example
├── hyp2f1.pro                                    # Hypergeometric 2F1 function
├── hyperu.pro                                    # Confluent hypergeometric U function
├── qpint1d.pro                                   # Numerical quadrature integration
├── Io_aligned_field_line_trace_JRM33+con2020_dlat=0.1_degree.h5  # Field line data
├── Nerney2025_reference_model_4-10RJ.h5         # Reference model
└── Example_Test_Output/                          # Sample outputs by distribution type
```

## Quick Start

### Compile and Run

```idl
IDL> @diffusive_equilibrium
IDL> basic_example_use_of_diffusive_equilibrium_code
```

This compiles helper functions from `diffusive_equilibrium.pro` and processes a single Io-aligned field line at Jupiter, saving plots as PNG files.

## Available Distribution Functions

The code supports six distribution function types, set via `type_` string variable:

1. **`'Maxwellian'`** - Isotropic Maxwellian (Bagenal & Sullivan, 1981)
2. **`'Aniso_Maxwellian'`** - Anisotropic Maxwellian (Huang & Birmingham, 1992)
3. **`'Aniso_Maxwellian_Const_Tperp'`** - Constant perpendicular temperature (Bagenal, 1994; Mei et al., 1995)
4. **`'Aniso_Kappa'`** - Standard anisotropic kappa (Meyer-Vernet et al., 1995; Moncuquet et al., 2002)
5. **`'Aniso_Product_Kappa'`** - Product kappa distribution (Nerney, 2025)
6. **`'Fried_Egg'`** - "Fried-Egg" distribution: Maxwellian parallel, kappa perpendicular (Nerney, 2025)

Different distribution types can be assigned to different species.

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

### Field Line Trace Data (HDF5 format)
- **s**: Arc length along field line (RJ)
- **x, y, z**: Cartesian coordinates (RJ)
- **rho**: Cylindrical radius (RJ)
- **r**: Radial distance (RJ)
- **lat**: Latitude (degrees)
- **B**: Magnetic field magnitude (nT)

Data interpolated to 0.1 degree latitude resolution (1365 points)

### Reference Model (HDF5 format)
- **rho_ceq**: Centrifugal equator radii (4-10 RJ, 601 points)
- **n0**: Reference densities (cm⁻³) [601×10 array]
- **T0**: Reference temperatures (eV) [601×10 array]
- **kappa0**: Reference kappa values [601×10 array]
- **kappaT0**: Characteristic temperatures for kappa fits [601×10 array]
- **species**: Species names as byte array

## Example Usage

The example processes 10 plasma species along an Io-aligned field line:
- Ion species: O⁺, O²⁺, S⁺, S²⁺, S³⁺, H⁺, Na⁺, O⁺(hot)
- Electron populations: e⁻(hot), e⁻(cold)

```idl
; Set distribution type
type_ = 'Aniso_Maxwellian'  ; or 'Fried_Egg', 'Aniso_Kappa', etc.
species_type = REPLICATE(type_, nspec)

; Define planet and corotation
planet_ = 'Jupiter'
fcor = 1.0  ; Fraction of corotation (1.0 = perfect corotation)

; Run diffusive equilibrium calculation
res = DIFF_EQ(pos, pos0, B_ratio, species_arr, deltaU, planet_, fcor)
```

**Note:** The last species is always assumed to be core/cold electrons, adjusted for charge neutrality.

## Special Functions Implementation

For `Aniso_Product_Kappa` and `Fried_Egg` distributions, special functions not available in standard IDL are provided:

- **hyp2f1.pro**: Gauss hypergeometric function ₂F₁(a,b;c;z) via numerical quadrature
- **hyperu.pro**: Confluent hypergeometric function U(a,b,z) via numerical quadrature
- **qpint1d.pro**: Adaptive 1D numerical integration (based on QUADPACK)

These use numerical integration and are slower than native implementations.

## Output

The code generates:
- Plasma densities n(s) in cm⁻³
- Parallel and perpendicular temperatures in eV
- Kappa parameters (where applicable)
- Electrostatic potential φ in volts
- Centrifugal + gravitational potential difference ΔU in J/kg
- Visualization plots saved as PNG files (500 dpi)

Six plots are generated:
1. Density vs arc length
2. Density vs latitude
3. T_parallel vs latitude
4. T_perpendicular vs latitude
5. κ_parallel vs latitude
6. κ_perpendicular vs latitude

## Performance

Performance on a 6-core 2.6 GHz Intel Core i7 (2019 MacBook Pro, 32 GB RAM) for a single Io-aligned field line (1365 points):

| Distribution Type | Execution Time | Notes |
|------------------|----------------|-------|
| Aniso_Maxwellian | ~4.7 seconds   | Direct calculation |
| Fried_Egg        | ~104.7 seconds | Uses numerical quadrature for special functions |
| Aniso_Product_Kappa | ~100+ seconds | Uses numerical quadrature for special functions |

**Performance Note:** Distribution types requiring special functions (Product Kappa, Fried-Egg) are significantly slower due to numerical integration. For processing many field lines with these distributions, consider using the parallelized Python or Fortran versions instead.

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

Numerical integration routines (qpint1d.pro) based on QUADPACK Fortran package by Piessens et al. (1983), IDL implementation by Craig Markwardt.
```
