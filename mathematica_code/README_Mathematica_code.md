```markdown
# Diffusive Equilibrium Code for Plasma Density Calculations (Mathematica Version)

## Overview

This Mathematica package provides tools for calculating steady-state plasma densities along magnetic field lines using diffusive equilibrium theory. The code extrapolates plasma parameters from a reference location to arbitrary positions along field lines, accounting for gravitational, centrifugal, and electrostatic potential energies in a rotating reference frame. This implementation leverages Mathematica's symbolic computation and parallel processing capabilities.

**Author:** Edward (Eddie) G. Nerney  
**Year:** 2025  
**Publication:** Nerney, E. G. (2025), *Journal of Geophysical Research: Space Physics*, https://doi.org/10.1029/2024JA033582  
**Code DOI:** [10.5281/zenodo.15623974](http://doi.org/10.5281/zenodo.15623974)

## Features

- Multiple distribution function models (Maxwellian, Anisotropic Maxwellian, Kappa distributions)
- **Automatic parallel computation using Mathematica's built-in parallel kernels**
- Support for multi-species plasmas with charge neutrality constraints
- Comprehensive temperature and kappa parameter calculations
- Example implementation for Jupiter's Io-aligned field line
- High-precision symbolic and numerical computation capabilities
- Optimized compiled functions for performance-critical sections

## Requirements

### Mathematica Version
- Tested on Mathematica 14.2
- Should work on any modern Mathematica version (≥ 12.0 recommended)

### Dependencies
- No external packages required (uses built-in Mathematica functions)
- Automatic parallel kernel management
- HDF5 import capability (built-in)

## File Structure

```
├── basic_example_use_of_diffusive_equilibrium_code.nb  # Main example notebook
├── diffusiveEquilibriumOptimized.wl                   # Core functions package
├── Io_aligned_field_line_trace.h5                     # Field line data (HDF5)
├── Nerney2025_1D_radial_ceq_reference_model.h5        # Reference model (HDF5)
└── Example_Test_Output/                               # Sample outputs by distribution type
```

## Quick Start

1. Open `basic_example_use_of_diffusive_equilibrium_code.nb` in Mathematica
2. Run the first cell to quit any existing kernel sessions (recommended):
   ```mathematica
   Quit[]
   ```
3. Run the main code cell to execute the entire analysis

The notebook will:
- Load the optimized package (`diffusiveEquilibriumOptimized.wl`)
- Launch parallel kernels automatically
- Process the Io-aligned field line
- Generate and save visualization plots

## Available Distribution Functions

Set the `speciesType` variable in the notebook to one of:

```mathematica
speciesType = "Maxwellian";               (* Bagenal & Sullivan (1981) *)
speciesType = "Aniso_Maxwellian";         (* Huang & Birmingham (1992) *)
speciesType = "Aniso_Maxwellian_const_Tperp"; (* Bagenal (1994) *)
speciesType = "Aniso_kappa";              (* Meyer-Vernet et al. (1995) *)
speciesType = "Aniso_product_kappa";      (* Nerney (2025) *)
speciesType = "Fried_Egg";                (* Nerney (2025) *)
```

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

## Performance

Performance on a 6-core 2.6 GHz Intel Core i7 (2019 MacBook Pro, 32 GB RAM) for a single Io-aligned field line (1341 points):

| Distribution Type | Execution Time | Notes |
|------------------|----------------|-------|
| Aniso_Maxwellian | **4.7 seconds** | Direct calculation, comparable to other implementations |
| Fried_Egg | 199.4 seconds | Slowest of all language implementations |
| Aniso_Product_Kappa | ~200 seconds | Uses numerical integration for special functions |

**Performance Notes:**
- Mathematica version is the slowest for complex distributions requiring special functions
- The implementation prioritizes accuracy and flexibility over raw performance
- Parallel kernels provide automatic load balancing
- For production runs with many field lines, consider Python or Fortran versions

## Parallel Processing

The code automatically:
- Launches available parallel kernels
- Distributes computations across kernels
- Uses `ParallelEvaluate` for initialization
- Employs `parallelDiffEq` function for main computations

Monitor parallel kernel usage:
```mathematica
kernelCount = Length[Kernels[]];
Print["Running with ", kernelCount, " parallel kernels"];
```

## Input/Output

### Input Files (HDF5 format)
- **Field line trace**: `Io_aligned_field_line_trace.h5`
  - Contains: `/s`, `/x`, `/y`, `/z`, `/rho`, `/r`, `/lat`, `/elong`, `/wlong`, `/B`
- **Reference model**: `Nerney2025_1D_radial_ceq_reference_model.h5`
  - Contains: `/n_0/`, `/T_0/`, `/kappa_0/`, `/kappa_temps_0/` for each species

### Output Files (PNG format)
Generated in current directory (600 dpi resolution):
1. `deltaU_vs_latitude.png` - Potential energy profile with local maxima
2. `<dist>_diff_eq_densities_vs_s_log_aligned_Io_fl.png` - Density vs arc length
3. `<dist>_diff_all_eq_densities_vs_lat_log_aligned_Io_fl.png` - Density vs latitude
4. `<dist>_all_diff_eq_Tpar_vs_lat_log_aligned_Io_fl.png` - T_parallel vs latitude
5. `<dist>_all_diff_eq_Tperp_vs_lat_log_aligned_Io_fl.png` - T_perpendicular vs latitude
6. `<dist>_all_diff_eq_kappa_par_vs_lat_log_aligned_Io_fl.png` - κ_parallel vs latitude
7. `<dist>_all_diff_eq_kappa_perp_vs_lat_log_aligned_Io_fl.png` - κ_perpendicular vs latitude

Where `<dist>` is the distribution type (e.g., `Aniso_Maxwellian`)

## Example Usage

The example processes 10 plasma species along an Io-aligned field line:
- Ion species: O⁺, O²⁺, S⁺, S²⁺, S³⁺, H⁺, Na⁺, O⁺(hot)
- Electron populations: eh⁻ (hot), e⁻ (cold)

Key code sections:
```mathematica
(* Set distribution type *)
speciesType = "Aniso_Maxwellian";

(* Planet and corotation *)
planet = "Jupiter";
fcor = 1.0;  (* Fraction of corotation *)

(* Main computation using parallel processing *)
{nOut, phi, TparOut, TperpOut, kappaparOut, kappaperpOut} = 
    DiffusiveEquilibriumOptimized`parallelDiffEq[
        Pos, Pos0, Bratio, species0, deltaU, planet, fcor, npointsfl];
```

**Note:** The last species is always assumed to be core/cold electrons, adjusted for charge neutrality.

## Data Storage

Results can be saved and loaded using Mathematica's native format:
```mathematica
(* Save results *)
Export["Diff_eq_plasma_parameter_along_Io_aligned_fl.mx", 
       {n, TPar, TPerp, kappaPar, kappaPerp, phi, deltaU}];

(* Load results *)
{nLoaded, TParLoaded, TPerpLoaded, kappaParLoaded, kappaPerpLoaded, 
 phiLoaded, deltaULoaded} = Import["Diff_eq_plasma_parameter_along_Io_aligned_fl.mx"];
```

## Optimization Features

The `diffusiveEquilibriumOptimized.wl` package includes:
- **Compiled functions** for performance-critical calculations
- **Packed arrays** for memory efficiency
- **Vectorized operations** where possible
- **Automatic memoization** for repeated calculations
- **Efficient root-finding** algorithms

## Visualization

The code generates publication-quality plots using Mathematica's visualization capabilities:
- Log-scale plots for densities and temperatures
- Automatic legend generation with proper superscripts/subscripts
- Grid lines and appropriate axis labels
- High-resolution export (600 dpi)

## Tips and Troubleshooting

- **Memory management**: Run `Quit[]` before starting to clear previous sessions
- **Parallel kernels**: Ensure sufficient RAM for parallel kernels (each uses ~500 MB)
- **Performance**: For faster execution with simpler distributions, reduce parallel kernels
- **Accuracy**: Mathematica maintains arbitrary precision where possible
- **Special functions**: Built-in hypergeometric functions provide high accuracy but slower speed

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

Mathematica's built-in special functions and parallel computing capabilities enable high-precision calculations with automatic load balancing.
```
