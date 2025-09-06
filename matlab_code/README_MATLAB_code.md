```markdown
# Diffusive Equilibrium Code for Plasma Density Calculations (MATLAB Version)

## Overview

This MATLAB package provides tools for calculating steady-state plasma densities along magnetic field lines using diffusive equilibrium theory. The code extrapolates plasma parameters from a reference location to arbitrary positions along field lines, accounting for gravitational, centrifugal, and electrostatic potential energies in a rotating reference frame.

**Author:** Edward (Eddie) G. Nerney  
**Year:** 2025  
**Publication:** Nerney, E. G. (2025), *Journal of Geophysical Research: Space Physics*, https://doi.org/10.1029/2024JA033582  
**Code DOI:** [10.5281/zenodo.15623974](http://doi.org/10.5281/zenodo.15623974)

## Features

- Multiple distribution function models (Maxwellian, Anisotropic Maxwellian, Kappa distributions)
- Support for multi-species plasmas with charge neutrality constraints
- Comprehensive temperature and kappa parameter calculations
- Example implementation for Jupiter's Io-aligned field line
- Object-oriented design with Species class
- Native MATLAB visualization capabilities

## Requirements

### MATLAB Version
- Tested on MATLAB R2024b
- Should work with any modern MATLAB version (≥ R2018b recommended)
- **No external toolboxes required** (uses only basic MATLAB functionality)

## File Structure

```
├── Basic_Example_use_of_Diffusive_Equilibrium.m       # Main example script
├── plasma.m                                           # Core plasma physics functions
├── Species.m                                         # Species class definition
├── Io_aligned_field_line_trace_JRM33+con2020_dlat=0.1_degree.mat  # Field line data
├── Nerney2025_reference_model_4-10RJ.mat             # Reference model data
└── Example_Test_Output/                              # Sample outputs by distribution type
```

## Quick Start

1. Open MATLAB and navigate to the code directory
2. Run the main example script:
```matlab
Basic_Example_use_of_Diffusive_Equilibrium
```

The script will:
- Load field line and reference model data
- Create 10 species objects with specified parameters
- Calculate diffusive equilibrium along the field line
- Generate and save visualization plots

## Available Distribution Functions

Set the `dist_type` variable in the script to one of:

```matlab
dist_type = repmat({'Maxwellian'}, 1, nspec);               % Bagenal & Sullivan (1981)
dist_type = repmat({'Aniso_Maxwellian'}, 1, nspec);         % Huang & Birmingham (1992)
dist_type = repmat({'Aniso_Maxwellian_const_Tperp'}, 1, nspec); % Bagenal (1994)
dist_type = repmat({'Aniso_kappa'}, 1, nspec);              % Meyer-Vernet et al. (1995)
dist_type = repmat({'Aniso_product_kappa'}, 1, nspec);      % Nerney (2025)
dist_type = repmat({'Fried_Egg'}, 1, nspec);                % Nerney (2025)
```

Different distribution types can be assigned to different species by modifying individual elements of the cell array.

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
| Aniso_Maxwellian | **0.7 seconds** | Fastest implementation across all languages |
| Fried_Egg | 54.6 seconds | Uses numerical integration for special functions |
| Aniso_Product_Kappa | ~55 seconds | Similar complexity to Fried_Egg |

**Performance Notes:**
- MATLAB version shows excellent performance for simple distributions
- Optimized vectorization where possible
- Built-in numerical integration for special functions
- For production runs with many field lines, consider MATLAB's Parallel Computing Toolbox

## Input/Output

### Input Files (MAT format)

**Field Line Trace Data:** `Io_aligned_field_line_trace_JRM33+con2020_dlat=0.1_degree.mat`
- `s`: Arc length along field line (RJ)
- `x, y, z`: Cartesian coordinates (RJ)
- `rho`: Cylindrical radius (RJ)
- `r`: Radial distance (RJ)
- `lat`: Latitude (degrees)
- `wlong`: West longitude (degrees)
- `B`: Magnetic field magnitude (nT)

**Reference Model:** `Nerney2025_reference_model_4-10RJ.mat`
- `n0`: Reference densities [601×10] (cm⁻³)
- `T0`: Reference temperatures [601×10] (eV)
- `kappa0`: Reference kappa values [601×10]
- `kappaT0`: Characteristic temperatures for kappa fits [601×10] (eV)
- `species`: Cell array of species names

### Output Files (PNG format)

Generated plots saved in current directory:
1. `<dist>_densities_vs_s.png` - Density vs arc length
2. `<dist>_densities_vs_lat.png` - Density vs latitude
3. `<dist>_Tpar_vs_lat.png` - T_parallel vs latitude
4. `<dist>_Tperp_vs_lat.png` - T_perpendicular vs latitude
5. `<dist>_kappa_par_vs_lat.png` - κ_parallel vs latitude
6. `<dist>_kappa_perp_vs_lat.png` - κ_perpendicular vs latitude

Where `<dist>` is the distribution type (e.g., `Aniso_Maxwellian`)

## Example Usage

The example processes 10 plasma species along an Io-aligned field line:
- Ion species: O⁺, O²⁺, S⁺, S²⁺, S³⁺, H⁺, Na⁺, O⁺(hot)
- Electron populations: eh⁻ (hot), e⁻ (cold)

Key code sections:
```matlab
% Set distribution type for all species
dist_type = repmat({'Aniso_Maxwellian'}, 1, nspec);

% Create Species objects
for i = 1:nspec
    species_0{i} = Species( ...
        species_names{i}, ...
        species_m(i)*kg_per_u, ...
        species_q(i)*ELEMENTARY_CHARGE, ...
        species_T(i)*ELEMENTARY_CHARGE, ...
        A0_array(i), ...
        species_kval(i), ...
        lam_array(i), ...
        species_n(i), ...
        dist_type{i} ...
    );
end

% Main computation loop
for ipt = 1:npointsfl
    [densVec, phiVal] = plasma.diff_eq(Pos(ipt,:), Pos0, Bratio(ipt), ...
                                       [species_0{:}], deltaU(ipt), planet, fcor);
    % ... process results
end
```

**Note:** The last species is always assumed to be core/cold electrons, adjusted for charge neutrality.

## Species Names Convention

To ensure valid MATLAB struct field names, the species use modified names:
- `Op` → O⁺
- `O2p` → O²⁺
- `Sp` → S⁺
- `S2p` → S²⁺
- `S3p` → S³⁺
- `Hp` → H⁺
- `Nap` → Na⁺
- `Oph` → O⁺(hot)
- `ehm` → eh⁻
- `em` → e⁻

## Data Storage

Results are stored in MATLAB structures and can be saved:
```matlab
% Save results to MAT file
outname = [dist_type{1}, '_DiffEq_IoAligned.mat'];
save(outname, 'n','T_par','T_perp','kappa_par','kappa_perp','phi','deltaU','-v7');

% Access specific species data
electron_density = n.em;        % Core electron density
oxygen_temp_par = T_par.Op;     % O+ parallel temperature
```

## Key Functions in plasma.m

- `define_planet(planet)`: Returns planet parameters (radius, rotation rate, GM)
- `calc_deltaU(...)`: Calculates gravitational + centrifugal potential difference
- `find_local_maxima(...)`: Identifies local maxima in potential profile
- `diff_eq(...)`: Main solver for diffusive equilibrium
- `calc_temps(...)`: Calculates parallel and perpendicular temperatures
- `calc_kappa_vals(...)`: Calculates kappa parameters

## Species Class

The `Species.m` class encapsulates plasma species properties:
- Constructor accepts all physical parameters
- Distribution-specific density, temperature, and kappa calculations
- Clean object-oriented interface

## Visualization

MATLAB's native plotting capabilities provide:
- Log-scale plots for densities and temperatures
- Automatic legend generation with LaTeX formatting
- Grid lines and publication-quality labels
- Easy customization of plot properties

## Tips and Troubleshooting

- **Memory**: MATLAB efficiently handles array operations; pre-allocation improves speed
- **Performance**: Use MATLAB Profiler to identify bottlenecks
- **Parallel Computing**: For multiple field lines, consider `parfor` with Parallel Computing Toolbox
- **Debugging**: Use MATLAB's interactive debugger with breakpoints
- **Visualization**: Customize plots using MATLAB's extensive graphics properties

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

MATLAB's built-in numerical functions and object-oriented programming features enable clean, maintainable scientific computing code.
```
