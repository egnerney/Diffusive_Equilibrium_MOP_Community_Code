//=======================================================================
//  diffusive_equilibrium.h
// Created May 2025
//
// @author: Edward (Eddie) G. Nerney
//
// Nerney (2025)
//
// Diffusive Equilibrium Code for finding steady state plasma Densities
// at extrapolated location s given plasma parameters at s along same 
// magnetic field line trace. s is arc length along field line.
// In assumed non inertial rotating frame with planet at \Omega in rad/s,
// or with fraction of corotation fcor given
// along fixed magnetic field lines given field line traces,
// including gravitational potential energy (only important close to planet), 
// Centrifugal potential energy, and electrostatic potential energy.
//
// Assumes dynamic accessibility to 
// all locations along field line in steady state,
// plasma frozen to field line,
// So No cross-field drift (beyond small gyration around B),
// No significant scattering to transport particles across field lines,
// equivalently for MHD Alfvén's theorem frozen-in flux theorem or large magnetic reynolds number,
// no collisions or sources or losses of particles (no loss cone), 
// no drift or transport (though boundary condition can be informed by),
// the dist. function same at reference location s0 as s,
// energy conserved (no sources or losses of energy or dissipation),
// magnetic moment conserved (adiabatic) or timescales all >>> gyroperiod,
// Assumes neutrality spatial scales >>> debye length,
// and assumes plasma frame is the same as the rotating frame.
//
// T parallel or Tpar is given T parameter 
// with T perpendicular or Tperp given by A*T.
// or A = Tperp/Tpar (Anisotropy Factor)
// For Kappa distributions Temps are characteristic temps or T_c not "real" temps. T
// Where real temps are defined as as Tperp = pperp/n and Tpar = Tpar/n
// For standard kappas the relation is
// Tpar = Tpar_c/(1-3/(2*kappa)), Tperp = Tperp_c/(1-3/(2*kappa))  
// For product kappas there can be different kappa_par and kappa_perp
// Tpar = Tpar_c/(1-1/(2*kappa_par)), Tperp = Tperp_c/(1 - 1/(kappa_perp))  
// kappa parameter given is assumed to be parallel kappa or kappa_par
// kappa_par = kappa
// then perp. kappa value is kappa_perp = lambda * kappa
// lambda = kappa_perp/kappa_par
//=======================================================================

#ifndef DIFFUSIVE_EQUILIBRIUM_H
#define DIFFUSIVE_EQUILIBRIUM_H

#include <vector>
#include <array>
#include <string>
#include <cmath>
#include <complex>
#include <limits>
#include <algorithm>

// Include the actual special functions headers you provided
#include "chgu.h"           // For Confluent Hypergeometric U function

// The hyper_2f1.hpp file uses complex without std:: prefix
// So we need to make it available before including
using std::complex;
#include "hyper_2f1.hpp"    // For Hypergeometric 2F1 function

//-----------------------------------------------------------------------
// Type for plasma species parameters
//-----------------------------------------------------------------------
struct SpeciesType {
    // Type for plasma species parameters.
    // Attributes:
    // -----------
    // name : str
    //     Species name (e.g., 'O+', 'e-', 'S++', etc.).
    // m : float
    //     Mass in AMU (if prior to conversion) or in kg (if SI).
    // q : float
    //     Charge in elementary charges (if prior to conversion) or in Coulombs (if SI).
    // T : float
    //     Characteristic temperature in eV (if prior to conversion) or Joules (if SI).
    // A : float
    //     Anisotropy factor A0 = T_perp / T_par at reference location, if relevant.
    // kappa : float
    //     Kappa parameter. For Maxwellian, kappa -> infinity.
    // lam : float
    //     λ = kappa_perp / kappa_par (only needed in product-kappa or more exotic models).
    // n : float
    //     Number density at reference location (in cm^-3 or other consistent units).
    // dist_type : str
    //     Distribution type. Must match a key in density_functions dict (e.g., 'Maxwellian',
    //     'Aniso_Maxwellian', 'Aniso_kappa','Product_kappa', 'Fried_Egg').
    
    std::string name;
    double m, q, T, A, kappa, lam, n;
    std::string dist_type;
    
    // Constructor
    SpeciesType(const std::string& name_, double m_, double q_, double T_, 
                double A_, double kappa_, double lam_, double n_, 
                const std::string& dist_type_)
        : name(name_), m(m_), q(q_), T(T_), A(A_), 
          kappa(kappa_), lam(lam_), n(n_), dist_type(dist_type_) {}
};

//-----------------------------------------------------------------------
// Type for maxima
//-----------------------------------------------------------------------
struct MaximaType {
    std::vector<int> idx;       // indices
    std::vector<double> lat;    // latitude (deg)
    std::vector<double> val;    // ΔU value
};

//-----------------------------------------------------------------------
// Type for diffusive equilibrium result
//-----------------------------------------------------------------------
struct DiffeqResultType {
    std::vector<double> n;       // densities for each species (m⁻³)
    double phi;                  // electrostatic potential (V)
    double dU;                   // ΔU supplied to solver (J kg⁻¹)
};

//-----------------------------------------------------------------------
// Public API function declarations
//-----------------------------------------------------------------------

// Species initialization helper
SpeciesType species_init(const std::string& name, double m, double q, double T,
                         double A, double kappa, double lam, double n,
                         const std::string& dist_type);

// Planet definition
std::array<double, 3> define_planet(const std::string& planet);

// Density functions
double maxwellian_density(const SpeciesType& sp, double deltaU, double phi, double Bratio);
double aniso_maxwellian_density(const SpeciesType& sp, double deltaU, double phi, double Bratio);
double aniso_maxwellian_const_tperp_density(const SpeciesType& sp, double deltaU, double phi, double Bratio);
double aniso_kappa_density(const SpeciesType& sp, double deltaU, double phi, double Bratio);
double aniso_product_kappa_density(const SpeciesType& sp, double deltaU, double phi, double Bratio);
double fried_egg_density(const SpeciesType& sp, double deltaU, double phi, double Bratio);

// Temperature functions
std::array<double, 2> maxwellian_temperature(const SpeciesType& sp, double deltaU, double phi, double Bratio);
std::array<double, 2> aniso_maxwellian_temperature(const SpeciesType& sp, double deltaU, double phi, double Bratio);
std::array<double, 2> aniso_maxwellian_const_tperp_temperature(const SpeciesType& sp, double deltaU, double phi, double Bratio);
std::array<double, 2> aniso_kappa_temperature(const SpeciesType& sp, double deltaU, double phi, double Bratio);
std::array<double, 2> aniso_product_kappa_temperature(const SpeciesType& sp, double deltaU, double phi, double Bratio);
std::array<double, 2> fried_egg_temperature(const SpeciesType& sp, double deltaU, double phi, double Bratio);

// Kappa functions
std::array<double, 2> maxwellian_kappa(const SpeciesType& sp, double deltaU, double phi, double Bratio);
std::array<double, 2> aniso_maxwellian_kappa(const SpeciesType& sp, double deltaU, double phi, double Bratio);
std::array<double, 2> aniso_maxwellian_const_tperp_kappa(const SpeciesType& sp, double deltaU, double phi, double Bratio);
std::array<double, 2> aniso_kappa_kappa(const SpeciesType& sp, double deltaU, double phi, double Bratio);
std::array<double, 2> aniso_product_kappa_kappa(const SpeciesType& sp, double deltaU, double phi, double Bratio);
std::array<double, 2> fried_egg_kappa(const SpeciesType& sp, double deltaU, double phi, double Bratio);

// Other functions
double calc_deltau(double r0_in, double lat0_in, double r_in, double lat_in, 
                   const std::string& planet, double fcor);
MaximaType find_local_maxima(const std::vector<double>& du, const std::vector<double>& lat);

// Main solver
DiffeqResultType diff_eq(std::vector<SpeciesType>& species, double dU, double br, int eIdx);

// Convenience functions
void calc_temps(const std::vector<SpeciesType>& species, double dU, double phi, double br,
                std::vector<double>& Tpar, std::vector<double>& Tperp);
void calc_kappa_vals(const std::vector<SpeciesType>& species, double dU, double phi, double br,
                     std::vector<double>& kpar, std::vector<double>& kperp);

// Generic dispatch helpers
double get_density(const SpeciesType& sp, double dU, double phi, double br);
std::array<double, 2> get_temperature(const SpeciesType& sp, double dU, double phi, double br);
std::array<double, 2> get_kappa(const SpeciesType& sp, double dU, double phi, double br);

#endif // DIFFUSIVE_EQUILIBRIUM_H
