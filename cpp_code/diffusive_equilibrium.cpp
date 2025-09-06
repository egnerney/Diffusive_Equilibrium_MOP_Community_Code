//=======================================================================
//  diffusive_equilibrium.cpp
// Created May 2025
//
// @author: Edward (Eddie) G. Nerney
//
// Nerney (2025)
//
// Diffusive Equilibrium Code implementation
//=======================================================================

#include "diffusive_equilibrium.h"
#include <iostream>
#include <cctype>
#include <cstring>

//-----------------------------------------------------------------------
// Helper function to convert string to lowercase
//-----------------------------------------------------------------------
static std::string to_lower(const std::string& str) {
    std::string out = str;
    for (char& c : out) {
        c = std::tolower(c);
    }
    return out;
}

//-----------------------------------------------------------------------
// Species initialization
//-----------------------------------------------------------------------
SpeciesType species_init(const std::string& name, double m, double q, double T,
                         double A, double kappa, double lam, double n,
                         const std::string& dist_type) {
    return SpeciesType(name, m, q, T, A, kappa, lam, n, dist_type);
}

//-----------------------------------------------------------------------
// Planet definition
//-----------------------------------------------------------------------
std::array<double, 3> define_planet(const std::string& planet) {
    // Returns planet-specific parameters: radius (m), rotation rate (rad/s),
    // and GM (m^3/s^2).
    //
    // Parameters
    // ----------
    // planet : str
    //    Name of the planet
    //
    // Returns
    // -------
    // RP : double
    //    Planetary Equatorial radius (1 bar level) in meters.
    // Omega : double
    //    Rotation rate in rad/s. 
    // GM : double
    //    Gravitational parameter G*M_planet in m^3/s^2.
    
    std::string planet_lower = to_lower(planet);
    
    if (planet_lower == "earth") {
        return {3.3781e6, 7.29210e-5, 3.9860e14};
    } else if (planet_lower == "jupiter") {
        return {7.1492e7, 1.7585e-4, 1.26687e17};
    } else if (planet_lower == "saturn") {
        return {6.0268e7, 1.6379e-4, 3.7931e16};
    } else if (planet_lower == "uranus") {
        return {2.5559e7, 1.0120e-4, 5.7940e15};
    } else if (planet_lower == "neptune") {
        return {2.4764e7, 1.0830e-4, 6.8351e15};
    } else {
        std::cerr << "Planet \"" << planet << "\" not supported in DEFINE_PLANET." << std::endl;
        return {-1.0, -1.0, -1.0};
    }
}

//====================  Stage-2 density helpers  ========================
//-----------------------------------------------------------------------
static double safe_exp(double x) {
    if (x > 700.0) {
        return std::exp(700.0);
    } else if (x < -700.0) {
        return std::exp(-700.0);
    } else {
        return std::exp(x);
    }
}

//-----------------------------------------------------------------------
double maxwellian_density(const SpeciesType& sp, double deltaU, double phi, double /*Bratio*/) {
    // Isotropic Maxwellian distribution: n(s) ~ exp[-(m*deltaU + q*Phi)/T ].
    //
    // B-field ratio (Bratio) is not used in the isotropic Maxwellian formula,
    // but is included for uniform interface.
    //
    // References:
    // -----------
    // Bagenal & Sullivan (1981), eq. for isotropic Maxwellian
    //
    // Parameters:
    // -----------
    // species : Species
    // Contains n, m, q, T (SI or consistent units).
    // deltaU : double
    // Gravitational + centrifugal potential energy difference per unit mass.
    // Phi : double
    // Electrostatic potential difference (voltage).
    // Bratio : double
    // B(s) / B0. (Unused here but included for interface consistency.)
    //
    // Returns:
    // --------
    // n_local : double
    // Number density at location s.
    
    double n_local = sp.n * safe_exp(-(sp.m * deltaU + sp.q * phi) / sp.T);
    return n_local;
}

//-----------------------------------------------------------------------
double aniso_maxwellian_density(const SpeciesType& sp, double deltaU, double phi, double Bratio) {
    // Anisotropic Maxwellian distribution (standard form), where T_par is constant
    // along the field line, but T_perp(s) ~ 1 / [ A + (1 - A)*B0/B ].
    //
    // n(s) = n0 / [ A0 + (1 - A0)*(B0/B) ] * exp[ - (m*deltaU + q*Phi)/T_par ]
    //
    // References:
    // -----------
    // Huang & Birmingham (1992)
    //
    // Parameters:
    // -----------
    // species : Species
    //    Must have .A = T_perp0 / T_par0 at reference location.
    // deltaU : double
    //    Potential energy difference per unit mass (grav + cent).
    // Phi : double
    //    Electrostatic potential difference.
    // Bratio : double
    //    B(s)/B0.
    //
    // Returns:
    // --------
    // n_local : double
    //    Computed number density at s.
    
    double br = std::max(Bratio, 1.0e-15);
    double denom = sp.A + (1.0 - sp.A) / br;
    denom = std::max(denom, 1.0e-15);
    double n_local = (sp.n / denom) * safe_exp(-(sp.m * deltaU + sp.q * phi) / sp.T);
    return n_local;
}

//-----------------------------------------------------------------------
double aniso_maxwellian_const_tperp_density(const SpeciesType& sp, double deltaU, double phi, double Bratio) {
    // Alternate anisotropic Maxwellian variant where T_perp is also assumed constant
    // (along with T_par). This leads to a different expression:
    //
    // n(s) ~ (B(s)/B0)^(1 - A0) * exp[-(m*deltaU + q*Phi)/T_par ].
    //
    // References:
    // -----------
    // Bagenal & Sullivan (1981), Bagenal (1994), Mei, Thorne, Bagenal (1995)
    //
    // Parameters:
    // -----------
    // species : Species
    //    .A is T_perp/T_par (constant).
    // deltaU : double
    //    Potential energy difference per unit mass.
    // Phi : double
    //    Electrostatic potential difference.
    // Bratio : double
    //    B(s)/B0.
    //
    // Returns:
    // --------
    // n_local : double
    //    Number density at s.
    
    double n_local = sp.n * std::pow(Bratio, 1.0 - sp.A) * safe_exp(-(sp.m * deltaU + sp.q * phi) / sp.T);
    return n_local;
}

//-----------------------------------------------------------------------
double aniso_kappa_density(const SpeciesType& sp, double deltaU, double phi, double Bratio) {
    // Standard anisotropic kappa distribution with single kappa (same parallel & perp):
    //   n(s) = [ n0 / ( A0 + (1-A0)(B0/B) ) ] * [ 1 + (m deltaU + q Phi) / (kappa T_par) ]^(0.5 - kappa)
    //
    // References:
    // -----------
    // Meyer-Vernet et al. (1995); Moncuquet et al. (2002)
    //
    // Parameters:
    // -----------
    // species : Species
    //    Has .kappa, .A, .T, .m, .q
    // deltaU : double
    //    Potential difference per unit mass (grav + cent).
    // Phi : double
    //    Electrostatic potential difference.
    // Bratio : double
    //    B(s)/B0.
    //
    // Returns:
    // --------
    // n_local : double
    //    Number density at s.
    
    double br = std::max(Bratio, 1.0e-15);
    double denom = sp.A + (1.0 - sp.A) / br;
    denom = std::max(denom, 1.0e-15);
    double PE = (sp.m * deltaU + sp.q * phi) / (sp.kappa * sp.T);
    PE = std::max(PE, -1.0 + 1.0e-15);
    double n_local = (sp.n / denom) * std::pow(1.0 + PE, 0.5 - sp.kappa);
    return n_local;
}

//-----------------------------------------------------------------------
double aniso_product_kappa_density(const SpeciesType& sp, double deltaU, double phi, double Bratio) {
    // Product kappa distribution with possibly different kappa_par and kappa_perp:
    //    f ~ [1 + (m v_par^2)/(2 kappa_par T_par)]^(-kappa_par - a) *
    //         [1 + (m v_perp^2)/(2 kappa_perp T_perp)]^(-kappa_perp - b)
    // The integral solution typically involves hypergeometric functions.
    //
    // This function includes a rough check for B/B0 >= 1. If B < B0, we set Bratio = 1 + eps
    // as integral diverges for B/B0<1
    //
    // References:
    // -----------
    // Nerney (2025)
    //  
    //   hypergeometric function used for 2F1(a,b,c,z)  is in hyper_2f1.hpp
    //
    // Parameters:
    // -----------
    // species : Species
    //    Has .kappa (interpreted as kappa_par), .lam ( = kappa_perp / kappa_par ), etc.
    // deltaU : double
    // Phi : double
    // Bratio : double
    //    B(s)/B0.
    //
    // Returns:
    // --------
    // n_local : double
    //    Number density at s (via hypergeometric for small kappa; a simpler expression for large).
    
    double br = std::max(Bratio, 1.0);
    double k0 = sp.kappa;
    double kperp0 = k0 * sp.lam;
    double ktot = k0 + kperp0;
    double n0 = sp.n;
    double Tpar0 = sp.T;
    double A0 = sp.A;
    double beta_ = (sp.m * deltaU + sp.q * phi) / (k0 * Tpar0);
    beta_ = std::max(beta_, -1.0 + 1.0e-15);
    double x = A0 * (br - 1.0);
    
    double n_local;
    
    if (br == 1.0) {
        n_local = n0 * std::pow(1.0 + beta_, 0.5 - k0);
    } else {
        if (k0 < 17.0 && kperp0 < 17.0) {
            double delta_val = (sp.lam * A0) * (br - 1.0) / (1.0 + beta_);
            std::complex<double> hf = hyper_2f1(
                std::complex<double>(1.0, 0.0),
                std::complex<double>(kperp0 + 1.0, 0.0),
                std::complex<double>(ktot + 1.5, 0.0),
                std::complex<double>(1.0 - 1.0 / delta_val, 0.0)
            );
            double factor = k0 / (ktot + 0.5);
            double outer = (n0 / x) * std::pow(1.0 + beta_, 0.5 - k0);
            n_local = br * outer * factor * hf.real();
        } else {
            double expf = br * std::pow(1.0 + beta_, 0.5 - k0);
            double hypfac = 1.0 / (x + 1.0 + beta_);
            n_local = n0 * expf * hypfac;
        }
    }
    
    return n_local;
}

//-----------------------------------------------------------------------
double fried_egg_density(const SpeciesType& sp, double deltaU, double phi, double Bratio) {
    // "Fried-Egg" distribution: Maxwellian in parallel (kappa_par -> inf),
    // kappa in the perpendicular direction. The velocity-space integral leads
    // to exponential integrals E_n(x).
    //
    // n(s) ~ [some prefactor]* exp[-(m*deltaU + q*Phi)/T_par + ... ] * E_{kappa+1}(kappa * x)
    // with x = A0*(B/B0 - 1).
    //
    // For physically consistent solutions in the derived formula, we
    // require B >= B0.
    //
    // References:
    // -----------
    // Nerney (2025)
    //
    // Tricomi Confluent Hyper. Function U(a,b,x) used is in (special_functions.f90 as chgu())
    //
    // Parameters:
    // -----------
    // species : Species
    //    Has .kappa (the perp kappa), .A = T_perp0/T_par0, .T = T_par in eV or J, etc.
    // deltaU : double
    //    Potential difference per unit mass
    // Phi : double
    //    Electrostatic potential difference
    // Bratio : double
    //    B(s)/B0
    //
    // Returns:
    // --------
    // n_local : double
    //    Number density at s, using the "fried-egg" limit.
    
    double br = std::max(Bratio, 1.0);
    double k0 = sp.kappa;
    double A0 = sp.A;
    double x = A0 * (br - 1.0);
    double z = k0 * x;
    double expf = safe_exp(-(sp.m * deltaU + sp.q * phi) / sp.T);
    
    double n_local;
    
    if (br == 1.0) {
        n_local = sp.n * expf;
        return n_local;
    }
    
    double factor;
    if (x < 1.0e-4) {
        factor = 1.0;
    } else if (k0 >= 15.0) {
        factor = 1.0 / (1.0 + x) - x / (k0 * std::pow(1.0 + x, 3));
    } else if (x >= 30.0) {
        factor = (-6.0 + k0 * (-11.0 + 2.0 * x - (6.0 + (-3.0 + x) * x) * k0 + 
                  (-1.0 + x) * (1.0 + x * x) * k0 * k0)) / 
                 (std::pow(x, 4) * std::pow(k0, 3));
    } else {
        double fu;
        int md;
        chgu(1.0, 1.0 - k0, z, fu, md);
        factor = k0 * fu;
    }
    
    n_local = sp.n * br * factor * expf;
    return n_local;
}

//#######################################################################
//                            TEMPERATURES
//#######################################################################

//-----------------------------------------------------------------------
// 4.1  isotropic Maxwellian  (T∥ = T⊥ = const)
//-----------------------------------------------------------------------
std::array<double, 2> maxwellian_temperature(const SpeciesType& sp, double /*deltaU*/, double /*phi*/, double /*Bratio*/) {
    return {sp.T, sp.T};
}

//-----------------------------------------------------------------------
// 4.2  anisotropic Maxwellian  (T∥ const, T⊥ varies with B)
//-----------------------------------------------------------------------
std::array<double, 2> aniso_maxwellian_temperature(const SpeciesType& sp, double /*deltaU*/, double /*phi*/, double Bratio) {
    double br = std::max(Bratio, 1.0e-15);
    double denom = sp.A + (1.0 - sp.A) / br;
    denom = std::max(denom, 1.0e-15);
    return {sp.T, sp.A * sp.T / denom};
}

//-----------------------------------------------------------------------
// 4.3  anisotropic Maxwellian with constant T⊥
//-----------------------------------------------------------------------
std::array<double, 2> aniso_maxwellian_const_tperp_temperature(const SpeciesType& sp, double /*deltaU*/, double /*phi*/, double /*Bratio*/) {
    return {sp.T, sp.A * sp.T};
}

//-----------------------------------------------------------------------
// 4.4  standard anisotropic κ
//-----------------------------------------------------------------------
std::array<double, 2> aniso_kappa_temperature(const SpeciesType& sp, double deltaU, double phi, double Bratio) {
    double beta_ = (sp.m * deltaU + sp.q * phi) / (sp.kappa * sp.T);
    beta_ = std::max(beta_, -1.0 + 1.0e-15);
    
    double br = std::max(Bratio, 1.0e-15);
    double denom = sp.A + (1.0 - sp.A) / br;
    denom = std::max(denom, 1.0e-15);
    
    double Tpar = sp.T * (1.0 + beta_);                        // T∥
    double Tperp = sp.A * sp.T * (1.0 + beta_) / denom;       // T⊥
    
    return {Tpar, Tperp};
}

//-----------------------------------------------------------------------
// 4.5  product-κ  (impure: needs ₂F₁) Nerney (2025)
//-----------------------------------------------------------------------
std::array<double, 2> aniso_product_kappa_temperature(const SpeciesType& sp, double deltaU, double phi, double Bratio) {
    double br = std::max(Bratio, 1.0);
    if (br == 1.0) {
        return {sp.T, sp.A * sp.T};
    }
    
    double beta_ = (sp.m * deltaU + sp.q * phi) / (sp.kappa * sp.T);
    beta_ = std::max(beta_, -1.0 + 1.0e-15);
    double kpar0 = sp.kappa;
    double kperp0 = kpar0 * sp.lam;
    double ktot = kpar0 + kperp0;
    double A0 = sp.A;
    double x = A0 * (br - 1.0);
    double Tpar0 = sp.T;
    double Tperp0 = A0 * Tpar0;
    
    // --- large-κ shortcut ------------------------------------------
    if (kpar0 >= 17.0 && kperp0 >= 17.0) {
        // Approximation for large kappa
        double Tpar = Tpar0 * (1.0 + beta_);
        double Tperp = br * Tperp0 * (1.0 + beta_) / (x + 1.0 + beta_);
        return {Tpar, Tperp};
    }
    
    // --- full calculation ------------------------------------------
    double delta_val = (sp.lam * A0) * (br - 1.0) / (1.0 + beta_);
    
    double F1 = hyper_2f1(
        std::complex<double>(1.0, 0.0),
        std::complex<double>(kperp0 + 1.0, 0.0),
        std::complex<double>(ktot + 1.5, 0.0),
        std::complex<double>(1.0 - 1.0 / delta_val, 0.0)
    ).real();
    
    double F2 = hyper_2f1(
        std::complex<double>(2.0, 0.0),
        std::complex<double>(kperp0 + 1.0, 0.0),
        std::complex<double>(ktot + 1.5, 0.0),
        std::complex<double>(1.0 - 1.0 / delta_val, 0.0)
    ).real();
    
    double F3q = hyper_2f1(
        std::complex<double>(0.75, 0.0),
        std::complex<double>(kperp0 + 1.0, 0.0),
        std::complex<double>(ktot + 1.5, 0.0),
        std::complex<double>(1.0 - 1.0 / delta_val, 0.0)
    ).real();
    
    double F7q = hyper_2f1(
        std::complex<double>(1.75, 0.0),
        std::complex<double>(kperp0 + 1.0, 0.0),
        std::complex<double>(ktot + 1.5, 0.0),
        std::complex<double>(1.0 - 1.0 / delta_val, 0.0)
    ).real();
    
    double H1h = hyper_2f1(
        std::complex<double>(1.0, 0.0),
        std::complex<double>(kperp0 + 1.0, 0.0),
        std::complex<double>(ktot + 0.5, 0.0),
        std::complex<double>(1.0 - 1.0 / delta_val, 0.0)
    ).real() / std::tgamma(ktot + 0.5);
    
    double H3q = hyper_2f1(
        std::complex<double>(1.0, 0.0),
        std::complex<double>(kperp0 + 1.0, 0.0),
        std::complex<double>(ktot + 0.75, 0.0),
        std::complex<double>(1.0 - 1.0 / delta_val, 0.0)
    ).real() / std::tgamma(ktot + 0.75);
    
    double H3h = F1 / std::tgamma(ktot + 1.5);
    
    double H7q = hyper_2f1(
        std::complex<double>(1.0, 0.0),
        std::complex<double>(kperp0 + 1.0, 0.0),
        std::complex<double>(ktot + 1.75, 0.0),
        std::complex<double>(1.0 - 1.0 / delta_val, 0.0)
    ).real() / std::tgamma(ktot + 1.75);
    
    double C1 = 4.0 * ktot - 1.0;
    double C2 = 2.0 * ktot - 1.0;
    double C3 = 4.0 * kpar0 - 1.0;
    double C4 = 2.0 * kpar0 - 1.0;
    
    // ---- T⊥ --------------------------------------------------------
    double numP = (beta_ + 1.0) * kpar0 * Tperp0 * (A0 + x) / (3.0 * A0 * x);
    double denP = C1 * F3q / (3.0 * F7q) - C2 * F1 / (2.0 * F2);
    double Tperp = numP / denP;
    
    // ---- T∥ --------------------------------------------------------
    double numT = 8.0 * (beta_ + 1.0) * kpar0 * Tpar0;
    double denT = C3 * C1 * H7q / H3q - 2.0 * C4 * C2 * H3h / H1h;
    double Tpar = numT / denT;
    
    return {Tpar, Tperp};
}

//-----------------------------------------------------------------------
// 4.6  "Fried-Egg" distribution  (impure: needs U) (Nerney 2025)
//-----------------------------------------------------------------------
std::array<double, 2> fried_egg_temperature(const SpeciesType& sp, double /*deltaU*/, double /*phi*/, double Bratio) {
    double br = std::max(Bratio, 1.0);
    double k0 = sp.kappa;
    double A0 = sp.A;
    double x = A0 * (br - 1.0);
    double z = k0 * x;
    double Tperp0 = A0 * sp.T;
    double Tpar = sp.T;  // T∥ constant in Fried-Egg
    
    if (br == 1.0) {
        // If B/B0 = 1 then we are at reference location s0
        return {Tpar, Tperp0};
    }
    
    double factor;
    
    if (x < 1.0e-4) {
        factor = 1.0;
    } else if (k0 >= 100.0) {
        // 0th order approximation is just
        // Tperp result is same as Aniso Maxwellian (Huang & Birmingham)
        // factor = 1./(1. + x) as Bratio/(1. + x) = 1/(A0+(1-A0)B0/B)
        // Good to 0.25 % for k0>100 for all x>0
        // Better for larger k0 and larger x 
        factor = 1.0 / (1.0 + x);
    } else if (k0 >= 15.0) {
        // Good to 0.05% for all x>0 
        // Better for larger kappa and larger x 
        factor = 1.0 / (1.0 + x) - x / (k0 * std::pow(1.0 + x, 3));
    } else if (x >= 7.0) {
        // For k0> 1, Bratio>1, and x>7. this 5th order approximation
        // Good to better than 0.22% for all all k0>1 
        // better for larger x or k0
        double C1 = (3.0 + k0) * (4.0 + k0 * (7.0 + k0));
        double C2 = -x * std::pow(1.0 + k0, 2) * (4.0 + k0);
        double C3 = -std::pow(x, 3) * std::pow(k0, 2) * (1.0 + k0) + 
                    std::pow(x, 2) * k0 * (1.0 + k0) * (2.0 + k0);
        double C4 = std::pow(x, 4) * std::pow(k0, 3) + C3 + C2 + C1;
        double numer = -4.0 + k0 * C4;
        double denom = std::pow(x, 5) * std::pow(k0, 4);
        factor = numer / denom;
    } else {
        // for x<7 and k0 <15
        double U0, U1, U1q, U5q;
        int md;
        chgu(k0 + 1.0, k0, z, U0, md);
        chgu(k0 + 1.0, k0 + 1.0, z, U1, md);
        chgu(k0 + 1.0, k0 + 0.25, z, U1q, md);
        chgu(k0 + 1.0, k0 + 1.25, z, U5q, md);
        
        // denominator = 4.0* (U5q/U1q) - 3.0 *(U1/U0)
        factor = 1.0 / (x * (4.0 * (U5q / U1q) - 3.0 * (U1 / U0)));
    }
    
    double Tperp = br * Tperp0 * factor;
    return {Tpar, Tperp};
}

//#######################################################################
//                           KAPPA 
//#######################################################################

//-----------------------------------------------------------------------
// 5.1  Maxwellian  →  no κ (return huge values for infinity)
//-----------------------------------------------------------------------
std::array<double, 2> maxwellian_kappa(const SpeciesType& /*sp*/, double /*deltaU*/, double /*phi*/, double /*Bratio*/) {
    double inf = std::numeric_limits<double>::max();
    return {inf, inf};  // ∞ → represent by huge()
}

//-----------------------------------------------------------------------
// 5.2  anisotropic Maxwellian  (same)
//-----------------------------------------------------------------------
std::array<double, 2> aniso_maxwellian_kappa(const SpeciesType& /*sp*/, double /*deltaU*/, double /*phi*/, double /*Bratio*/) {
    double inf = std::numeric_limits<double>::max();
    return {inf, inf};
}

//-----------------------------------------------------------------------
// 5.3  anisotropic Maxwellian const-T⊥  (same)
//-----------------------------------------------------------------------
std::array<double, 2> aniso_maxwellian_const_tperp_kappa(const SpeciesType& /*sp*/, double /*deltaU*/, double /*phi*/, double /*Bratio*/) {
    double inf = std::numeric_limits<double>::max();
    return {inf, inf};
}

//-----------------------------------------------------------------------
// 5.4  standard κ  (κ constant)
//-----------------------------------------------------------------------
std::array<double, 2> aniso_kappa_kappa(const SpeciesType& sp, double /*deltaU*/, double /*phi*/, double /*Bratio*/) {
    return {sp.kappa, sp.kappa};
}

//-----------------------------------------------------------------------
// 5.5  product-κ   (impure – uses ₂F₁) Nerney (2025)
//-----------------------------------------------------------------------
std::array<double, 2> aniso_product_kappa_kappa(const SpeciesType& sp, double deltaU, double phi, double Bratio) {
    double br = std::max(Bratio, 1.0);
    double kpar0 = sp.kappa;
    double kperp0 = kpar0 * sp.lam;
    
    if (br == 1.0) {
        // If Bratio = 1 then at reference location s0
        return {kpar0, kperp0};
    }
    
    double beta_ = (sp.m * deltaU + sp.q * phi) / (sp.kappa * sp.T);
    beta_ = std::max(beta_, -1.0 + 1.0e-15);
    
    if (kpar0 >= 30.0 && kperp0 >= 30.0) {
        // For larger kappa values, return constant kappa 
        // (approximation for large kappa matches standard kappa behavior)
        return {kpar0, kperp0};
    }
    
    // Full calculation with hypergeometric functions
    double A0 = sp.A;
    // x is not used in this branch, so commenting out
    // double x = A0 * (br - 1.0);
    double k_tot = kpar0 + kperp0;
    double delta_val = (sp.lam * A0) * (br - 1.0) / (1.0 + beta_);
    
    double F1 = hyper_2f1(
        std::complex<double>(1.0, 0.0),
        std::complex<double>(kperp0 + 1.0, 0.0),
        std::complex<double>(k_tot + 1.5, 0.0),
        std::complex<double>(1.0 - 1.0 / delta_val, 0.0)
    ).real();
    
    double F2 = hyper_2f1(
        std::complex<double>(2.0, 0.0),
        std::complex<double>(kperp0 + 1.0, 0.0),
        std::complex<double>(k_tot + 1.5, 0.0),
        std::complex<double>(1.0 - 1.0 / delta_val, 0.0)
    ).real();
    
    double F3q = hyper_2f1(
        std::complex<double>(0.75, 0.0),
        std::complex<double>(kperp0 + 1.0, 0.0),
        std::complex<double>(k_tot + 1.5, 0.0),
        std::complex<double>(1.0 - 1.0 / delta_val, 0.0)
    ).real();
    
    double F7q = hyper_2f1(
        std::complex<double>(1.75, 0.0),
        std::complex<double>(kperp0 + 1.0, 0.0),
        std::complex<double>(k_tot + 1.5, 0.0),
        std::complex<double>(1.0 - 1.0 / delta_val, 0.0)
    ).real();
    
    double H1h = hyper_2f1(
        std::complex<double>(1.0, 0.0),
        std::complex<double>(kperp0 + 1.0, 0.0),
        std::complex<double>(k_tot + 0.5, 0.0),
        std::complex<double>(1.0 - 1.0 / delta_val, 0.0)
    ).real() / std::tgamma(k_tot + 0.5);
    
    double H3q = hyper_2f1(
        std::complex<double>(1.0, 0.0),
        std::complex<double>(kperp0 + 1.0, 0.0),
        std::complex<double>(k_tot + 0.75, 0.0),
        std::complex<double>(1.0 - 1.0 / delta_val, 0.0)
    ).real() / std::tgamma(k_tot + 0.75);
    
    double H3h = F1 / std::tgamma(k_tot + 1.5);
    
    double H7q = hyper_2f1(
        std::complex<double>(1.0, 0.0),
        std::complex<double>(kperp0 + 1.0, 0.0),
        std::complex<double>(k_tot + 1.75, 0.0),
        std::complex<double>(1.0 - 1.0 / delta_val, 0.0)
    ).real() / std::tgamma(k_tot + 1.75);
    
    double C1 = 4.0 * k_tot - 1.0;
    double C2 = 2.0 * k_tot - 1.0;
    double C3 = 4.0 * kpar0 - 1.0;
    double C4 = 2.0 * kpar0 - 1.0;
    
    double kperp = 1.0 / (2.0 * C1 * F3q * F2 / (C2 * F1 * F7q) - 4.0) + 1.0;  // κ⊥
    double fac1 = C3 * C1 / (C4 * C2);
    double fac2 = fac1 * H1h * H7q / (H3q * H3h);
    double kpar = (fac2 - 2.0) / (2.0 * fac2 - 8.0);  // κ∥
    
    return {kpar, kperp};
}

//-----------------------------------------------------------------------
// 5.6  Fried-Egg distribution (impure – uses U) (Nerney 2025)
//-----------------------------------------------------------------------
std::array<double, 2> fried_egg_kappa(const SpeciesType& sp, double /*deltaU*/, double /*phi*/, double Bratio) {
    double br = std::max(Bratio, 1.0);
    double k0 = sp.kappa;
    double inf = std::numeric_limits<double>::max();
    
    if (br == 1.0) {
        // If Bratio = 1 we are at reference location
        return {inf, k0};  // κ∥ → ∞, κ⊥ constant
    }
    
    double A0 = sp.A;
    double x = A0 * (br - 1.0);
    double z = k0 * x;
    
    if (x < 1.0e-4) {
        return {inf, k0};
    } else if (k0 >= 50.0) {
        return {inf, k0};
    } else if (x >= 15.0) {
        // x>=15.
        // Series expansion about x = infinity to 2nd order
        // Good to 0.4% for k0 >1 and x>15
        double kperp = (std::pow(x, 2) * std::pow(k0, 2) / (1.0 + k0) + 
                       (x * k0 * (27.0 + 8.0 * k0)) / (4.0 * (1.0 + k0)) + 
                       (289.0 * (2.0 + k0)) / (16.0 * x * k0 * (1.0 + k0)));
        return {inf, kperp};
    } else {
        double U0, U1, U1q, U5q;
        int md;
        chgu(k0 + 1.0, k0, z, U0, md);
        chgu(k0 + 1.0, k0 + 1.0, z, U1, md);
        chgu(k0 + 1.0, k0 + 0.25, z, U1q, md);
        chgu(k0 + 1.0, k0 + 1.25, z, U5q, md);
        double fac = U0 * U5q / (U1q * U1);
        double kperp = (0.75 - fac) / (1.0 - fac);
        return {inf, kperp};
    }
}

//#######################################################################
//                            Other
//#######################################################################

//-----------------------------------------------------------------------
// 6)  ΔU  (gravitational + centrifugal)  – pure
//-----------------------------------------------------------------------
double calc_deltau(double r0_in, double lat0_in, double r_in, double lat_in, 
                   const std::string& planet, double fcor) {
    // planet-radii & deg -> J kg⁻¹
    
    std::array<double, 3> p = define_planet(planet);
    if (p[0] < 0.0 || p[1] < 0.0 || p[2] < 0.0) {
        return 0.0;
    }
    
    double rp = p[0];
    double omega0 = p[1];
    double gm = p[2];
    double omega = omega0 * fcor;
    
    const double deg2rad = std::acos(-1.0) / 180.0;
    
    double r0 = r0_in * rp;
    double r = r_in * rp;
    double lat0 = lat0_in * deg2rad;
    double lat = lat_in * deg2rad;
    
    double dU = (-gm / r - 0.5 * r * r * std::cos(lat) * std::cos(lat) * omega * omega) -
                (-gm / r0 - 0.5 * r0 * r0 * std::cos(lat0) * std::cos(lat0) * omega * omega);
    
    return dU;
}

//-----------------------------------------------------------------------
// sort_perm  – returns permutation that sorts array x(:) ascending
//              (simple insertion sort; O(n²) but fine for n≲10⁴)
//-----------------------------------------------------------------------
static std::vector<int> sort_perm(const std::vector<double>& x) {
    int n = x.size();
    std::vector<int> perm(n);
    for (int i = 0; i < n; i++) {
        perm[i] = i;
    }
    
    // Simple insertion sort
    for (int i = 1; i < n; i++) {
        int tmp = perm[i];
        int j = i - 1;
        while (j >= 0 && x[tmp] < x[perm[j]]) {
            perm[j + 1] = perm[j];
            j--;
        }
        perm[j + 1] = tmp;
    }
    
    return perm;
}

//=======================================================================
// find_local_maxima – identify all local peaks in ΔU versus latitude
//                     (output already sorted by latitude ascending)
//=======================================================================
MaximaType find_local_maxima(const std::vector<double>& du, const std::vector<double>& lat) {
    MaximaType peaks;
    
    // ---------------- sanity checks -------------------------------------
    int n = du.size();
    if (n != static_cast<int>(lat.size()) || n < 3) {
        // Return empty result
        return peaks;
    }
    
    // ---------------- sort by latitude ----------------------------------
    std::vector<int> perm = sort_perm(lat);
    std::vector<double> duS(n), latS(n);
    for (int i = 0; i < n; i++) {
        duS[i] = du[perm[i]];
        latS[i] = lat[perm[i]];
    }
    
    // ---------------- locate peaks --------------------------------------
    std::vector<int> peakPos;
    for (int i = 1; i < n - 1; i++) {
        if (duS[i] > duS[i - 1] && duS[i] > duS[i + 1]) {
            peakPos.push_back(i);
        }
    }
    
    if (peakPos.empty()) {  // no maxima
        return peaks;
    }
    
    // ---------------- fill result (already latitude-sorted) -------------
    peaks.idx.resize(peakPos.size());
    peaks.lat.resize(peakPos.size());
    peaks.val.resize(peakPos.size());
    
    for (size_t i = 0; i < peakPos.size(); i++) {
        peaks.idx[i] = perm[peakPos[i]];  // original indices
        peaks.lat[i] = latS[peakPos[i]];
        peaks.val[i] = duS[peakPos[i]];
    }
    
    return peaks;
}

//#######################################################################
//                           Solver
//#######################################################################

//--------------------- generic dispatch helpers ------------------------
double get_density(const SpeciesType& sp, double dU, double phi, double br) {
    std::string dist_lower = to_lower(sp.dist_type);
    
    if (dist_lower == "maxwellian") {
        return maxwellian_density(sp, dU, phi, br);
    } else if (dist_lower == "aniso_maxwellian") {
        return aniso_maxwellian_density(sp, dU, phi, br);
    } else if (dist_lower == "aniso_maxwellian_const_tperp") {
        return aniso_maxwellian_const_tperp_density(sp, dU, phi, br);
    } else if (dist_lower == "aniso_kappa") {
        return aniso_kappa_density(sp, dU, phi, br);
    } else if (dist_lower == "aniso_product_kappa") {
        return aniso_product_kappa_density(sp, dU, phi, br);
    } else if (dist_lower == "fried_egg") {
        return fried_egg_density(sp, dU, phi, br);
    } else {
        return 0.0;
    }
}

std::array<double, 2> get_temperature(const SpeciesType& sp, double dU, double phi, double br) {
    std::string dist_lower = to_lower(sp.dist_type);
    
    if (dist_lower == "maxwellian") {
        return maxwellian_temperature(sp, dU, phi, br);
    } else if (dist_lower == "aniso_maxwellian") {
        return aniso_maxwellian_temperature(sp, dU, phi, br);
    } else if (dist_lower == "aniso_maxwellian_const_tperp") {
        return aniso_maxwellian_const_tperp_temperature(sp, dU, phi, br);
    } else if (dist_lower == "aniso_kappa") {
        return aniso_kappa_temperature(sp, dU, phi, br);
    } else if (dist_lower == "aniso_product_kappa") {
        return aniso_product_kappa_temperature(sp, dU, phi, br);
    } else if (dist_lower == "fried_egg") {
        return fried_egg_temperature(sp, dU, phi, br);
    } else {
        return {0.0, 0.0};
    }
}

std::array<double, 2> get_kappa(const SpeciesType& sp, double dU, double phi, double br) {
    std::string dist_lower = to_lower(sp.dist_type);
    
    if (dist_lower == "maxwellian") {
        return maxwellian_kappa(sp, dU, phi, br);
    } else if (dist_lower == "aniso_maxwellian") {
        return aniso_maxwellian_kappa(sp, dU, phi, br);
    } else if (dist_lower == "aniso_maxwellian_const_tperp") {
        return aniso_maxwellian_const_tperp_kappa(sp, dU, phi, br);
    } else if (dist_lower == "aniso_kappa") {
        return aniso_kappa_kappa(sp, dU, phi, br);
    } else if (dist_lower == "aniso_product_kappa") {
        return aniso_product_kappa_kappa(sp, dU, phi, br);
    } else if (dist_lower == "fried_egg") {
        return fried_egg_kappa(sp, dU, phi, br);
    } else {
        return {0.0, 0.0};
    }
}

//-------------------- charge density helpers ---------------------------
static double net_charge_density(const std::vector<SpeciesType>& species, double dU, double phi, double br) {
    double rho = 0.0;
    for (const auto& sp : species) {
        rho += sp.q * get_density(sp, dU, phi, br);
    }
    return rho;
}

static double local_relative_error(const std::vector<SpeciesType>& species, double dU, double phi, double br, int eIdx) {
    double ne = get_density(species[eIdx], dU, phi, br);
    if (std::abs(ne) < 1.0e-30) {
        return std::numeric_limits<double>::max();
    } else {
        return std::abs(net_charge_density(species, dU, phi, br) / (species[eIdx].q * ne));
    }
}

//-------------------- DIFF_EQ root solver ------------------------------
DiffeqResultType diff_eq(std::vector<SpeciesType>& species, double dU, double br, int eIdx) {
    // species(:)  : array of species (electron must be at eIdx)
    // dU          : ΔU for this location (J kg⁻¹)
    // br          : B(s)/B₀
    // eIdx        : index of cold electron species in the input array
    
    DiffeqResultType res;
    int nSpec = species.size();
    
    //---------- Step-1 : adjust cold-electron reference density -------
    double ionCharge = 0.0;
    for (int i = 0; i < nSpec; i++) {
        if (i != eIdx) {
            ionCharge += species[i].q * species[i].n;
        }
    }
    species[eIdx].n = -ionCharge / species[eIdx].q;  // enforce neutrality at s₀
    
    //---------- Step-2 : bracket the root ----------------------------
    double phi1 = 0.0, phi2 = 0.0, dphi = 1.0;
    double nq1 = net_charge_density(species, dU, phi1, br);
    double nq2 = net_charge_density(species, dU, phi2, br);
    int maxIter = 10000;
    int iter = 0;
    
    while (nq1 * nq2 > 0.0 && iter < maxIter) {
        phi1 = phi1 - dphi;
        phi2 = phi2 + dphi;
        nq1 = net_charge_density(species, dU, phi1, br);
        nq2 = net_charge_density(species, dU, phi2, br);
        iter++;
    }
    
    if (iter == maxIter) {
        std::cerr << "DIFF_EQ: failed to bracket root." << std::endl;
        res.phi = 0.0;
        res.dU = dU;
        return res;
    }
    
    //---------- Step-3 : bisection to required tolerance -------------
    double tol = 1.0e-8;  // Relative neutrality to electron density tolerance
    double phiMid = 0.5 * (phi1 + phi2);
    double relMid = local_relative_error(species, dU, phiMid, br, eIdx);
    iter = 0;
    
    while (relMid > tol && iter < maxIter) {
        if (net_charge_density(species, dU, phiMid, br) * nq1 < 0.0) {
            phi2 = phiMid;
            nq2 = net_charge_density(species, dU, phi2, br);
        } else {
            phi1 = phiMid;
            nq1 = net_charge_density(species, dU, phi1, br);
        }
        phiMid = 0.5 * (phi1 + phi2);
        relMid = local_relative_error(species, dU, phiMid, br, eIdx);
        iter++;
    }
    
    //---------- Step-4 : final densities -----------------------------
    res.n.resize(nSpec);
    for (int i = 0; i < nSpec; i++) {
        res.n[i] = get_density(species[i], dU, phiMid, br);
    }
    
    res.phi = phiMid;
    res.dU = dU;
    
    return res;
}

//---------------- convenience vector wrappers -------------------------
void calc_temps(const std::vector<SpeciesType>& species, double dU, double phi, double br,
                std::vector<double>& Tpar, std::vector<double>& Tperp) {
    int nSpec = species.size();
    Tpar.resize(nSpec);
    Tperp.resize(nSpec);
    
    for (int i = 0; i < nSpec; i++) {
        std::array<double, 2> pair = get_temperature(species[i], dU, phi, br);
        Tpar[i] = pair[0];
        Tperp[i] = pair[1];
    }
}

void calc_kappa_vals(const std::vector<SpeciesType>& species, double dU, double phi, double br,
                     std::vector<double>& kpar, std::vector<double>& kperp) {
    int nSpec = species.size();
    kpar.resize(nSpec);
    kperp.resize(nSpec);
    
    for (int i = 0; i < nSpec; i++) {
        std::array<double, 2> pair = get_kappa(species[i], dU, phi, br);
        kpar[i] = pair[0];
        kperp[i] = pair[1];
    }
}
