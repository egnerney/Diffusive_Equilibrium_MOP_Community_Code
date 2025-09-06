//=======================================================================
//  basic_example_use.cpp
// Created May 2025
//
// @author: Edward (Eddie) G. Nerney
//
// Nerney (2025)
//
// Diffusive Equilibrium Code for basic example use along Io aligned JRM33+Con2020 field line
// finding steady state plasma Densities
// at extrapolated location s given plasma parameters at s along same 
// magnetic field line trace. s is arc length along field line.
// In assumed non inertial rotating frame with planet at \Omega in rad/s,
// or with fraction of corotation fcor given
// along fixed magnetic field lines given field line traces,
// including gravitational potential energy (only important close to planet), 
// Centrifugal potential energy, and electrostatic potential energy.
//=======================================================================

#include "diffusive_equilibrium.h"
#include <iostream>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <vector>
#include <string>
#include <cmath>
#include <chrono>
#include <cstring>
#include <algorithm>
#include <stdexcept>
#include <limits>

//====================================================================
//  CSV Reader Functions
//====================================================================

// Read 1D CSV file (single column of values)
std::vector<double> read_csv_1d(const std::string& filename) {
    std::vector<double> data;
    std::ifstream file(filename);
    
    if (!file.is_open()) {
        throw std::runtime_error("Cannot open file: " + filename);
    }
    
    std::string line;
    while (std::getline(file, line)) {
        if (!line.empty()) {
            data.push_back(std::stod(line));
        }
    }
    
    file.close();
    return data;
}

// Read 2D CSV file (multiple columns)
std::vector<std::vector<double>> read_csv_2d(const std::string& filename) {
    std::vector<std::vector<double>> data;
    std::ifstream file(filename);
    
    if (!file.is_open()) {
        throw std::runtime_error("Cannot open file: " + filename);
    }
    
    std::string line;
    while (std::getline(file, line)) {
        if (line.empty()) continue;
        
        std::vector<double> row;
        std::stringstream ss(line);
        std::string cell;
        
        while (std::getline(ss, cell, ',')) {
            row.push_back(std::stod(cell));
        }
        
        if (!row.empty()) {
            data.push_back(row);
        }
    }
    
    file.close();
    return data;
}

//====================================================================
//  Plotting Functions
//====================================================================

// Attempt to get first 10 matplotlib default like colors for plots in gnuplot
std::string tab10_hex(int idx) {
    const std::string tab10[] = {
        "#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd",
        "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf"
    };
    return tab10[idx % 10];
}

std::string to_string_sci(double r) {
    std::ostringstream oss;
    oss << std::scientific << std::setprecision(8) << r;
    return oss.str();
}

//-----------------------------------------------------------------------
// gnuplot helper - improved for publication quality plots
//-----------------------------------------------------------------------
void make_plot_gnuplot(const std::vector<double>& x, 
                      const std::vector<std::vector<double>>& y,
                      const std::vector<std::string>& lbl, 
                      const std::string& xt, const std::string& yt, 
                      const std::string& ttl, const std::string& fname,
                      bool logy = false, 
                      const std::vector<double>& vlines = {}) {
    
    int ns = lbl.size();
    int npts = x.size();
    std::vector<bool> good(ns);
    
    // mark curves that contain at least one finite value
    for (int j = 0; j < ns; j++) {
        good[j] = false;
        for (int i = 0; i < npts; i++) {
            if (!std::isnan(y[j][i]) && std::isfinite(y[j][i])) {
                good[j] = true;
                break;
            }
        }
    }
    
    // Check if ANY curves have valid data
    bool any_good = std::any_of(good.begin(), good.end(), [](bool g) { return g; });
    
    // If no valid data at all, create an empty plot with message
    if (!any_good) {
        std::ofstream ugp("__tmp_plot.gp");
        ugp << "set term pngcairo size 2500,1875 font 'Arial,24'" << std::endl;
        ugp << "set output '" << fname << "'" << std::endl;
        ugp << "set encoding utf8" << std::endl;
        ugp << "set xlabel '" << xt << "' font 'Arial-Bold,28'" << std::endl;
        ugp << "set ylabel '" << yt << "' font 'Arial-Bold,28'" << std::endl;
        ugp << "set title '" << ttl << "' font 'Arial-Bold,32'" << std::endl;
        ugp << "set tics font 'Arial,22'" << std::endl;
        ugp << "set key font 'Arial,20'" << std::endl;
        ugp << "set border linewidth 2" << std::endl;
        
        // Set reasonable x range
        double xmin = *std::min_element(x.begin(), x.end());
        double xmax = *std::max_element(x.begin(), x.end());
        ugp << "set xrange [" << xmin << ":" << xmax << "]" << std::endl;
        ugp << "set yrange [0:1]" << std::endl;
        
        // Create empty plot with message
        ugp << "set label 'No data available for this distribution type' at graph 0.5,0.5 center font 'Arial,30'" << std::endl;
        ugp << "plot NaN notitle" << std::endl;
        ugp.close();
        
        system("gnuplot __tmp_plot.gp");
        system("rm -f __tmp_plot.gp");
        return;
    }
    
    // Calculate actual data ranges for curves with valid data
    double ymin = std::numeric_limits<double>::max();
    double ymax = std::numeric_limits<double>::lowest();
    bool found_valid = false;
    
    for (int j = 0; j < ns; j++) {
        if (!good[j]) continue;
        for (int i = 0; i < npts; i++) {
            if (!std::isnan(y[j][i]) && std::isfinite(y[j][i]) && y[j][i] > 0) {
                ymin = std::min(ymin, y[j][i]);
                ymax = std::max(ymax, y[j][i]);
                found_valid = true;
            }
        }
    }
    
    // If no valid range found, set defaults
    if (!found_valid || ymin >= ymax || !std::isfinite(ymin) || !std::isfinite(ymax)) {
        ymin = 1.0;
        ymax = 100.0;
    }
    
    // Adjust y-range for better visibility
    if (logy && ymin > 0 && ymax > 0) {
        // Add padding in log space - reduced from excessive padding
        double log_padding = 0.5;  // Half order of magnitude padding
        ymin = ymin / std::pow(10, log_padding);
        ymax = ymax * std::pow(10, log_padding);
        
        // Ensure minimum visibility range
        if (ymax / ymin < 10) {
            double center = std::sqrt(ymin * ymax);
            ymin = center / 10;
            ymax = center * 10;
        }
    }
    
    //---------------- data file -----------------------------------------
    std::ofstream udat("__tmp_data.dat");
    for (int i = 0; i < npts; i++) {
        udat << std::scientific << std::setprecision(10) << x[i];
        for (int j = 0; j < ns; j++) {
            if (!std::isnan(y[j][i]) && std::isfinite(y[j][i])) {
                udat << " " << std::scientific << std::setprecision(10) << y[j][i];
            } else {
                udat << " NaN";
            }
        }
        udat << std::endl;
    }
    udat.close();
    
    //---------------- gnuplot script ------------------------------------
    std::ofstream ugp("__tmp_plot.gp");
    
    // Enhanced settings for publication quality
    ugp << "set term pngcairo size 2500,1875 font 'Arial,24'" << std::endl;
    ugp << "set output '" << fname << "'" << std::endl;
    ugp << "set encoding utf8" << std::endl;
    
    // Bold and larger labels
    ugp << "set xlabel '" << xt << "' font 'Arial-Bold,28'" << std::endl;
    ugp << "set ylabel '" << yt << "' font 'Arial-Bold,28'" << std::endl;
    ugp << "set title '" << ttl << "' font 'Arial-Bold,32'" << std::endl;
    
    // Larger tic labels and key
    ugp << "set tics font 'Arial,22'" << std::endl;
    ugp << "set key font 'Arial,20' spacing 1.2" << std::endl;
    
    // Thicker border
    ugp << "set border linewidth 2" << std::endl;
    
    ugp << "set datafile missing 'NaN'" << std::endl;
    
    // Set appropriate y-range
    if (logy && any_good) {
        ugp << "set logscale y" << std::endl;
        ugp << "set format y '10^{%T}'" << std::endl;
        
        // Special handling for kappa plots to fix repeated tick labels
        if (ttl.find("κ") != std::string::npos) {
            // Calculate the log range
            double log_min = std::log10(ymin);
            double log_max = std::log10(ymax);
            double log_range = log_max - log_min;
            
            // Set explicit ticks to avoid repetition
            ugp << "unset ytics" << std::endl;  // Clear default ticks
            
            // Generate appropriate tick positions
            int min_exp = (int)std::floor(log_min);
            int max_exp = (int)std::ceil(log_max);
            
            // If range is very small, use fractional exponents
            if (max_exp - min_exp <= 1) {
                // Use more granular ticks
                ugp << "set ytics (";
                bool first = true;
                for (double exp = min_exp; exp <= max_exp; exp += 0.5) {
                    double val = std::pow(10, exp);
                    if (val >= ymin && val <= ymax) {
                        if (!first) ugp << ", ";
                        if (exp == std::floor(exp)) {
                            ugp << "\"10^{" << (int)exp << "}\" " << val;
                        } else {
                            ugp << "\"\" " << val;  // Minor tick without label
                        }
                        first = false;
                    }
                }
                ugp << ")" << std::endl;
            } else {
                // Use integer exponents only
                ugp << "set ytics (";
                bool first = true;
                for (int exp = min_exp; exp <= max_exp; exp++) {
                    double val = std::pow(10, exp);
                    if (val >= ymin * 0.9 && val <= ymax * 1.1) {  // Include slightly outside range
                        if (!first) ugp << ", ";
                        ugp << "\"10^{" << exp << "}\" " << val;
                        first = false;
                    }
                }
                ugp << ")" << std::endl;
            }
            
            // Add minor ticks for better resolution
            ugp << "set mytics 10" << std::endl;
            ugp << "set grid ytics mytics lw 1 lc rgb '#cccccc'" << std::endl;
        }
        
        ugp << "set yrange [" << to_string_sci(ymin) << ":" << to_string_sci(ymax) << "]" << std::endl;
    }
    
    // Vertical dashed lines with thicker width
    for (double vl : vlines) {
        ugp << "set arrow from " << to_string_sci(vl) 
            << ", graph 0 to " << to_string_sci(vl) 
            << ", graph 1 nohead dt 2 lw 2" << std::endl;
    }
    
    // Style lines with thicker width
    for (int j = 0; j < ns; j++) {
        std::string c = tab10_hex(j);
        ugp << "set style line " << (j + 1) 
            << " lt 1 lw 4 lc rgb '" << c << "'" << std::endl;  // Increased from lw 2 to lw 4
    }
    
    //---------------- plot command ---------------------------------------
    int first = -1;
    for (int k = 0; k < ns; k++) {
        if (good[k]) {
            first = k;
            break;
        }
    }
    
    if (first >= 0) {
        ugp << "plot '__tmp_data.dat' using 1:" << (first + 2) 
            << " with lines ls " << (first + 1) 
            << " title '" << lbl[first] << "'";
        
        for (int k = first + 1; k < ns; k++) {
            if (good[k]) {
                ugp << ", \\" << std::endl;
                ugp << "     '__tmp_data.dat' using 1:" << (k + 2) 
                    << " with lines ls " << (k + 1) 
                    << " title '" << lbl[k] << "'";
            }
        }
        ugp << std::endl;
    }
    
    ugp.close();
    
    //---------------- run & tidy -----------------------------------------
    system("gnuplot __tmp_plot.gp");
    system("rm -f __tmp_data.dat __tmp_plot.gp");
}

//====================================================================
//  Main Program
//====================================================================

int main() {
    try {
        // Add timing variables
        auto t_start = std::chrono::high_resolution_clock::now();
        clock_t cpu_start = clock();
        
        //--------------------------------------------------------------------
        //  0.  Physical constants
        //--------------------------------------------------------------------
        const double kg_per_u = 1.66053906892e-27;
        const double e_charge = 1.602176634e-19;
        const double EV_TO_JOULE = e_charge;
        const double JOULE_TO_EV = 1.0 / e_charge;
        
        //--------------------------------------------------------------------
        //  1.  Field-line arrays
        //--------------------------------------------------------------------
        std::vector<double> s, x, y, z, rho, r, lat, wlon, B;
        int npoints;
        
        //--------------------------------------------------------------------
        //  2.  Reference-model matrices (601×10)
        //--------------------------------------------------------------------
        std::vector<std::vector<double>> n0_mat, T0_mat, k0_mat, kappaT0;
        
        //--------------------------------------------------------------------
        //  3.  Species meta-data
        //--------------------------------------------------------------------
        const int nspec = 10;
        const int iofl_idx = 190;  // Io field-line in ρ grid (C++ 0-based: 191-1=190)
        
        //--------------------------------------------------------------------
        //  Species display labels
        //--------------------------------------------------------------------
        std::vector<std::string> spname = {
            "O+",      
            "O++",     
            "S+",      
            "S++",     
            "S+++",    
            "H+",      
            "Na+",     
            "O+(hot)", 
            "eh-",     
            "e-"       
        };
        
        const double m_e = 5.485799090441e-4;
        const double m_H = 1.0078;
        const double m_O = 15.999;
        const double m_S = 32.065;
        const double m_Na = 22.990;
        
        std::vector<double> m_u = {
            m_O - m_e,        // O+
            m_O - 2 * m_e,    // O++
            m_S - m_e,        // S+
            m_S - 2 * m_e,    // S++
            m_S - 3 * m_e,    // S+++
            m_H - m_e,        // H+
            m_Na - m_e,       // Na+
            m_O - m_e,        // O+(hot)
            m_e,              // eh-
            m_e               // e-
        };
        
        std::vector<double> q_unit = {1, 2, 1, 2, 3, 1, 1, 1, -1, -1};
        std::vector<double> A_arr(nspec, 2.0);
        std::vector<double> lam_arr(nspec, 1.0);
        
        // Available Distribution Types:
        // std::string dist_tag = "Maxwellian"; // Bagenal & Sullivan (1981) etc.
        // std::string dist_tag = "Aniso_Maxwellian"; // Huang & Birmingham (1992)
        // std::string dist_tag = "Aniso_Maxwellian_Const_Tperp"; // Bagenal & Sullivan (1981), Bagenal (1994)
        // std::string dist_tag = "Aniso_Kappa"; // Meyer-Vernet et al. (1995), Moncuquet et al. (2002)
        // std::string dist_tag = "Aniso_Product_Kappa"; // Nerney (2025)
        // std::string dist_tag = "Fried_Egg"; // Nerney (2025)
        
        std::string dist_tag = "Aniso_Maxwellian"; // Set Distribution type
        
        // User-friendly title
        std::string nice_tag = dist_tag;
        std::replace(nice_tag.begin(), nice_tag.end(), '_', ' ');
        
        std::vector<SpeciesType> sp;
        const int cold_e_idx = 9;  // C++ 0-based indexing (10-1=9)
        
        //====================================================================
        //  Load field-line vectors (from CSV files)
        //====================================================================
        std::cout << "Loading field line data..." << std::endl;
        
        s = read_csv_1d("s.csv");
        npoints = s.size();
        x = read_csv_1d("x.csv");
        y = read_csv_1d("y.csv");
        z = read_csv_1d("z.csv");
        rho = read_csv_1d("rho.csv");
        r = read_csv_1d("r.csv");
        lat = read_csv_1d("lat.csv");
        wlon = read_csv_1d("wlong.csv");
        B = read_csv_1d("B.csv");
        
        std::cout << "  Loaded " << npoints << " field line points" << std::endl;
        
        //====================================================================
        //  Load reference model matrices
        //====================================================================
        std::cout << "Loading reference model matrices..." << std::endl;
        
        n0_mat = read_csv_2d("n0.csv");
        T0_mat = read_csv_2d("T0.csv");
        k0_mat = read_csv_2d("kappa0.csv");
        kappaT0 = read_csv_2d("kappa_temps_0.csv");
        
        int matrix_rows = n0_mat.size();
        int matrix_cols = n0_mat[0].size();
        
        std::cout << "  Loaded " << matrix_rows << " x " << matrix_cols 
                  << " matrices (field lines x species)" << std::endl;
        
        // Verify the Io field line index is valid
        if (iofl_idx >= matrix_rows) {
            std::cerr << "Error: Io field line index " << iofl_idx 
                      << " is out of range for matrix with " << matrix_rows << " rows" << std::endl;
            return 1;
        }
        
        //====================================================================
        //  Build species array
        //====================================================================
        for (int j = 0; j < nspec; j++) {
            sp.push_back(species_init(
                spname[j],
                m_u[j] * kg_per_u,
                q_unit[j] * e_charge,
                T0_mat[iofl_idx][j] * EV_TO_JOULE,
                A_arr[j],
                k0_mat[iofl_idx][j],
                lam_arr[j],
                n0_mat[iofl_idx][j],
                dist_tag
            ));
        }
        
        //====================================================================
        //  Planet constants & ΔU
        //====================================================================
        const std::string planet_ = "Jupiter";
        const double fcor = 1.0;
        
        // Find centrifugal equator index
        auto ceq_it = std::max_element(rho.begin(), rho.end());
        int ceq_idx = std::distance(rho.begin(), ceq_it);
        
        double B0 = B[ceq_idx];
        std::vector<double> Bratio(npoints);
        std::vector<double> dU(npoints);
        
        for (int i = 0; i < npoints; i++) {
            Bratio[i] = B[i] / B0;
            dU[i] = calc_deltau(r[ceq_idx], lat[ceq_idx], r[i], lat[i], planet_, fcor);
        }
        
        //====================================================================
        //  Quick ΔU vs latitude plot
        //====================================================================
        
        // Compute local maxima
        std::vector<double> lat_peak;
        for (int ii = 1; ii < npoints - 1; ii++) {
            if (dU[ii] > dU[ii - 1] && dU[ii] > dU[ii + 1]) {
                lat_peak.push_back(lat[ii]);
            }
        }
        
        std::vector<std::vector<double>> dU_2d(1, dU);
        std::vector<std::string> dU_labels = {"ΔU"};
        make_plot_gnuplot(lat, dU_2d, dU_labels, 
                         "Latitude (deg)", "ΔU (J/kg)", 
                         "Io FL: centrifugal+grav ΔU", "deltaU_vs_lat.png",
                         false, lat_peak);
        
        //====================================================================
        //  Allocate outputs
        //====================================================================
        std::vector<std::vector<double>> n_out(nspec, std::vector<double>(npoints));
        std::vector<std::vector<double>> Tpar_out(nspec, std::vector<double>(npoints));
        std::vector<std::vector<double>> Tperp_out(nspec, std::vector<double>(npoints));
        std::vector<std::vector<double>> kpar_out(nspec, std::vector<double>(npoints));
        std::vector<std::vector<double>> kperp_out(nspec, std::vector<double>(npoints));
        std::vector<double> phi_out(npoints);
        
        //====================================================================
        //  Main field-line loop
        //====================================================================
        std::cout << "Solving field-line points..." << std::endl;
        
        for (int i = 0; i < npoints; i++) {
            if (i % 100 == 0) {
                std::cout << "point " << i << " / " << (npoints - 1) << std::endl;
            }
            
            DiffeqResultType sol = diff_eq(sp, dU[i], Bratio[i], cold_e_idx);
            
            for (int j = 0; j < nspec; j++) {
                n_out[j][i] = sol.n[j];
            }
            phi_out[i] = sol.phi;
            
            for (int j = 0; j < nspec; j++) {
                std::array<double, 2> Ttmp = get_temperature(sp[j], dU[i], phi_out[i], Bratio[i]);
                Tpar_out[j][i] = Ttmp[0];
                Tperp_out[j][i] = Ttmp[1];
                
                std::array<double, 2> Ktmp = get_kappa(sp[j], dU[i], phi_out[i], Bratio[i]);
                kpar_out[j][i] = Ktmp[0];
                kperp_out[j][i] = Ktmp[1];
            }
        }
        
        // End timing
        auto t_end = std::chrono::high_resolution_clock::now();
        clock_t cpu_end = clock();
        
        // Calculate times
        double cpu_time_used = double(cpu_end - cpu_start) / CLOCKS_PER_SEC;
        std::chrono::duration<double> wall_time = t_end - t_start;
        
        // Print timing results
        std::cout << std::endl;
        std::cout << "======================================" << std::endl;
        std::cout << "SERIAL TIMING RESULTS:" << std::endl;
        std::cout << "======================================" << std::endl;
        std::cout << "Total points:       " << npoints << std::endl;
        std::cout << std::fixed << std::setprecision(6);
        std::cout << "CPU time:           " << cpu_time_used << " seconds" << std::endl;
        std::cout << "Wall clock time:    " << wall_time.count() << " seconds" << std::endl;
        std::cout << "Points/sec:         " << npoints / wall_time.count() << std::endl;
        std::cout << "======================================" << std::endl;
        std::cout << std::endl;
        
        std::cout << "All points solved (serial)." << std::endl;
        
        //====================================================================
        //  Produce six PNG plots
        //====================================================================
        make_plot_gnuplot(s, n_out, spname,
                         "s (R_J)", "n (m^{-3})", nice_tag + " n vs s",
                         dist_tag + "_n_vs_s.png", true);
        
        make_plot_gnuplot(lat, n_out, spname,
                         "Latitude (deg)", "n (m^{-3})", nice_tag + " n vs lat",
                         dist_tag + "_n_vs_lat.png", true);
        
        // Convert temperatures to eV for plotting
        std::vector<std::vector<double>> Tpar_eV(nspec, std::vector<double>(npoints));
        std::vector<std::vector<double>> Tperp_eV(nspec, std::vector<double>(npoints));
        for (int j = 0; j < nspec; j++) {
            for (int i = 0; i < npoints; i++) {
                Tpar_eV[j][i] = Tpar_out[j][i] * JOULE_TO_EV;
                Tperp_eV[j][i] = Tperp_out[j][i] * JOULE_TO_EV;
            }
        }
        
        make_plot_gnuplot(lat, Tpar_eV, spname,
                         "Latitude (deg)", "T∥ (eV)", nice_tag + " T∥ vs lat",
                         dist_tag + "_Tpar_vs_lat.png", true);
        
        make_plot_gnuplot(lat, Tperp_eV, spname,
                         "Latitude (deg)", "T⊥ (eV)", nice_tag + " T⊥ vs lat",
                         dist_tag + "_Tperp_vs_lat.png", true);
        
        // Handle infinite kappa values for Maxwellians
        // Set to NaN for plotting
        const double BIG = 1.0e100;
        for (int j = 0; j < nspec; j++) {
            for (int i = 0; i < npoints; i++) {
                if (kpar_out[j][i] > BIG || kpar_out[j][i] <= 0) {
                    kpar_out[j][i] = std::numeric_limits<double>::quiet_NaN();
                }
                if (kperp_out[j][i] > BIG || kperp_out[j][i] <= 0) {
                    kperp_out[j][i] = std::numeric_limits<double>::quiet_NaN();
                }
            }
        }
        
        make_plot_gnuplot(lat, kpar_out, spname,
                         "Latitude (deg)", "κ∥", nice_tag + " κ∥ vs lat",
                         dist_tag + "_kappa_par_vs_lat.png", true);
        
        make_plot_gnuplot(lat, kperp_out, spname,
                         "Latitude (deg)", "κ⊥", nice_tag + " κ⊥ vs lat",
                         dist_tag + "_kappa_perp_vs_lat.png", true);
        
        std::cout << "PNG files written – done." << std::endl;
        
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << std::endl;
        return 1;
    }
    
    return 0;
}
