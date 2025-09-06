#include <iostream>
#include <iomanip>
#include <vector>
#include <cmath>
#include "chgu.h"  // Include the header file

// Simple function to compute HypergeometricU
double HypergeometricU(double a, double b, double x) {
    double hu;
    int md;
    chgu(a, b, x, hu, md);
    return hu;
}

// Function to compute HypergeometricU with method info
double HypergeometricU(double a, double b, double x, int& method) {
    double hu;
    chgu(a, b, x, hu, method);
    return hu;
}

// Example: Computing a table of values
void compute_table() {
    std::cout << "\n=== Table of U(a,b,x) values ===" << std::endl;
    std::cout << std::setw(10) << "a" << std::setw(10) << "b" 
              << std::setw(10) << "x" << std::setw(20) << "U(a,b,x)" << std::endl;
    std::cout << std::string(60, '-') << std::endl;
    
    // Test cases
    std::vector<std::vector<double>> test_cases = {
        {0.5, 1.0, 1.0},
        {1.0, 2.0, 1.0},
        {2.0, 3.0, 0.5},
        {0.5, 1.5, 2.0},
        {1.5, 3.0, 0.5}
    };
    
    for (const auto& tc : test_cases) {
        double a = tc[0];
        double b = tc[1];
        double x = tc[2];
        double result = HypergeometricU(a, b, x);
        
        std::cout << std::setw(10) << std::fixed << std::setprecision(4) << a 
                  << std::setw(10) << b << std::setw(10) << x 
                  << std::setw(20) << std::scientific << std::setprecision(10) 
                  << result << std::endl;
    }
}

// Example: Using in a scientific calculation
void scientific_example() {
    std::cout << "\n=== Scientific Calculation Example ===" << std::endl;
    std::cout << "Computing Whittaker function W(k,m,z) = exp(-z/2) * z^(m+1/2) * U(m-k+1/2, 2m+1, z)" << std::endl;
    
    double k = 1.0;
    double m = 0.5;
    double z = 2.0;
    
    // Whittaker W function in terms of U
    double a = m - k + 0.5;  // a = 0.5 - 1.0 + 0.5 = 0.0
    double b = 2*m + 1;      // b = 2*0.5 + 1 = 2.0
    
    double U_value = HypergeometricU(a, b, z);
    double W_value = std::exp(-z/2) * std::pow(z, m + 0.5) * U_value;
    
    std::cout << "  k = " << k << ", m = " << m << ", z = " << z << std::endl;
    std::cout << "  U(" << a << ", " << b << ", " << z << ") = " << U_value << std::endl;
    std::cout << "  W(" << k << ", " << m << ", " << z << ") = " << W_value << std::endl;
}

// Example: Solving a differential equation using U(a,b,x)
void differential_equation_example() {
    std::cout << "\n=== Differential Equation Solution ===" << std::endl;
    std::cout << "Kummer's equation: x*y'' + (b-x)*y' - a*y = 0" << std::endl;
    std::cout << "General solution: y = C1*M(a,b,x) + C2*U(a,b,x)" << std::endl;
    
    double a = 1.5;
    double b = 2.5;
    double x = 1.0;
    
    // Get both M and U
    double hg_M;
    chgm(a, b, x, hg_M);
    
    int method;
    double hg_U = HypergeometricU(a, b, x, method);
    
    const char* method_names[] = {"Unknown", "CHGUS", "CHGUL", "CHGUBI", "CHGUIT"};
    
    std::cout << "  For a=" << a << ", b=" << b << ", x=" << x << ":" << std::endl;
    std::cout << "  M(a,b,x) = " << hg_M << std::endl;
    std::cout << "  U(a,b,x) = " << hg_U << " (method: " << method_names[method] << ")" << std::endl;
    
    // Example with boundary conditions
    double C1 = 1.0;  // coefficient for M
    double C2 = 0.5;  // coefficient for U
    double y = C1 * hg_M + C2 * hg_U;
    std::cout << "  Solution with C1=" << C1 << ", C2=" << C2 << ": y = " << y << std::endl;
}

// Example: Computing derivatives using recurrence relations
void derivative_example() {
    std::cout << "\n=== Computing Derivatives ===" << std::endl;
    std::cout << "Using recurrence: d/dx U(a,b,x) = -a * U(a+1,b+1,x)" << std::endl;
    
    double a = 1.0;
    double b = 2.0;
    double x = 1.5;
    
    double U_val = HypergeometricU(a, b, x);
    double U_deriv = -a * HypergeometricU(a + 1, b + 1, x);
    
    std::cout << "  U(" << a << "," << b << "," << x << ") = " << U_val << std::endl;
    std::cout << "  dU/dx = " << U_deriv << std::endl;
}

int main() {
    std::cout << "========================================" << std::endl;
    std::cout << "   External Program Using CHGU Library  " << std::endl;
    std::cout << "========================================" << std::endl;
    
    // Set output precision
    std::cout << std::scientific << std::setprecision(10);
    
    // Run examples
    compute_table();
    scientific_example();
    differential_equation_example();
    derivative_example();
    
    std::cout << "\n========================================" << std::endl;
    std::cout << "         Examples Completed              " << std::endl;
    std::cout << "========================================" << std::endl;
    
    return 0;
}
