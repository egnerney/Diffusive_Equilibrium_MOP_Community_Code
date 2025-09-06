#ifndef CHGU_H
#define CHGU_H

// Define rk8 equivalent - double precision
typedef double rk8;

// Function declarations for external use

// Main function - Tricomi confluent hypergeometric function U(a,b,x)
// Parameters:
//   a, b, x: function parameters
//   hu: output - the value of U(a,b,x)
//   md: output - method used (1=CHGUS, 2=CHGUL, 3=CHGUBI, 4=CHGUIT)
void chgu(rk8 a, rk8 b, rk8 x, rk8& hu, int& md);

// Kummer confluent hypergeometric function M(a,b,x) 
// Parameters:
//   a, b, x: function parameters
//   hg: output - the value of M(a,b,x)
void chgm(rk8 a, rk8 b, rk8 x, rk8& hg);

// Gamma function
// Parameters:
//   x: input value
//   ga: output - Gamma(x)
void gamma(rk8 x, rk8& ga);

// Psi (digamma) function
// Parameters:
//   x: input value
//   ps: output - Psi(x)
void psi(rk8 x, rk8& ps);

// Internal helper functions (usually not needed externally, but available if required)
void chgus(rk8 a, rk8 b, rk8 x, rk8& hu, int& id);
void chgul(rk8 a, rk8 b, rk8 x, rk8& hu, int& id);
void chgubi(rk8 a, rk8 b, rk8 x, rk8& hu, int& id);
void chguit(rk8 a, rk8 b, rk8 x, rk8& hu, int& id);

#endif // CHGU_H
