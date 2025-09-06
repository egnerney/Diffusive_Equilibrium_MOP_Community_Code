// hyper_2f1_wrapper.hpp - Wrapper to handle namespace issues with hyper_2f1.hpp
#ifndef HYPER_2F1_WRAPPER_HPP
#define HYPER_2F1_WRAPPER_HPP

#include <complex>

// Make complex available without std:: for the original header
using std::complex;

// Now include the original header which uses complex without std::
#include "hyper_2f1.hpp"

// No need to re-declare - the original header already declares the function

#endif // HYPER_2F1_WRAPPER_HPP
