#pragma once
#include"dual.hpp"
#include <vector>



// Polynomial; takes a vector < pair< coeff, exp> >
template<typename T>
dual<T> poly_dynamic(dual<T> x, const std::vector<std::pair<T, T>>& terms)
{
    // terms[i] = { coefficient, exponent }
    // f(x) = sum of  coeff * x^exp  for each term

    dual<T> result(T(0), T(0));

    for (const auto& [coeff, exp] : terms)
        result = result + dual<T>(coeff, T(0)) * pow(x, exp);

    return result;
}



// This is a template for Gaussian density.
// This way, any complicated function can be templated.
// Gaussian PDF  f(x) = exp(-(x-mu)^2 / 2*sigma^2)
template<typename T>
dual<T> gaussian_pdf(dual<T> x, T mu, T sigma)
{
    dual<T> z = (x - mu) / sigma;
    return exp(pow(z, T(2)) * T(-0.5));
}
