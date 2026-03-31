#include <iostream>
#include "function_template.hpp"
#include <functional>

int main()
{
    //A simple polynomial
    double x_val = 2.5;
    dual<double> x(x_val, 1.0);
    std::vector<std::pair<double, double>> coeff_exp_vec = {
        {2.0, 3.0},
        { -5.0, 1.4 },
        { 7.0, 2.4 },
        { -1.1, -0.4 }
    };

    dual<double> f = poly_dynamic(x, coeff_exp_vec);
    std::cout << "f (" << x_val << ") = " << f.getVal() << "\n";
    std::cout << "f'(" << x_val << ") = " << f.getGrad() << "\n\n";

    
    //Combination of arithmetic, trigo, inverse trigo and logarithmic:
    // 
    //The expression:   x^2 + 5*sin(log(x)) + cosh(x)

    x_val = 4.3;
    dual<double> x1(x_val, 1.0);

    std::function<dual<double>(dual<double>)> combined_expression = [](dual<double> x) {
        return pow(x, 2.0) + 5 * sin(log(x)) + cosh(x);
        };
    auto f1 = combined_expression(x1);

    std::cout << "f (" << x_val << ") = " << f1.getVal() << "\n";
    std::cout << "f'(" << x_val << ") = " << f1.getGrad() << "\n\n";

    return 0;
}