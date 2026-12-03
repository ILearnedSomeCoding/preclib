#include "../prec_cas.hpp"

#include <iostream>

int main(){
    exact_context context;
    exact_expr x = context.symbol("x");
    exact_expr log_x = context.natural_logarithm(x);
    exact_expr log_x1 = context.natural_logarithm(x + context.integer(1));
    exact_expr primitive = log_x * log_x1 +
        context.power(log_x, context.integer(-1)) * log_x1;
    exact_expr integrand = context.differentiate(primitive, x);

    risch_options options;
    options.maximum_degree = 12;
    options.maximum_matrix_entries = 65536;
    options.maximum_nodes = 12000;
    risch_result result = context.integrate_elementary(integrand, x, options);
    if(result.status != risch_status::elementary ||
       result.remainder != context.integer(0)){
        std::cerr << "shifted Laurent grid: status=" << (int)result.status
                  << " diagnostic=" << result.diagnostic
                  << " part=" << result.elementary_part.to_string()
                  << " remainder=" << result.remainder.to_string() << '\n';
        return 1;
    }

    exact_expr error = context.simplify(context.expand(
        context.differentiate(result.elementary_part, x) - integrand, 100000));
    if(error != context.integer(0)){
        std::cerr << "shifted Laurent derivative mismatch: "
                  << error.to_string() << '\n';
        return 1;
    }
    std::cout << "shifted Laurent RDE grid ok\n";
}
