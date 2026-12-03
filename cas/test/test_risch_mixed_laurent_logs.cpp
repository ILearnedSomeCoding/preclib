#include "../prec_cas.hpp"

#include <algorithm>
#include <iostream>

int main(){
    exact_context context;
    exact_expr x = context.symbol("x");
    exact_expr log_x = context.natural_logarithm(x);
    exact_expr log_x1 = context.natural_logarithm(x + context.integer(1));
    exact_expr primitive =
        context.power(log_x, context.integer(3)) *
            context.power(log_x1, context.integer(2)) +
        context.power(log_x, context.integer(-2)) *
            context.power(log_x1, context.integer(3)) +
        context.power(log_x, context.integer(3)) +
        context.power(x, context.integer(2));
    exact_expr integrand = context.differentiate(primitive, x);

    risch_options options;
    options.maximum_degree = 16;
    options.maximum_matrix_entries = 65536;
    options.maximum_nodes = 20000;
    risch_result result = context.integrate_elementary(integrand, x, options);
    if(result.status != risch_status::elementary ||
       result.remainder != context.integer(0)){
        std::cerr << "mixed Laurent logarithm RDE: status="
                  << (int)result.status << " diagnostic=" << result.diagnostic
                  << " part=" << result.elementary_part.to_string()
                  << " remainder=" << result.remainder.to_string() << '\n';
        return 1;
    }
    bool preserves_pole_condition = std::find(result.conditions.begin(),
        result.conditions.end(), log_x) != result.conditions.end();
    if(!preserves_pole_condition){
        std::cerr << "missing log(x) != 0 condition; conditions=";
        for(const exact_expr &condition : result.conditions)
            std::cerr << condition.to_string() << "; ";
        std::cerr << '\n';
        return 1;
    }

    exact_expr derivative_error = context.simplify(context.expand(
        context.differentiate(result.elementary_part, x) - integrand, 100000));
    if(derivative_error != context.integer(0)){
        std::cerr << "mixed Laurent logarithm derivative mismatch: "
                  << derivative_error.to_string() << '\n';
        return 1;
    }
    std::cout << "mixed Laurent logarithm RDE ok\n";
}
