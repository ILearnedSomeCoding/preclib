#include "../prec_cas.hpp"

#include <algorithm>
#include <iostream>
#include <tuple>

static bool verified_primitive(exact_context &context,
                               const exact_expr &integrand,
                               const exact_expr &variable,
                               const exact_expr &variable_value){
    risch_result result = context.integrate_elementary(integrand, variable);
    if(result.status != risch_status::elementary ||
       result.remainder != context.integer(0)){
        std::cerr << "strict integration status " << (int)result.status
                  << ": " << result.diagnostic << '\n';
        return false;
    }
    exact_expr error = context.simplify(context.substitute(
        context.differentiate(result.elementary_part, variable) - integrand,
        variable, variable_value));
    if(error != context.integer(0))
        std::cerr << "strict derivative verification returned "
                  << error.to_string() << " for " << integrand.to_string() << '\n';
    return error == context.integer(0);
}

int main(){
    exact_context context;
    exact_expr x = context.symbol("x");
    exact_expr exp_x = context.exponential(x);
    exact_expr exp_x2 = context.exponential(context.power(x,
        context.integer(2)));
    exact_expr b = context.symbol("b");
    exact_expr log_x = context.natural_logarithm(x);
    exact_expr log_square = context.power(log_x, context.integer(2));
    exact_expr logarithmic_exponential = context.exponential(log_square);

    exact_expr polynomial_rhs = x * exp_x;
    exact_expr rational_rhs = exp_x * x /
        context.power(x + context.integer(1), context.integer(2));
    exact_expr polynomial_rate_rhs = context.integer(2) * x * exp_x2;
    exact_expr negative_exponential_polynomial_rhs =
        x * context.exponential(-x);
    exact_expr negative_base_power_polynomial_rhs = x /
        context.power(context.integer(2), x);
    if(!verified_primitive(context, polynomial_rhs, x, context.integer(0)) ||
       !verified_primitive(context, rational_rhs, x, context.integer(0)) ||
       !verified_primitive(context, polynomial_rate_rhs, x, context.integer(0))){
        std::cerr << "a constructive polynomial RDE case failed\n";
        return 1;
    }
    exact_expr degree_five_cofactor = context.power(x, context.integer(5)) +
        context.integer(3) * context.power(x, context.integer(2)) -
        context.integer(7);
    exact_expr degree_five_input = degree_five_cofactor * exp_x;
    exact_expr degree_five_primitive = exp_x * (
        context.power(x, context.integer(5)) -
        context.integer(5) * context.power(x, context.integer(4)) +
        context.integer(20) * context.power(x, context.integer(3)) -
        context.integer(57) * context.power(x, context.integer(2)) +
        context.integer(114) * x - context.integer(121));
    risch_result degree_five_result = context.integrate_elementary(
        degree_five_input, x);
    if(degree_five_result.status != risch_status::elementary ||
       degree_five_result.remainder != context.integer(0) ||
       context.simplify(degree_five_result.elementary_part -
           degree_five_primitive) != context.integer(0) ||
       context.simplify(context.differentiate(
           degree_five_result.elementary_part, x) - degree_five_input) !=
           context.integer(0)){
        std::cerr << "degree-five exponential polynomial RDE failed: "
                  << degree_five_result.diagnostic << " primitive="
                  << degree_five_result.elementary_part.to_string() << '\n';
        return 1;
    }
    exact_expr degree_five_public = context.integrate(degree_five_input, x);
    if(degree_five_public.operation() == exact_opcode::integral ||
       context.simplify(context.differentiate(degree_five_public, x) -
           degree_five_input) != context.integer(0)){
        std::cerr << "public integration missed degree-five exponential "
                     "polynomial\n";
        return 1;
    }
    auto verify_negative_rate = [&](const exact_expr &integrand,
                                    const exact_expr &normalized_integrand,
                                    const exact_expr &expected,
                                    const exact_expr &factor){
        risch_result result = context.integrate_elementary(integrand, x);
        if(result.status != risch_status::elementary ||
           result.remainder != context.integer(0) ||
           context.simplify(result.elementary_part - expected) !=
               context.integer(0)){
            std::cerr << "negative-rate exponential polynomial RDE failed: "
                      << result.diagnostic << " primitive="
                      << result.elementary_part.to_string() << '\n';
            return false;
        }
        exact_expr error = context.simplify((
            context.differentiate(result.elementary_part, x) -
            normalized_integrand) / factor);
        if(error != context.integer(0))
            error = context.simplify(context.expand(error));
        if(error != context.integer(0))
            error = context.simplify(context.factor(error));
        if(error != context.integer(0))
            std::cerr << "negative-rate derivative identity failed: "
                      << error.to_string() << '\n';
        return error == context.integer(0);
    };
    exact_expr negative_exponential_factor = context.exponential(-x);
    if(!verify_negative_rate(negative_exponential_polynomial_rhs,
            negative_exponential_polynomial_rhs,
            -(x + context.integer(1)) * negative_exponential_factor,
            negative_exponential_factor)) return 1;
    exact_expr public_negative_exponential = context.integrate(
        x / context.exponential(x), x);
    if(public_negative_exponential.operation() == exact_opcode::integral){
        std::cerr << "public integration missed x/exp(x): "
                  << public_negative_exponential.to_string() << '\n';
        return 1;
    }
    exact_expr log_two = context.natural_logarithm(context.integer(2));
    exact_expr negative_base_power_factor =
        context.power(context.integer(2), -x);
    exact_expr negative_base_power_primitive = negative_base_power_factor *
        (-x / log_two - context.integer(1) /
            context.power(log_two, context.integer(2)));
    exact_expr normalized_negative_base_power_rhs =
        x * negative_base_power_factor;
    if(!verify_negative_rate(negative_base_power_polynomial_rhs,
            normalized_negative_base_power_rhs,
            negative_base_power_primitive, negative_base_power_factor))
        return 1;
    exact_expr public_negative_base_power = context.integrate(
        negative_base_power_polynomial_rhs, x);
    if(public_negative_base_power.operation() == exact_opcode::integral){
        std::cerr << "public integration missed x/2^x: "
                  << public_negative_base_power.to_string() << '\n';
        return 1;
    }
    exact_expr shifted_laurent_rhs = context.integer(1) /
        (context.exponential(context.integer(3) * x) +
         context.exponential(context.integer(2) * x + context.integer(1)));
    risch_result shifted_laurent_result = context.integrate_elementary(
        shifted_laurent_rhs, x);
    if(shifted_laurent_result.status != risch_status::elementary ||
       shifted_laurent_result.remainder != context.integer(0)){
        std::cerr << "shifted exponential Laurent RDE failed: "
                  << shifted_laurent_result.elementary_part.to_string()
                  << " status=" << (int)shifted_laurent_result.status
                  << " remainder=" << shifted_laurent_result.remainder.to_string()
                  << " diagnostic=" << shifted_laurent_result.diagnostic << '\n';
        return 1;
    }
    exact_expr shifted_laurent_numerator = exp_x /
        (context.exponential(context.integer(3) * x) +
         context.exponential(context.integer(2) * x + context.integer(1)));
    risch_result shifted_laurent_numerator_result = context.integrate_elementary(
        shifted_laurent_numerator, x);
    if(shifted_laurent_numerator_result.status != risch_status::elementary ||
       shifted_laurent_numerator_result.remainder != context.integer(0)){
        std::cerr << "shifted exponential numerator RDE failed: "
                  << shifted_laurent_numerator_result.elementary_part.to_string()
                  << " status=" << (int)shifted_laurent_numerator_result.status
                  << " diagnostic=" << shifted_laurent_numerator_result.diagnostic << '\n';
        return 1;
    }
    exact_expr negative_shifted_laurent = context.integer(1) /
        (context.exponential(-context.integer(3) * x) +
         context.exponential(-context.integer(2) * x + context.integer(1)));
    risch_result negative_shifted_result = context.integrate_elementary(
        negative_shifted_laurent, x);
    if(negative_shifted_result.status != risch_status::elementary ||
       negative_shifted_result.remainder != context.integer(0)){
        std::cerr << "negative shifted exponential Laurent RDE failed: "
                  << negative_shifted_result.elementary_part.to_string()
                  << " status=" << (int)negative_shifted_result.status
                  << " diagnostic=" << negative_shifted_result.diagnostic << '\n';
        return 1;
    }
    exact_expr mixed_laurent = context.integer(1) /
        (context.exponential(x) + context.exponential(-x));
    risch_result mixed_laurent_result = context.integrate_elementary(
        mixed_laurent, x);
    if(mixed_laurent_result.status != risch_status::elementary ||
       mixed_laurent_result.remainder != context.integer(0)){
        std::cerr << "mixed-sign exponential Laurent RDE failed: "
                  << mixed_laurent_result.elementary_part.to_string()
                  << " status=" << (int)mixed_laurent_result.status
                  << " diagnostic=" << mixed_laurent_result.diagnostic << '\n';
        return 1;
    }
    exact_expr shifted_mixed_laurent = context.integer(1) /
        (context.exponential(x) +
         context.exponential(-x + context.integer(1)));
    risch_result shifted_mixed_result = context.integrate_elementary(
        shifted_mixed_laurent, x);
    if(shifted_mixed_result.status != risch_status::elementary ||
       shifted_mixed_result.remainder != context.integer(0)){
        std::cerr << "shifted mixed-sign exponential Laurent RDE failed: "
                  << shifted_mixed_result.elementary_part.to_string()
                  << " status=" << (int)shifted_mixed_result.status
                  << " diagnostic=" << shifted_mixed_result.diagnostic << '\n';
        return 1;
    }
    exact_expr a = context.symbol("a");
    exact_expr symbolic_shifted_mixed = context.integer(1) /
        (context.exponential(x + a) + context.exponential(-x));
    risch_result symbolic_shifted_result = context.integrate_elementary(
        symbolic_shifted_mixed, x);
    if(symbolic_shifted_result.status != risch_status::elementary ||
       symbolic_shifted_result.remainder != context.integer(0)){
        std::cerr << "symbolic shifted exponential Laurent RDE failed: "
                  << symbolic_shifted_result.elementary_part.to_string()
                  << " status=" << (int)symbolic_shifted_result.status
                  << " diagnostic=" << symbolic_shifted_result.diagnostic << '\n';
        return 1;
    }
    exact_expr cubic_laurent = context.integer(1) /
        (context.integer(1) + context.exponential(x) +
         context.exponential(context.integer(2) * x));
    risch_result cubic_laurent_result = context.integrate_elementary(
        cubic_laurent, x);
    if(cubic_laurent_result.status != risch_status::elementary ||
       cubic_laurent_result.remainder != context.integer(0)){
        std::cerr << "cubic exponential Laurent RDE failed: "
                  << cubic_laurent_result.elementary_part.to_string()
                  << " status=" << (int)cubic_laurent_result.status
                  << " diagnostic=" << cubic_laurent_result.diagnostic << '\n';
        return 1;
    }
    exact_expr mixed_cubic_laurent = context.integer(1) /
        (context.integer(1) + context.exponential(x) +
         context.exponential(-x));
    risch_result mixed_cubic_result = context.integrate_elementary(
        mixed_cubic_laurent, x);
    if(mixed_cubic_result.status != risch_status::elementary ||
       mixed_cubic_result.remainder != context.integer(0)){
        std::cerr << "mixed cubic exponential Laurent RDE failed: "
                  << mixed_cubic_result.elementary_part.to_string()
                  << " status=" << (int)mixed_cubic_result.status
                  << " diagnostic=" << mixed_cubic_result.diagnostic << '\n';
        return 1;
    }
    exact_expr mixed_cubic_legacy = context.integrate(mixed_cubic_laurent, x);
    if(mixed_cubic_legacy.operation() == exact_opcode::integral){
        std::cerr << "public mixed cubic exponential integration failed: "
                  << mixed_cubic_legacy.to_string() << '\n';
        return 1;
    }
    exact_expr symbolic_mixed_cubic = context.integer(1) /
        (context.integer(1) + context.exponential(x + a) +
         context.exponential(-x));
    risch_result symbolic_mixed_cubic_result = context.integrate_elementary(
        symbolic_mixed_cubic, x);
    if(symbolic_mixed_cubic_result.status != risch_status::elementary ||
       symbolic_mixed_cubic_result.remainder != context.integer(0)){
        std::cerr << "symbolic mixed cubic exponential RDE failed: "
                  << symbolic_mixed_cubic_result.elementary_part.to_string()
                  << " status=" << (int)symbolic_mixed_cubic_result.status
                  << " diagnostic=" << symbolic_mixed_cubic_result.diagnostic << '\n';
        return 1;
    }
    exact_expr mixed_tower_log_argument = context.integer(1) + exp_x * log_x;
    exact_expr mixed_tower_log_derivative =
        context.differentiate(mixed_tower_log_argument, x) /
        mixed_tower_log_argument;
    risch_result mixed_tower_log_result = context.integrate_elementary(
        mixed_tower_log_derivative, x);
    exact_expr mixed_tower_log_error = context.integer(1);
    if(mixed_tower_log_result.status == risch_status::elementary)
        mixed_tower_log_error = context.simplify(
            context.differentiate(mixed_tower_log_result.elementary_part, x) -
            mixed_tower_log_derivative);
    if(mixed_tower_log_result.status != risch_status::elementary ||
       mixed_tower_log_result.remainder != context.integer(0) ||
       mixed_tower_log_result.elementary_part !=
           context.natural_logarithm(mixed_tower_log_argument) ||
       mixed_tower_log_result.conditions.size() != 1 ||
       mixed_tower_log_result.conditions[0] != mixed_tower_log_argument ||
       mixed_tower_log_error != context.integer(0)){
        std::cerr << "mixed-tower logarithmic derivative failed: "
                  << mixed_tower_log_result.diagnostic
                  << " primitive="
                  << mixed_tower_log_result.elementary_part.to_string()
                  << " conditions="
                  << mixed_tower_log_result.conditions.size()
                  << " derivative error=" << mixed_tower_log_error.to_string()
                  << '\n';
        return 1;
    }
    exact_expr scaled_mixed_tower_log_derivative =
        context.integer(3) * mixed_tower_log_derivative;
    risch_result scaled_mixed_tower_log_result = context.integrate_elementary(
        scaled_mixed_tower_log_derivative, x);
    if(scaled_mixed_tower_log_result.status != risch_status::elementary ||
       scaled_mixed_tower_log_result.remainder != context.integer(0) ||
       scaled_mixed_tower_log_result.elementary_part !=
           context.integer(3) *
               context.natural_logarithm(mixed_tower_log_argument) ||
       scaled_mixed_tower_log_result.conditions.size() != 1 ||
       scaled_mixed_tower_log_result.conditions[0] !=
           mixed_tower_log_argument ||
       context.simplify(context.differentiate(
           scaled_mixed_tower_log_result.elementary_part, x) -
           scaled_mixed_tower_log_derivative) != context.integer(0)){
        std::cerr << "scaled mixed-tower logarithmic derivative failed: "
                  << scaled_mixed_tower_log_result.diagnostic
                  << " primitive="
                  << scaled_mixed_tower_log_result.elementary_part.to_string()
                  << '\n';
        return 1;
    }
    exact_expr logarithmic_exponential_rhs = logarithmic_exponential *
        (context.integer(1) + context.integer(2) * log_x);
    risch_result logarithmic_result = context.integrate_elementary(
        logarithmic_exponential_rhs, x);
    exact_expr logarithmic_error = context.simplify(
        context.differentiate(logarithmic_result.elementary_part, x) -
        logarithmic_exponential_rhs);
    if(logarithmic_result.status != risch_status::elementary ||
       logarithmic_result.remainder != context.integer(0) ||
       logarithmic_error != context.integer(0)){
        std::cerr << "logarithmic strict integration status "
                  << (int)logarithmic_result.status << ": "
                  << logarithmic_result.diagnostic << " primitive="
                  << logarithmic_result.elementary_part.to_string()
                  << " remainder=" << logarithmic_result.remainder.to_string()
                  << " error=" << logarithmic_error.to_string() << '\n';
        std::cerr << "logarithmic exponential chain RDE failed\n";
        return 1;
    }
    exact_expr symbolic_logarithmic_rhs = a * logarithmic_exponential *
        (context.integer(1) + context.integer(2) * log_x);
    risch_result symbolic_logarithmic_result = context.integrate_elementary(
        symbolic_logarithmic_rhs, x);
    exact_expr symbolic_logarithmic_expected = a * x * logarithmic_exponential;
    if(symbolic_logarithmic_result.status != risch_status::elementary ||
       symbolic_logarithmic_result.remainder != context.integer(0) ||
       context.simplify(symbolic_logarithmic_result.elementary_part -
                        symbolic_logarithmic_expected) != context.integer(0)){
        std::cerr << "symbolic logarithmic exponential RDE failed: "
                  << symbolic_logarithmic_result.elementary_part.to_string()
                  << " diagnostic=" << symbolic_logarithmic_result.diagnostic << '\n';
        return 1;
    }
    exact_expr ordinary_logarithmic_exponential = context.integrate(
        logarithmic_exponential_rhs, x);
    exact_expr ordinary_logarithmic_error = context.simplify(
        context.differentiate(ordinary_logarithmic_exponential, x) -
        logarithmic_exponential_rhs);
    if(ordinary_logarithmic_error != context.integer(0)){
        std::cerr << "ordinary integration missed logarithmic exponential "
                     "chain: "
                  << ordinary_logarithmic_exponential.to_string() << '\n';
        return 1;
    }

    exact_expr logarithmic_polynomial_rhs = logarithmic_exponential *
        (context.integer(1) + log_x + context.integer(2) *
         context.power(log_x, context.integer(2)));
    risch_result logarithmic_polynomial_result = context.integrate_elementary(
        logarithmic_polynomial_rhs, x);
    exact_expr logarithmic_polynomial_error = context.simplify(
        context.differentiate(logarithmic_polynomial_result.elementary_part, x) -
        logarithmic_polynomial_rhs);
    if(logarithmic_polynomial_result.status != risch_status::elementary ||
       logarithmic_polynomial_result.remainder != context.integer(0) ||
       logarithmic_polynomial_error != context.integer(0)){
        std::cerr << "logarithmic polynomial RDE failed: "
                  << logarithmic_polynomial_result.elementary_part.to_string()
                  << '\n';
        return 1;
    }

    exact_expr log_power_input = context.power(log_x, context.integer(2));
    risch_result log_power_result = context.integrate_elementary(
        log_power_input, x);
    exact_expr log_power_expected = x *
        (context.power(log_x, context.integer(2)) - context.integer(2) * log_x +
         context.integer(2));
    exact_expr log_power_error = context.simplify(context.expand(
        context.differentiate(log_power_result.elementary_part, x) -
        log_power_input, 100000));
    if(log_power_result.status != risch_status::elementary ||
       log_power_result.remainder != context.integer(0) ||
       log_power_error != context.integer(0) ||
       context.simplify(log_power_result.elementary_part -
                        log_power_expected) != context.integer(0)){
        std::cerr << "logarithm power RDE failed: "
                  << log_power_result.elementary_part.to_string()
                  << " error=" << log_power_error.to_string() << '\n';
        return 1;
    }

    exact_expr quadratic_log_exponential = context.exponential(
        context.power(log_x, context.integer(2)));
    exact_expr gaussian_log_pullback = quadratic_log_exponential / x;
    risch_result gaussian_log_result = context.integrate_elementary(
        gaussian_log_pullback, x);
    if(gaussian_log_result.status != risch_status::proven_nonelementary ||
       gaussian_log_result.elementary_part != context.integer(0) ||
       gaussian_log_result.remainder != gaussian_log_pullback ||
       !gaussian_log_result.conditions.empty() ||
       context.simplify(context.differentiate(
           gaussian_log_result.elementary_part, x) +
           gaussian_log_result.remainder - gaussian_log_pullback) !=
           context.integer(0)){
        std::cerr << "quadratic logarithmic exponential was not certified: "
                  << gaussian_log_result.diagnostic << " status="
                  << static_cast<int>(gaussian_log_result.status) << '\n';
        return 1;
    }
    exact_expr rational_log_argument =
        (context.power(x, context.integer(2)) + context.integer(1)) /
        (x + context.integer(2));
    exact_expr rational_log = context.natural_logarithm(
        rational_log_argument);
    exact_expr rational_log_pullback = context.exponential(
        context.power(rational_log, context.integer(2))) *
        context.differentiate(rational_log, x);
    risch_result rational_log_result = context.integrate_elementary(
        rational_log_pullback, x);
    if(rational_log_result.status != risch_status::proven_nonelementary ||
       rational_log_result.remainder != rational_log_pullback ||
       !rational_log_result.conditions.empty()){
        std::cerr << "rational-log exponential was not certified: "
                  << rational_log_result.diagnostic << " status="
                  << static_cast<int>(rational_log_result.status) << '\n';
        return 1;
    }
    exact_expr elementary_log_exponential = context.exponential(log_x) / x;
    risch_result elementary_log_result = context.integrate_elementary(
        elementary_log_exponential, x);
    if(elementary_log_result.status != risch_status::elementary ||
       elementary_log_result.remainder != context.integer(0) ||
       context.simplify(context.differentiate(
           elementary_log_result.elementary_part, x) -
           elementary_log_exponential) != context.integer(0)){
        std::cerr << "linear logarithmic exponential was misclassified: "
                  << elementary_log_result.diagnostic << " status="
                  << static_cast<int>(elementary_log_result.status) << '\n';
        return 1;
    }
    exact_expr elementary_quadratic_cofactor = log_x *
        quadratic_log_exponential / x;
    risch_result elementary_quadratic_result = context.integrate_elementary(
        elementary_quadratic_cofactor, x);
    if(elementary_quadratic_result.status != risch_status::elementary ||
       elementary_quadratic_result.remainder != context.integer(0) ||
       context.simplify(context.differentiate(
           elementary_quadratic_result.elementary_part, x) -
           elementary_quadratic_cofactor) != context.integer(0)){
        std::cerr << "integrable quadratic logarithmic exponential was "
                     "misclassified: "
                  << elementary_quadratic_result.diagnostic << " status="
                  << static_cast<int>(elementary_quadratic_result.status)
                  << '\n';
        return 1;
    }
    exact_expr polynomial_log_cofactor =
        context.integer(2) * context.power(log_x, context.integer(3)) +
        context.integer(6) * context.power(log_x, context.integer(2)) +
        context.integer(10) * log_x + context.integer(3);
    exact_expr polynomial_log_input = polynomial_log_cofactor *
        quadratic_log_exponential / x;
    exact_expr polynomial_log_primitive =
        (context.power(log_x, context.integer(2)) +
         context.integer(3) * log_x + context.integer(4)) *
        quadratic_log_exponential;
    risch_result polynomial_log_result = context.integrate_elementary(
        polynomial_log_input, x);
    exact_expr polynomial_log_derivative_error = context.simplify(
        context.expand(context.differentiate(
            polynomial_log_result.elementary_part, x) -
            polynomial_log_input, 100000));
    if(polynomial_log_result.status != risch_status::elementary ||
       polynomial_log_result.remainder != context.integer(0) ||
       context.simplify(polynomial_log_result.elementary_part -
                        polynomial_log_primitive) != context.integer(0) ||
       polynomial_log_derivative_error != context.integer(0)){
        std::cerr << "polynomial logarithmic hyperexponential RDE failed: "
                  << polynomial_log_result.diagnostic << " status="
                  << static_cast<int>(polynomial_log_result.status)
                  << " result="
                  << polynomial_log_result.elementary_part.to_string()
                  << " expected=" << polynomial_log_primitive.to_string()
                  << " difference=" << context.simplify(
                      polynomial_log_result.elementary_part -
                      polynomial_log_primitive).to_string()
                  << " derivative error="
                  << polynomial_log_derivative_error.to_string()
                  << " remainder="
                  << polynomial_log_result.remainder.to_string() << '\n';
        return 1;
    }
    exact_expr incompatible_log_input =
        context.power(log_x, context.integer(2)) *
        quadratic_log_exponential / x;
    risch_result incompatible_log_result = context.integrate_elementary(
        incompatible_log_input, x);
    if(incompatible_log_result.status != risch_status::proven_nonelementary ||
       incompatible_log_result.remainder != incompatible_log_input ||
       !incompatible_log_result.conditions.empty()){
        std::cerr << "incompatible logarithmic RDE was not certified: "
                  << incompatible_log_result.diagnostic << " status="
                  << static_cast<int>(incompatible_log_result.status) << '\n';
        return 1;
    }

    exact_expr rational_log_shift = log_x + context.integer(1);
    exact_expr rational_log_solution = context.integer(1) /
        rational_log_shift;
    exact_expr rational_log_forcing =
        -context.integer(1) /
            context.power(rational_log_shift, context.integer(2)) +
        context.integer(2) * log_x / rational_log_shift;
    exact_expr rational_log_input = quadratic_log_exponential *
        rational_log_forcing / x;
    exact_expr rational_log_primitive = rational_log_solution *
        quadratic_log_exponential;
    risch_result rational_log_rde_result = context.integrate_elementary(
        rational_log_input, x);
    exact_expr rational_log_rde_error = context.simplify(context.expand(
        context.differentiate(rational_log_rde_result.elementary_part, x) -
        rational_log_input, 100000));
    if(rational_log_rde_result.status != risch_status::elementary ||
       rational_log_rde_result.remainder != context.integer(0) ||
       rational_log_rde_error != context.integer(0) ||
       context.simplify(rational_log_rde_result.elementary_part -
                        rational_log_primitive) != context.integer(0)){
        std::cerr << "rational logarithmic hyperexponential RDE failed: "
                  << rational_log_rde_result.diagnostic << " result="
                  << rational_log_rde_result.elementary_part.to_string()
                  << " derivative error=" << rational_log_rde_error.to_string()
                  << '\n';
        return 1;
    }
    exact_expr no_rational_log_solution_input = quadratic_log_exponential /
        (x * rational_log_shift);
    risch_result no_rational_log_solution = context.integrate_elementary(
        no_rational_log_solution_input, x);
    if(no_rational_log_solution.status != risch_status::proven_nonelementary ||
       no_rational_log_solution.remainder != no_rational_log_solution_input){
        std::cerr << "rational logarithmic RDE without a rational solution "
                     "was not certified: "
                  << no_rational_log_solution.diagnostic << " status="
                  << static_cast<int>(no_rational_log_solution.status) << '\n';
        return 1;
    }

    exact_expr nested_log_derivative = context.integer(1) /
        (x * log_x);
    risch_result nested_log_result = context.integrate_elementary(
        nested_log_derivative, x);
    exact_expr nested_log_expected = context.natural_logarithm(
        context.absolute_value(log_x));
    if(nested_log_result.status != risch_status::elementary ||
       nested_log_result.remainder != context.integer(0) ||
       context.simplify(nested_log_result.elementary_part -
                        nested_log_expected) != context.integer(0)){
        std::cerr << "nested logarithm RDE failed: "
                  << nested_log_result.elementary_part.to_string()
                  << " diagnostic=" << nested_log_result.diagnostic << '\n';
        return 1;
    }
    exact_expr triple_log_derivative = context.integer(1) /
        (x * log_x * context.natural_logarithm(log_x));
    risch_result triple_log_result = context.integrate_elementary(
        triple_log_derivative, x);
    exact_expr triple_log_expected = context.natural_logarithm(
        context.absolute_value(context.natural_logarithm(log_x)));
    if(triple_log_result.status != risch_status::elementary ||
       triple_log_result.remainder != context.integer(0) ||
       context.simplify(triple_log_result.elementary_part -
                        triple_log_expected) != context.integer(0)){
        std::cerr << "triple logarithm RDE failed: "
                  << triple_log_result.elementary_part.to_string()
                  << " diagnostic=" << triple_log_result.diagnostic << '\n';
        return 1;
    }
    exact_expr quad_log_1 = context.natural_logarithm(log_x);
    exact_expr quad_log_2 = context.natural_logarithm(quad_log_1);
    exact_expr quad_log_derivative = context.integer(1) /
        (x * log_x * quad_log_1 * quad_log_2);
    risch_result quad_log_result = context.integrate_elementary(
        quad_log_derivative, x);
    exact_expr quad_log_expected = context.natural_logarithm(
        context.absolute_value(quad_log_2));
    if(quad_log_result.status != risch_status::elementary ||
       quad_log_result.remainder != context.integer(0) ||
       context.simplify(quad_log_result.elementary_part -
                        quad_log_expected) != context.integer(0)){
        std::cerr << "fourth logarithm RDE failed: "
                  << quad_log_result.elementary_part.to_string()
                  << " diagnostic=" << quad_log_result.diagnostic << '\n';
        return 1;
    }
    exact_expr affine_log = a * log_x + b;
    exact_expr log_abs_square = context.natural_logarithm(
        context.absolute_value(context.power(affine_log,
                                             context.integer(2))));
    exact_expr log_abs_square_expected = context.integer(2) *
        context.natural_logarithm(context.absolute_value(affine_log));
    if(context.simplify(log_abs_square - log_abs_square_expected) !=
       context.integer(0)){
        std::cerr << "absolute logarithm power normalization failed: "
                  << context.simplify(log_abs_square).to_string() << '\n';
        return 1;
    }
    exact_expr log_abs_cube = context.natural_logarithm(
        context.absolute_value(context.power(affine_log,
                                             context.integer(3))));
    exact_expr log_abs_cube_expected = context.integer(3) *
        context.natural_logarithm(context.absolute_value(affine_log));
    if(context.simplify(log_abs_cube - log_abs_cube_expected) !=
       context.integer(0)){
        std::cerr << "absolute logarithm cubic-power normalization failed: "
                  << context.simplify(log_abs_cube).to_string() << '\n';
        return 1;
    }
    exact_expr log_abs_reciprocal_square = context.natural_logarithm(
        context.absolute_value(context.power(affine_log,
                                             context.integer(-2))));
    exact_expr log_abs_reciprocal_square_expected = context.integer(-2) *
        context.natural_logarithm(context.absolute_value(affine_log));
    if(context.simplify(log_abs_reciprocal_square -
                        log_abs_reciprocal_square_expected) !=
       context.integer(0)){
        std::cerr << "absolute logarithm reciprocal-power normalization "
                     "failed: "
                  << context.simplify(log_abs_reciprocal_square).to_string()
                  << '\n';
        return 1;
    }
    exact_expr affine_log_square_pole = context.integer(1) /
        (x * context.power(affine_log, context.integer(2)));
    risch_result affine_log_square_result = context.integrate_elementary(
        affine_log_square_pole, x);
    exact_expr affine_log_square_expected = -context.integer(1) /
        (a * affine_log);
    bool affine_log_has_a_condition = std::find(
        affine_log_square_result.conditions.begin(),
        affine_log_square_result.conditions.end(), a) !=
        affine_log_square_result.conditions.end();
    if(affine_log_square_result.status != risch_status::elementary ||
       affine_log_square_result.remainder != context.integer(0) ||
       context.simplify(affine_log_square_result.elementary_part -
                        affine_log_square_expected) != context.integer(0) ||
       !affine_log_has_a_condition){
        std::cerr << "symbolic affine logarithm square-pole RDE failed: "
                  << affine_log_square_result.elementary_part.to_string()
                  << " diagnostic=" << affine_log_square_result.diagnostic << '\n';
        return 1;
    }
    exact_expr affine_log_simple_pole = context.integer(1) /
        (x * affine_log);
    risch_result affine_log_simple_result = context.integrate_elementary(
        affine_log_simple_pole, x);
    exact_expr affine_log_simple_expected =
        context.natural_logarithm(affine_log) / a;
    bool affine_log_simple_has_a_condition = std::find(
        affine_log_simple_result.conditions.begin(),
        affine_log_simple_result.conditions.end(), a) !=
        affine_log_simple_result.conditions.end();
    if(affine_log_simple_result.status != risch_status::elementary ||
       affine_log_simple_result.remainder != context.integer(0) ||
       context.simplify(affine_log_simple_result.elementary_part -
                        affine_log_simple_expected) != context.integer(0) ||
       !affine_log_simple_has_a_condition){
        std::cerr << "symbolic affine logarithm simple-pole RDE failed: "
                  << affine_log_simple_result.elementary_part.to_string()
                  << " diagnostic=" << affine_log_simple_result.diagnostic << '\n';
        return 1;
    }
    exact_expr scalar_log_simple_pole = context.integer(3) /
        (x * affine_log);
    risch_result scalar_log_simple_result = context.integrate_elementary(
        scalar_log_simple_pole, x);
    exact_expr scalar_log_simple_expected = context.integer(3) *
        context.natural_logarithm(affine_log) / a;
    if(scalar_log_simple_result.status != risch_status::elementary ||
       scalar_log_simple_result.remainder != context.integer(0) ||
       context.simplify(scalar_log_simple_result.elementary_part -
                        scalar_log_simple_expected) != context.integer(0)){
        std::cerr << "constant multiple affine logarithm simple-pole failed: "
                  << scalar_log_simple_result.elementary_part.to_string()
                  << " diagnostic=" << scalar_log_simple_result.diagnostic << '\n';
        return 1;
    }
    exact_expr affine_log_cube_pole = context.integer(1) /
        (x * context.power(affine_log, context.integer(3)));
    risch_result affine_log_cube_result = context.integrate_elementary(
        affine_log_cube_pole, x);
    exact_expr affine_log_cube_expected = -context.integer(1) /
        (context.integer(2) * a * context.power(affine_log,
                                                  context.integer(2)));
    if(affine_log_cube_result.status != risch_status::elementary ||
       affine_log_cube_result.remainder != context.integer(0) ||
       context.simplify(affine_log_cube_result.elementary_part -
                        affine_log_cube_expected) != context.integer(0)){
        std::cerr << "symbolic affine logarithm cube-pole RDE failed: "
                  << affine_log_cube_result.elementary_part.to_string()
                  << " diagnostic=" << affine_log_cube_result.diagnostic << '\n';
        return 1;
    }
    exact_expr affine_log_quartic_pole = context.integer(1) /
        (x * context.power(affine_log, context.integer(4)));
    risch_result affine_log_quartic_result = context.integrate_elementary(
        affine_log_quartic_pole, x);
    exact_expr affine_log_quartic_expected = -context.integer(1) /
        (context.integer(3) * a * context.power(affine_log,
                                                  context.integer(3)));
    if(affine_log_quartic_result.status != risch_status::elementary ||
       affine_log_quartic_result.remainder != context.integer(0) ||
       context.simplify(affine_log_quartic_result.elementary_part -
                        affine_log_quartic_expected) != context.integer(0)){
        std::cerr << "symbolic affine logarithm quartic-pole RDE failed: "
                  << affine_log_quartic_result.elementary_part.to_string()
                  << " diagnostic=" << affine_log_quartic_result.diagnostic << '\n';
        return 1;
    }
    exact_expr scalar_log_square_pole = context.integer(3) /
        (x * context.power(affine_log, context.integer(2)));
    risch_result scalar_log_square_result = context.integrate_elementary(
        scalar_log_square_pole, x);
    exact_expr scalar_log_square_expected = -context.integer(3) /
        (a * affine_log);
    if(scalar_log_square_result.status != risch_status::elementary ||
       scalar_log_square_result.remainder != context.integer(0) ||
       context.simplify(scalar_log_square_result.elementary_part -
                        scalar_log_square_expected) != context.integer(0)){
        std::cerr << "constant multiple affine logarithm pole failed: "
                  << scalar_log_square_result.elementary_part.to_string()
                  << " diagnostic=" << scalar_log_square_result.diagnostic << '\n';
        return 1;
    }
    exact_expr shifted_log_square = context.power(
        context.natural_logarithm(x + context.integer(1)), context.integer(2));
    exact_expr symbolic_log_sum = a * log_power_input + b * shifted_log_square;
    risch_result symbolic_log_left = context.integrate_elementary(
        a * log_power_input, x);
    risch_result symbolic_log_right = context.integrate_elementary(
        b * shifted_log_square, x);
    risch_result symbolic_log_sum_result = context.integrate_elementary(
        symbolic_log_sum, x);
    exact_expr shifted_log_primitive = (x + context.integer(1)) *
        (shifted_log_square - context.integer(2) *
         context.natural_logarithm(x + context.integer(1)) + context.integer(2));
    exact_expr symbolic_log_sum_expected = a * log_power_expected +
        b * shifted_log_primitive;
    if(symbolic_log_sum_result.status != risch_status::elementary ||
       symbolic_log_sum_result.remainder != context.integer(0) ||
       context.simplify(symbolic_log_sum_result.elementary_part -
                        symbolic_log_sum_expected) != context.integer(0)){
        std::cerr << "additive symbolic logarithm RDE failed: "
                  << symbolic_log_sum_result.elementary_part.to_string()
                  << " diagnostic=" << symbolic_log_sum_result.diagnostic
                  << " left=" << (int)symbolic_log_left.status << ":"
                  << symbolic_log_left.diagnostic << " right="
                  << (int)symbolic_log_right.status << ":"
                  << symbolic_log_right.diagnostic << '\n';
        return 1;
    }
    exact_expr symbolic_constant_sum = a + b * log_x;
    risch_result symbolic_constant_sum_result = context.integrate_elementary(
        symbolic_constant_sum, x);
    exact_expr symbolic_constant_sum_error = context.differentiate(
        symbolic_constant_sum_result.elementary_part, x) - symbolic_constant_sum;
    bool symbolic_constant_sum_verified = true;
    for(const auto &values : {std::tuple<int, int, int>{2, 3, 1},
                              std::tuple<int, int, int>{-1, 4, 2}}){
        exact_expr specialized_error = context.substitute(
            symbolic_constant_sum_error, a, context.integer(std::get<0>(values)));
        specialized_error = context.substitute(
            specialized_error, b, context.integer(std::get<1>(values)));
        specialized_error = context.simplify(context.substitute(
            specialized_error, x, context.integer(std::get<2>(values))));
        if(specialized_error != context.integer(0)){
            symbolic_constant_sum_error = specialized_error;
            symbolic_constant_sum_verified = false;
            break;
        }
    }
    if(symbolic_constant_sum_result.status != risch_status::elementary ||
       symbolic_constant_sum_result.remainder != context.integer(0) ||
       !symbolic_constant_sum_verified){
        std::cerr << "symbolic constant term integration failed: "
                  << symbolic_constant_sum_result.elementary_part.to_string()
                  << " status=" << (int)symbolic_constant_sum_result.status
                  << " diagnostic=" << symbolic_constant_sum_result.diagnostic
                  << " error=" << symbolic_constant_sum_error.to_string() << '\n';
        return 1;
    }
    exact_expr public_symbolic_constant_sum = context.integrate(
        symbolic_constant_sum, x);
    if(public_symbolic_constant_sum.operation() == exact_opcode::integral){
        std::cerr << "public integration rejected a certified symbolic constant "
                     "sum: " << public_symbolic_constant_sum.to_string() << '\n';
        return 1;
    }

    exact_expr half = context.rational(
        precq_t(precn_t(1), precn_t(2)));
    exact_expr sqrt_x = context.power(x, half);
    exact_expr log_over_sqrt_input = log_x / sqrt_x;
    risch_result log_over_sqrt_result = context.integrate_elementary(
        log_over_sqrt_input, x);
    exact_expr log_over_sqrt_expected = sqrt_x *
        (context.integer(2) * log_x - context.integer(4));
    exact_expr log_over_sqrt_error = context.simplify(context.expand(
        context.differentiate(log_over_sqrt_result.elementary_part, x) -
        log_over_sqrt_input, 100000));
    if(log_over_sqrt_result.status != risch_status::elementary ||
       log_over_sqrt_result.remainder != context.integer(0) ||
       context.simplify(log_over_sqrt_result.elementary_part -
                        log_over_sqrt_expected) != context.integer(0)){
        std::cerr << "logarithm over square-root RDE failed: "
                  << log_over_sqrt_result.elementary_part.to_string()
                  << " error=" << log_over_sqrt_error.to_string() << '\n';
        return 1;
    }

    exact_expr third = context.rational(
        precq_t(precn_t(1), precn_t(3)));
    exact_expr cube_root_x = context.power(x, third);
    exact_expr cube_root_log_input = cube_root_x *
        (context.integer(1) + log_x);
    risch_result cube_root_log_result = context.integrate_elementary(
        cube_root_log_input, x);
    exact_expr cube_root_log_expected = context.power(x,
        context.rational(precq_t(precn_t(4), precn_t(3)))) *
        (context.rational(precq_t(precn_t(3), precn_t(4))) * log_x -
         context.rational(precq_t(precn_t(9), precn_t(16))) +
         context.rational(precq_t(precn_t(3), precn_t(4))));
    if(cube_root_log_result.status != risch_status::elementary ||
       cube_root_log_result.remainder != context.integer(0) ||
       context.simplify(cube_root_log_result.elementary_part -
                        cube_root_log_expected) != context.integer(0)){
        std::cerr << "fractional logarithm RDE failed: "
                  << cube_root_log_result.elementary_part.to_string() << '\n';
        return 1;
    }

    exact_expr reciprocal_log_input = context.integer(1) / log_x;
    risch_result reciprocal_log_result = context.integrate_elementary(
        reciprocal_log_input, x);
    if(reciprocal_log_result.status != risch_status::proven_nonelementary ||
       reciprocal_log_result.remainder != reciprocal_log_input){
        std::cerr << "reciprocal logarithm Risch decision failed: "
                  << "status=" << (int)reciprocal_log_result.status
                  << " part=" << reciprocal_log_result.elementary_part.to_string()
                  << " remainder=" << reciprocal_log_result.remainder.to_string()
                  << " diagnostic=" << reciprocal_log_result.diagnostic << '\n';
        return 1;
    }

    exact_expr shifted_log = context.natural_logarithm(x + context.integer(1));
    exact_expr mixed_log_product = log_x * shifted_log;
    exact_expr mixed_log_product_input = context.differentiate(
        mixed_log_product, x);
    exact_expr symbolic_multiple_input = a * mixed_log_product_input;
    risch_result symbolic_multiple_result = context.integrate_elementary(
        symbolic_multiple_input, x);
    if(symbolic_multiple_result.status != risch_status::elementary ||
       symbolic_multiple_result.remainder != context.integer(0) ||
       context.simplify(symbolic_multiple_result.elementary_part -
                        a * mixed_log_product) != context.integer(0)){
        std::cerr << "constant multiple primitive RDE failed: "
                  << symbolic_multiple_result.elementary_part.to_string()
                  << " diagnostic=" << symbolic_multiple_result.diagnostic << '\n';
        return 1;
    }

    exact_expr nested_log = context.natural_logarithm(log_x);
    exact_expr nested_exponential = context.exponential(
        context.power(nested_log, context.integer(2)));
    exact_expr nested_rhs = nested_exponential *
        (context.integer(1) + log_x + context.integer(2) * nested_log);
    risch_result nested_result = context.integrate_elementary(nested_rhs, x);
    exact_expr nested_error = context.simplify(
        context.differentiate(nested_result.elementary_part, x) - nested_rhs);
    if(nested_result.status != risch_status::elementary ||
       nested_result.remainder != context.integer(0) ||
       nested_error != context.integer(0)){
        std::cerr << "nested logarithmic RDE failed: "
                  << nested_result.elementary_part.to_string() << '\n';
        return 1;
    }

    exact_expr nested_product_inner = log_x * nested_log;
    exact_expr nested_product_exponential = context.exponential(
        nested_product_inner);
    exact_expr nested_product_rhs = nested_product_exponential *
        (context.integer(2) + nested_log);
    risch_result nested_product_result = context.integrate_elementary(
        nested_product_rhs, x);
    exact_expr nested_product_error = context.simplify(context.expand(
        context.differentiate(nested_product_result.elementary_part, x) -
        nested_product_rhs, 100000));
    if(nested_product_result.status != risch_status::elementary ||
       nested_product_result.remainder != context.integer(0) ||
       nested_product_error != context.integer(0)){
        std::cerr << "nested product RDE failed: "
                  << nested_product_result.elementary_part.to_string()
                  << " status=" << (int)nested_product_result.status
                  << " error=" << nested_product_error.to_string() << '\n';
        return 1;
    }

    exact_expr cubic_denominator = context.power(x, context.integer(3)) +
        context.integer(1);
    exact_expr symbolic_rational_input = (a * x + b) / cubic_denominator;
    risch_result symbolic_rational_result = context.integrate_elementary(
        symbolic_rational_input, x);
    exact_expr symbolic_rational_error = context.integer(0);
    exact_expr symbolic_rational_derivative = context.differentiate(
        symbolic_rational_result.elementary_part, x) - symbolic_rational_input;
    for(const auto &values : {std::tuple<int, int, int>{2, 3, 0},
                              std::tuple<int, int, int>{2, 3, 1},
                              std::tuple<int, int, int>{-1, 4, 2}}){
        exact_expr specialized_error = context.substitute(
            symbolic_rational_derivative, a, context.integer(std::get<0>(values)));
        specialized_error = context.substitute(
            specialized_error, b, context.integer(std::get<1>(values)));
        specialized_error = context.simplify(context.substitute(
            specialized_error, x, context.integer(std::get<2>(values))));
        if(specialized_error != context.integer(0)){
            symbolic_rational_error = specialized_error;
            break;
        }
    }
    if(symbolic_rational_result.status != risch_status::elementary ||
       symbolic_rational_result.remainder != context.integer(0) ||
       symbolic_rational_error != context.integer(0)){
        std::cerr << "symbolic rational numerator distribution failed: "
                  << symbolic_rational_result.elementary_part.to_string()
                  << " status=" << (int)symbolic_rational_result.status
                  << " diagnostic=" << symbolic_rational_result.diagnostic
                  << " error=" << symbolic_rational_error.to_string() << '\n';
        return 1;
    }

    risch_result no_rational_solution =
        context.integrate_elementary(exp_x2, x);
    if(no_rational_solution.status != risch_status::proven_nonelementary){
        std::cerr << "expected the complete RDE bound to prove exp(x^2) "
                     "non-elementary, got: "
                  << no_rational_solution.diagnostic << '\n';
        return 1;
    }

    exact_expr exp_x3 = context.exponential(context.power(x,
        context.integer(3)));
    exact_expr x_times_exp_x3 = x * exp_x3;
    risch_result cubic_rate_non_elementary = context.integrate_elementary(
        x_times_exp_x3, x);
    if(cubic_rate_non_elementary.status !=
           risch_status::proven_nonelementary ||
       cubic_rate_non_elementary.remainder != x_times_exp_x3){
        std::cerr << "expected the polynomial RDE bound to prove "
                     "x*exp(x^3) non-elementary, got: "
                  << cubic_rate_non_elementary.diagnostic << " status="
                  << (int)cubic_rate_non_elementary.status << '\n';
        return 1;
    }
    exact_expr cubic_rate_chain_input = context.integer(3) *
        context.power(x, context.integer(2)) * exp_x3;
    risch_result cubic_rate_chain_result = context.integrate_elementary(
        cubic_rate_chain_input, x);
    if(cubic_rate_chain_result.status != risch_status::elementary ||
       cubic_rate_chain_result.remainder != context.integer(0) ||
       context.simplify(cubic_rate_chain_result.elementary_part - exp_x3) !=
           context.integer(0) ||
       context.simplify(context.differentiate(
           cubic_rate_chain_result.elementary_part, x) -
           cubic_rate_chain_input) != context.integer(0)){
        std::cerr << "cubic-rate chain RDE failed: "
                  << cubic_rate_chain_result.diagnostic << '\n';
        return 1;
    }

    exact_expr rational_exponential = context.exponential(
        context.integer(1) /
        context.power(x + context.integer(1), context.integer(2)));
    risch_result rational_exponential_result = context.integrate_elementary(
        rational_exponential, x);
    if(rational_exponential_result.status !=
           risch_status::proven_nonelementary ||
       rational_exponential_result.remainder != rational_exponential){
        std::cerr << "expected exp(1/(x+1)^2) to have a finite-pole "
                     "non-elementary certificate, got: "
                  << rational_exponential_result.diagnostic << '\n';
        return 1;
    }
    exact_expr mixed_rational_exponential = context.exponential(
        x + context.integer(1) /
        context.power(x + context.integer(1), context.integer(2)));
    risch_result mixed_rational_exponential_result =
        context.integrate_elementary(mixed_rational_exponential, x);
    if(mixed_rational_exponential_result.status !=
           risch_status::proven_nonelementary ||
       mixed_rational_exponential_result.remainder !=
           mixed_rational_exponential){
        std::cerr << "finite-pole certificate failed with a polynomial "
                     "part in the rational exponent: "
                  << mixed_rational_exponential_result.diagnostic << '\n';
        return 1;
    }
    exact_expr scaled_rational_exponential = context.integer(2) *
        rational_exponential;
    risch_result scaled_rational_exponential_result =
        context.integrate_elementary(scaled_rational_exponential, x);
    if(scaled_rational_exponential_result.status !=
           risch_status::proven_nonelementary ||
       scaled_rational_exponential_result.remainder !=
           scaled_rational_exponential){
        std::cerr << "finite-pole certificate failed for a nonzero rational "
                     "scalar coefficient: "
                  << scaled_rational_exponential_result.diagnostic << '\n';
        return 1;
    }
    exact_expr scalar = context.symbol("scalar");
    context.assume(scalar, "positive");
    exact_expr symbolic_scaled_rational_exponential = scalar *
        rational_exponential;
    risch_result symbolic_scaled_rational_exponential_result =
        context.integrate_elementary(symbolic_scaled_rational_exponential, x);
    if(symbolic_scaled_rational_exponential_result.status !=
           risch_status::proven_nonelementary ||
       symbolic_scaled_rational_exponential_result.remainder !=
           symbolic_scaled_rational_exponential){
        std::cerr << "finite-pole certificate failed for a symbol proven "
                     "nonzero: "
                  << symbolic_scaled_rational_exponential_result.diagnostic
                  << '\n';
        return 1;
    }
    exact_expr mixed_constant_exponential = scalar + rational_exponential;
    risch_result mixed_constant_exponential_result =
        context.integrate_elementary(mixed_constant_exponential, x);
    if(mixed_constant_exponential_result.status !=
           risch_status::proven_nonelementary ||
       mixed_constant_exponential_result.remainder != rational_exponential ||
       context.simplify(mixed_constant_exponential_result.elementary_part -
                        scalar * x) != context.integer(0)){
        std::cerr << "exact constant Laurent coefficient was not integrated: "
                  << mixed_constant_exponential_result.diagnostic << '\n';
        return 1;
    }
    exact_expr symbolic_linear_exponential = scalar * exp_x;
    risch_result symbolic_linear_exponential_result =
        context.integrate_elementary(symbolic_linear_exponential, x);
    if(symbolic_linear_exponential_result.status != risch_status::elementary ||
       symbolic_linear_exponential_result.remainder != context.integer(0) ||
       context.simplify(symbolic_linear_exponential_result.elementary_part -
                        symbolic_linear_exponential) != context.integer(0)){
        std::cerr << "symbolic constant exponential coefficient was not "
                     "pulled through the RDE: "
                  << symbolic_linear_exponential_result.diagnostic << '\n';
        return 1;
    }
    exact_expr irrational_linear_exponential = context.square_root(
        context.integer(2)) * exp_x;
    risch_result irrational_linear_exponential_result =
        context.integrate_elementary(irrational_linear_exponential, x);
    if(irrational_linear_exponential_result.status != risch_status::elementary ||
       irrational_linear_exponential_result.remainder != context.integer(0) ||
       context.simplify(irrational_linear_exponential_result.elementary_part -
                        irrational_linear_exponential) != context.integer(0)){
        std::cerr << "exact non-rational exponential coefficient was not "
                     "pulled through the RDE: "
                  << irrational_linear_exponential_result.diagnostic << '\n';
        return 1;
    }
    exact_expr sqrt_two = context.square_root(context.integer(2));
    exact_expr mixed_exact_laurent = scalar + sqrt_two * exp_x +
        context.exponential(-x);
    risch_result mixed_exact_laurent_result =
        context.integrate_elementary(mixed_exact_laurent, x);
    exact_expr mixed_exact_laurent_expected = scalar * x +
        sqrt_two * exp_x - context.exponential(-x);
    if(mixed_exact_laurent_result.status != risch_status::elementary ||
       mixed_exact_laurent_result.remainder != context.integer(0) ||
       context.simplify(mixed_exact_laurent_result.elementary_part -
                        mixed_exact_laurent_expected) != context.integer(0)){
        std::cerr << "mixed exact Laurent coefficients were not integrated: "
                  << mixed_exact_laurent_result.diagnostic << '\n';
        return 1;
    }
    exact_expr symbolic_quadratic_exponential = scalar * exp_x2;
    risch_result symbolic_quadratic_exponential_result =
        context.integrate_elementary(symbolic_quadratic_exponential, x);
    if(symbolic_quadratic_exponential_result.status !=
           risch_status::proven_nonelementary ||
       symbolic_quadratic_exponential_result.remainder !=
           symbolic_quadratic_exponential ||
       symbolic_quadratic_exponential_result.conditions.size() != 0){
        std::cerr << "symbolic constant was not propagated through the "
                     "non-elementary quadratic RDE: "
                  << symbolic_quadratic_exponential_result.diagnostic << '\n';
        return 1;
    }
    exact_expr unconstrained_scalar = context.symbol("unconstrained_scalar");
    exact_expr unknown_quadratic_exponential = unconstrained_scalar * exp_x2;
    risch_result unknown_quadratic_exponential_result =
        context.integrate_elementary(unknown_quadratic_exponential, x);
    if(unknown_quadratic_exponential_result.status !=
           risch_status::proven_nonelementary ||
       unknown_quadratic_exponential_result.remainder !=
           unknown_quadratic_exponential ||
       unknown_quadratic_exponential_result.conditions.size() != 1 ||
       unknown_quadratic_exponential_result.conditions[0] !=
           unconstrained_scalar){
        std::cerr << "unknown constant was not retained as a nonzero "
                     "condition for the quadratic exponential: "
                  << unknown_quadratic_exponential_result.diagnostic << '\n';
        return 1;
    }
    exact_expr symbolic_slope = context.symbol("slope");
    exact_expr symbolic_slope_exponential = context.exponential(
        symbolic_slope * x + context.integer(1));
    risch_result symbolic_slope_result = context.integrate_elementary(
        symbolic_slope_exponential, x);
    exact_expr symbolic_slope_expected = symbolic_slope_exponential /
        symbolic_slope;
    if(symbolic_slope_result.status != risch_status::elementary ||
       symbolic_slope_result.remainder != context.integer(0) ||
       context.simplify(symbolic_slope_result.elementary_part -
                        symbolic_slope_expected) != context.integer(0) ||
       symbolic_slope_result.conditions.size() != 1 ||
       symbolic_slope_result.conditions[0] != symbolic_slope){
        std::cerr << "symbolic affine exponential slope was not handled: "
                  << symbolic_slope_result.diagnostic << '\n';
        return 1;
    }
    exact_expr symbolic_logistic_input = context.integer(1) /
        (context.integer(1) + context.exponential(symbolic_slope * x));
    risch_result symbolic_logistic_result = context.integrate_elementary(
        symbolic_logistic_input, x);
    exact_expr symbolic_logistic_expected =
        (symbolic_slope * x - context.natural_logarithm(context.integer(1) +
            context.exponential(symbolic_slope * x))) / symbolic_slope;
    if(symbolic_logistic_result.status != risch_status::elementary ||
       symbolic_logistic_result.remainder != context.integer(0) ||
       context.simplify(symbolic_logistic_result.elementary_part -
                        symbolic_logistic_expected) != context.integer(0) ||
       symbolic_logistic_result.conditions.size() != 2 ||
       std::find(symbolic_logistic_result.conditions.begin(),
           symbolic_logistic_result.conditions.end(), symbolic_slope) ==
           symbolic_logistic_result.conditions.end() ||
       std::find(symbolic_logistic_result.conditions.begin(),
           symbolic_logistic_result.conditions.end(),
           context.integer(1) + context.exponential(symbolic_slope * x)) ==
           symbolic_logistic_result.conditions.end()){
        std::cerr << "symbolic-slope rational exponential integral failed: "
                  << symbolic_logistic_result.diagnostic
                  << " primitive="
                  << symbolic_logistic_result.elementary_part.to_string()
                  << " conditions="
                  << symbolic_logistic_result.conditions.size() << '\n';
        return 1;
    }
    exact_expr symbolic_logistic_numerator =
        context.exponential(symbolic_slope * x) /
        (context.integer(1) + context.exponential(symbolic_slope * x));
    risch_result symbolic_logistic_numerator_result =
        context.integrate_elementary(symbolic_logistic_numerator, x);
    exact_expr symbolic_logistic_numerator_expected =
        context.natural_logarithm(context.integer(1) +
            context.exponential(symbolic_slope * x)) / symbolic_slope;
    if(symbolic_logistic_numerator_result.status != risch_status::elementary ||
       symbolic_logistic_numerator_result.remainder != context.integer(0) ||
       context.simplify(symbolic_logistic_numerator_result.elementary_part -
                        symbolic_logistic_numerator_expected) !=
           context.integer(0) ||
       symbolic_logistic_numerator_result.conditions.size() != 2 ||
       std::find(symbolic_logistic_numerator_result.conditions.begin(),
           symbolic_logistic_numerator_result.conditions.end(),
           symbolic_slope) ==
           symbolic_logistic_numerator_result.conditions.end() ||
       std::find(symbolic_logistic_numerator_result.conditions.begin(),
           symbolic_logistic_numerator_result.conditions.end(),
           context.integer(1) + context.exponential(symbolic_slope * x)) ==
           symbolic_logistic_numerator_result.conditions.end()){
        std::cerr << "symbolic-slope exponential numerator integral failed: "
                  << symbolic_logistic_numerator_result.diagnostic
                  << " primitive="
                  << symbolic_logistic_numerator_result.elementary_part.to_string()
                  << '\n';
        return 1;
    }
    exact_expr second_mixed_tower_log_argument = context.integer(1) +
        context.exponential(x) * context.natural_logarithm(x + context.integer(1));
    exact_expr mixed_tower_pole_argument = context.integer(2) +
        context.exponential(context.exponential(x)) *
            context.natural_logarithm(x + context.integer(2));
    exact_expr mixed_tower_power_argument = context.integer(3) +
        context.exponential(context.exponential(context.exponential(x)));
    exact_expr sum_mixed_tower_differentials = a * (
        context.differentiate(mixed_tower_log_argument, x) /
            mixed_tower_log_argument +
        context.integer(2) *
            context.differentiate(second_mixed_tower_log_argument, x) /
            second_mixed_tower_log_argument +
        context.integer(5) *
            context.differentiate(mixed_tower_pole_argument, x) /
            context.power(mixed_tower_pole_argument, context.integer(3)) +
        context.integer(7) *
            context.differentiate(mixed_tower_power_argument, x) *
            context.power(mixed_tower_power_argument, context.integer(4)));
    risch_result sum_mixed_tower_log_result = context.integrate_elementary(
        sum_mixed_tower_differentials, x);
    exact_expr sum_mixed_tower_derivative_error = context.simplify(
        context.expand(context.differentiate(
            sum_mixed_tower_log_result.elementary_part, x) -
            sum_mixed_tower_differentials));
    if(sum_mixed_tower_log_result.status != risch_status::elementary ||
       sum_mixed_tower_log_result.remainder != context.integer(0) ||
       sum_mixed_tower_log_result.conditions.size() != 3 ||
       sum_mixed_tower_derivative_error != context.integer(0)){
        std::cerr << "sum of mixed-tower logarithmic derivatives failed: "
                  << sum_mixed_tower_log_result.diagnostic
                  << " primitive="
                  << sum_mixed_tower_log_result.elementary_part.to_string()
                  << " conditions="
                  << sum_mixed_tower_log_result.conditions.size()
                  << " derivative error="
                  << sum_mixed_tower_derivative_error.to_string()
                  << " {";
        for(const exact_expr &condition : sum_mixed_tower_log_result.conditions)
            std::cerr << condition.to_string() << ", ";
        std::cerr << "}\n";
        return 1;
    }
    exact_expr ordinary_chain_argument = context.sine(x) +
        context.power(x + context.integer(1), context.integer(2));
    exact_expr ordinary_positive_chain =
        context.differentiate(ordinary_chain_argument, x) *
        context.power(ordinary_chain_argument, context.integer(4));
    risch_result ordinary_positive_chain_result = context.integrate_elementary(
        ordinary_positive_chain, x);
    exact_expr ordinary_positive_chain_expected =
        context.power(ordinary_chain_argument, context.integer(5)) /
        context.integer(5);
    exact_expr ordinary_positive_chain_public = context.integrate(
        ordinary_positive_chain, x);
    if(ordinary_positive_chain_result.status != risch_status::elementary ||
       ordinary_positive_chain_result.remainder != context.integer(0) ||
       context.simplify(ordinary_positive_chain_result.elementary_part -
                        ordinary_positive_chain_expected) !=
           context.integer(0) ||
       context.simplify(ordinary_positive_chain_public -
                        ordinary_positive_chain_expected) != context.integer(0) ||
       context.simplify(context.differentiate(
           ordinary_positive_chain_result.elementary_part, x) -
           ordinary_positive_chain) != context.integer(0)){
        std::cerr << "ordinary composite positive-power integral failed: "
                  << ordinary_positive_chain_result.diagnostic << " primitive="
                  << ordinary_positive_chain_result.elementary_part.to_string()
                  << " strict conditions="
                  << ordinary_positive_chain_result.conditions.size()
                  << " public=" << ordinary_positive_chain_public.to_string()
                  << " public difference="
                  << context.simplify(ordinary_positive_chain_public -
                      ordinary_positive_chain_expected).to_string()
                  << '\n';
        return 1;
    }
    exact_expr rational_sine_chain = context.cosine(x) /
        (context.integer(1) + context.power(context.sine(x), context.integer(2)));
    risch_result rational_sine_chain_result = context.integrate_elementary(
        rational_sine_chain, x);
    exact_expr rational_sine_chain_expected = context.arc_tangent(
        context.sine(x));
    if(rational_sine_chain_result.status != risch_status::elementary ||
       rational_sine_chain_result.remainder != context.integer(0) ||
       !rational_sine_chain_result.conditions.empty() ||
       context.simplify(rational_sine_chain_result.elementary_part -
                        rational_sine_chain_expected) != context.integer(0) ||
       context.simplify(context.differentiate(
           rational_sine_chain_result.elementary_part, x) -
           rational_sine_chain) != context.integer(0)){
        std::cerr << "rational chain substitution integral failed: "
                  << rational_sine_chain_result.diagnostic << " primitive="
                  << rational_sine_chain_result.elementary_part.to_string()
                  << '\n';
        return 1;
    }
    exact_expr symbolic_chain_scale = context.symbol("a");
    exact_expr scaled_rational_sine_chain =
        symbolic_chain_scale * rational_sine_chain;
    risch_result scaled_rational_sine_chain_result =
        context.integrate_elementary(scaled_rational_sine_chain, x);
    exact_expr scaled_rational_sine_chain_expected = symbolic_chain_scale *
        rational_sine_chain_expected;
    if(scaled_rational_sine_chain_result.status != risch_status::elementary ||
       scaled_rational_sine_chain_result.remainder != context.integer(0) ||
       context.simplify(scaled_rational_sine_chain_result.elementary_part -
                        scaled_rational_sine_chain_expected) !=
           context.integer(0) ||
       context.simplify(context.differentiate(
           scaled_rational_sine_chain_result.elementary_part, x) -
           scaled_rational_sine_chain) != context.integer(0)){
        std::cerr << "symbolically scaled rational chain substitution failed: "
                  << scaled_rational_sine_chain_result.diagnostic
                  << " primitive="
                  << scaled_rational_sine_chain_result.elementary_part.to_string()
                  << '\n';
        return 1;
    }
    exact_expr symbolic_numerator_chain = context.cosine(x) *
        (symbolic_chain_scale + context.sine(x)) /
        (context.integer(1) + context.power(context.sine(x),
                                              context.integer(2)));
    risch_result symbolic_numerator_chain_result = context.integrate_elementary(
        symbolic_numerator_chain, x);
    if(symbolic_numerator_chain_result.status != risch_status::elementary ||
       symbolic_numerator_chain_result.remainder != context.integer(0)){
        std::cerr << "symbolic rational numerator chain substitution failed: "
                  << symbolic_numerator_chain_result.diagnostic
                  << " primitive="
                  << symbolic_numerator_chain_result.elementary_part.to_string()
                  << '\n';
        return 1;
    }
    exact_expr logarithmic_chain_parameter = context.natural_logarithm(x);
    exact_expr mixed_rational_chain =
        context.differentiate(logarithmic_chain_parameter, x) *
        (logarithmic_chain_parameter + context.integer(1) /
            (context.integer(1) + logarithmic_chain_parameter));
    risch_result mixed_rational_chain_result = context.integrate_elementary(
        mixed_rational_chain, x);
    exact_expr mixed_rational_chain_error = context.simplify(context.expand(
        context.differentiate(mixed_rational_chain_result.elementary_part, x) -
        mixed_rational_chain));
    if(mixed_rational_chain_result.status != risch_status::elementary ||
       mixed_rational_chain_result.remainder != context.integer(0) ||
       mixed_rational_chain_error != context.integer(0)){
        std::cerr << "mixed rational chain substitution failed: "
                  << mixed_rational_chain_result.diagnostic << " primitive="
                  << mixed_rational_chain_result.elementary_part.to_string()
                  << " derivative error="
                  << mixed_rational_chain_error.to_string()
                  << '\n';
        return 1;
    }
    exact_expr nested_log_chain = context.natural_logarithm(
        context.natural_logarithm(x));
    exact_expr formal_nested_log_derivative = context.formal_derivative(
        nested_log_chain, x);
    exact_expr formal_nested_log_input = formal_nested_log_derivative /
        (context.integer(1) + nested_log_chain);
    risch_result formal_nested_log_result = context.integrate_elementary(
        formal_nested_log_input, x);
    exact_expr evaluated_nested_log_input =
        context.differentiate(nested_log_chain, x) /
        (context.integer(1) + nested_log_chain);
    exact_expr formal_nested_log_error = context.simplify(context.expand(
        context.differentiate(formal_nested_log_result.elementary_part, x) -
        evaluated_nested_log_input));
    if(formal_nested_log_result.status != risch_status::elementary ||
       formal_nested_log_result.remainder != context.integer(0) ||
       formal_nested_log_error != context.integer(0)){
        std::cerr << "formal derivative chain substitution failed: "
                  << formal_nested_log_result.diagnostic << " primitive="
                  << formal_nested_log_result.elementary_part.to_string()
                  << " derivative error="
                  << formal_nested_log_error.to_string() << '\n';
        return 1;
    }
    exact_expr second_formal_nested_log_derivative =
        context.formal_derivative(formal_nested_log_derivative, x);
    risch_result second_formal_nested_log_result = context.integrate_elementary(
        second_formal_nested_log_derivative, x);
    exact_expr first_nested_log_derivative =
        context.differentiate(nested_log_chain, x);
    exact_expr evaluated_second_nested_log_derivative =
        context.differentiate(first_nested_log_derivative, x);
    exact_expr second_formal_nested_log_error = context.simplify(
        context.expand(context.differentiate(
            second_formal_nested_log_result.elementary_part, x) -
            evaluated_second_nested_log_derivative));
    if(second_formal_nested_log_result.status != risch_status::elementary ||
       second_formal_nested_log_result.remainder != context.integer(0) ||
       second_formal_nested_log_error != context.integer(0)){
        std::cerr << "nested formal derivative evaluation failed: "
                  << second_formal_nested_log_result.diagnostic
                  << " primitive="
                  << second_formal_nested_log_result.elementary_part.to_string()
                  << " derivative error="
                  << second_formal_nested_log_error.to_string() << '\n';
        return 1;
    }
    exact_expr formal_log_slope = context.symbol("formal_log_slope");
    exact_expr formal_log_offset = context.symbol("formal_log_offset");
    exact_expr formal_affine_log = context.natural_logarithm(
        formal_log_slope * x + formal_log_offset);
    exact_expr formal_affine_log_input =
        context.formal_derivative(formal_affine_log, x) /
        (context.integer(1) + formal_affine_log);
    risch_result formal_affine_log_result = context.integrate_elementary(
        formal_affine_log_input, x);
    exact_expr formal_affine_log_expected = context.differentiate(
        formal_affine_log, x) / (context.integer(1) + formal_affine_log);
    exact_expr formal_affine_log_error = context.simplify(context.expand(
        context.differentiate(formal_affine_log_result.elementary_part, x) -
        formal_affine_log_expected));
    if(formal_affine_log_result.status != risch_status::elementary ||
       formal_affine_log_result.remainder != context.integer(0) ||
       formal_affine_log_error != context.integer(0)){
        std::cerr << "parameterized formal logarithmic chain failed: "
                  << formal_affine_log_result.diagnostic << " primitive="
                  << formal_affine_log_result.elementary_part.to_string()
                  << " derivative error="
                  << formal_affine_log_error.to_string() << '\n';
        return 1;
    }
    exact_expr formal_rational_log_argument =
        (context.power(x, context.integer(2)) + context.integer(1)) /
        (x + context.integer(2));
    exact_expr formal_rational_log =
        context.natural_logarithm(formal_rational_log_argument);
    exact_expr formal_rational_log_input =
        context.formal_derivative(formal_rational_log, x) /
        (context.integer(1) + formal_rational_log);
    risch_result formal_rational_log_result = context.integrate_elementary(
        formal_rational_log_input, x);
    exact_expr formal_rational_log_expected = context.differentiate(
        formal_rational_log, x) / (context.integer(1) + formal_rational_log);
    exact_expr formal_rational_log_error = context.simplify(context.expand(
        context.differentiate(formal_rational_log_result.elementary_part, x) -
        formal_rational_log_expected));
    if(formal_rational_log_result.status != risch_status::elementary ||
       formal_rational_log_result.remainder != context.integer(0) ||
       formal_rational_log_error != context.integer(0)){
        std::cerr << "formal rational logarithmic chain failed: "
                  << formal_rational_log_result.diagnostic << " primitive="
                  << formal_rational_log_result.elementary_part.to_string()
                  << " derivative error="
                  << formal_rational_log_error.to_string() << '\n';
        return 1;
    }
    exact_expr independent_exponential_product =
        (context.integer(1) + context.integer(2) * x) *
        context.exponential(x) *
        context.exponential(context.power(x, context.integer(2)));
    risch_result independent_exponential_product_result =
        context.integrate_elementary(independent_exponential_product, x);
    exact_expr independent_exponential_product_error =
        context.simplify(context.expand(context.differentiate(
            independent_exponential_product_result.elementary_part, x) -
            independent_exponential_product));
    if(independent_exponential_product_result.status !=
           risch_status::elementary ||
       independent_exponential_product_result.remainder != context.integer(0) ||
       independent_exponential_product_error != context.integer(0)){
        std::cerr << "independent exponential product rule failed: "
                  << independent_exponential_product_result.diagnostic
                  << " primitive="
                  << independent_exponential_product_result.elementary_part.to_string()
                  << " derivative error="
                  << independent_exponential_product_error.to_string()
                  << '\n';
        return 1;
    }
    risch_options tiny_formal_derivative_budget;
    tiny_formal_derivative_budget.maximum_nodes = 1;
    risch_result formal_derivative_budget_result = context.integrate_elementary(
        formal_nested_log_input, x, tiny_formal_derivative_budget);
    if(formal_derivative_budget_result.status != risch_status::resource_limit){
        std::cerr << "formal derivative node budget was not enforced: "
                  << formal_derivative_budget_result.diagnostic << '\n';
        return 1;
    }
    risch_options expansion_budget;
    expansion_budget.maximum_nodes =
        formal_nested_log_derivative.reachable_node_count();
    risch_result derivative_expansion_budget_result =
        context.integrate_elementary(formal_nested_log_derivative, x,
                                     expansion_budget);
    if(derivative_expansion_budget_result.status !=
       risch_status::resource_limit ||
       derivative_expansion_budget_result.diagnostic !=
           "formal derivative normalization node budget exceeded"){
        std::cerr << "formal derivative expansion exceeded its node budget "
                     "without resource_limit: "
                  << derivative_expansion_budget_result.diagnostic << '\n';
        return 1;
    }
    exact_expr rational_logarithmic_chain = context.integer(1) / x /
        (context.integer(1) + context.power(logarithmic_chain_parameter,
                                             context.integer(2)));
    risch_result rational_logarithmic_chain_result =
        context.integrate_elementary(rational_logarithmic_chain, x);
    if(rational_logarithmic_chain_result.status != risch_status::elementary ||
       rational_logarithmic_chain_result.remainder != context.integer(0)){
        std::cerr << "logarithmic rational chain substitution failed: "
                  << rational_logarithmic_chain_result.diagnostic
                  << " primitive="
                  << rational_logarithmic_chain_result.elementary_part.to_string()
                  << '\n';
        return 1;
    }
    exact_expr ordinary_negative_chain =
        context.differentiate(ordinary_chain_argument, x) /
        context.power(ordinary_chain_argument, context.integer(3));
    risch_result ordinary_negative_chain_result = context.integrate_elementary(
        ordinary_negative_chain, x);
    exact_expr ordinary_negative_chain_expected =
        -context.integer(1) /
        (context.integer(2) * context.power(ordinary_chain_argument,
                                             context.integer(2)));
    exact_expr ordinary_negative_chain_derivative_error = context.simplify(
        context.expand(context.differentiate(
            ordinary_negative_chain_result.elementary_part, x) -
            ordinary_negative_chain));
    if(ordinary_negative_chain_result.status != risch_status::elementary ||
       ordinary_negative_chain_result.remainder != context.integer(0) ||
       context.simplify(ordinary_negative_chain_result.elementary_part -
                        ordinary_negative_chain_expected) !=
           context.integer(0) ||
       ordinary_negative_chain_result.conditions.size() != 1 ||
       context.simplify(ordinary_negative_chain_result.conditions[0] -
                        ordinary_chain_argument) != context.integer(0) ||
       ordinary_negative_chain_derivative_error != context.integer(0)){
        std::cerr << "ordinary composite negative-power integral failed: "
                  << ordinary_negative_chain_result.diagnostic << " primitive="
                  << ordinary_negative_chain_result.elementary_part.to_string()
                  << " conditions="
                  << ordinary_negative_chain_result.conditions.size();
        if(!ordinary_negative_chain_result.conditions.empty())
            std::cerr << " condition="
                      << ordinary_negative_chain_result.conditions[0].to_string()
                      << " expected=" << ordinary_chain_argument.to_string()
                      << " condition difference="
                      << context.simplify(
                          ordinary_negative_chain_result.conditions[0] -
                          ordinary_chain_argument).to_string();
        std::cerr << " status=" << (int)ordinary_negative_chain_result.status
                  << " remainder="
                  << ordinary_negative_chain_result.remainder.to_string()
                  << " primitive difference="
                  << context.simplify(
                      ordinary_negative_chain_result.elementary_part -
                      ordinary_negative_chain_expected).to_string()
                  << " derivative error="
                  << ordinary_negative_chain_derivative_error.to_string();
        std::cerr << '\n';
        return 1;
    }
    exact_expr pure_exponential_log_argument = context.integer(1) +
        context.exponential(context.exponential(x));
    exact_expr pure_exponential_log_derivative =
        context.differentiate(pure_exponential_log_argument, x) /
        pure_exponential_log_argument;
    risch_result pure_exponential_log_result = context.integrate_elementary(
        pure_exponential_log_derivative, x);
    if(pure_exponential_log_result.status != risch_status::elementary ||
       pure_exponential_log_result.remainder != context.integer(0) ||
       context.simplify(pure_exponential_log_result.elementary_part -
           context.natural_logarithm(pure_exponential_log_argument)) !=
           context.integer(0) ||
       pure_exponential_log_result.conditions.size() != 1 ||
       pure_exponential_log_result.conditions[0] !=
           pure_exponential_log_argument ||
       context.simplify(context.differentiate(
           pure_exponential_log_result.elementary_part, x) -
           pure_exponential_log_derivative) != context.integer(0)){
        std::cerr << "pure exponential tower logarithmic derivative failed: "
                  << pure_exponential_log_result.diagnostic
                  << " primitive="
                  << pure_exponential_log_result.elementary_part.to_string()
                  << " conditions="
                  << pure_exponential_log_result.conditions.size() << '\n';
        return 1;
    }
    exact_expr symbolic_exp_parameter =
        context.exponential(symbolic_slope * x);
    exact_expr symbolic_quadratic_denominator = context.integer(1) +
        symbolic_exp_parameter +
        context.power(symbolic_exp_parameter, context.integer(2));
    exact_expr symbolic_quadratic_input = symbolic_exp_parameter /
        symbolic_quadratic_denominator;
    risch_result symbolic_quadratic_result = context.integrate_elementary(
        symbolic_quadratic_input, x);
    if(symbolic_quadratic_result.status != risch_status::elementary ||
       symbolic_quadratic_result.remainder != context.integer(0) ||
       symbolic_quadratic_result.conditions.size() != 1 ||
       symbolic_quadratic_result.conditions[0] != symbolic_slope){
        std::cerr << "symbolic-slope quadratic exponential integral failed: "
                  << symbolic_quadratic_result.diagnostic
                  << " primitive="
                  << symbolic_quadratic_result.elementary_part.to_string()
                  << " conditions="
                  << symbolic_quadratic_result.conditions.size() << '\n';
        return 1;
    }
    exact_expr symbolic_cubic_denominator =
        symbolic_quadratic_denominator +
        context.power(symbolic_exp_parameter, context.integer(3));
    exact_expr symbolic_cubic_input = context.integer(1) /
        symbolic_cubic_denominator;
    risch_result symbolic_cubic_result = context.integrate_elementary(
        symbolic_cubic_input, x);
    if(symbolic_cubic_result.status != risch_status::elementary ||
       symbolic_cubic_result.remainder != context.integer(0) ||
       symbolic_cubic_result.conditions.size() != 1 ||
       symbolic_cubic_result.conditions[0] != symbolic_slope){
        std::cerr << "symbolic-slope cubic exponential rational integral failed: "
                  << symbolic_cubic_result.diagnostic
                  << " primitive="
                  << symbolic_cubic_result.elementary_part.to_string()
                  << " conditions="
                  << symbolic_cubic_result.conditions.size() << '\n';
        return 1;
    }
    exact_expr symbolic_repeated_pole_input = symbolic_exp_parameter /
        context.power(context.integer(1) + symbolic_exp_parameter,
                      context.integer(3));
    risch_result symbolic_repeated_pole_result = context.integrate_elementary(
        symbolic_repeated_pole_input, x);
    if(symbolic_repeated_pole_result.status != risch_status::elementary ||
       symbolic_repeated_pole_result.remainder != context.integer(0) ||
       symbolic_repeated_pole_result.conditions.size() != 2 ||
       std::find(symbolic_repeated_pole_result.conditions.begin(),
           symbolic_repeated_pole_result.conditions.end(), symbolic_slope) ==
           symbolic_repeated_pole_result.conditions.end()){
        std::cerr << "symbolic-slope repeated-pole exponential integral failed: "
                  << symbolic_repeated_pole_result.diagnostic
                  << " primitive="
                  << symbolic_repeated_pole_result.elementary_part.to_string()
                  << " conditions="
                  << symbolic_repeated_pole_result.conditions.size() << " {";
        for(const exact_expr &condition : symbolic_repeated_pole_result.conditions)
            std::cerr << condition.to_string() << "; ";
        std::cerr << "}\n";
        return 1;
    }
    exact_expr symbolic_slope_polynomial = x * x + context.integer(2) * x +
        context.integer(3);
    exact_expr symbolic_slope_polynomial_input = symbolic_slope_polynomial *
        symbolic_slope_exponential;
    risch_result symbolic_slope_polynomial_result = context.integrate_elementary(
        symbolic_slope_polynomial_input, x);
    exact_expr symbolic_slope_polynomial_error = context.simplify(context.expand(
        context.differentiate(symbolic_slope_polynomial_result.elementary_part,
                              x) - symbolic_slope_polynomial_input, 100000));
    if(symbolic_slope_polynomial_result.status != risch_status::elementary ||
       symbolic_slope_polynomial_result.remainder != context.integer(0) ||
       symbolic_slope_polynomial_error != context.integer(0) ||
       symbolic_slope_polynomial_result.conditions.size() != 1 ||
       symbolic_slope_polynomial_result.conditions[0] != symbolic_slope){
        std::cerr << "symbolic affine exponential polynomial RDE failed: "
                  << symbolic_slope_polynomial_result.diagnostic << '\n';
        return 1;
    }
    exact_expr symbolic_degree_five_cofactor =
        context.power(x,context.integer(5))+
        context.integer(3)*context.power(x,context.integer(2))-
        context.integer(7);
    exact_expr symbolic_degree_five_input = symbolic_degree_five_cofactor*
        symbolic_slope_exponential;
    risch_result symbolic_degree_five_result = context.integrate_elementary(
        symbolic_degree_five_input,x);
    exact_expr symbolic_degree_five_error = context.simplify(context.expand(
        context.differentiate(symbolic_degree_five_result.elementary_part,x)-
        symbolic_degree_five_input,100000));
    if(symbolic_degree_five_result.status != risch_status::elementary ||
       symbolic_degree_five_result.remainder != context.integer(0) ||
       symbolic_degree_five_error != context.integer(0) ||
       symbolic_degree_five_result.conditions.size() != 1 ||
       symbolic_degree_five_result.conditions[0] != symbolic_slope){
        std::cerr << "symbolic-slope degree-five RDE failed: "
                  << symbolic_degree_five_result.diagnostic
                  << " primitive="
                  << symbolic_degree_five_result.elementary_part.to_string()
                  << " conditions="
                  << symbolic_degree_five_result.conditions.size() << '\n';
        return 1;
    }
    exact_expr symbolic_slope_inverse_input = x /
        symbolic_slope_exponential;
    risch_result symbolic_slope_inverse_result = context.integrate_elementary(
        symbolic_slope_inverse_input, x);
    exact_expr symbolic_slope_inverse_error = context.simplify(context.expand(
        context.differentiate(symbolic_slope_inverse_result.elementary_part,
                              x) - symbolic_slope_inverse_input, 100000));
    if(symbolic_slope_inverse_result.status != risch_status::elementary ||
       symbolic_slope_inverse_result.remainder != context.integer(0) ||
       symbolic_slope_inverse_error != context.integer(0) ||
       symbolic_slope_inverse_result.conditions.size() != 1 ||
       symbolic_slope_inverse_result.conditions[0] != symbolic_slope){
        std::cerr << "symbolic affine inverse exponential RDE failed: "
                  << symbolic_slope_inverse_result.diagnostic << '\n';
        return 1;
    }
    exact_expr symbolic_slope_laurent = symbolic_slope_exponential +
        context.power(symbolic_slope_exponential, context.integer(-1));
    risch_result symbolic_slope_laurent_result = context.integrate_elementary(
        symbolic_slope_laurent, x);
    exact_expr symbolic_slope_laurent_error = context.simplify(context.expand(
        context.differentiate(symbolic_slope_laurent_result.elementary_part,
                              x) - symbolic_slope_laurent, 100000));
    if(symbolic_slope_laurent_result.status != risch_status::elementary ||
       symbolic_slope_laurent_result.remainder != context.integer(0) ||
       symbolic_slope_laurent_error != context.integer(0) ||
       symbolic_slope_laurent_result.conditions.size() != 1){
        std::cerr << "symbolic affine exponential Laurent RDE failed: "
                  << symbolic_slope_laurent_result.diagnostic
                  << " status=" << (int)symbolic_slope_laurent_result.status
                  << " primitive="
                  << symbolic_slope_laurent_result.elementary_part.to_string()
                  << " remainder="
                  << symbolic_slope_laurent_result.remainder.to_string()
                  << " conditions="
                  << symbolic_slope_laurent_result.conditions.size() << '\n';
        return 1;
    }
    exact_expr same_slope_shifted = context.exponential(symbolic_slope * x +
        context.integer(1)) + context.integer(2) *
        context.exponential(symbolic_slope * x + context.integer(2));
    risch_result same_slope_shifted_result = context.integrate_elementary(
        same_slope_shifted, x);
    exact_expr same_slope_shifted_error = context.simplify(context.expand(
        context.differentiate(same_slope_shifted_result.elementary_part, x) -
        same_slope_shifted, 100000));
    if(same_slope_shifted_result.status != risch_status::elementary ||
       same_slope_shifted_result.remainder != context.integer(0) ||
       same_slope_shifted_error != context.integer(0) ||
       same_slope_shifted_result.conditions.size() != 1 ||
       same_slope_shifted_result.conditions[0] != symbolic_slope){
        std::cerr << "same-symbolic-slope exponential reduction failed: "
                  << same_slope_shifted_result.diagnostic << '\n';
        return 1;
    }
    exact_expr integer_multiple_slopes = context.exponential(symbolic_slope * x) +
        context.integer(2) * context.exponential(
            context.integer(2) * symbolic_slope * x);
    risch_result integer_multiple_slopes_result = context.integrate_elementary(
        integer_multiple_slopes, x);
    exact_expr integer_multiple_slopes_error = context.simplify(context.expand(
        context.differentiate(integer_multiple_slopes_result.elementary_part, x) -
        integer_multiple_slopes, 100000));
    integer_multiple_slopes_error = context.simplify(context.expand(
        context.substitute(integer_multiple_slopes_error,
            context.exponential(context.integer(2) * symbolic_slope * x),
            context.power(context.exponential(symbolic_slope * x),
                          context.integer(2))), 100000));
    if(integer_multiple_slopes_result.status != risch_status::elementary ||
       integer_multiple_slopes_result.remainder != context.integer(0) ||
       integer_multiple_slopes_error != context.integer(0) ||
       integer_multiple_slopes_result.conditions.size() != 1 ||
       integer_multiple_slopes_result.conditions[0] != symbolic_slope){
        std::cerr << "integer-multiple symbolic slopes were not reduced: "
                  << integer_multiple_slopes_result.diagnostic
                  << " status=" << (int)integer_multiple_slopes_result.status
                  << " primitive="
                  << integer_multiple_slopes_result.elementary_part.to_string()
                  << " remainder="
                  << integer_multiple_slopes_result.remainder.to_string()
                  << " error=" << integer_multiple_slopes_error.to_string()
                  << " conditions="
                  << integer_multiple_slopes_result.conditions.size() << '\n';
        return 1;
    }
    exact_expr rational_multiple_slopes = context.exponential(
        symbolic_slope * x) + context.integer(2) * context.exponential(
            context.integer(3) * symbolic_slope * x / context.integer(2));
    risch_result rational_multiple_slopes_result = context.integrate_elementary(
        rational_multiple_slopes, x);
    exact_expr rational_common_generator = context.exponential(
        symbolic_slope * x / context.integer(2));
    exact_expr rational_multiple_slopes_error = context.simplify(context.expand(
        context.differentiate(rational_multiple_slopes_result.elementary_part,
                              x) - rational_multiple_slopes, 100000));
    rational_multiple_slopes_error = context.simplify(context.expand(
        context.substitute(rational_multiple_slopes_error,
            context.exponential(context.integer(3) * symbolic_slope * x /
                                context.integer(2)),
            context.power(rational_common_generator, context.integer(3))),
        100000));
    rational_multiple_slopes_error = context.simplify(context.expand(
        context.substitute(rational_multiple_slopes_error,
            context.exponential(symbolic_slope * x),
            context.power(rational_common_generator, context.integer(2))),
        100000));
    bool rational_slope_conditions_valid =
        !rational_multiple_slopes_result.conditions.empty();
    for(const exact_expr &condition :
        rational_multiple_slopes_result.conditions){
        exact_expr condition_error = context.simplify(context.expand(
            context.integer(2) * condition - symbolic_slope, 100000));
        rational_slope_conditions_valid = rational_slope_conditions_valid &&
            (condition == symbolic_slope ||
             condition_error == context.integer(0));
    }
    if(rational_multiple_slopes_result.status != risch_status::elementary ||
       rational_multiple_slopes_result.remainder != context.integer(0) ||
       rational_multiple_slopes_error != context.integer(0) ||
       !rational_slope_conditions_valid){
        std::cerr << "rational-multiple symbolic slopes were not reduced: "
                  << rational_multiple_slopes_result.diagnostic
                  << " primitive="
                  << rational_multiple_slopes_result.elementary_part.to_string()
                  << " error=" << rational_multiple_slopes_error.to_string()
                  << " conditions=";
        for(const exact_expr &condition :
            rational_multiple_slopes_result.conditions)
            std::cerr << condition.to_string() << ' ';
        std::cerr << '\n';
        return 1;
    }
    exact_expr conditional_scaled_rational_exponential = unconstrained_scalar *
        rational_exponential;
    risch_result conditional_scaled_rational_exponential_result =
        context.integrate_elementary(conditional_scaled_rational_exponential,
                                     x);
    if(conditional_scaled_rational_exponential_result.status !=
           risch_status::proven_nonelementary ||
       conditional_scaled_rational_exponential_result.remainder !=
           conditional_scaled_rational_exponential ||
       conditional_scaled_rational_exponential_result.conditions.size() != 1 ||
       conditional_scaled_rational_exponential_result.conditions[0] !=
           unconstrained_scalar){
        std::cerr << "finite-pole certificate failed to retain the scalar "
                     "nonzero condition: "
                  << conditional_scaled_rational_exponential_result.diagnostic
                  << '\n';
        return 1;
    }
    exact_expr signed_rational_slopes = context.exponential(
        symbolic_slope * x) + context.exponential(
            -symbolic_slope * x / context.integer(3));
    risch_result signed_rational_slopes_result = context.integrate_elementary(
        signed_rational_slopes, x);
    exact_expr signed_common_generator = context.exponential(
        symbolic_slope * x / context.integer(3));
    exact_expr signed_rational_slopes_error = context.simplify(context.expand(
        context.differentiate(signed_rational_slopes_result.elementary_part,
                              x) - signed_rational_slopes, 100000));
    signed_rational_slopes_error = context.simplify(context.expand(
        context.substitute(signed_rational_slopes_error,
            context.exponential(-symbolic_slope * x / context.integer(3)),
            context.power(signed_common_generator, context.integer(-1))),
        100000));
    signed_rational_slopes_error = context.simplify(context.expand(
        context.substitute(signed_rational_slopes_error,
            context.exponential(symbolic_slope * x),
            context.power(signed_common_generator, context.integer(3))),
        100000));
    if(signed_rational_slopes_result.status != risch_status::elementary ||
       signed_rational_slopes_result.remainder != context.integer(0) ||
       signed_rational_slopes_error != context.integer(0) ||
       signed_rational_slopes_result.conditions.empty()){
        std::cerr << "signed rational-multiple slopes were not reduced: "
                  << signed_rational_slopes_result.diagnostic
                  << " primitive="
                  << signed_rational_slopes_result.elementary_part.to_string()
                  << " error=" << signed_rational_slopes_error.to_string()
                  << '\n';
        return 1;
    }
    exact_expr irrational_slope_ratio = context.square_root(context.integer(2)) *
        symbolic_slope;
    exact_expr incommensurate_slope_input = context.integer(1) /
        (context.exponential(symbolic_slope * x) +
         context.exponential(irrational_slope_ratio * x));
    risch_result incommensurate_slope_result = context.integrate_elementary(
        incommensurate_slope_input, x);
    if(incommensurate_slope_result.status != risch_status::unsupported){
        std::cerr << "an unproved irrational slope relation was accepted: "
                  << incommensurate_slope_result.elementary_part.to_string()
                  << " status=" << (int)incommensurate_slope_result.status
                  << '\n';
        return 1;
    }
    exact_expr squared_rational_exponential = context.power(
        rational_exponential, context.integer(2));
    risch_result squared_rational_exponential_result =
        context.integrate_elementary(squared_rational_exponential, x);
    if(squared_rational_exponential_result.status !=
           risch_status::proven_nonelementary ||
       squared_rational_exponential_result.remainder !=
           squared_rational_exponential){
        std::cerr << "finite-pole certificate failed for an exponential "
                     "square: "
                  << squared_rational_exponential_result.diagnostic << '\n';
        return 1;
    }
    exact_expr reciprocal_rational_exponential = context.power(
        rational_exponential, context.integer(-1));
    risch_result reciprocal_rational_exponential_result =
        context.integrate_elementary(reciprocal_rational_exponential, x);
    if(reciprocal_rational_exponential_result.status !=
           risch_status::proven_nonelementary ||
       reciprocal_rational_exponential_result.remainder !=
           reciprocal_rational_exponential){
        std::cerr << "finite-pole certificate failed for an exponential "
                     "reciprocal: "
                  << reciprocal_rational_exponential_result.diagnostic << '\n';
        return 1;
    }
    exact_expr high_degree_rational_denominator = context.power(x,
        context.integer(40)) + context.integer(1);
    exact_expr high_degree_rational_primitive =
        context.integer(1) / high_degree_rational_denominator;
    exact_expr high_degree_rational_derivative = context.differentiate(
        high_degree_rational_primitive, x);
    risch_options high_degree_rational_budget;
    high_degree_rational_budget.maximum_degree = 96;
    high_degree_rational_budget.maximum_nodes = 20000;
    risch_result high_degree_rational_result = context.integrate_elementary(
        high_degree_rational_derivative, x, high_degree_rational_budget);
    if(high_degree_rational_result.status != risch_status::elementary ||
       high_degree_rational_result.remainder != context.integer(0) ||
       !high_degree_rational_result.conditions.empty() ||
       context.simplify(context.differentiate(
           high_degree_rational_result.elementary_part, x) -
           high_degree_rational_derivative) != context.integer(0)){
        std::cerr << "configured degree budget was ignored while classifying "
                     "rational domain conditions: "
                  << high_degree_rational_result.diagnostic
                  << " conditions={";
        for(const exact_expr &condition : high_degree_rational_result.conditions)
            std::cerr << condition.to_string() << ", ";
        std::cerr << "}\n";
        return 1;
    }
    risch_options constrained;
    constrained.maximum_nodes = 64;
    constrained.maximum_degree = 64;
    risch_result bounded_result = context.integrate_elementary(
        context.power(x + context.integer(1), context.integer(100)),
        x, constrained);
    if(bounded_result.status == risch_status::elementary){
        std::cerr << "strict integration accepted a high-degree candidate "
                     "outside the configured budget\n";
        return 1;
    }
    std::cout << "risch core RDE cases ok\n";
}
