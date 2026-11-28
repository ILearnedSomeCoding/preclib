#include "../prec_cas.hpp"

#include <algorithm>
#include <iostream>

int main(){
    exact_context context;
    exact_expr x = context.symbol("x");
    exact_expr a = context.symbol("a");
    exact_expr b = context.symbol("b");
    exact_expr scale = context.symbol("scale");
    exact_expr slope = context.symbol("slope");
    exact_expr root_scale = context.symbol("root_scale");
    exact_expr input = context.exponential(context.power(x,
        context.integer(3))) /
        (context.power(x + a, context.integer(2)) *
         context.power(x + b, context.integer(2)));

    risch_options options;
    options.maximum_degree = 8;
    options.maximum_matrix_entries = 4096;
    options.maximum_nodes = 6000;
    risch_result result = context.integrate_elementary(input, x, options);
    auto has_separation_condition = [&](const std::vector<exact_expr> &conditions){
        for(const exact_expr &condition : conditions)
            if(context.simplify(condition - (b - a)) == context.integer(0) ||
               context.simplify(condition - (a - b)) == context.integer(0))
                return true;
        return false;
    };
    auto has_opposite_conditions = [&](const std::vector<exact_expr> &conditions){
        for(size_t i = 0; i < conditions.size(); ++i)
            for(size_t j = i + 1; j < conditions.size(); ++j)
                if(context.simplify(conditions[i] + conditions[j]) ==
                   context.integer(0))
                    return true;
        return false;
    };
    auto has_integer_power_condition = [&](const std::vector<exact_expr> &conditions){
        for(const exact_expr &condition : conditions)
            if(condition.operation() == exact_opcode::power) return true;
        return false;
    };
    if(result.status != risch_status::unsupported ||
       result.elementary_part == context.integer(0) ||
       result.remainder == context.integer(0) ||
       !has_separation_condition(result.conditions) ||
       has_opposite_conditions(result.conditions) ||
       has_integer_power_condition(result.conditions)){
        std::cerr << "status=" << (int)result.status << " diagnostic="
                  << result.diagnostic << " part="
                  << result.elementary_part.to_string() << " remainder="
                  << result.remainder.to_string() << '\n';
        return 1;
    }
    exact_expr specialized_error = context.differentiate(
        result.elementary_part, x) + result.remainder - input;
    specialized_error = context.substitute(specialized_error, a,
        context.integer(1));
    specialized_error = context.substitute(specialized_error, b,
        context.integer(3));
    for(int64_t sample : {-2, 0, 1, 4}){
        exact_expr at_sample = context.simplify(context.substitute(
            specialized_error, x, context.integer(sample)));
        if(at_sample != context.integer(0)){
            std::cerr << "specialized decomposition failed at " << sample
                      << ": " << at_sample.to_string() << '\n';
            return 1;
        }
    }

    exact_expr expanded_a = context.integer(2) * x * x +
        context.integer(4) * a * x + context.integer(2) * a * a;
    exact_expr expanded_b = scale * x * x +
        context.integer(2) * scale * b * x + scale * b * b;
    if(expanded_a.operation() != exact_opcode::add ||
       expanded_b.operation() != exact_opcode::add){
        std::cerr << "expanded affine-power test did not build an expanded DAG\n";
        return 1;
    }
    exact_expr expanded_input = context.exponential(context.power(x,
        context.integer(3))) / (expanded_a * expanded_b);
    risch_result expanded_result = context.integrate_elementary(expanded_input,
        x, options);
    if(expanded_result.status != risch_status::unsupported ||
       expanded_result.elementary_part == context.integer(0) ||
       expanded_result.remainder == context.integer(0) ||
       !has_separation_condition(expanded_result.conditions) ||
       std::find(expanded_result.conditions.begin(),
           expanded_result.conditions.end(), scale) ==
           expanded_result.conditions.end()){
        std::cerr << "expanded affine powers: status="
                  << (int)expanded_result.status << " diagnostic="
                  << expanded_result.diagnostic << " part="
                  << expanded_result.elementary_part.to_string()
                  << " remainder=" << expanded_result.remainder.to_string()
                  << '\n';
        return 1;
    }
    exact_expr expanded_error = context.differentiate(
        expanded_result.elementary_part, x) + expanded_result.remainder -
        expanded_input;
    expanded_error = context.substitute(expanded_error, a,
        context.integer(1));
    expanded_error = context.substitute(expanded_error, b,
        context.integer(3));
    expanded_error = context.substitute(expanded_error, scale,
        context.integer(3));
    for(int64_t sample : {-2, 0, 1, 4})
        if(context.simplify(context.substitute(expanded_error, x,
                context.integer(sample))) != context.integer(0)){
            std::cerr << "expanded affine decomposition failed at "
                      << sample << '\n';
            return 1;
        }
    context.assume(scale, "positive");
    risch_result assumed_scale_result = context.integrate_elementary(
        expanded_input, x, options);
    if(assumed_scale_result.status != risch_status::unsupported ||
       !has_separation_condition(assumed_scale_result.conditions) ||
       std::find(assumed_scale_result.conditions.begin(),
           assumed_scale_result.conditions.end(), scale) !=
           assumed_scale_result.conditions.end()){
        std::cerr << "positive leading-coefficient assumption was not used\n";
        return 1;
    }
    context.assume(scale, "none");

    exact_expr merged_pole_input = context.exponential(context.power(x,
        context.integer(3))) /
        ((slope * x + slope * a) * (x + a) * (x + b));
    risch_result merged_pole_result = context.integrate_elementary(
        merged_pole_input, x, options);
    if(merged_pole_result.status != risch_status::unsupported ||
       merged_pole_result.elementary_part == context.integer(0) ||
       merged_pole_result.remainder == context.integer(0) ||
       !has_separation_condition(merged_pole_result.conditions) ||
       std::find(merged_pole_result.conditions.begin(),
           merged_pole_result.conditions.end(), slope) ==
           merged_pole_result.conditions.end()){
        std::cerr << "scaled identical affine poles did not merge: status="
                  << (int)merged_pole_result.status << " diagnostic="
                  << merged_pole_result.diagnostic << '\n';
        return 1;
    }
    exact_expr merged_error = context.differentiate(
        merged_pole_result.elementary_part, x) +
        merged_pole_result.remainder - merged_pole_input;
    merged_error = context.substitute(merged_error, slope,
        context.integer(2));
    merged_error = context.substitute(merged_error, a, context.integer(1));
    merged_error = context.substitute(merged_error, b, context.integer(3));
    for(int64_t sample : {-2, 0, 1, 4})
        if(context.simplify(context.substitute(merged_error, x,
                context.integer(sample))) != context.integer(0)){
            std::cerr << "merged affine-pole identity failed at "
                      << sample << '\n';
            return 1;
        }
    exact_expr nonzero_radical = context.square_root(context.i());
    exact_expr nonzero_exponential = context.exponential(a);
    exact_expr factored_slope_input = context.exponential(context.power(x,
        context.integer(3))) /
        (nonzero_exponential * context.absolute_value(nonzero_radical) *
         nonzero_radical * context.square_root(root_scale) * slope *
         (x + a) * (x + a) * (x + b));
    risch_result factored_slope_result = context.integrate_elementary(
        factored_slope_input, x, options);
    if(factored_slope_result.status != risch_status::unsupported ||
       factored_slope_result.elementary_part == context.integer(0) ||
       factored_slope_result.remainder == context.integer(0) ||
       !has_separation_condition(factored_slope_result.conditions) ||
       std::find(factored_slope_result.conditions.begin(),
           factored_slope_result.conditions.end(), slope) ==
           factored_slope_result.conditions.end() ||
       std::find(factored_slope_result.conditions.begin(),
           factored_slope_result.conditions.end(), root_scale) ==
           factored_slope_result.conditions.end() ||
       std::find(factored_slope_result.conditions.begin(),
           factored_slope_result.conditions.end(),
           context.square_root(root_scale)) !=
           factored_slope_result.conditions.end() ||
       std::find(factored_slope_result.conditions.begin(),
           factored_slope_result.conditions.end(), nonzero_exponential) !=
           factored_slope_result.conditions.end() ||
       std::find(factored_slope_result.conditions.begin(),
           factored_slope_result.conditions.end(), nonzero_radical) !=
           factored_slope_result.conditions.end()){
        std::cerr << "factored radical/slope conditions were mishandled: status="
                  << (int)factored_slope_result.status << " diagnostic="
                  << factored_slope_result.diagnostic << " conditions={";
        for(const exact_expr &condition : factored_slope_result.conditions)
            std::cerr << condition.to_string() << ", ";
        std::cerr << "}\n";
        return 1;
    }
    exact_expr factored_slope_error = context.differentiate(
        factored_slope_result.elementary_part, x) +
        factored_slope_result.remainder - factored_slope_input;
    factored_slope_error = context.substitute(factored_slope_error, slope,
        context.integer(2));
    factored_slope_error = context.substitute(factored_slope_error,
        root_scale, context.integer(5));
    factored_slope_error = context.substitute(factored_slope_error, a,
        context.integer(1));
    factored_slope_error = context.substitute(factored_slope_error, b,
        context.integer(3));
    for(int64_t sample : {-2, 0, 1, 4})
        if(context.simplify(context.substitute(factored_slope_error, x,
                context.integer(sample))) != context.integer(0)){
            std::cerr << "factored slope identity failed at "
                      << sample << '\n';
            return 1;
        }
    context.assume(slope, "positive");
    risch_result assumed_slope_result = context.integrate_elementary(
        factored_slope_input, x, options);
    if(assumed_slope_result.status != risch_status::unsupported ||
       !has_separation_condition(assumed_slope_result.conditions) ||
       std::find(assumed_slope_result.conditions.begin(),
           assumed_slope_result.conditions.end(), root_scale) ==
           assumed_slope_result.conditions.end() ||
       std::find(assumed_slope_result.conditions.begin(),
           assumed_slope_result.conditions.end(), slope) !=
           assumed_slope_result.conditions.end()){
        std::cerr << "positive slope assumption was not used\n";
        return 1;
    }
    context.assume(slope, "none");

    exact_expr logarithm = context.natural_logarithm(x);
    exact_expr logarithmic_input = context.exponential(context.power(logarithm,
        context.integer(3))) /
        (x * context.power(logarithm + a, context.integer(2)) *
         context.power(logarithm + b, context.integer(2)));
    risch_result logarithmic_result = context.integrate_elementary(
        logarithmic_input, x, options);
    if(logarithmic_result.status != risch_status::unsupported ||
       logarithmic_result.elementary_part == context.integer(0) ||
       logarithmic_result.remainder == context.integer(0) ||
       !has_separation_condition(logarithmic_result.conditions)){
        std::cerr << "logarithmic substitution: status="
                  << (int)logarithmic_result.status << " diagnostic="
                  << logarithmic_result.diagnostic << " part="
                  << logarithmic_result.elementary_part.to_string()
                  << " remainder=" << logarithmic_result.remainder.to_string()
                  << '\n';
        return 1;
    }
    std::cout << "independent affine pole partial Hermite ok\n";
}
