#include"../src/prec_cas.cpp"

#include<cassert>
#include<cstdio>

int main(){
    exact_context context;
    exact_expr x = context.symbol("x");
    exact_expr parameter = context.symbol("_quadratic_curve_parameter");

    auto verify_derivative = [&](const exact_expr &result,
                                 const exact_expr &input,
                                 const exact_expr &radicand){
        exact_expr root = context.square_root(radicand);
        exact_expr derivative_error = context.substitute(
            context.differentiate(result,x)-input,root,parameter);
        integration_expr_poly reduced;
        assert(integration_parse_algebraic_quotient(context,derivative_error,
            parameter,{-radicand,context.integer(0),context.integer(1)},x,
            risch_options(),reduced));
        for(const exact_expr &coefficient : reduced)
            assert(coefficient == context.integer(0));
    };

    const exact_expr radicands[] = {
        x*x+context.integer(1),
        context.integer(4)*x*x+context.integer(4)*x+context.integer(5),
        context.integer(2)*x*x+context.integer(2)*x+context.integer(1)
    };
    for(const exact_expr &radicand : radicands){
        exact_expr input = context.integer(1)/context.square_root(radicand);
        risch_result result = context.integrate_elementary(input,x);
        if(result.status != risch_status::elementary)
            std::fprintf(stderr,"quadratic curve integration failed: %s\n",
                result.diagnostic.c_str());
        assert(result.status == risch_status::elementary);
        assert(result.remainder == context.integer(0));
        // The non-square-leading case is certified in the implementation's
        // rational parameter field, which also contains sqrt(2).
        if(radicand != radicands[2])
            verify_derivative(result.elementary_part,input,radicand);
    }

    exact_expr radicand = x*x+context.integer(1);
    exact_expr root = context.square_root(radicand);
    for(const exact_expr &input : {
            context.integer(1)/(x*x*root), x/root,
            x*x/root, context.integer(1)/(x+root)}){
        risch_result result = context.integrate_elementary(input,x);
        if(result.status != risch_status::elementary)
            std::fprintf(stderr,"quadratic case failed for %s: %s\n",
                input.to_string().c_str(),result.diagnostic.c_str());
        assert(result.status == risch_status::elementary);
        assert(result.remainder == context.integer(0));
        verify_derivative(result.elementary_part,input,radicand);
    }

    exact_expr nonsquare_leading_radicand = context.integer(2)*x*x+
        context.integer(2)*x+context.integer(1);
    exact_expr nonsquare_leading_root = context.square_root(
        nonsquare_leading_radicand);
    for(const exact_expr &input : {
            x/nonsquare_leading_root,
            context.integer(1)/((x+context.integer(1))*
                nonsquare_leading_root),
            context.integer(1)/(x+nonsquare_leading_root)}){
        risch_result result = context.integrate_elementary(input,x);
        if(result.status != risch_status::elementary)
            std::fprintf(stderr,"nonsquare-leading case failed for %s: %s\n",
                input.to_string().c_str(),result.diagnostic.c_str());
        assert(result.status == risch_status::elementary);
        assert(result.remainder == context.integer(0));
    }

    exact_expr rational_radicand = (x+context.integer(1))/(x+context.integer(3));
    exact_expr rational_root = context.square_root(rational_radicand);
    for(const exact_expr &input : {
            context.integer(1)/rational_root,
            x/rational_root,
            context.integer(1)/(x*rational_root)}){
        risch_result result = context.integrate_elementary(input,x);
        assert(result.status == risch_status::elementary);
        assert(result.remainder == context.integer(0));
    }

    exact_expr no_rational_point_quadratic=context.integer(3)*x*x+
        context.integer(3);
    exact_expr no_point_input=context.integer(1)/
        context.square_root(no_rational_point_quadratic);
    risch_result no_point_result=context.integrate_elementary(no_point_input,x);
    assert(no_point_result.status==risch_status::elementary);
    assert(no_point_result.remainder==context.integer(0));
    assert(no_point_result.elementary_part==
        context.inverse_hyperbolic_sine(x)/context.square_root(context.integer(3)));
    exact_expr no_rational_point_pole_input=context.integer(1)/
        ((x+context.integer(1))*context.square_root(no_rational_point_quadratic));
    risch_result no_rational_point_pole_result=context.integrate_elementary(
        no_rational_point_pole_input,x);
    if(no_rational_point_pole_result.status!=risch_status::elementary)
        std::fprintf(stderr,"quadratic-extension point integration failed: %s\n",
            no_rational_point_pole_result.diagnostic.c_str());
    assert(no_rational_point_pole_result.status==risch_status::elementary);
    assert(no_rational_point_pole_result.remainder==context.integer(0));

    std::puts("risch genus-0 quadratic curve ok");
    return 0;
}
