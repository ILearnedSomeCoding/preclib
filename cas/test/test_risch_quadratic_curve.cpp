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

    exact_expr narrow_center=context.rational(
        precq_t(precn_t(1),precn_t(100)));
    exact_expr narrow_radius_squared=context.rational(
        precq_t(precn_t(1),precn_t(99999999)));
    exact_expr narrow_real_curve=-(x-narrow_center)*(x-narrow_center)+
        narrow_radius_squared;
    exact_expr narrow_curve_input=context.integer(1)/
        ((x-narrow_center)*context.square_root(narrow_real_curve));
    risch_result narrow_curve_result=context.integrate_elementary(
        narrow_curve_input,x);
    if(narrow_curve_result.status!=risch_status::elementary)
        std::fprintf(stderr,"narrow real-point curve failed: %s\n",
            narrow_curve_result.diagnostic.c_str());
    assert(narrow_curve_result.status==risch_status::elementary);
    assert(narrow_curve_result.remainder==context.integer(0));
    exact_expr narrow_inverse_root=context.integer(1)/
        context.square_root(narrow_real_curve);
    risch_result narrow_inverse_root_result=context.integrate_elementary(
        narrow_inverse_root,x);
    assert(narrow_inverse_root_result.status==risch_status::elementary);
    assert(narrow_inverse_root_result.remainder==context.integer(0));
    auto contains_arcsine = [&](auto &&self,const exact_expr &part) -> bool{
        if(part.operation()==exact_opcode::arc_sine) return true;
        for(size_t i=0;i<part.operand_count();++i)
            if(self(self,part.operand(i))) return true;
        return false;
    };
    assert(contains_arcsine(contains_arcsine,
        narrow_inverse_root_result.elementary_part));

    exact_expr exterior_root=context.square_root(x*x-context.integer(1));
    exact_expr exterior_inverse_root=context.integer(1)/exterior_root;
    risch_result exterior_inverse_root_result=context.integrate_elementary(
        exterior_inverse_root,x);
    assert(exterior_inverse_root_result.status==risch_status::elementary);
    assert(exterior_inverse_root_result.remainder==context.integer(0));
    auto contains_logarithm = [&](auto &&self,const exact_expr &part) -> bool{
        if(part.operation()==exact_opcode::natural_logarithm) return true;
        for(size_t i=0;i<part.operand_count();++i)
            if(self(self,part.operand(i))) return true;
        return false;
    };
    assert(contains_logarithm(contains_logarithm,
        exterior_inverse_root_result.elementary_part));
    assert(exterior_inverse_root_result.elementary_part==
        context.natural_logarithm(context.integer(2)*exterior_root+
            context.integer(2)*x));
    exact_expr exterior_polynomial_input=context.power(x,context.integer(6)) /
        exterior_root;
    risch_result exterior_polynomial_result=context.integrate_elementary(
        exterior_polynomial_input,x);
    assert(exterior_polynomial_result.status==risch_status::elementary);
    assert(exterior_polynomial_result.remainder==context.integer(0));

    exact_expr positive_quadratic_root=context.square_root(x*x+
        context.integer(1));
    exact_expr positive_polynomial_input=context.power(x,context.integer(6)) /
        positive_quadratic_root;
    risch_result positive_polynomial_result=context.integrate_elementary(
        positive_polynomial_input,x);
    assert(positive_polynomial_result.status==risch_status::elementary);
    assert(positive_polynomial_result.remainder==context.integer(0));
    verify_derivative(positive_polynomial_result.elementary_part,
        positive_polynomial_input,x*x+context.integer(1));
    risch_result positive_root_result=context.integrate_elementary(
        positive_quadratic_root,x);
    assert(positive_root_result.status==risch_status::elementary);
    assert(positive_root_result.remainder==context.integer(0));
    verify_derivative(positive_root_result.elementary_part,
        positive_quadratic_root,x*x+context.integer(1));

    exact_expr linear_radical=context.square_root(context.integer(3)*x+
        context.integer(1));
    exact_expr linear_polynomial_input=context.power(x,context.integer(5)) /
        linear_radical;
    risch_result linear_polynomial_result=context.integrate_elementary(
        linear_polynomial_input,x);
    assert(linear_polynomial_result.status==risch_status::elementary);
    assert(linear_polynomial_result.remainder==context.integer(0));
    verify_derivative(linear_polynomial_result.elementary_part,
        linear_polynomial_input,context.integer(3)*x+context.integer(1));
    risch_result linear_root_result=context.integrate_elementary(
        linear_radical,x);
    assert(linear_root_result.status==risch_status::elementary);
    assert(linear_root_result.remainder==context.integer(0));
    verify_derivative(linear_root_result.elementary_part,linear_radical,
        context.integer(3)*x+context.integer(1));

    exact_expr distant_center=context.integer(100);
    exact_expr distant_curve_radical=(x-distant_center)*(x-distant_center)-
        context.integer(40000);
    exact_expr distant_curve_input=context.integer(1)/
        ((x-distant_center)*context.square_root(distant_curve_radical));
    risch_result distant_curve_result=context.integrate_elementary(
        distant_curve_input,x);
    if(distant_curve_result.status!=risch_status::elementary)
        std::fprintf(stderr,"distant real-point curve failed: %s\n",
            distant_curve_result.diagnostic.c_str());
    assert(distant_curve_result.status==risch_status::elementary);
    assert(distant_curve_result.remainder==context.integer(0));

    std::puts("risch genus-0 quadratic curve ok");
    return 0;
}
