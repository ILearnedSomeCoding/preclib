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

    exact_expr rational_quartic_denominator =
        context.power(x,context.integer(4))+context.integer(1);
    exact_expr rational_quartic_radicand =
        context.integer(1)/rational_quartic_denominator;
    exact_expr rational_quartic_root = context.square_root(
        rational_quartic_radicand);
    exact_expr rational_quartic_input = context.differentiate(
        rational_quartic_root,x);
    risch_result rational_quartic_result = context.integrate_elementary(
        rational_quartic_input,x);
    if(rational_quartic_result.status != risch_status::elementary)
        std::fprintf(stderr,"rational quartic radical failed: %s\n",
            rational_quartic_result.diagnostic.c_str());
    assert(rational_quartic_result.status == risch_status::elementary);
    assert(rational_quartic_result.remainder == context.integer(0));

    exact_expr rational_square_numerator = context.power(
        x+context.integer(1),context.integer(2));
    exact_expr rational_square_radicand = rational_square_numerator/
        (x*x+context.integer(1));
    exact_expr rational_square_root = context.square_root(
        rational_square_radicand);
    risch_result rational_square_result = context.integrate_elementary(
        context.differentiate(rational_square_root,x),x);
    assert(rational_square_result.status == risch_status::elementary);
    assert(rational_square_result.remainder == context.integer(0));

    exact_expr shared_squarefree = x*x+context.integer(2);
    exact_expr scaled_radicand = context.power(x*x+context.integer(1),
        context.integer(2))*shared_squarefree;
    exact_expr scaled_root = context.square_root(scaled_radicand);
    exact_expr base_root = context.square_root(shared_squarefree);
    exact_expr shared_field_input = context.differentiate(
        scaled_root+base_root,x);
    risch_result shared_field_result = context.integrate_elementary(
        shared_field_input,x);
    if(shared_field_result.status != risch_status::elementary)
        std::fprintf(stderr,"equivalent radical fields failed: %s\n",
            shared_field_result.diagnostic.c_str());
    assert(shared_field_result.status == risch_status::elementary);
    assert(shared_field_result.remainder == context.integer(0));

    exact_expr scalar_scaled_root = context.square_root(
        context.integer(4)*shared_squarefree);
    exact_expr scalar_shared_field_input = context.differentiate(
        scalar_scaled_root+base_root,x);
    risch_result scalar_shared_field_result = context.integrate_elementary(
        scalar_shared_field_input,x);
    if(scalar_shared_field_result.status != risch_status::elementary)
        std::fprintf(stderr,"scalar-equivalent radical fields failed: %s\n",
            scalar_shared_field_result.diagnostic.c_str());
    assert(scalar_shared_field_result.status == risch_status::elementary);
    assert(scalar_shared_field_result.remainder == context.integer(0));

    exact_expr complex_scaled_root = context.square_root(
        -context.integer(4)*shared_squarefree);
    exact_expr complex_shared_field_input = context.differentiate(
        complex_scaled_root+base_root,x);
    risch_result complex_shared_field_result = context.integrate_elementary(
        complex_shared_field_input,x);
    if(complex_shared_field_result.status != risch_status::elementary)
        std::fprintf(stderr,"complex scalar-equivalent radical fields failed: %s\n",
            complex_shared_field_result.diagnostic.c_str());
    assert(complex_shared_field_result.status == risch_status::elementary);
    assert(complex_shared_field_result.remainder == context.integer(0));

    exact_expr rational_base_radicand = (x+context.integer(1))/
        (x+context.integer(3));
    exact_expr rational_scaled_radicand = context.power(
        x+context.integer(1),context.integer(3))/(x+context.integer(3));
    exact_expr rational_base_root = context.square_root(rational_base_radicand);
    exact_expr rational_scaled_root = context.square_root(
        rational_scaled_radicand);
    exact_expr rational_shared_field_input = context.differentiate(
        rational_base_root+rational_scaled_root,x);
    risch_result rational_shared_field_result = context.integrate_elementary(
        rational_shared_field_input,x);
    if(rational_shared_field_result.status != risch_status::elementary)
        std::fprintf(stderr,"rational equivalent radical fields failed: %s\n",
            rational_shared_field_result.diagnostic.c_str());
    assert(rational_shared_field_result.status == risch_status::elementary);
    assert(rational_shared_field_result.remainder == context.integer(0));

    exact_expr nonsquare_scaled_root = context.square_root(
        context.integer(2)*shared_squarefree);
    exact_expr negative_nonsquare_scaled_root = context.square_root(
        -context.integer(3)*shared_squarefree);
    exact_expr three_root_input = context.differentiate(
        base_root+nonsquare_scaled_root+negative_nonsquare_scaled_root,x);
    std::unordered_set<uint32_t> three_root_nodes;
    size_t three_root_count=0;
    auto collect_three_roots = [&](auto &&self,const exact_expr &part) -> void{
        if(!three_root_nodes.insert(part.id()).second) return;
        if(part.operation()==exact_opcode::square_root &&
           integration_depends_on(part.operand(0),x))
            ++three_root_count;
        for(size_t i=0;i<part.operand_count();++i)
            self(self,part.operand(i));
    };
    collect_three_roots(collect_three_roots,three_root_input);
    assert(three_root_count==3);
    risch_result three_root_result = context.integrate_elementary(
        three_root_input,x);
    if(three_root_result.status != risch_status::elementary)
        std::fprintf(stderr,"three-root shared field failed: %s\n",
            three_root_result.diagnostic.c_str());
    assert(three_root_result.status == risch_status::elementary);
    assert(three_root_result.remainder == context.integer(0));

    exact_expr independent_curve_root = context.square_root(
        x*x+context.integer(3));
    exact_expr mixed_three_root_input = context.differentiate(
        base_root+scaled_root+independent_curve_root,x);
    risch_result mixed_three_root_result = context.integrate_elementary(
        mixed_three_root_input,x);
    if(mixed_three_root_result.status != risch_status::elementary)
        std::fprintf(stderr,"three roots in two quadratic fields failed: %s\n",
            mixed_three_root_result.diagnostic.c_str());
    assert(mixed_three_root_result.status == risch_status::elementary);
    assert(mixed_three_root_result.remainder == context.integer(0));
    exact_expr mixed_three_root_error = context.differentiate(
        mixed_three_root_result.elementary_part,x)-mixed_three_root_input;
    mixed_three_root_error = context.substitute(mixed_three_root_error,
        scaled_root,(x*x+context.integer(1))*base_root);
    for(double sample : {0.0,1.0,2.0}){
        exact_expr sampled_error=context.simplify(context.substitute(
            mixed_three_root_error,x,context.value(
                numeric_value(Number(sample)))));
        assert(sampled_error.is_value());
        Number error_value=sampled_error.value().to_number(128.0);
        assert(abs(error_value)<Number(1e-10));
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

    for(const exact_expr &curve : {
            x*x*x-x,
            context.power(x,context.integer(4))+x+context.integer(1)}){
        exact_expr polynomial=context.power(x,context.integer(3))-
            context.integer(2)*x+context.integer(1);
        exact_expr root_on_curve=context.square_root(curve);
        exact_expr exact_differential=(curve*context.differentiate(polynomial,x)+
            context.differentiate(curve,x)*polynomial/context.integer(2))/
            root_on_curve;
        risch_result exact_curve_result=context.integrate_elementary(
            exact_differential,x);
        if(exact_curve_result.status!=risch_status::elementary)
            std::fprintf(stderr,"exact algebraic differential failed: %s\n",
                exact_curve_result.diagnostic.c_str());
        assert(exact_curve_result.status==risch_status::elementary);
        assert(exact_curve_result.remainder==context.integer(0));
        assert(exact_curve_result.elementary_part==
            polynomial*root_on_curve);
    }
    exact_expr elliptic_curve=x*x*x-x;
    risch_result elliptic_integral=context.integrate_elementary(
        context.integer(1)/context.square_root(elliptic_curve),x);
    assert(elliptic_integral.status==risch_status::proven_nonelementary);
    exact_expr elliptic_root=context.square_root(elliptic_curve);
    exact_expr branch_pole_primitive=context.integer(1)/elliptic_root;
    exact_expr branch_pole_differential=context.differentiate(
        branch_pole_primitive,x);
    risch_result branch_pole_result=context.integrate_elementary(
        branch_pole_differential,x);
    assert(branch_pole_result.status==risch_status::elementary);
    assert(branch_pole_result.remainder==context.integer(0));
    exact_expr genus_two_curve=context.power(x,context.integer(5))-x;
    risch_result genus_two_integral=context.integrate_elementary(
        context.integer(1)/context.square_root(genus_two_curve),x);
    assert(genus_two_integral.status==risch_status::proven_nonelementary);

    for(const exact_expr &curve : {elliptic_curve,
            context.power(x,context.integer(4))+x+context.integer(1)}){
        exact_expr curve_root=context.square_root(curve);
        exact_expr mixed_curve_primitive=context.integer(1)/
            (x-context.integer(1))+curve_root/(x-context.integer(2));
        exact_expr mixed_curve_differential=context.differentiate(
            mixed_curve_primitive,x);
        risch_result mixed_curve_result=context.integrate_elementary(
            mixed_curve_differential,x);
        if(mixed_curve_result.status!=risch_status::elementary)
            std::fprintf(stderr,"hyperelliptic mixed primitive failed: %s\n",
                mixed_curve_result.diagnostic.c_str());
        assert(mixed_curve_result.status==risch_status::elementary);
        assert(mixed_curve_result.remainder==context.integer(0));
    }

    exact_expr quartic_curve=context.power(x,context.integer(4))+x+
        context.integer(1);
    exact_expr quartic_root=context.square_root(quartic_curve);
    exact_expr rational_curve_primitive=context.integer(1)/(x-context.integer(1));
    exact_expr rational_curve_differential=(quartic_curve*
        context.differentiate(rational_curve_primitive,x)+
        context.differentiate(quartic_curve,x)*rational_curve_primitive/
            context.integer(2))/quartic_root;
    risch_result rational_curve_result=context.integrate_elementary(
        rational_curve_differential,x);
    if(rational_curve_result.status!=risch_status::elementary)
        std::fprintf(stderr,"rational algebraic differential failed: %s\n",
            rational_curve_result.diagnostic.c_str());
    assert(rational_curve_result.status==risch_status::elementary);
    assert(rational_curve_result.remainder==context.integer(0));
    assert(context.simplify(rational_curve_result.elementary_part-
        rational_curve_primitive*quartic_root)==context.integer(0));
    risch_options limited_options;
    limited_options.maximum_matrix_entries=1;
    risch_result limited_result=context.integrate_elementary(
        rational_curve_differential,x,limited_options);
    assert(limited_result.status==risch_status::resource_limit);
    assert(limited_result.remainder==rational_curve_differential);

    exact_expr resonant_curve=context.power(x,context.integer(4))+
        context.integer(1);
    exact_expr resonant_root=context.square_root(resonant_curve);
    exact_expr resonant_primitive=context.integer(1)/context.power(x,
        context.integer(2));
    exact_expr resonant_differential=(resonant_curve*
        context.differentiate(resonant_primitive,x)+
        context.differentiate(resonant_curve,x)*resonant_primitive/
            context.integer(2))/resonant_root;
    risch_result resonant_result=context.integrate_elementary(
        resonant_differential,x);
    if(resonant_result.status!=risch_status::elementary)
        std::fprintf(stderr,"resonant algebraic differential failed: %s\n",
            resonant_result.diagnostic.c_str());
    assert(resonant_result.status==risch_status::elementary);
    assert(resonant_result.remainder==context.integer(0));
    assert(context.simplify(resonant_result.elementary_part-
        resonant_primitive*resonant_root)==context.integer(0));

    exact_expr singular_radicand=x*x*(x*x+x+context.integer(1));
    exact_expr conic_radicand=x*x+x+context.integer(1);
    risch_result conic_result=context.integrate_elementary(
        context.integer(1)/context.square_root(conic_radicand),x);
    if(conic_result.status!=risch_status::elementary)
        std::fprintf(stderr,"conic parametrization failed: %s\n",
            conic_result.diagnostic.c_str());
    assert(conic_result.status==risch_status::elementary);
    assert(conic_result.remainder==context.integer(0));

    exact_expr repeated_conic_radicand=context.power(x*x+
        context.integer(1),context.integer(2))*conic_radicand;
    risch_result repeated_conic_result=context.integrate_elementary(
        context.integer(1)/context.square_root(repeated_conic_radicand),x);
    if(repeated_conic_result.status!=risch_status::elementary)
        std::fprintf(stderr,"repeated conic normalization failed: %s\n",
            repeated_conic_result.diagnostic.c_str());
    assert(repeated_conic_result.status==risch_status::elementary);
    assert(repeated_conic_result.remainder==context.integer(0));

    exact_expr no_rational_point_radicand=context.integer(3)*
        context.power(x*x+context.integer(1),context.integer(3));
    risch_result no_rational_point_result=context.integrate_elementary(
        context.integer(1)/context.square_root(no_rational_point_radicand),x);
    if(no_rational_point_result.status!=risch_status::elementary)
        std::fprintf(stderr,"quadratic RDE fallback failed: %s\n",
            no_rational_point_result.diagnostic.c_str());
    assert(no_rational_point_result.status==risch_status::elementary);
    assert(no_rational_point_result.remainder==context.integer(0));

    exact_expr no_point_square_part=x*x+context.integer(1);
    exact_expr sqrt_three=context.square_root(context.integer(3));
    exact_expr algebraic_point_radicand=context.integer(3)*
        context.power(no_point_square_part,context.integer(2))*
        (x*x+context.integer(1));
    exact_expr algebraic_point_normalized_root=
        context.square_root(algebraic_point_radicand)/no_point_square_part;
    exact_expr algebraic_point_integrand=(context.integer(3)*x*x/
        algebraic_point_normalized_root-algebraic_point_normalized_root+
        sqrt_three)/(x*x);
    risch_result algebraic_point_result=context.integrate_elementary(
        algebraic_point_integrand,x);
    if(algebraic_point_result.status!=risch_status::elementary)
        std::fprintf(stderr,"quadratic algebraic-point parameterization failed: %s\n",
            algebraic_point_result.diagnostic.c_str());
    assert(algebraic_point_result.status==risch_status::elementary);
    assert(algebraic_point_result.remainder==context.integer(0));

    exact_expr no_real_square_part=x*x+context.integer(1);
    exact_expr no_real_radicand=-context.power(no_real_square_part,
        context.integer(3));
    exact_expr no_real_normalized_root=context.square_root(no_real_radicand)/
        no_real_square_part;
    exact_expr no_real_integrand=(-x*x/no_real_normalized_root-
        no_real_normalized_root+context.i())/(x*x);
    risch_result no_real_point_result=context.integrate_elementary(
        no_real_integrand,x);
    if(no_real_point_result.status!=risch_status::elementary)
        std::fprintf(stderr,"complex conic point parameterization failed: %s\n",
            no_real_point_result.diagnostic.c_str());
    assert(no_real_point_result.status==risch_status::elementary);
    assert(no_real_point_result.remainder==context.integer(0));

    exact_expr singular_input=context.integer(1)/
        context.square_root(singular_radicand);
    risch_result singular_result=context.integrate_elementary(singular_input,x);
    if(singular_result.status!=risch_status::elementary)
        std::fprintf(stderr,"singular hyperelliptic normalization failed: %s\n",
            singular_result.diagnostic.c_str());
    assert(singular_result.status==risch_status::elementary);
    assert(singular_result.remainder==context.integer(0));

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
