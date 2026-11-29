#include"../src/prec_cas.cpp"

#include<cassert>
#include<cstdio>

int main(){
    exact_context context;
    exact_expr x=context.symbol("x");
    using status=integration_parametric_rde_status;
    integration_expr_poly exact,remainder;

    exact_expr cubic=x*x*x-x;
    integration_expr_poly cubic_modulus{-cubic,context.integer(0),
        context.integer(1)};
    assert(integration_algebraic_infinity_reduce(context,
        {context.integer(0),context.integer(1)},cubic_modulus,x,
        risch_options(),exact,remainder)==status::solved);
    integration_expr_poly cubic_dz,cubic_derivative;
    assert(integration_algebraic_implicit_derivation(context,cubic_modulus,x,
        risch_options(),cubic_dz));
    assert(integration_algebraic_quotient_derivative(context,exact,
        cubic_modulus,cubic_dz,x,risch_options(),cubic_derivative));
    for(size_t i=0;i<2;++i){
        exact_expr error=(i<cubic_derivative.size()?cubic_derivative[i]:
            context.integer(0))+remainder[i]-(i==1?context.integer(1):
            context.integer(0));
        assert(integration_normalize_expr_coefficient(context,error,x,64));
        assert(error==context.integer(0));
    }

    exact_expr odd_p=x*x*x*x*x-x;
    integration_expr_poly odd_modulus{-odd_p,context.integer(0),
        context.integer(1)};
    exact_expr odd_dp=context.differentiate(odd_p,x);
    assert(integration_algebraic_infinity_reduce(context,
        {context.integer(0),odd_dp/(context.integer(2)*odd_p)},odd_modulus,
        x,risch_options(),exact,remainder)==status::solved);
    assert(exact.size()==2 && exact[0]==context.integer(0) &&
        exact[1]==context.integer(1));
    for(const auto &coefficient : remainder)
        assert(coefficient==context.integer(0));

    assert(integration_algebraic_infinity_reduce(context,
        {context.integer(0),context.integer(1)+
            x*odd_dp/(context.integer(2)*odd_p)},odd_modulus,
        x,risch_options(),exact,remainder)==status::solved);
    assert(exact.size()==2 && exact[0]==context.integer(0) && exact[1]==x);
    for(const auto &coefficient : remainder)
        assert(coefficient==context.integer(0));

    exact_expr even_p=x*x*x*x*x*x+x+context.integer(1);
    integration_expr_poly even_modulus{-even_p,context.integer(0),
        context.integer(1)};
    exact_expr even_dp=context.differentiate(even_p,x);
    assert(integration_algebraic_infinity_reduce(context,
        {context.integer(0),even_dp/(context.integer(2)*even_p)},even_modulus,
        x,risch_options(),exact,remainder)==status::solved);
    assert(exact.size()==2 && exact[0]==context.integer(0) &&
        exact[1]==context.integer(1));
    for(const auto &coefficient : remainder)
        assert(coefficient==context.integer(0));

    exact_expr repeated_scale=x*x+context.integer(1);
    exact_expr repeated_p=repeated_scale*repeated_scale*odd_p;
    integration_expr_poly repeated_modulus{-repeated_p,context.integer(0),
        context.integer(1)};
    exact_expr repeated_dp=context.differentiate(repeated_p,x);
    assert(integration_algebraic_infinity_reduce(context,
        {context.integer(0),repeated_dp/(context.integer(2)*repeated_p)},
        repeated_modulus,x,risch_options(),exact,remainder)==status::solved);
    assert(exact.size()==2 && exact[0]==context.integer(0) &&
        exact[1]==context.integer(1));
    for(const auto &coefficient : remainder)
        assert(coefficient==context.integer(0));

    for(const exact_expr &low_degree_p :
            {x,x*x+context.integer(1)}){
        integration_expr_poly low_degree_modulus{-low_degree_p,
            context.integer(0),context.integer(1)};
        exact_expr low_degree_dp=context.differentiate(low_degree_p,x);
        assert(integration_algebraic_infinity_reduce(context,
            {context.integer(0),low_degree_dp/
                (context.integer(2)*low_degree_p)},low_degree_modulus,x,
            risch_options(),exact,remainder)==status::solved);
        assert(exact.size()==2 && exact[0]==context.integer(0) &&
            exact[1]==context.integer(1));
        for(const auto &coefficient : remainder)
            assert(coefficient==context.integer(0));
    }

    integration_expr_poly shifted_modulus{
        x*x-x*x*x,context.integer(2)*x,context.integer(1)};
    assert(integration_algebraic_infinity_reduce(context,
        {context.rational(precq_t(precn_t(1),precn_t(2))),
         context.rational(precq_t(precn_t(3),precn_t(2)))/x},
        shifted_modulus,x,risch_options(),exact,remainder)==status::solved);
    assert(exact.size()==2 && exact[0]==context.integer(0) &&
        exact[1]==context.integer(1));
    for(const auto &coefficient : remainder)
        assert(coefficient==context.integer(0));

    exact_expr rational_shift=context.integer(1)/x;
    exact_expr rational_shift_p=odd_p;
    integration_expr_poly rational_shift_modulus{
        rational_shift*rational_shift-rational_shift_p,
        context.integer(2)*rational_shift,context.integer(1)};
    exact_expr rational_shift_rate=context.differentiate(rational_shift_p,x)/
        (context.integer(2)*rational_shift_p);
    assert(integration_algebraic_infinity_reduce(context,
        {context.integer(1)/(x*x)+rational_shift_rate*rational_shift,
         rational_shift_rate},rational_shift_modulus,x,risch_options(),
        exact,remainder)==status::solved);
    integration_expr_poly rational_shift_dy,rational_shift_derivative;
    assert(integration_algebraic_implicit_derivation(context,
        rational_shift_modulus,x,risch_options(),rational_shift_dy));
    assert(integration_algebraic_quotient_derivative(context,exact,
        rational_shift_modulus,rational_shift_dy,x,risch_options(),
        rational_shift_derivative));
    for(size_t i=0;i<2;++i){
        exact_expr error=(i<rational_shift_derivative.size()
            ? rational_shift_derivative[i] : context.integer(0))+remainder[i]-
            (i==0 ? context.integer(1)/(x*x)+
                rational_shift_rate*rational_shift : rational_shift_rate);
        assert(integration_normalize_expr_coefficient(context,error,x,64));
        assert(error==context.integer(0));
    }

    integration_expr_poly shifted_holomorphic{
        rational_shift/rational_shift_p,context.integer(1)/rational_shift_p};
    assert(integration_hyperelliptic_holomorphic_certificate(context,
        shifted_holomorphic,rational_shift_modulus,x,risch_options()));
    integration_expr_poly shifted_holomorphic_with_rational{
        shifted_holomorphic[0]+context.integer(1)/(x+context.integer(1)),
        shifted_holomorphic[1]};
    assert(integration_hyperelliptic_holomorphic_certificate(context,
        shifted_holomorphic_with_rational,rational_shift_modulus,x,
        risch_options()));
    assert(integration_algebraic_infinity_reduce(context,shifted_holomorphic,
        rational_shift_modulus,x,risch_options(),exact,remainder)==status::solved);
    integration_expr_poly shifted_holomorphic_dy,
        shifted_holomorphic_derivative;
    assert(integration_algebraic_implicit_derivation(context,
        rational_shift_modulus,x,risch_options(),shifted_holomorphic_dy));
    assert(integration_algebraic_quotient_derivative(context,exact,
        rational_shift_modulus,shifted_holomorphic_dy,x,risch_options(),
        shifted_holomorphic_derivative));
    bool shifted_holomorphic_remainder_nonzero=false;
    for(size_t i=0;i<2;++i){
        exact_expr error=(i<shifted_holomorphic_derivative.size()
            ? shifted_holomorphic_derivative[i] : context.integer(0))+remainder[i]-
            shifted_holomorphic[i];
        assert(integration_normalize_expr_coefficient(context,error,x,64));
        assert(error==context.integer(0));
        shifted_holomorphic_remainder_nonzero |=
            remainder[i]!=context.integer(0);
    }
    assert(shifted_holomorphic_remainder_nonzero);

    integration_expr_poly shifted_second_kind{
        x*x*rational_shift/rational_shift_p,
        x*x/rational_shift_p};
    assert(integration_hyperelliptic_polynomial_no_elementary_certificate(
        context,shifted_second_kind,rational_shift_modulus,x,risch_options()));
    shifted_second_kind[0]=context.integer(1)/(x+context.integer(1));
    assert(integration_hyperelliptic_polynomial_no_elementary_certificate(
        context,shifted_second_kind,rational_shift_modulus,x,risch_options()));

    exact_expr rational_radical=context.integer(1)/
        (x*x+context.integer(1));
    integration_expr_poly rational_radical_modulus{
        -rational_radical,context.integer(0),context.integer(1)};
    assert(integration_algebraic_infinity_reduce(context,
        {context.integer(0),-x},rational_radical_modulus,x,risch_options(),
        exact,remainder)==status::solved);
    integration_expr_poly rational_radical_dy,rational_radical_derivative;
    assert(integration_algebraic_implicit_derivation(context,
        rational_radical_modulus,x,risch_options(),rational_radical_dy));
    assert(integration_algebraic_quotient_derivative(context,exact,
        rational_radical_modulus,rational_radical_dy,x,risch_options(),
        rational_radical_derivative));
    for(size_t i=0;i<2;++i){
        exact_expr error=(i<rational_radical_derivative.size()
            ? rational_radical_derivative[i] : context.integer(0))+remainder[i]-
            (i==0 ? context.integer(0) : -x);
        assert(integration_normalize_expr_coefficient(context,error,x,64));
        assert(error==context.integer(0));
    }

    exact_expr shifted_rational_radical=rational_shift;
    exact_expr shifted_radical_p=rational_radical;
    integration_expr_poly shifted_rational_radical_modulus{
        shifted_rational_radical*shifted_rational_radical-shifted_radical_p,
        context.integer(2)*shifted_rational_radical,context.integer(1)};
    exact_expr shifted_radical_rate=context.differentiate(shifted_radical_p,x)/
        (context.integer(2)*shifted_radical_p);
    exact_expr shifted_radical_f0=context.integer(1)/(x*x)+
        shifted_radical_rate*shifted_rational_radical;
    assert(integration_algebraic_infinity_reduce(context,
        {shifted_radical_f0,shifted_radical_rate},
        shifted_rational_radical_modulus,x,risch_options(),exact,remainder)==
        status::solved);
    integration_expr_poly shifted_radical_dy,shifted_radical_derivative;
    assert(integration_algebraic_implicit_derivation(context,
        shifted_rational_radical_modulus,x,risch_options(),
        shifted_radical_dy));
    assert(integration_algebraic_quotient_derivative(context,exact,
        shifted_rational_radical_modulus,shifted_radical_dy,x,risch_options(),
        shifted_radical_derivative));
    for(size_t i=0;i<2;++i){
        exact_expr error=(i<shifted_radical_derivative.size()
            ? shifted_radical_derivative[i] : context.integer(0))+remainder[i]-
            (i==0 ? shifted_radical_f0 : shifted_radical_rate);
        assert(integration_normalize_expr_coefficient(context,error,x,64));
        assert(error==context.integer(0));
    }

    std::puts("risch hyperelliptic infinity chart ok");
    return 0;
}
