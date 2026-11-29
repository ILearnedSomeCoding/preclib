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

    std::puts("risch hyperelliptic infinity chart ok");
    return 0;
}
