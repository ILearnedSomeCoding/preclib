#include"../src/prec_cas.cpp"

#include<cassert>
#include<cstdio>

int main(){
    exact_context context;
    exact_expr x=context.symbol("x");
    exact_expr radicand=context.power(x,context.integer(4))+context.integer(1);
    exact_expr root=context.square_root(radicand);
    auto verifies_decomposition=[&](const exact_expr &primitive,
                                   const exact_expr &remainder,
                                   const exact_expr &integrand,
                                   const exact_expr &curve_radicand,
                                   const exact_expr &curve_root){
        exact_expr y=context.symbol("_verify_y");
        integration_expr_poly modulus{
            -curve_radicand,context.integer(0),context.integer(1)};
        exact_expr error=context.differentiate(primitive,x)+remainder-integrand;
        error=context.substitute(error,curve_root,y);
        std::vector<exact_expr> roots;
        std::unordered_set<uint32_t> seen;
        auto collect_roots=[&](auto &&self,const exact_expr &part)->void{
            if(!seen.insert(part.id()).second) return;
            if(part.operation()==exact_opcode::square_root)
                roots.push_back(part);
            for(size_t i=0;i<part.operand_count();++i)
                self(self,part.operand(i));
        };
        collect_roots(collect_roots,error);
        for(const exact_expr &candidate_root : roots){
            exact_expr identity=candidate_root.operand(0)-curve_radicand;
            if(integration_normalize_expr_coefficient(context,identity,x,64) &&
               identity==context.integer(0))
                error=context.substitute(error,candidate_root,y);
        }
        error=error*y;
        integration_expr_poly reduced;
        if(!integration_parse_algebraic_quotient(context,error,y,modulus,x,
                risch_options(),reduced)) return false;
        for(const exact_expr &coefficient : reduced)
            if(!integration_expr_zero(context,coefficient)) return false;
        return true;
    };
    auto verifies_derivative=[&](const exact_expr &primitive,
                                 const exact_expr &integrand,
                                 const exact_expr &curve_radicand,
                                 const exact_expr &curve_root){
        return verifies_decomposition(primitive,context.integer(0),integrand,
                                      curve_radicand,curve_root);
    };

    risch_result elliptic=context.integrate_elementary(
        context.integer(1)/root,x);
    assert(elliptic.status==risch_status::proven_nonelementary);
    assert(elliptic.remainder!=context.integer(0));

    exact_expr cubic_curve=context.power(x,context.integer(3))-x;
    exact_expr cubic_root=context.square_root(cubic_curve);
    exact_expr cubic_holomorphic_integrand=context.integer(1)/cubic_root;
    risch_result cubic_holomorphic=context.integrate_elementary(
        cubic_holomorphic_integrand,x);
    assert(cubic_holomorphic.status==risch_status::proven_nonelementary);
    assert(cubic_holomorphic.remainder!=context.integer(0));
    assert(verifies_decomposition(cubic_holomorphic.elementary_part,
        cubic_holomorphic.remainder,cubic_holomorphic_integrand,cubic_curve,
        cubic_root));

    exact_expr quintic_curve=context.power(x,context.integer(5))-x;
    exact_expr quintic_root=context.square_root(quintic_curve);
    exact_expr quintic_holomorphic_integrand=x/quintic_root;
    risch_result quintic_holomorphic=context.integrate_elementary(
        quintic_holomorphic_integrand,x);
    assert(quintic_holomorphic.status==risch_status::proven_nonelementary);
    assert(quintic_holomorphic.remainder!=context.integer(0));
    assert(verifies_decomposition(quintic_holomorphic.elementary_part,
        quintic_holomorphic.remainder,quintic_holomorphic_integrand,
        quintic_curve,quintic_root));

    exact_expr quintic_outside_holomorphic_basis=
        context.power(x,context.integer(2))/quintic_root;
    risch_result quintic_second_kind=context.integrate_elementary(
        quintic_outside_holomorphic_basis,x);
    if(quintic_second_kind.status!=risch_status::proven_nonelementary)
        std::fprintf(stderr,"quintic second kind status=%d diagnostic=%s part=%s remainder=%s\n",
            (int)quintic_second_kind.status,
            quintic_second_kind.diagnostic.c_str(),
            quintic_second_kind.elementary_part.to_string().c_str(),
            quintic_second_kind.remainder.to_string().c_str());
    assert(quintic_second_kind.status==risch_status::proven_nonelementary);
    assert(quintic_second_kind.remainder!=context.integer(0));
    assert(verifies_decomposition(quintic_second_kind.elementary_part,
        quintic_second_kind.remainder,quintic_outside_holomorphic_basis,
        quintic_curve,quintic_root));

    exact_expr quintic_x4_integrand=context.power(x,context.integer(4))/
        quintic_root;
    risch_result quintic_x4=context.integrate_elementary(quintic_x4_integrand,x);
    assert(quintic_x4.status==risch_status::proven_nonelementary);
    assert(verifies_decomposition(quintic_x4.elementary_part,
        quintic_x4.remainder,quintic_x4_integrand,quintic_curve,quintic_root));

    exact_expr quintic_exact_integrand=context.differentiate(quintic_root,x);
    risch_result quintic_exact=context.integrate_elementary(
        quintic_exact_integrand,x);
    assert(quintic_exact.status==risch_status::elementary);
    assert(quintic_exact.remainder==context.integer(0));
    assert(quintic_exact.elementary_part.operation()==exact_opcode::square_root);
    exact_expr root_identity=quintic_exact.elementary_part.operand(0)-quintic_curve;
    assert(integration_normalize_expr_coefficient(context,root_identity,x,64));
    assert(root_identity==context.integer(0));
    exact_expr normalized_quintic_exact_integrand=context.substitute(
        quintic_exact_integrand,quintic_root,quintic_exact.elementary_part);
    assert(verifies_derivative(quintic_exact.elementary_part,
        normalized_quintic_exact_integrand,quintic_curve,
        quintic_exact.elementary_part));

    exact_expr septic_curve=context.power(x,context.integer(7))-x;
    exact_expr septic_root=context.square_root(septic_curve);
    exact_expr septic_nonexact_integrand=context.power(x,context.integer(7))/
        septic_root;
    risch_result septic_nonexact=context.integrate_elementary(
        septic_nonexact_integrand,x);
    assert(septic_nonexact.status==risch_status::proven_nonelementary);
    exact_expr canonical_septic_root=context.integer(0);
    auto find_septic_root=[&](auto &&self,const exact_expr &part)->void{
        if(canonical_septic_root!=context.integer(0)) return;
        if(part.operation()==exact_opcode::square_root){
            canonical_septic_root=part;
            return;
        }
        for(size_t i=0;i<part.operand_count() &&
                canonical_septic_root==context.integer(0);++i)
            self(self,part.operand(i));
    };
    find_septic_root(find_septic_root,septic_nonexact.remainder);
    assert(canonical_septic_root!=context.integer(0));
    assert(canonical_septic_root.operation()==exact_opcode::square_root);
    exact_expr septic_root_identity=canonical_septic_root.operand(0)-septic_curve;
    assert(integration_normalize_expr_coefficient(context,septic_root_identity,x,64));
    assert(septic_root_identity==context.integer(0));
    exact_expr normalized_septic_integrand=context.substitute(
        septic_nonexact_integrand,septic_root,canonical_septic_root);
    assert(verifies_decomposition(septic_nonexact.elementary_part,
        septic_nonexact.remainder,normalized_septic_integrand,septic_curve,
        canonical_septic_root));

    exact_expr septic_radicand_derivative=context.differentiate(septic_curve,x);
    exact_expr septic_exact_numerator=septic_curve+x*
        septic_radicand_derivative/context.integer(2);
    integration_expr_poly septic_modulus{
        -septic_curve,context.integer(0),context.integer(1)};
    integration_expr_poly septic_exact_residual{context.integer(0),
        septic_exact_numerator/septic_curve};
    assert(!integration_hyperelliptic_polynomial_no_elementary_certificate(context,
        septic_exact_residual,septic_modulus,x,risch_options()));

    exact_expr septic_exact_primitive=x*septic_root;
    exact_expr septic_exact_integrand=context.differentiate(
        septic_exact_primitive,x);
    risch_result septic_exact=context.integrate_elementary(
        septic_exact_integrand,x);
    assert(septic_exact.status==risch_status::elementary);
    assert(septic_exact.remainder==context.integer(0));
    assert(verifies_decomposition(septic_exact.elementary_part,
        septic_exact.remainder,septic_exact_integrand,septic_curve,
        septic_root));

    exact_expr sextic_curve=context.power(x,context.integer(6))+x+
        context.integer(1);
    exact_expr sextic_root=context.square_root(sextic_curve);
    exact_expr sextic_second_kind_integrand=context.power(x,context.integer(3)) /
        sextic_root;
    risch_result sextic_second_kind=context.integrate_elementary(
        sextic_second_kind_integrand,x);
    assert(sextic_second_kind.status==risch_status::proven_nonelementary);
    assert(verifies_decomposition(sextic_second_kind.elementary_part,
        sextic_second_kind.remainder,sextic_second_kind_integrand,sextic_curve,
        sextic_root));

    exact_expr sextic_exact_integrand=context.differentiate(sextic_root,x);
    risch_result sextic_exact=context.integrate_elementary(
        sextic_exact_integrand,x);
    assert(sextic_exact.status==risch_status::elementary);
    assert(sextic_exact.remainder==context.integer(0));
    assert(verifies_decomposition(sextic_exact.elementary_part,
        sextic_exact.remainder,sextic_exact_integrand,sextic_curve,sextic_root));

    exact_expr residue_curve=context.power(x,context.integer(6))+
        context.power(x,context.integer(5))+context.integer(1);
    integration_expr_poly residue_modulus{ -residue_curve,context.integer(0),
        context.integer(1)};
    exact_expr zero_residue_numerator=context.power(x,context.integer(4))-
        context.power(x,context.integer(2))*context.value(numeric_value(3)/
            numeric_value(8));
    integration_expr_poly zero_residue_input{context.integer(0),
        zero_residue_numerator/residue_curve};
    assert(integration_hyperelliptic_polynomial_no_elementary_certificate(
        context,zero_residue_input,residue_modulus,x,risch_options()));
    integration_expr_poly nonzero_residue_input{context.integer(0),
        context.power(x,context.integer(4))/residue_curve};
    assert(!integration_hyperelliptic_polynomial_no_elementary_certificate(
        context,nonzero_residue_input,residue_modulus,x,risch_options()));

    exact_expr second_kind_integrand=context.power(x,context.integer(2))/root;
    risch_result second_kind=context.integrate_elementary(
        second_kind_integrand,x);
    assert(second_kind.status==risch_status::proven_nonelementary);
    assert(second_kind.remainder!=context.integer(0));
    exact_expr mixed_kind_integrand=(context.integer(1)+
        context.power(x,context.integer(2)))/root;
    risch_result mixed_kind=context.integrate_elementary(
        mixed_kind_integrand,x);
    assert(mixed_kind.status==risch_status::proven_nonelementary);
    assert(mixed_kind.remainder!=context.integer(0));

    exact_expr elementary_integrand=x/root;
    risch_result elementary=context.integrate_elementary(
        elementary_integrand,x);
    if(elementary.status!=risch_status::elementary)
        std::fprintf(stderr,"positive case: status=%d diagnostic=%s part=%s remainder=%s\n",
            (int)elementary.status,elementary.diagnostic.c_str(),
            elementary.elementary_part.to_string().c_str(),
            elementary.remainder.to_string().c_str());
    assert(elementary.status==risch_status::elementary);
    assert(elementary.remainder==context.integer(0));
    assert(verifies_derivative(elementary.elementary_part,elementary_integrand,
                               radicand,root));

    exact_expr cubic_integrand=context.power(x,context.integer(3))/root;
    risch_result cubic=context.integrate_elementary(cubic_integrand,x);
    if(cubic.status!=risch_status::elementary)
        std::fprintf(stderr,"cubic case: status=%d diagnostic=%s remainder=%s\n",
            (int)cubic.status,cubic.diagnostic.c_str(),
            cubic.remainder.to_string().c_str());
    assert(cubic.status==risch_status::elementary);
    assert(cubic.remainder==context.integer(0));
    assert(verifies_derivative(cubic.elementary_part,cubic_integrand,radicand,root));

    exact_expr quintic_integrand=context.power(x,context.integer(5))/root;
    risch_result quintic=context.integrate_elementary(quintic_integrand,x);
    if(quintic.status!=risch_status::elementary)
        std::fprintf(stderr,"quintic case: status=%d diagnostic=%s remainder=%s\n",
            (int)quintic.status,quintic.diagnostic.c_str(),
            quintic.remainder.to_string().c_str());
    assert(quintic.status==risch_status::elementary);
    assert(quintic.remainder==context.integer(0));
    assert(verifies_derivative(quintic.elementary_part,quintic_integrand,radicand,root));

    exact_expr septic_integrand=context.power(x,context.integer(7))/root;
    risch_result septic=context.integrate_elementary(septic_integrand,x);
    if(septic.status!=risch_status::elementary)
        std::fprintf(stderr,"septic case: status=%d diagnostic=%s remainder=%s\n",
            (int)septic.status,septic.diagnostic.c_str(),
            septic.remainder.to_string().c_str());
    assert(septic.status==risch_status::elementary);
    assert(septic.remainder==context.integer(0));
    assert(verifies_derivative(septic.elementary_part,septic_integrand,radicand,root));

    exact_expr nonic_integrand=context.power(x,context.integer(9))/root;
    risch_result nonic=context.integrate_elementary(nonic_integrand,x);
    if(nonic.status!=risch_status::elementary)
        std::fprintf(stderr,"nonic case: status=%d diagnostic=%s remainder=%s\n",
            (int)nonic.status,nonic.diagnostic.c_str(),
            nonic.remainder.to_string().c_str());
    assert(nonic.status==risch_status::elementary);
    assert(nonic.remainder==context.integer(0));
    assert(verifies_derivative(nonic.elementary_part,nonic_integrand,radicand,root));

    exact_expr other_radicand=context.power(x,context.integer(4))+
        context.integer(2)*context.power(x,context.integer(2))+context.integer(2);
    exact_expr other_root=context.square_root(other_radicand);
    exact_expr other_second_kind_integrand=context.power(x,context.integer(2))/other_root;
    risch_result other_second_kind=context.integrate_elementary(
        other_second_kind_integrand,x);
    assert(other_second_kind.status==risch_status::proven_nonelementary);
    exact_expr other_elementary_integrand=x/other_root;
    risch_result other_elementary=context.integrate_elementary(
        other_elementary_integrand,x);
    assert(other_elementary.status==risch_status::elementary);
    assert(other_elementary.remainder==context.integer(0));
    assert(verifies_derivative(other_elementary.elementary_part,
        other_elementary_integrand,other_radicand,other_root));

    exact_expr translated_radicand=context.power(x,context.integer(4))+
        context.integer(4)*context.power(x,context.integer(3))+
        context.integer(8)*context.power(x,context.integer(2))+
        context.integer(8)*x+context.integer(5);
    exact_expr translated_root=context.square_root(translated_radicand);
    exact_expr translated_second_kind=context.power(x+context.integer(1),
        context.integer(2))/translated_root;
    risch_result translated_non_elementary=context.integrate_elementary(
        translated_second_kind,x);
    assert(translated_non_elementary.status==risch_status::proven_nonelementary);
    exact_expr translated_partial=x/translated_root;
    risch_result translated_mixed=context.integrate_elementary(
        translated_partial,x);
    if(translated_mixed.status!=risch_status::proven_nonelementary)
        std::fprintf(stderr,"translated mixed: status=%d diagnostic=%s part=%s remainder=%s\n",
            (int)translated_mixed.status,translated_mixed.diagnostic.c_str(),
            translated_mixed.elementary_part.to_string().c_str(),
            translated_mixed.remainder.to_string().c_str());
    assert(translated_mixed.status==risch_status::proven_nonelementary);
    assert(translated_mixed.elementary_part!=context.integer(0));
    assert(translated_mixed.remainder!=context.integer(0));
    assert(verifies_decomposition(translated_mixed.elementary_part,
        translated_mixed.remainder,translated_partial,translated_radicand,
        translated_root));
    exact_expr translated_elementary=(x+context.integer(1))/translated_root;
    risch_result translated_integral=context.integrate_elementary(
        translated_elementary,x);
    assert(translated_integral.status==risch_status::elementary);
    assert(translated_integral.remainder==context.integer(0));
    assert(verifies_derivative(translated_integral.elementary_part,
        translated_elementary,translated_radicand,translated_root));

    exact_expr affine_coordinate=context.integer(2)*x+context.integer(3);
    exact_expr affine_radicand=context.power(affine_coordinate,context.integer(4))+
        context.integer(2)*context.power(affine_coordinate,context.integer(2))+
        context.integer(2);
    exact_expr affine_root=context.square_root(affine_radicand);
    exact_expr affine_second_kind=context.power(affine_coordinate,context.integer(2)) /
        affine_root;
    risch_result affine_non_elementary=context.integrate_elementary(
        affine_second_kind,x);
    assert(affine_non_elementary.status==risch_status::proven_nonelementary);
    assert(affine_non_elementary.remainder!=context.integer(0));

    std::puts("risch hyperelliptic quartic ok");
}
