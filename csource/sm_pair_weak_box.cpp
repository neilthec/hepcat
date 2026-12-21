#include "sm_pair_weak_box.hpp"
#include "sm_pair_weak_inputs.hpp"
#include "sm_pair_weak_kernel.hpp"
#include "sm_pair_integrals.hpp"

namespace hepcat::sm_loop {
namespace {
using R=long double;
const R loop=1/(16*std::acos(-1.L)*std::acos(-1.L));
}

struct weak_box_pair::data {
    two_mass_parameters<R> base;
    std::vector<pair_detail::weak_cycle<R>> paths;
    R scale;
    data(const model& sm,const std::string& beam,const std::string& field,ew_inputs in)
        :scale(in.scale) {
        Algebra a(&sm.algebra());
        validation::parameters values;
        for (const auto& [name,x]:symbolic::bindings(sm,in)) values[name]=x;
        auto get=[&](Id id) {
            const auto x=validation::evaluate_scalar(a,id,values);
            if (x.imag()!=0 || !std::isfinite(x.real()))
                throw std::invalid_argument("Expected finite real masses and couplings");
            return x.real();
        };
        base=pair_detail::weak_inputs(sm,beam,field,a,0.L,get);
        paths=pair_detail::weak_cycles(sm,beam,field,a,base,get);
    }
};
weak_box_pair::weak_box_pair(const model& sm,const std::string& beam,const std::string& field,
                             ew_inputs in):p(std::make_shared<data>(sm,beam,field,in)) {}

namespace {
unsigned spin_index(std::array<int,4> h) {
    unsigned index=0;
    for (int sign:h) {
        if (sign!=1 && sign!=-1) throw std::invalid_argument("Expected twice-helicities +1 or -1");
        index=2*index+(sign>0);
    }
    return index;
}

ct_value moment(const pair_tensor& t,int i,int j,R w) {
    const auto& m=i<0?t.metric:i==0?t.scalar:j==0?t.vector[i-1]:t.tensor[i-1][j-1];
    if (std::abs(m.double_pole)>0)
        throw std::runtime_error("Unexpected double pole in massive weak product");
    return {{},loop*w*m.uv,loop*w*m.ir,loop*w*m.finite};
}
}
weak_box_result::spin weak_box_result::helicity(std::array<int,4> h) const {
    return amplitudes[spin_index(h)];
}
weak_product_result::spin weak_product_result::helicity(std::array<int,4> h) const {
    return amplitudes[spin_index(h)];
}

weak_box_result weak_box_pair::evaluate(R s,R cosine) const {
    auto k=p->base;
    k.s=s;
    pair_detail::require_weak_region(k);
    if (!(std::abs(cosine)<1)) throw std::invalid_argument("Require an interior polar cosine");
    using spin=pair_detail::virtual_spin<R>;
    const spin kin(k,cosine,{-1,-1,-1,-1});
    // All helicities share the scalar moments, including the longitudinal
    // parts. Preserve the full complex values until the interference.
    std::vector<pair_tensor> integrals;
    integrals.reserve(p->paths.size());
    for (const auto& c:p->paths) {
        integrals.push_back(c.integral(kin,0,[&](std::vector<R> q,std::vector<R> m) {
            return pair_integrals(q,m,p->scale);
        }));
    }
    weak_box_result result{};
    for (unsigned i=0;i<16;++i) {
        if (!pair_detail::active_weak_spin(k,i)) continue;
        std::array<int,4> h;
        for (unsigned j=0;j<4;++j) h[j]=(i&(8>>j))?1:-1;
        const spin state(k,cosine,h);
        auto& out=result.amplitudes[i];
        out.born=state.vertices().tree;
        for (unsigned l=0;l<p->paths.size();++l) {
            const auto& c=p->paths[l];
            auto& sum=c.charged?out.charged:out.neutral;
            const auto& t=integrals[l];
            c.sew(state,[&](int x,int y,R w) {
                sum=sum+moment(t,x,y,w);
            });
        }
        out.loop=out.neutral+out.charged;
        result.born+=k.weight*out.born*out.born;
        const auto collect=[&](ct_value& total,const ct_value& v) {
            if (!(std::isfinite(std::abs(v.finite)) && std::abs(v.uv)+std::abs(v.ir)<1.e-10L))
                throw std::runtime_error("Nonfinite or singular weak four-link product");
            const R factor=2*k.weight*out.born;
            total.uv+=factor*v.uv.real();
            total.ir+=factor*v.ir.real();
            total.finite+=factor*v.finite.real();
        };
        collect(result.neutral,out.neutral);
        collect(result.charged,out.charged);
    }
    result.loop=result.neutral+result.charged;
    return result;
}

weak_product_result weak_box_pair::products(R s,R cosine) const {
    const auto projected=evaluate(s,cosine);
    weak_product_result result{};
    result.born=projected.born;
    auto k=p->base;
    k.s=s;
    using spin=pair_detail::virtual_spin<R>;
    using terms=weak_product_terms;
    const spin kin(k,cosine,{-1,-1,-1,-1});
    std::vector<std::array<pair_tensor,3>> tensors(p->paths.size());
    for (unsigned j=0;j<p->paths.size();++j) {
        const auto& c=p->paths[j];
        if (c.links[0].scalar && c.links[1].scalar) continue;
        for (unsigned mask=1;mask<=3;++mask)
            tensors[j][mask-1]=c.integral(kin,mask,[&](std::vector<R> q,std::vector<R> m) {
                return pair_integrals(q,m,p->scale);
            });
    }
    constexpr auto pieces=std::array{&terms::upper,&terms::lower,&terms::both};
    for (unsigned i=0;i<16;++i) {
        if (!pair_detail::active_weak_spin(k,i)) continue;
        std::array<int,4> h;
        for (unsigned j=0;j<4;++j) h[j]=(i&(8>>j))?1:-1;
        const spin state(k,cosine,h);
        auto& out=result.amplitudes[i];
        const auto& box=projected.amplitudes[i];
        out.born=box.born;
        out.neutral.four=box.neutral;
        out.charged.four=box.charged;
        for (unsigned j=0;j<p->paths.size();++j) {
            const auto& c=p->paths[j];
            auto& sector=c.charged?out.charged:out.neutral;
            for (unsigned mask=1;mask<=3;++mask) {
                auto& v=sector.*pieces[mask-1];
                c.restore(state,mask,[&](int x,int y,R w) {
                    v=v+moment(tensors[j][mask-1],x,y,w);
                });
            }
        }
        const R weight=2*k.weight*out.born;
        for (auto member:{&terms::four,&terms::upper,&terms::lower,&terms::both}) {
            const auto& n=out.neutral.*member;
            const auto& w=out.charged.*member;
            for (const auto& z:{n,w})
                if (!std::isfinite(std::abs(z.finite)+std::abs(z.uv)) || !(std::abs(z.ir)<1.e-10L))
                    throw std::runtime_error("Nonfinite or IR singular massive weak product");
            out.loop.*member=n+w;
            result.neutral.*member=result.neutral.*member+weight*n;
            result.charged.*member=result.charged.*member+weight*w;
            result.loop.*member=result.loop.*member+weight*(n+w);
        }
        for (auto* v:{&out.neutral,&out.charged,&out.loop})
            v->total=v->four+v->upper+v->lower+v->both;
    }
    for (auto* v:{&result.neutral,&result.charged,&result.loop})
        v->total=v->four+v->upper+v->lower+v->both;
    return result;
}
} // namespace hepcat::sm_loop
