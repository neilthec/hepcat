#include "sm_pair_weak_vertex.hpp"
#include "sm_pair_weak_inputs.hpp"
#include "sm_pair_weak_vertex_kernel.hpp"
#include "sm_pair_integrals.hpp"

namespace hepcat::sm_loop {
namespace {
using R=long double;
using spin=pair_detail::virtual_spin<R>;
using path=pair_detail::vertex_path<R>;
using terms=weak_vertex_terms;
constexpr auto parts=std::array{&terms::projected,&terms::first,&terms::second,&terms::both};
const R norm=1/(16*std::acos(-1.L)*std::acos(-1.L));

// Either single cancellation gives the same invariants, although the
// momentum chord and the spinor factors are different.
struct moments {
    pair_tensor triangle,bubble;
    pair_laurent tadpole;
    moments(const path& p,R s,R scale) {
        const R e=p.external*p.external,u=p.mass*p.mass,w=p.boson2;
        triangle=pair_integrals({e,s,e},{w,u,u},scale);
        bubble=pair_integrals({e},{w,u},scale);
        tadpole.uv=w;
        tadpole.finite=w*(1+std::log(scale*scale/w));
    }
    ct_value get(unsigned mask,int i,int j,R factor) const {
        const auto& t=mask?bubble:triangle;
        const auto& m=mask==3?tadpole:i<0?t.metric:i==0?t.scalar:
                      j==0?t.vector[i-1]:t.tensor[i-1][j-1];
        if (std::abs(m.double_pole)>0)
            throw std::runtime_error("Unexpected double pole in weak vertex");
        const R weight=norm*factor;
        return {{},weight*m.uv,weight*m.ir,weight*m.finite};
    }
};
}

struct weak_vertex_pair::data {
    two_mass_parameters<R> base;
    std::vector<path> paths;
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
        paths=pair_detail::vertex_paths<R>(sm,beam,field,a,get);
    }
};
weak_vertex_pair::weak_vertex_pair(const model& sm,const std::string& beam,
         const std::string& field,ew_inputs in):p(std::make_shared<data>(sm,beam,field,in)) {}

weak_vertex_result::spin weak_vertex_result::helicity(std::array<int,4> h) const {
    unsigned index=0;
    for (int sign:h) {
        if (sign!=1 && sign!=-1) throw std::invalid_argument("Expected twice-helicities +1 or -1");
        index=2*index+(sign>0);
    }
    return amplitudes[index];
}

weak_vertex_result weak_vertex_pair::evaluate(R s,R cosine) const {
    auto k=p->base;
    k.s=s;
    pair_detail::require_weak_region(k);
    if (!(std::abs(cosine)<1)) throw std::invalid_argument("Require an interior polar cosine");
    weak_vertex_result result{};
    std::vector<moments> tensors;
    tensors.reserve(p->paths.size());
    for (const auto& c:p->paths) tensors.emplace_back(c,s,p->scale);
    for (unsigned i=0;i<16;++i) {
        if (!pair_detail::active_weak_spin(k,i)) continue;
        std::array<int,4> h;
        for (unsigned j=0;j<4;++j) h[j]=(i&(8>>j))?1:-1;
        const spin v(k,cosine,h);
        auto& out=result.amplitudes[i];
        out.born=v.vertices().tree;
        for (unsigned j=0;j<p->paths.size();++j) {
            const auto& c=p->paths[j];
            auto& line=c.incident?out.incident:out.outgoing;
            auto& sector=c.charged?out.charged:out.neutral;
            auto& side=c.incident?out.initial:out.final;
            auto& channel=c.charged?side.charged:side.neutral;
            const R local=norm*c.sew(v,[&](unsigned mask,int x,int y,R w) {
                const auto z=tensors[j].get(mask,x,y,w);
                const auto member=parts[mask];
                channel.*member=channel.*member+z;
                line.*member=line.*member+z;
                sector.*member=sector.*member+z;
                out.loop.*member=out.loop.*member+z;
            });
            for (auto* group:{&channel,&line,&sector,&out.loop}) group->rational.finite+=local;
        }
        for (auto* t:{&out.initial.neutral,&out.initial.charged,&out.final.neutral,&out.final.charged}) {
            t->total=t->projected+t->first+t->second+t->both;
            t->continued=t->total+t->rational;
        }
        result.born+=k.weight*out.born*out.born;
        auto collect=[&](terms& sum,terms& line) {
            line.total=line.projected+line.first+line.second+line.both;
            line.continued=line.total+line.rational;
            for (auto key:{parts[0],parts[1],parts[2],parts[3],&terms::total,
                          &terms::rational,&terms::continued}) {
                const auto& z=line.*key;
                if (!std::isfinite(std::abs(z.uv)+std::abs(z.finite)) || !(std::abs(z.ir)<1.e-10L))
                    throw std::runtime_error("Nonfinite or IR singular massive weak vertex");
                sum.*key=sum.*key+(2*k.weight*out.born)*z;
            }
        };
        collect(result.incident,out.incident);
        collect(result.outgoing,out.outgoing);
        collect(result.neutral,out.neutral);
        collect(result.charged,out.charged);
        collect(result.loop,out.loop);
    }
    return result;
}
} // namespace hepcat::sm_loop
