#include "sm_pair_boson_vertex.hpp"
#include "sm_pair_weak_inputs.hpp"
#include "sm_pair_boson_vertex_kernel.hpp"
#include "sm_pair_integrals.hpp"

namespace hepcat::sm_loop {
namespace {
using R=long double;
using spin=pair_detail::virtual_spin<R>;
using path=pair_detail::boson_path<R>;
using terms=boson_vertex_terms;
const R norm=1/(16*std::acos(-1.L)*std::acos(-1.L));

// All helicities and both orientations at the same point can share
// the same invariant moments. Construct only the ones requested.
struct moments {
    R s,scale;
    std::map<std::pair<std::vector<R>,std::vector<R>>,pair_tensor> cache;
    ct_value get(const path& p,unsigned mask,int i,int j,R factor) {
        const auto& t=*p.integral(s,mask,[&](std::vector<R> inv,std::vector<R> m) {
            auto [it,first]=cache.try_emplace(std::make_pair(inv,m));
            auto& v=it->second;
            if (first) {
                if (m.size()==1) {
                    v.scalar.uv=m[0];
                    v.scalar.finite=m[0]*(1+std::log(scale*scale/m[0]));
                } else v=pair_integrals(inv,m,scale);
            }
            return &v;
        });
        const auto& x=i<0?t.metric:i==0?t.scalar:j==0?t.vector[i-1]:t.tensor[i-1][j-1];
        if (std::abs(x.double_pole)>0)
            throw std::runtime_error("Unexpected double pole in weak boson pair");
        const R w=norm*factor;
        return {{},w*x.uv,w*x.ir,w*x.finite};
    }
};
}
struct boson_vertex_pair::data {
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
        paths=pair_detail::boson_paths<R>(sm,beam,field,a,get);
    }
};
boson_vertex_pair::boson_vertex_pair(const model& sm,const std::string& beam,
         const std::string& field,ew_inputs in):p(std::make_shared<data>(sm,beam,field,in)) {}

boson_vertex_result::spin boson_vertex_result::helicity(std::array<int,4> h) const {
    unsigned index=0;
    for (int sign:h) {
        if (sign!=1 && sign!=-1) throw std::invalid_argument("Expected twice-helicities +1 or -1");
        index=2*index+(sign>0);
    }
    return amplitudes[index];
}

boson_vertex_result boson_vertex_pair::evaluate(R s,R cosine) const {
    auto k=p->base;
    k.s=s;
    pair_detail::require_weak_region(k);
    if (!(std::abs(cosine)<1)) throw std::invalid_argument("Require an interior polar cosine");
    boson_vertex_result result{};
    moments tensors{s,p->scale,{}};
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
            const R local=norm*c.sew(v,[&](bool dual,unsigned mask,int x,int y,R w) {
                const auto z=tensors.get(c,mask,x,y,w);
                const auto member=dual?&terms::projected:&terms::total;
                channel.*member=channel.*member+z;
                line.*member=line.*member+z;
                sector.*member=sector.*member+z;
                out.loop.*member=out.loop.*member+z;
            });
            for (auto* group:{&channel,&line,&sector,&out.loop}) group->rational.finite+=local;
        }
        for (auto* t:{&out.initial.neutral,&out.initial.charged,&out.final.neutral,&out.final.charged}) {
            t->continued=t->total+t->rational;
        }
        result.born+=k.weight*out.born*out.born;
        auto collect=[&](terms& sum,terms& line) {
            line.continued=line.total+line.rational;
            for (auto key:{&terms::projected,&terms::total,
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
