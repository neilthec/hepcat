#include "sm_neutral_pair.hpp"
#include "sm_tensor_event.hpp"
#include "sm_pair_virtual_spin.hpp"
#include "sm_pair_vertex.hpp"
#include "sm_symbolic_inputs.hpp"

namespace hepcat::sm_loop {
namespace {
using R=long double;
const std::string& neutral_beam(const model& sm,const std::string& beam) {
    if (sm.is_feynman() || sm.has_sewing_flags() || sm.particle(beam).mass!="0")
        throw std::invalid_argument("Expected an elementary model and a neutral lepton beam");
    return beam;
}
}

neutral_pair_result::spin neutral_pair_result::helicity(std::array<int,4> h) const {
    unsigned key=0;
    for (int i:h) {
        if (i!=1 && i!=-1) throw std::invalid_argument("Expected twice-helicities +1 or -1");
        key=2*key+(i>0);
    }
    return amplitudes[key];
}

neutral_pair::neutral_pair(const model& sm,const std::string& beam,const std::string& field,ew_inputs in)
    :weak(sm,neutral_beam(sm,beam),field,in) {
    const auto& name=sm.particle(field).mass;
    final_mass=name=="0"?0:symbolic::bindings(sm,in).at(name);
}

neutral_pair_result neutral_pair::evaluate(R s,R cosine) const {
    const auto k=weak.kinematics(s);
    const auto w=weak.evaluate(s,cosine);
    const auto v=k.m==0?pair_vertex{}:evaluate_pair_vertex(k.m,s,weak.scale());
    const R pi=std::acos(-1.L),factor=k.final_charge*k.final_charge/(16*pi*pi);
    neutral_pair_result result{};
    for (unsigned j=0;j<4;++j) {
        if (k.m==0 && j!=1) continue;
        auto& out=result.amplitudes[4+j];
        const auto& data=w.amplitudes[4+j];
        out.born=data.born;
        out.weak=data.loop;
        if (k.m!=0) {
            const std::array<int,4> h{-1,1,j&2?1:-1,j&1?1:-1};
            const auto p=pair_detail::virtual_spin<R>(k,cosine,h).vertices();
            unsigned index=0;
            for (const auto* f:{&v.vector,&v.axial,&v.momentum,&v.scalar,&v.pseudoscalar}) {
                if (std::abs(f->double_pole)>0)
                    throw std::runtime_error("Unexpected double pole on the massive line");
                const R x=factor*p.second[index++];
                out.photonic.uv+=x*f->uv;
                out.photonic.ir+=x*f->single_pole;
                out.photonic.finite+=x*f->finite;
            }
        }
        out.loop=out.weak+out.photonic;
        if (!(std::abs(out.loop.uv)<1.e-10L && std::isfinite(std::abs(out.loop.finite)+std::abs(out.loop.ir))))
            throw std::runtime_error("Uncanceled UV pole or nonfinite neutral-beam amplitude");
        const R weight=k.weight*out.born;
        result.born+=weight*out.born;
        result.virt=result.virt+(2*weight)*out.loop;
    }
    return result;
}

struct neutral_transfer::data {
    const model& sm;
    ew_inputs in;
    R threshold2;
    struct projection {
        moment_detail::prepared_tensor born,ew,strong;
        explicit projection(const neutral_transfer_expression& x)
            :born(x.born),ew(x.loop),strong(x.gluon) {}
    };
    std::vector<projection> spins;
    data(const model& sm,const std::string& beam,const std::string& field,ew_inputs in)
        :sm(sm),in(in) {
        const auto& lepton=sm.particle(beam);
        const int h=lepton.name==beam?-1:1;
        const bool chiral=lepton.mass=="0";
        for (int a:{-1,1}) for (int b:{-1,1}) for (int c:{-1,1}) for (int d:{-1,1}) {
            if (chiral && (a!=h || c!=h)) continue;
            spins.emplace_back(sew_neutral_transfer(sm,beam,field,{a,b,c,d}));
        }
        const auto parameters=symbolic::bindings(sm,in);
        const R n=chiral?0:parameters.at(lepton.mass);
        const R m=parameters.at(sm.particle(field).mass);
        if (!(m>0 && (chiral || n>0))) throw std::invalid_argument("Invalid elastic masses");
        threshold2=(n+m)*(n+m);
    }
};

neutral_transfer::neutral_transfer(const model& sm,const std::string& beam,const std::string& field,
                                   ew_inputs in)
    :p(std::make_shared<data>(sm,beam,field,in)) {}

neutral_transfer_result neutral_transfer::evaluate(R s,R z) const {
    if (!(s>p->threshold2 && std::isfinite(s) && std::abs(z)<1))
        throw std::invalid_argument("Expected open elastic scattering and interior angle");
    moment_detail::tensor_event event(p->sm,p->in,s,z,model_alpha_s(p->sm));
    neutral_transfer_result out{};
    out.amplitudes.resize(p->spins.size());
    const R average=p->spins.size()==4?.5L:.25L;
    for (unsigned i=0;i<p->spins.size();++i) {
        const auto& spin=p->spins[i];
        const auto b=event.evaluate(spin.born);
        auto& v=out.amplitudes[i];
        v.born=b.finite.real();
        v.ew=event.evaluate(spin.ew);
        v.strong=event.evaluate(spin.strong);
        if (!(std::abs(b.finite.imag())<1.e-12L &&
              std::abs(v.ew.uv)+std::abs(v.strong.uv)<1.e-10L &&
              std::isfinite(std::abs(b.finite)+std::abs(v.ew.finite)+std::abs(v.strong.finite)
                            +std::abs(v.ew.ir)+std::abs(v.strong.ir))))
            throw std::runtime_error("Nonfinite transfer or uncanceled UV pole");
        // The initial color average cancels the final color sum.
        out.born+=average*v.born*v.born;
        out.ew=out.ew+(2*average*v.born)*v.ew;
        out.strong=out.strong+(2*average*v.born)*v.strong;
    }
    return out;
}
} // namespace hepcat::sm_loop
