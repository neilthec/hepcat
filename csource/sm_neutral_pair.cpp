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
    R mass2;
    struct projection {
        moment_detail::prepared_tensor born,ew,strong;
        explicit projection(const neutral_transfer_expression& x)
            :born(x.born),ew(x.loop),strong(x.gluon) {}
    };
    std::vector<projection> spins;
    data(const model& sm,const std::string& beam,const std::string& field,ew_inputs in)
        :sm(sm),in(in) {
        const int h=sm.particle(beam).name==beam?-1:1;
        for (int i:{-1,1}) for (int j:{-1,1})
            spins.emplace_back(sew_neutral_transfer(sm,beam,field,{h,i,h,j}));
        const R m=symbolic::bindings(sm,in).at(sm.particle(field).mass);
        if (!(m>0)) throw std::invalid_argument("Expected a massive partner");
        mass2=m*m;
    }
};

neutral_transfer::neutral_transfer(const model& sm,const std::string& beam,const std::string& field,
                                   ew_inputs in)
    :p(std::make_shared<data>(sm,beam,field,in)) {}

neutral_transfer_result neutral_transfer::evaluate(R s,R z) const {
    if (!(s>p->mass2 && std::isfinite(s) && std::abs(z)<1))
        throw std::invalid_argument("Expected open elastic scattering and interior angle");
    moment_detail::tensor_event event(p->sm,p->in,s,z,model_alpha_s(p->sm));
    neutral_transfer_result out{};
    for (unsigned i=0;i<4;++i) {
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
        // The factor two in the interference cancels the spin average.
        out.born+=v.born*v.born/2;
        out.ew=out.ew+v.born*v.ew;
        out.strong=out.strong+v.born*v.strong;
    }
    return out;
}
} // namespace hepcat::sm_loop
