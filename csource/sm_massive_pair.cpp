#include "sm_charged_pair.hpp"
#include "sm_neutral_exchange.hpp"
#include "sm_pair_integrals.hpp"
#include "sm_pair_spin.hpp"
#include "sm_symbolic_inputs.hpp"
#include "loop_integral.hpp"
#include "loop_sewing.hpp"

#include <cmath>
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
using R=long double;
using C=std::complex<R>;
using spin=pair_detail::spin<R>;
const R pi=std::acos(-1.L);
void require(bool ok,const char* reason) {
    if (!ok) throw std::invalid_argument(reason);
}
unsigned index(int beam,int h,int j){return 4*beam+2*(h>0)+(j>0);}
}

massive_pair_result::end massive_pair_result::helicity(std::array<int,4> h) const {
    for (int i:h) require(i==1 || i==-1,"Fermion helicities must be +1 or -1");
    if (h[0]==h[1]) return {};
    return channels[index(h[0]>0,h[2],h[3])];
}

namespace {
struct kinematics {
    const massive_pair_formula& f;
    const model& sm;
    R s,root,m,k,velocity,colors;
    ew_inputs in;
    std::array<neutral_result,2> first;
    std::array<massive_current_result,2> second;
    std::array<R,2> den;
    std::array<std::array<ct_value,2>,2> insertion;
    validation::parameters values;
    struct cycle {
        bool crossed;
        R U,V,mu;
        struct coupling {int beam,i,j; R weight;};
        std::vector<coupling> weights;
        pair_tensor B,C3;
    };
    std::vector<cycle> cycles;

    R mass(const std::string& field) const {
        const auto& name=sm.particle(field).mass;
        return name=="0"?0:values.at(name).real();
    }
    kinematics(const massive_pair_formula& expr,const model& mod,R transfer,ew_inputs inputs,massive_current_options options={})
        :f(expr),sm(mod),s(transfer),in(inputs) {
        for (const auto& [name,x]:symbolic::bindings(sm,in)) values[name]=x;
        for (const auto& name:f.light) require(mass(name)==0,"The incident line must be massless");
        m=mass(f.field);
        require(m>0 && std::isfinite(s) && s>4*m*m && s!=in.mz*in.mz,
                "Require positive final mass and open phase space away from the Z pole");
        root=std::sqrt(s);
        k=std::sqrt(s/4-m*m);
        velocity=2*k/root;
        colors=std::abs(sm.particle(f.field).color);
        den={1/s,1/(s-in.mz*in.mz)};
        const electroweak pairs(sm,in);
        for (int a:{0,1}) {
            first[a]=evaluate_neutral_exchange(f.incident[a],sm,s,in,options.charge_at_mz);
            second[a]=evaluate_massive_exchange(f.final[a],sm,s,in,options);
            for(int b:{0,1}) {
                const auto type=a!=b?ew_channel::az:a?ew_channel::zz:ew_channel::aa;
                insertion[a][b]=ct_value::variation(pairs.renormalized(type,s).value);
            }
        }
        Algebra ar;
        for (const auto& row:f.cycles) {
            const R u=mass(row.first),v=mass(row.second),mu=mass(row.partner);
            cycle x{row.crossed,u*u,v*v,mu,{},{},{}};
            for (const auto& w:row.weights) {
                const auto weight=validation::evaluate_scalar(ar,validation_detail::import_expression(ar,w.factor),values);
                require(weight.imag()==0,"Real chiral couplings required");
                x.weights.push_back({w.beam,w.in,w.out,weight.real()/(16*pi*pi)});
            }
            if (u || v) {
                x.B=pair_integrals({s},{x.U,x.V},in.scale);
                x.C3=pair_integrals({s,m*m,m*m},{x.U,x.V,mu*mu},in.scale);
            }
            cycles.push_back(std::move(x));
        }
    }
    R neutral_weight() const {
        const auto& z=first[1].left;
        require(first[0].left.weak.tree==C{} && first[0].right.weak.tree==C{},"Charged beams need initial radiation");
        return 2*s*std::norm(z.weak.tree)*den[1]*den[1];
    }
    massive_pair_result at(R cosine) const {
        require(std::abs(cosine)<1,"An interior polar cosine is required");
        const R cs=std::sqrt((1+cosine)/2),sn=std::sqrt((1-cosine)/2),large=std::sqrt(root/2+k);
        std::vector<pair_tensor> D;
        for (const auto& x:cycles) {
            const R d=m*m-s/2+(x.crossed?1:-1)*root*k*cosine;
            D.push_back(pair_integrals({0,0,m*m,m*m,s,d},{x.U,0,x.V,x.mu*x.mu},in.scale));
        }
        massive_pair_result out{};
        for (int beam:{0,1}) for (int h:{-1,1}) for (int j:{-1,1}) {
            spin pol(root,m,k,cs,sn,large,m/large,beam,h,j);
            auto& z=out.channels[index(beam,h,j)];
            C tree{};
            std::array<ct_value,2> lower{};
            for (int a:{0,1}) {
                for (int i:{0,1}) {
                    const auto& part=i?second[a].right:second[a].left;
                    lower[a]=lower[a]+pol.current(i)*part.primary+pol.momentum(i)*part.momentum;
                }
            }
            for (int a:{0,1}) {
                const auto& part=beam?first[a].right:first[a].left;
                ct_value upper=part.weak;
                upper.ir+=part.photon_single;
                upper.finite+=part.photon_finite;
                const auto x=den[a]*upper*lower[a];
                tree+=x.tree;
                z.vertices=z.vertices+x;
                z.pole2+=den[a]*part.photon_double*lower[a].tree;
                for(int b:{0,1}) z.exchange=z.exchange-
                    (den[a]*den[b]*upper.tree*lower[b].tree)*insertion[a][b];
            }
            z.vertices.tree=0;
            for (unsigned c=0;c<cycles.size();++c) {
                const auto& x=cycles[c];
                for (const auto& w:x.weights) if (beam==w.beam) {
                    auto sink=[&](int n,int a,int b,R y) {
                        if (!y) return;
                        const auto& t=n==4?D[c]:n==3?x.C3:x.B;
                        const auto& v=a<0?t.metric:a&&b?t.tensor[a-1][b-1]:
                                      a||b?t.vector[a+b-1]:t.scalar;
                        const R weight=y*w.weight;
                        z.boxes=z.boxes+weight*ct_value{{},v.uv,v.ir,v.finite};
                        z.pole2+=weight*v.double_pole;
                    };
                    pol.sew(w.i,w.j,x.crossed,x.mu,x.U?1/x.U:0,x.V?1/x.V:0,x.U!=0,x.V!=0,sink);
                }
            }
            z.coefficient=ct_value(tree)+z.vertices+z.exchange+z.boxes;
            z.born=colors*std::norm(tree);
            const auto test=2*colors*std::conj(tree);
            z.double_pole=(test*z.pole2).real();
            z.single_pole=(test*z.coefficient.ir).real();
            z.finite=(test*z.coefficient.finite).real();
            out.born+=z.born;
            out.double_pole+=z.double_pole;
            out.single_pole+=z.single_pole;
            out.finite+=z.finite;
        }
        return out;
    }
};
}
massive_pair_result evaluate_massive_pair(const massive_pair_formula& f,const model& sm,
                                           R s,R cosine,ew_inputs in,massive_current_options options) {
    return kinematics(f,sm,s,in,options).at(cosine);
}

void pair_detail::charged_virtual(charged_pair_rate& out,const massive_pair_formula& f,
                                  const model& sm,R s,ew_inputs in,const charged_pair_options& opt) {
    kinematics k(f,sm,s,in,opt.current);
    R born=0;
    for (const auto& [x,w]:loop_sewing::integral::unit_rule(opt.order)) {
        const auto z=k.at(2*x-1);
        const R weight=k.velocity*w/(64*pi*s);
        born+=weight*z.born;
        out.virt.double_pole+=weight*z.double_pole;
        out.virt.single_pole+=weight*z.single_pole;
        out.virt.finite+=weight*z.finite;
    }
    out.born_error=std::abs(out.born-born);
}

four_fermion_rate integrate_massive_pair(const massive_pair_formula& f,const model& sm,
                                         R s,ew_inputs in,unsigned order,massive_current_options options) {
    require(order>=4,"At least four integration points required");
    kinematics k(f,sm,s,in,options);
    const R beam=k.neutral_weight();
    const auto radiative=evaluate_massive_photon_at(*f.final[1].photon,sm,s,in,options.cutoff_fraction);
    const R factor=k.velocity*beam/(16*pi*s);
    four_fermion_rate out{};
    out.born=factor*radiative.born;
    out.real={0,factor*radiative.real.single_pole,factor*radiative.real.finite};
    R born=0;
    for (const auto& [x,w]:loop_sewing::integral::unit_rule(order)) {
        const auto z=k.at(2*x-1);
        const R weight=k.velocity*w/(16*pi*s);
        born+=weight*z.born;
        out.virt.double_pole+=weight*z.double_pole;
        out.virt.single_pole+=weight*z.single_pole;
        out.virt.finite+=weight*z.finite;
    }
    out.born_error=std::abs(out.born-born);
    out.inclusive=out.born+out.virt.finite+out.real.finite;
    return out;
}

namespace {
// No virtual matrix elements or integral library calls enter a real point.
struct real_input {
    using matrix=pair_detail::dyad<C>;
    R m,beam,electric,left,right,colors;
    real_input(const massive_pair_formula& f,const model& sm,R s,ew_inputs in) {
        validation::parameters par;
        for (const auto& [name,v]:symbolic::bindings(sm,in)) par[name]=v;
        Algebra a;
        auto get=[&](const amp_expression& e) {
            return validation::evaluate_scalar(a,validation_detail::import_expression(a,e),par).real();
        };
        const auto& z=f.final[1];
        m=get(z.photon.value().vertex.mass);
        require(m>0 && std::isfinite(s) && s>4*m*m && s!=in.mz*in.mz,
                "Require open pair phase space away from the Z pole");
        require(get(f.incident[0].left.tree)==0 && get(f.incident[0].right.tree)==0 &&
                get(f.incident[1].right.tree)==0,"Need neutral incoming leptons");
        beam=get(f.incident[1].left.tree)/(s-in.mz*in.mz);
        electric=get(f.final[0].left.tree);
        left=get(z.left.tree);
        right=get(z.right.tree);
        colors=std::abs(sm.particle(f.field).color);
    }

    R angular(R s,R x,R y,R z,R phi) const {
        require(std::abs(z)<=1 && std::isfinite(phi) && x>0 && y>0 &&
                x+y<=s-4*m*m,"Nonphysical radiation inputs");
        const R root=std::sqrt(s),omega=(x+y)/(2*root);
        // In the photon frame k has only a single nonzero entry.
        // The transverse momentum follows directly from det(Q)=m².
        const R minus=x/(2*omega),other=y/(2*omega);
        const R pt2=(s-x-y)*minus*other/s-m*m;
        require(pt2>=-1.e-13L*s,"Radiative point outside the Dalitz region");
        const R pt=std::sqrt(std::max(R(0),pt2));
        const matrix Q{(m*m+pt*pt)/minus,pt,pt,minus};
        const matrix B{(m*m+pt*pt)/other,-pt,-pt,other};
        const matrix k{2*omega,0,0,0},unit{1,0,0,1};
        const C I{0,1};
        const matrix ex{0,1,1,0},ey{0,-I,I,0},ez{1,0,0,-1};
        const auto radial=std::cos(phi)*ex+std::sin(phi)*ey;
        const auto azimuth=(-std::sin(phi))*ex+std::cos(phi)*ey;
        const auto A=(-root)*(z*radial-std::sqrt(1-z*z)*ez-I*azimuth);
        // Square roots of the massive momenta sum over the two spin
        // columns. They satisfy sqrt(Q) sqrt(adj Q) = m exactly.
        auto column=[&](matrix p,int i){
            return (C(1)/std::sqrt(p.a+p.d+2*m))*(p.at(1-i)+m*unit);
        };
        R result=0;
        for (int pol:{0,1}) {
            const auto X=pol?ey:ex;
            matrix sum{};
            for(int i:{0,1}) {
                const auto emit=(pol?0:-2*pt)*unit+X.at(i)*k.at(1-i);
                const auto absorb=(pol?0:-2*pt)*unit-k.at(1-i)*X.at(i);
                const auto value=(1/x)*(emit*A.at(i))+(1/y)*(A.at(i)*absorb);
                sum=sum+(i?-right:left)*(column(Q,i)*value*column(B,i));
            }
            result+=std::norm(sum.a)+std::norm(sum.b)+std::norm(sum.c)+std::norm(sum.d);
        }
        return result*colors*beam*beam*electric*electric;
    }
};
} // namespace

R massive_pair_radiation(const massive_pair_formula& f,const model& sm,
                         R s,ew_inputs in,R x,R y) {
    const auto beam=real_input(f,sm,s,in).beam;
    return 2*s*beam*beam*radiative_square_at(*f.final[1].photon,sm,s,in,x,y);
}

R massive_pair_radiation(const massive_pair_formula& f,const model& sm,
                         R s,ew_inputs in,R x,R y,R z,R phi) {
    return real_input(f,sm,s,in).angular(s,x,y,z,phi);
}
} // namespace hepcat::sm_loop
