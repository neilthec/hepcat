#pragma once
#include "gluon_virtual.hpp"
#include "massive_subtraction.hpp"
#include "sm_boson_pair_event.hpp"

// One or two incoming gluons and two massive quark legs. Either quark
// may be crossed into the beam. The two cut variables are the
// CM gluon fraction x=2E5/Q and the direction of leg 3 in the 34 frame.
namespace hepcat::sm_loop::massive_ir {

// Initial-state convolution needs the Born term at a lower invariant.
// Retain only the prepared tree tensors, with all color orders coherent.
class gluon_beam_tree {
    const model& sm;
    ew_inputs in;
    boson_pair_detail::process mode;
    std::vector<moment_detail::prepared_tensor> tree;
    R threshold,alpha_s;
public:
    explicit gluon_beam_tree(const model& m)
        :sm(m),in(model_ew_inputs(sm)),mode(gluon_quark_detail::order(sm,hc_key,hc_field)),
         threshold(boson_pair_detail::threshold(sm,in,mode)),alpha_s(model_alpha_s(sm)) {
        for (const auto& a:gluon_quark_detail::all_spins(sm,hc_key,hc_field))
            tree.emplace_back(a.tree);
    }
    R operator()(R s,R z) const {
        gluon_quark_result p;
        if (mode.transfer)
            p.beam_states=3*8*2*boson_pair_detail::polarizations(mode.first).size();
        boson_pair_detail::evaluate_event(sm,in,mode,threshold,alpha_s,s,z,in.scale,
            [&](const auto& slot,auto phase,auto& event,const auto&,const auto& args) {
                auto& colors=p.linear[slot];
                for (const auto& t:tree)
                    colors.emplace_back().tree=phase*event.evaluate(t,{},args).finite;
            });
        return p.sum().tree.real();
    }
};

// Lightlike-timelike eikonal integral with a CM energy cut. Set n^0=1
// for the incoming direction and u=p/m for the massive leg. Combine the
// two denominators along u+r n with exp(2t)=1+2r u.n. Subtract the
// infinite-rapidity asymptote analytically before integrating the slope
// in epsilon. Writing h=t-log(u.n), cosh Y=(exp h + K exp(-h))/2
// leaves an exponentially decreasing integrand Y coth Y - h.
inline R mixed_slope(const leg& p,R H) {
    const auto K=std::max(1.L,2*(p.e/p.mass)*std::exp(-H)-std::exp(-2*H));
    const R width=22+.5L*std::log(K)+H;
    static const auto nodes=loop_sewing::integral::unit_rule(24);
    const unsigned intervals=1+unsigned(width/3);
    R integral=0;
    for (unsigned j=0;j<intervals;++j) for(auto [x,w]:nodes) {
        const R h=-H+width*(j+x)/intervals;
        const R y=std::acosh(std::max(1.L,(std::exp(h)+K*std::exp(-h))/2));
        integral+=w*(1+cusp(y)-h)*width/intervals;
    }
    return integral;
}

class gluon_beam {
    const born_point& b;
    const gluon_beam_tree& tree;
    std::array<dipole,6> terms{};
    std::array<bool,2> beam{};
    std::array<unsigned,2> quarks{};
    R born;
    static const gluon_beam_tree& prepared(const model& sm) {
        // One compiled callback fixes the model and incident channel.
        static const gluon_beam_tree t(sm);
        return t;
    }
    R density(direction n) const {
        R f=1;
        for (unsigned i:quarks) {
            const auto& a=b.p[i];
            f+=a.k/(a.rapidity()*a.projection(n));
        }
        return f/3;
    }
    // At fixed x, subtract the soft collinear limit once from the full
    // splitting kernel. The reduced flux is 1/z times the original one.
public:
    R collinear(R x) const {
        const auto Q=b.c.roots,q=Q*std::sqrt(1-x);
        const R recoil=(momentum(q,b.p[2].mass,b.p[3].mass)/q)/(b.p[2].k/Q);
        const auto a=2*b.p[beam[0]?0:1].e/Q;
        const R z=1-x/a;
        const auto B=tree(square(q),b.p[2].n[2]);
        return 3*b.c.alpha_s/pi*((1+square(1-z)*(1+1/square(z)))*recoil*B-born);
    }
private:
    direction draw(unsigned axis,R h,R phi) const {
        const auto& a=b.p[axis];
        const auto t=axis==0?2*h:a.lower()/a.k*std::expm1(2*a.rapidity()*h);
        const auto s=std::sqrt(std::max(0.L,t*(2-t)));
        const auto x=s*std::cos(phi),y=s*std::sin(phi);
        return {(1-t)*a.n[0]+x*a.n[2],y,(1-t)*a.n[2]-x*a.n[0]};
    }
public:
    integrated sum{};
    R double_pole=0;

    gluon_beam(const model& sm,const born_point& k,const host_virtual& v)
        :b(k),tree(prepared(sm)),beam{hc_key[0]=='G',std::string(hc_key).back()=='G'},born(v.born) {
        const R L=std::log(2*k.c.cut/k.c.scale);
        const bool transfer=std::string(hc_key).find('_')!=std::string::npos;
        quarks={transfer?1u:2u,3u};
        if (!(beam[0] || beam[1]) || !(k.p[quarks[0]].mass>0 && k.p[quarks[1]].mass>0)
            || (transfer && (!beam[0] || beam[1])))
            throw std::invalid_argument("Expected incoming gluons and two massive quark legs");
        unsigned index=0;
        for (unsigned i=0;i<4;++i) for (unsigned j=i+1;j<4;++j,++index) {
            const R weight=-k.c.alpha_s*v.color[index]/pi;
            if (weight==0) continue;
            const auto& a=k.p[i];const auto& d=k.p[j];
            const R prod=a.e*d.projection(a.n)+a.lower()*d.k*dot(a.n,d.n);
            terms[index]={i,j,prod,weight};
            if (a.mass>0 && d.mass>0) {
                const auto t=soft(a,d,prod,L);
                sum.pole+=weight*t.pole;
                sum.finite+=weight*t.finite;
            } else if (d.mass>0) {
                const auto H=std::log(d.projection(a.n)/d.mass);
                double_pole+=weight/2;
                sum.pole+=weight*(.5L-L-H);
                sum.finite+=weight*(square(L+H)-L+1+cusp(d.rapidity())-
                                     2*mixed_slope(d,H)+pi*pi/12);
            } else {
                double_pole+=weight;
                sum.pole-=weight*2*L;
                sum.finite+=weight*(2*L*L-pi*pi/6);
            }
        }
        // Soft endpoint of the MSbar plus distribution. The factorization
        // and renormalization scales coincide. Quarks are all massive.
        for (unsigned i=0;i<2;++i) if (beam[i]) {
            if (!(k.p[i].mass==0 && k.c.cut<k.p[i].e))
                throw std::invalid_argument("The radiation cut must be below the gluon beam energy");
            sum.pole+=k.c.alpha_s/(2*pi)*born*(5.5L+6*std::log(k.c.cut/k.p[i].e));
        }
        if (!(std::abs(v.qcd_single+sum.pole)+std::abs(v.qcd_double+double_pole)<1.e-7L*born))
            throw std::runtime_error("Massless-beam QCD pole cancellation failed");
    }
    R local(direction n) const {
        R w=0;
        for (const auto& t:terms) if (t.weight) {
            const auto& a=b.p[t.a];const auto& d=b.p[t.b];
            const auto x=a.projection(n),y=d.projection(n);
            w+=t.weight*(2*t.product/(x*y)-square(a.mass/x)-square(d.mass/y));
        }
        return w;
    }

    // Subtract the azimuth-averaged initial splitting function locally.
    // Four rotations cancel spin correlations and terms odd in transverse
    // momentum. Symmetrize the sampling density with exactly those rotations.
    template<class Real>
    R remainder(unsigned n,std::uint64_t seed,Real real) const {
        if (!n) throw std::invalid_argument("Missing gluon samples");
        std::mt19937_64 rng(seed);
        const auto u=[&] {return std::generate_canonical<R,48>(rng);};
        const R shift=u(),a=u(),c=u();
        R integral=0;
        for (unsigned j=0;j<n;++j) {
            R w=std::fmod(shift+(j+.5L)/n,1.L);
            if (w==0) w=std::numeric_limits<R>::epsilon();
            const R h=std::fmod(a+j*.75487766624669276005L,1.L);
            const R phi=2*pi*std::fmod(c+j*.56984029099805326591L,1.L);
            const R energy=w*b.c.cut;
            const auto delta=collinear(2*energy/b.c.roots);
            // In the collinear limit kT^2=(2E5)^2 y, y=(1-cos)/2.
            // After MSbar subtraction the finite term is log(4 E5^2/mu_F^2).
            R value=(beam[0]+beam[1])*delta*2*std::log(2*energy/b.c.scale);
            for (unsigned i:{0u,quarks[0],quarks[1]}) {
                auto v=draw(i,h,phi);
                R total=0,d=0;
                for (int r=0;r<4;++r) {
                    R lab[5][4];
                    const auto jac=b.recoil(energy,v,lab);
                    const auto q=jac*square(energy/(2*pi))*real(lab);
                    if (!(std::isfinite(q) && q>=0)) throw std::runtime_error("Invalid gluon radiation");
                    total+=q-local(v);
                    for (unsigned l=0;l<2;++l) if (beam[l])
                        total-=delta*2*b.p[l].e/b.p[l].projection(v);
                    d+=density(v);
                    v={-v[1],v[0],v[2]};
                }
                value+=total/(3*d);
            }
            integral+=value/w;
        }
        return integral/n;
    }
};
} // namespace hepcat::sm_loop::massive_ir
