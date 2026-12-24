#include "sm_quark_pair.hpp"
#include "sm_fermion_symbolic.hpp"
#include "sm_pair_charged_spin.hpp"
#include "sm_semileptonic_inputs.hpp"
#include "sm_gluon_coupling.hpp"
#include "sm_gluon_cut.hpp"
#include "sm_pair_ordered_spin.hpp"
#include "sm_pair_partner_transfer.hpp"
#include "sm_pair_weak_transfer.hpp"
#include "sm_pair_dressing.hpp"
#include "sm_pair_vertex_projection.hpp"
#include "sm_pair_weak_vertex_kernel.hpp"

namespace hepcat::sm_loop {
namespace {
using S=photon_detail::scalar;
using color=quark_color<S>;
using terms=quark_pair_terms<S,S>;
using namespace pair_detail;

struct quark_sewing {
    Algebra& a;
    const model& sm;
    S pi,unit,g,cf,ca2;
    S get(Id id) const {return {a,id};}
    S read(const amp_expression& x) const {return get(validation_detail::import_expression(a,x));}
    S fraction(int n,int d) const {return get(a.exact(mpq_class(n,d)));}
    quark_sewing(Algebra& a,const model& sm):a(a),sm(sm),
        pi(get(a.atom("Pi"))),unit(1/(16*pi*pi)),g(get(gluon_detail::strong_coupling(sm,a))),
        cf(fraction(4,3)),ca2(fraction(3,2)) {}

    // Complete the dyad carrying the adjoint insertion. The massless
    // chords are r and r+k, the quark chord is r-p. Write t for the
    // parameter of r-p. After shifting, r=t p-y k+l. In the transverse
    // product with a spectator X, the orbital term has 2(r.X) times
    // [D m S+(2-D)V(p-r)]. The antisymmetric pairing gives -8mt(p.X)S
    // and [2 s (1-t)+8m^2 t]V(X), by X adj(Y)+Y adj(X)=2 X.Y.
    // The metric moment closes the two l slots before taking D to 4.
    S adjoint(S m,S s,const std::array<S,5>& v) const {
        const auto u=(m*m).get(a);
        auto c=[&](int i,int j){
            return get(a.call("LoopPairC",{a.integer(i),a.integer(j),
                u,u,s.get(a),a.integer(0),u,a.integer(0)}));
        };
        // The first chord is -p, hence C_1 integrates -t.
        const auto d=get(a.atom("D"));
        const auto current=2*s*(c(0,0)+c(1,0))-8*m*m*c(1,0)+2*(d-2)*c(-1,-1);
        const auto scalar=2*m*(2*c(1,0)+(d-2)*c(1,1));
        return v[0]*current+v[2]*scalar;
    }

    // The physical color two-point insertion has sign -Pi. Its UV
    // subtraction keeps exactly the same active flavors as the cut.
    S inverse(S m,S s) const {
        const auto gluons=sew_gluon_two(sm);
        auto id=read(gluons.total).get(a);
        if (s.get(a)!=a.atom("LoopS")) {
            std::map<Id,Id> memo{{a.atom("LoopS"),s.get(a)}};
            auto change=[&](auto& self,Id i)->Id {
                if (const auto it=memo.find(i);it!=memo.end()) return it->second;
                auto n=a.node(i);
                if (n.args.empty() || n.head=="ModelParameter") return i;
                for (auto& k:n.args) k=self(self,k);
                return memo[i]=a.call(n.head,n.args);
            };
            id=change(change,id);
        }
        int flavors=0;
        for (const auto& f:sm.particles()) if (f.color==3 && f.spin2==1) ++flavors;
        const auto u=(m*m).get(a);
        // A pure MS-bar UV pole, with a nonzero dummy mass to
        // distinguish it from the infrared pole of a scaleless moment.
        const auto uv=get(a.call("LoopB0",{a.integer(0),u,u}))
                     -get(a.call("LoopPairMassLog",{m.get(a),s.get(a)}));
        return -get(id)+fraction(2*flavors-33,3)*unit*g*g*uv;
    }

    // An electroweak insertion leaves the color flow on the quark.
    // In particular, a charged transition couples the adjoint current
    // to the partner quark. No adjoint end exists on the W.
    S weak_current(const pairing& p,const ordered_spin& lines) const {
        const auto& spin=lines.spin;
        const S s=lines.k.s;
        auto shifts=[&](const std::string& name) {
            const auto x=sew_fermion(sm,name,fermion_sector::weak);
            return end_shift<S>{read(x.left_ct),read(x.right_ct),read(x.mass_ct)};
        };
        S sum;
        for (auto path:vertex_paths<S>(sm,p.beam,p.field,a,[&](Id i){return get(i);})) {
            path.z={}; path.yukawa={}; path.photon={g,g};
            const auto e=(path.external*path.external).get(a),u=(path.mass*path.mass).get(a);
            const auto w=path.boson2.get(a);
            const auto local=path.sew(spin,[&](unsigned mask,int i,int j,S x) {
                if (x==0) return;
                const auto r=a.integer(i),t=a.integer(j);
                const auto integral=mask==3?a.call("LoopTadpole",{w}):
                    mask?a.call("LoopPairB",{r,t,e,w,u}):a.call("LoopPairC",{r,t,e,s.get(a),e,w,u,u});
                sum=sum+x*get(integral);
            });
            sum=sum+local;
        }
        return unit*sum+external_ends(spin,shifts(p.beam),shifts(p.field));
    }

    // A single W spans the two lines. An additional gluon may
    // close on either line, or connect the two as an octet.
    terms current(const charged::transfer& x) const {
        constexpr auto strong=fermion_sector::qcd;
        const auto wave=x.field(x.n1,strong)+x.field(x.f1,strong)+x.field(x.n2,strong)+x.field(x.f2,strong);
        const auto ew=x.shifted()+x.vertex(true)+x.vertex(false)+x.boxes();
        const auto singlet=x.vertex(true,true)+x.vertex(false,true)+x.tree()*wave/2;
        return {{x.tree(),0},{0,0},{ew,0},{singlet,x.boxes(true)},{0,0}};
    }

    terms direct(const model_particle& u,const model_particle& d,
                 const model_particle& v,const model_particle& e,std::array<int,4> h) const {
        const S s=get(a.atom("LoopS")),z=get(a.atom("LoopCosTheta"));
        const symbolic::inputs in(sm,a);
        const S m1=get(in.mass(u.name)),m2=get(in.mass(d.name));
        const S m3=get(in.mass(v.name)),m4=get(in.mass(e.name));
        two_mass_parameters<S> k{};
        k.s=s;
        const auto state=charged::prepare(k,z,m2,m3,m4,h,m1);
        // Compute both transfers using the light-cone components
        // E + |p| and m^2/(E + |p|) to avoid an O(s) subtraction.
        const S r=state.root,initial=state.p.a;
        const S a3=(s+m3*m3-m4*m4)/(2*r)+state.kf;
        const S a4=(s+m4*m4-m3*m3)/(2*r)+state.kf;
        const S B=2*state.ki*state.kf;
        const S a2=(s-m1*m1+m2*m2)/(2*r)+state.ki;
        const S t=(m4*m4/a4-m2*m2/a2)*(m1*m1/initial-m3*m3/a3)-B*(1-z);
        const S uval=(m3*m3/a3-m2*m2/a2)*(m1*m1/initial-m4*m4/a4)-B*(1+z);
        return current(charged::transfer(sm,a,u,d,v,e,state,s,t,uval,false));
    }

    terms crossed(const model_particle& u,const model_particle& d,std::array<int,4> h) const {
        const ordered_spin pair({sm,u.name,d.name,h,true},a);
        const auto& state=pair.spin;
        auto spin=state;
        std::swap(spin.initial.left,spin.final.left);
        std::swap(spin.initial.row,spin.final.row);
        spin.L=state.p-state.Q;
        spin.Q=state.p-state.L;
        const auto s=pair.k.s,n=pair.k.beam_mass,m=pair.k.m;
        const auto B=2*state.ki*state.kf;
        const auto edge=-(n*n-m*m)*(n*n-m*m)/(s/2-m*m-n*n+B);
        const auto t=edge-B*(1-state.z),uval=edge-B*(1+state.z);
        return current(charged::transfer(sm,a,u,d,u,d,spin,t,s,uval,true));
    }

    terms neutral(const pairing& p) const {
        const auto weak=p.weak();
        const auto photon=p.photons();
        const auto born=read(weak.born);
        if (born.get(a)!=read(photon.born).get(a))
            throw std::logic_error("Inconsistent neutral color projections");
        ordered_spin lines(p,a);
        auto& k=lines.k;
        const auto& spin=lines.spin;
        const auto wa=spin.vertices();
        const S s=k.s,n=k.beam_mass,m=k.m;
        const S q1=k.beam_charge,q2=k.final_charge;
        k.final_charge=k.beam_charge=g;
        S mixed_cycles;
        color strong_cycles{};
        connections([&](connection c) {
            const auto transfer=spin.transfer(c.crossed);
            const auto u=spin.mass2(c.first),v=spin.mass2(c.second);
            const bool massless=c.first==exchange::photon && c.second==exchange::photon;
            if (massless) k.beam_charge=k.final_charge=1;
            S value;
            spin.sew(c,[&](int i,int j,S x) {
                if (x==0) return;
                const auto d=a.call("LoopPairD",{a.integer(i),a.integer(j),
                    (n*n).get(a),(n*n).get(a),(m*m).get(a),(m*m).get(a),
                    s.get(a),transfer.get(a),u.get(a), (n*n).get(a),v.get(a),(m*m).get(a)});
                value=value+x*get(d);
            });
            if (!massless) {
                mixed_cycles=mixed_cycles+unit*value;
                return;
            }
            // Both massless orderings contribute when just one
            // contraction carries color. For two adjoint contractions
            // apply the fundamental completeness relation twice.
            mixed_cycles=mixed_cycles+2*unit*value*q1*q2*g*g;
            k.beam_charge=k.final_charge=g;
            value=g*g*g*g*value;
            strong_cycles.singlet=strong_cycles.singlet+fraction(2,9)*unit*value;
            strong_cycles.octet=strong_cycles.octet+
                (c.crossed?fraction(7,6):fraction(-1,3))*unit*value;
        });
        k.final_left=k.final_right=k.beam_left=k.beam_right=get(a.integer(0));
        k.final_yukawa=k.beam_yukawa=0;
        const auto wg=spin.vertices();
        const auto form=sew_pair_vertex();
        auto line=[&](const std::array<S,5>& w,S mass) {
            return photon_detail::attach_moments(a,form,w,mass,s);
        };
        const auto x=line(wg.first_moments,n),y=line(wg.second_moments,m);
        const auto mix1=cf*unit*g*g*(line(wa.first_moments,n)+line(wa.second_moments,m));
        const auto mix8=mixed_cycles+unit*(q1*q1*x+q2*q2*y)+weak_current(p,lines);
        // The Abelian coefficient already contains the real wave
        // shift, for CF-CA/2. Supply the remaining CA/2 exactly once.
        auto residue=[&](const std::string& field) {
            return read(sew_fermion(sm,field,fermion_sector::qcd).left_ct);
        };
        const auto end=ca2*(residue(p.beam)+residue(p.field))/cf;
        const auto triangle=adjoint(n,s,wg.first)+adjoint(m,s,wg.second);
        const auto octet=strong_cycles.octet+wg.tree*(end+inverse(n,s))
            +unit*g*g*((cf-ca2)*(x+y)+ca2*triangle);
        return {{born,0},{0,wg.tree},{read(weak.loop)+read(photon.loop),0},
                {mix1,mix8},{strong_cycles.singlet,octet}};
    }
};
} // namespace

quark_pair_expression sew_quark_pair(const model& sm,const std::string& beam,const std::string& field,
                                      std::array<int,4> h,quark_channel channel) {
    const auto& f=sm.particle(beam);
    const auto& q=sm.particle(field);
    if (channel==quark_channel::weak_transfer) {
        if (sm.is_feynman() || sm.has_sewing_flags())
            throw std::invalid_argument("Expected the elementary constructive model");
        for (int sign:h) if (sign!=1 && sign!=-1)
            throw std::invalid_argument("Expected twice-helicities +1 or -1");
        const charged::weak_scattering w(sm,beam,field);
        Algebra a(&sm.algebra());
        const auto r=!w.allowed(h)?terms{}:w.project(sm,a,h,[&](const charged::transfer& x) -> terms {
            if (f.color==3 && q.color==3) return quark_sewing(a,sm).current(x);
            const auto ew=x.shifted()+x.vertex(true)+x.vertex(false)+x.boxes();
            const auto gluon=f.color==3?x.gluon(true):q.color==3?x.gluon(false):S(0);
            return {{x.tree(),0},{0,0},{ew,0},{gluon,0},{0,0}};
        });
        auto expr=[&](S x){return amp_expression(a,x.get(a),{f.mass,q.mass,w.c.mass,w.d.mass});};
        auto save=[&](color c){return quark_color<amp_expression>{expr(c.singlet),expr(c.octet)};};
        return {save(r.electroweak),save(r.strong),save(r.ew),save(r.mixed),save(r.qcd)};
    }
    const bool transfer=channel==quark_channel::transfer;
    if (sm.is_feynman() || sm.has_sewing_flags() || (!transfer && (f.name!=beam || q.name!=field)) ||
        f.color!=3 || q.color!=3 || f.spin2!=1 || q.spin2!=1 || f.mass=="0" || q.mass=="0" ||
        (channel==quark_channel::charged && beam==field))
        throw std::invalid_argument("Expected two massive quark pairs with a unique charged assignment");
    for (int sign:h) if (sign!=1 && sign!=-1)
        throw std::invalid_argument("Expected twice-helicities +1 or -1");
    Algebra a(&sm.algebra());
    const quark_sewing solver(a,sm);
    if (transfer && f.name==q.name && beam!=field)
        throw std::invalid_argument("Use the annihilation channel for a quark and its antiparticle");
    const bool current=channel==quark_channel::charged;
    const auto pair=[&](const model_particle& p) {
        return current?charged::transition(sm,p):charged::quark_doublet{p,{}};
    };
    const auto first=pair(f), last=pair(q);
    if (first.link!=last.link)
        throw std::invalid_argument("Quark currents must transfer the same charge");
    const auto& g=first.partner;
    const auto& v=last.partner;
    const pairing elastic{sm,f.name,q.name,h,true,true,field==q.name,false,
                          beam==f.name?pairing::incident::particle:pairing::incident::antiparticle};
    auto r=transfer?solver.neutral(elastic):
           current?solver.direct(f,g,q,v,h):solver.neutral({sm,beam,field,h,true});
    if (!current && has_exchange_pairing(sm,f,q)) {
        const bool same=beam==field;
        // The charged transfer reads and verifies its own orientation.
        // Either member can be the incident particle in annihilation.
        const auto x=[&]() {
            if (!transfer)
                return same?solver.neutral({sm,beam,field,h,true,true}):solver.crossed(f,q,h);
            if (same) {
                auto other=elastic;
                other.swap_daughters=true;
                return solver.neutral(other);
            }
            const ordered_spin lines(elastic,a);
            return project_partner_transfer(elastic,a,lines,[&](const auto& c) {
                return solver.current(c);
            });
        }();
        // Change delta_31 delta_24 and T^a_31 T^a_24 to the same
        // basis for this region. The W transfer includes the exchange
        // sign already. The neutral pairing needs a minus here.
        auto subtract=[&](color& y,color t) {
            const int sign=same?-1:1;
            y.singlet=y.singlet+sign*(solver.fraction(1,3)*t.singlet+solver.fraction(4,9)*t.octet);
            y.octet=y.octet+sign*(2*t.singlet-solver.fraction(1,3)*t.octet);
        };
        subtract(r.electroweak,x.electroweak);
        subtract(r.strong,x.strong);
        subtract(r.ew,x.ew);
        subtract(r.mixed,x.mixed);
        subtract(r.qcd,x.qcd);
    }
    auto expr=[&](S x){
        if (transfer) return amp_expression(a,x.get(a),{f.mass,q.mass,f.mass,q.mass});
        return amp_expression(a,x.get(a),{f.mass,g.mass,q.mass,v.mass});
    };
    auto save=[&](color c){return quark_color<amp_expression>{expr(c.singlet),expr(c.octet)};};
    return {save(r.electroweak),save(r.strong),save(r.ew),save(r.mixed),save(r.qcd)};
}
} // namespace hepcat::sm_loop
