#include "sm_loop_products.hpp"
#include "sm_loop_spin.hpp"
#include "sm_weak_sewing.hpp"
#include "higgs_zgamma_fermion.hpp"
#include "higgs_top.hpp"
#include <algorithm>
#include <limits>
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
namespace integral=loop_sewing::integral;
using namespace loop_sewing;
using R=integral::real;
using C=integral::complex;
using P=integral::polynomial;
using V=loop_dyad;
constexpr R pi=3.141592653589793238462643383279502884L;
void require(bool ok,const std::string& why) {
    if (!ok) throw std::invalid_argument(why);
}
R sq(R x) { return x*x; }
bool finite(C z) { return std::isfinite(z.real()) && std::isfinite(z.imag()); }
bool supported_boson(const std::string& name) {
    return name=="h" || name=="Z" || name=="W+" || name=="A.+" || name=="G.+";
}
V plus(V a,const V& b) {
    for (unsigned i=0;i<4;++i) a[i]+=b[i];
    return a;
}

struct input_data {
    const model& sm;
    const ew_inputs& in;
    R e,gz,v,strong;
    std::map<std::string,R> masses;
    vacuum_parameters weak;
    input_data(const model& m,const ew_inputs& p,R alpha_s):sm(m),in(p),
            weak{p.scale,p.alpha,0,p.mz,p.mw} {
        e=std::sqrt(4*pi*in.alpha);
        const R cw=in.mw/in.mz,sw=std::sqrt((1-cw)*(1+cw));
        gz=e*cw/sw;
        strong=std::sqrt(4*pi*alpha_s);
        v=2*in.mw*sw/e;
        const char* charged[]={"t","b","c","s","u","d","e","m","l"};
        for (unsigned i=0;i<9;++i) masses[charged[i]]=in.masses[i];
        masses["h"]=in.mh; masses["W+"]=in.mw; masses["Z"]=in.mz;
        for (const auto& f:m.particles()) if (f.mass=="0") masses[f.name]=0;
    }
    C imaginary() const { return {0,1}; }
    R mass(const std::string& name) const { return masses.at(sm.particle(name).name); }
    R scalar(unsigned n) const { return 3*sq(in.mh)/(n==3?v:sq(v)); }
    std::pair<R,R> coupling(const model_particle& a,const model_particle& b,
                            const std::string& end) const {
        if (end=="W+" || end=="W-")
            return {e*sewing_detail::left_vertex(sm,a,b,end,weak),0};
        require(a.name==b.name,"Incompatible neutral fermion ends");
        if (end=="h") {
            R y=mass(a.name)/v;
            return {y,y};
        }
        if (end=="Z" && a.mass=="0")
            return {e*sewing_detail::left_vertex(sm,a,b,end,weak),0};
        if (sm.particle(end).name=="G.+") {
            const R g=strong*minimal_vector_charge(sm,a.name,true);
            return {g,g};
        }
        const auto n=neutral_current(sm,a.name,in.mz,in.mw);
        if (end=="Z") return {e*(n.vector_charge+n.axial_charge),e*(n.vector_charge-n.axial_charge)};
        require(sm.particle(end).name=="A.+","Unsupported neutral interaction");
        return {e*n.charge,e*n.charge};
    }
};

using spin=spin_products<input_data,boson_end,R,P,V>;
using word=spin::word;
using position=spin::position;

V group_momentum(const std::vector<boson_end>& legs,mask leaves) {
    V p{};
    for (;leaves;leaves&=leaves-1) p=plus(p,legs[__builtin_ctzll(leaves)].p);
    return p;
}
} // namespace

boson_loops::boson_loops(const model& m,ew_inputs p,R strong)
    : sm(m),generate(m),input(p),alpha_s(strong) {
    require(strong>0 && std::isfinite(strong),"Invalid strong coupling");
    // Also validate the normalization of the elementary scalar and vector
    // spin products and both open orders of the local photon pairing.
    (void)electroweak(sm,input);
}

product_result boson_loops::proper(const std::vector<boson_end>& legs,product_options opt) const {
    return evaluate(legs,opt,false);
}

product_result boson_loops::evaluate(const std::vector<boson_end>& legs,product_options opt,
                                     bool attached) const {
    require(opt.sector>=ew_sector::bosons && opt.sector<=ew_sector::full,"Invalid EW sector");
    if (!opt.circulating.empty()) {
        const auto& f=sm.particle(opt.circulating);
        require(f.name==opt.circulating && (f.spin2==1 || supported_boson(f.name)),
                "Use the canonical name of a supported circulating particle");
        require(f.name!="G.+","Internal gluon spin and color sums are not implemented");
        require(opt.sector==ew_sector::full || (opt.sector==ew_sector::fermions)==(f.spin2==1),
                "Circulating species is outside the selected sector");
    }
    const input_data d(sm,input,alpha_s);
    species fields;
    unsigned gluons=0;
    R scale=1;
    V total{};
    for (const auto& e:legs) {
        const auto& f=sm.particle(e.field);
        require(supported_boson(f.name),"Unsupported external spin product for "+e.field);
        require(std::all_of(e.p.begin(),e.p.end(),finite),"Nonfinite external momentum");
        // Open dyads may be off shell, longitudinal or Ward probes.
        if (f.spin2==2) {
            require(std::all_of(e.polarization.begin(),e.polarization.end(),finite),
                    "Nonfinite external polarization");
            require(e.polarization!=V{},"Missing polarization for "+e.field);
        }
        if (f.name=="G.+") ++gluons;
        fields.push_back(e.field);
        total=plus(total,e.p);
        for (auto z:e.p) scale+=std::abs(z);
    }
    require(gluons<=2,"Only the single-trace coefficient for two gluons is supported");
    for (auto z:total) require(std::abs(z)<256*std::numeric_limits<R>::epsilon()*scale,
                              "External momenta must sum to zero");
    product_result out;
    options choice;
    choice.proper_only=!attached;
    generate.for_each_configuration(fields,[&](const configuration& term) {
        if ((opt.sector==ew_sector::fermions && !term.loop.closed_fermion) ||
            (opt.sector==ew_sector::bosons && term.loop.closed_fermion)) return true;
        const auto& cs=term.loop.corners;
        if (!opt.circulating.empty() && std::any_of(cs.begin(),cs.end(),[&](const auto& c) {
            return sm.particle(c.next).name!=opt.circulating;
        })) return true;
        for (const auto& c:cs)
            require(sm.particle(c.next).name!="G.+",
                    "Internal gluon spin and color sums are not implemented");
        C factor=R(term.sign())/(16*pi*pi*term.loop.symmetry_divisor);
        std::map<mask,boson_end> trees;
        for (auto it=term.branches.rbegin(); it!=term.branches.rend();++it) {
            const auto& [root,j]=*it;
            require(root->field=="h","Unsupported composite branch");
            const auto p=group_momentum(legs,root->leaves);
            const auto den=integral::inner(p,p)-sq(input.mh);
            require(den!=C{},"Singular tree pole");
            factor*=d.scalar(1+j->children.size())/den;
            trees.emplace(root->leaves,boson_end{"h",p,{}});
        }
        std::vector<position> path;
        std::vector<integral::link> links;
        const corner* previous=&cs.back();
        word before=word::moving({});
        for (const auto& c:cs) {
            const auto shift=group_momentum(legs,c.shift);
            links.push_back({shift,d.mass(c.next)});
            position pos{previous->next,c.next,before,word::moving(shift),{}};
            for (auto* arm:c.attachment.children)
                pos.ends.push_back(arm->terms.empty()?&legs.at(__builtin_ctzll(arm->leaves)):
                                                     &trees.at(arm->leaves));
            before=pos.after;
            path.push_back(std::move(pos));
            previous=&c;
        }
        const P numerator=term.loop.closed_fermion?spin::matter(d,path):spin::bosons(d,path);
        if (numerator.terms.empty()) return true;
        const integral::settings settings{input.scale,opt.order,opt.deformation,opt.max_samples};
        integral::moment_integral integral(links,factor*numerator,settings);
        out.loop+=integral.evaluate();
        ++out.products;
        return true;
    },choice);
    return out;
}

boson_loops::higgs_result boson_loops::higgs(const std::vector<V>& momenta,product_options opt) const {
    require(momenta.size()>=3 && momenta.size()<=64,"A connected Higgs tree needs at least three ends");
    require(opt.circulating.empty(),"On-shell subtractions require a complete sector");
    std::vector<boson_end> legs;
    for (const auto& p:momenta) {
        // The residue factors in the connected product assume on-shell
        // external particles. A proper product can use off-shell dyads.
        const R h=sq(input.mh);
        R scale=h;
        for (auto x:p) scale+=std::norm(x);
        require(std::isfinite(scale) && std::abs(integral::inner(p,p)-h)<=1e-10L*scale,
                "Connected Higgs products require finite on-shell momenta");
        legs.push_back({"h",p,{}});
    }
    const auto bare=evaluate(legs,opt,true);
    const auto ew=electroweak(sm,input).on_shell(opt.sector);
    sm_counterterms::matter fermions;
    for (const auto& f:sm.particles()) if (f.spin2==1) fermions[f.name]={};
    const sm_counterterms counter(sm,input,ew,alpha_s,{},fermions);
    const auto three=counter.scalar_potential(3),four=counter.scalar_potential(4);
    // Fix the last external end and collect trees on the rest. Splitting by
    // the first unused label avoids permuting identical scalar branches.
    const auto all=~mask{} >> (65-momenta.size());
    std::map<mask,ct_value> cache;
    auto tree=[&](auto& self,mask set) -> ct_value {
        if (!(set & (set-1))) return 1;
        const auto it=cache.find(set);
        if (it!=cache.end()) return it->second;
        ct_value product;
        auto split=[&](auto& parts,mask left,int n,ct_value weight) -> void {
            if (n==1) {
                product=product+weight*self(self,left);
                return;
            }
            for (mask rest=left^(left&-left); rest; rest=(rest-1)&left) {
                if (rest & (left&-left)) continue;
                if (__builtin_popcountll(rest)<n-1) continue;
                parts(parts,rest,n-1,weight*self(self,left^rest));
            }
        };
        split(split,set,2,three);
        split(split,set,3,four);
        if (set!=all) {
            const auto p=group_momentum(legs,set);
            product=-product*counter.pole(integral::inner(p,p),"h");
        }
        return cache[set]=product;
    };
    const auto variation=counter.insert(sm_counterterms::fields(legs.size(),{"h"}),
                                       [&](const auto&){return tree(tree,all);});
    ct_value combined=variation;
    combined.uv+=bare.loop.uv;
    combined.finite+=bare.loop.finite;
    return {bare,variation,combined};
}

} // namespace hepcat::sm_loop
