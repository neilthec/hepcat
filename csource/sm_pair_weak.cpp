#include "sm_pair_nlo.hpp"
#include "sm_scalar_vectors.hpp"
#include "sm_pair_weak_inputs.hpp"
#include "sm_triangle.hpp"
#include "sm_pair_dressing.hpp"
#include "sm_moment_evaluator.hpp"
#include "sm_tensor_event.hpp"
#include "sm_spin_integral.hpp"
#include "sm_symbolic_inputs.hpp"
#include "sm_pair_integrals.hpp"
#include "sm_contracted_moments.hpp"
#include <algorithm>
#include <cmath>

namespace hepcat::sm_loop {
namespace {
using R=long double;
using V=ct_value;
using Ch=ew_channel;
using namespace pair_detail;

R open_scale(const ew_inputs& in) {
    const R m=std::max({in.mz,in.mh,*std::max_element(in.masses.begin(),in.masses.end())});
    return 9*m*m;
}
end_shift<V> shifts(const fermion_loop& f,const std::string& name) {
    const auto z=f.on_shell(name,fermion_sector::weak);
    return {V::variation(z.left),V::variation(z.right),V::variation(z.mass)};
}
}
struct weak_pair::data {
    two_mass_evaluator base;
    closed_pair closed;
    weak_box_pair box;
    weak_vertex_pair fv;
    boson_vertex_pair bv;
    electroweak ew;
    ew_constants ct;
    end_shift<V> initial,final;
    data(const model& sm,const std::string& beam,const std::string& field,ew_inputs in)
        :base(pair_detail::weak_base(sm,beam,field,open_scale(in),in)),
         closed(sm,beam,field,in),box(sm,beam,field,in),fv(sm,beam,field,in),
         bv(sm,beam,field,in),ew(sm,in),ct(ew.on_shell(ew_sector::bosons)) {
        const fermion_loop f(sm,in);
        initial=shifts(f,beam);
        final=shifts(f,field);
    }
    regular_dressing<V> factors(R s) const {
        const auto& in=ew.inputs();
        const R c=in.mw/in.mz,tw=std::sqrt((1-c)*(1+c))/c;
        auto value=[&](Ch ch){return ew.vector_coefficients(ch,s,ew_sector::bosons);};
        auto d=[](ew_term t){return V::variation(t);};
        const auto zz=value(Ch::zz);
        const auto h=ew.self_energy(Ch::hh,s,ew_sector::bosons);
        return regular<V>(s,base.mz2,base.mh2,tw,d(ct.charge),d(ct.sine),d(ct.cosine),
            d(ct.vev),d(ct.mz2),d(value(Ch::aa).dyad),d(value(Ch::az).dyad),
            d(zz.transverse),d(zz.dyad),d(h.transverse.value)-d(ct.mh2));
    }
};

weak_pair::weak_pair(const model& sm,const std::string& beam,const std::string& field,ew_inputs in)
    :p(std::make_shared<data>(sm,beam,field,in)) {}
const closed_pair& weak_pair::closed() const {return p->closed;}
const weak_box_pair& weak_pair::boxes() const {return p->box;}
const weak_vertex_pair& weak_pair::fermion_vertices() const {return p->fv;}
const boson_vertex_pair& weak_pair::boson_vertices() const {return p->bv;}

weak_pair_result::spin weak_pair_result::helicity(std::array<int,4> h) const {
    unsigned j=0;
    for (int sign:h) {
        if (sign!=1 && sign!=-1) throw std::invalid_argument("Expected twice-helicities +1 or -1");
        j=2*j+(sign>0);
    }
    return amplitudes[j];
}

R weak_pair::scale() const {return p->ew.inputs().scale;}
two_mass_evaluator weak_pair::kinematics(R s) const {
    auto k=p->base;
    k.s=s;
    require_weak_region(k);
    return k;
}

weak_pair_result weak_pair::evaluate(R s,R cosine) const {
    const auto k=kinematics(s);
    if (!(std::abs(cosine)<1)) throw std::invalid_argument("Require an interior polar cosine");
    const auto c=p->factors(s);
    const auto matter=p->closed.evaluate(s,cosine);
    const auto box=p->box.products(s,cosine);
    const auto fv=p->fv.evaluate(s,cosine);
    const auto bv=p->bv.evaluate(s,cosine);
    weak_pair_result result{};
    using part=weak_pair_result::spin;
    for (unsigned i=0;i<16;++i) {
        if (!pair_detail::active_weak_spin(k,i)) continue;
        std::array<int,4> h;
        for (unsigned j=0;j<4;++j) h[j]=i&(8>>j)?1:-1;
        const virtual_spin<R> state(k,cosine,h);
        auto& v=result.amplitudes[i];
        v.born=matter.amplitudes[i].born;
        v.closed=matter.amplitudes[i].loop;
        v.boxes=box.amplitudes[i].loop.total;
        v.fermion_vertex=fv.amplitudes[i].loop.continued;
        v.boson_vertex=bv.amplitudes[i].loop.continued;
        v.bosonic=c.total(state.vertices());
        v.external=external_ends(state,p->initial,p->final);
        v.loop=v.bosonic+v.external+v.fermion_vertex+v.boson_vertex+v.boxes+v.closed;
        // Check each complex amplitude before spin sums. Keep the raw
        // remainder even when it lies within numerical precision.
        R size=0;
        for (const V& part:{v.bosonic,v.external,v.fermion_vertex,v.boson_vertex,v.boxes,v.closed})
            size+=std::abs(part.uv);
        if (!(std::isfinite(v.born) && std::isfinite(std::abs(v.loop.finite)) &&
              std::abs(v.loop.uv)+std::abs(v.loop.ir)<=1.e-10L*std::max(1.L,size)))
            throw std::runtime_error("Nonfinite or uncanceled pole in a weak pair helicity");
        result.born+=k.weight*v.born*v.born;
        for (auto member:{&part::bosonic,&part::external,&part::fermion_vertex,&part::boson_vertex,
                         &part::boxes,&part::closed,&part::loop})
            result.*member=result.*member+(2*k.weight*v.born)*(v.*member);
    }
    return result;
}

ct_value evaluate_pair_weak(const amp_expression& formula,const model& sm,ew_inputs in,R s,R z) {
    return evaluate_pair_nlo_expression(formula,sm,in,s,z);
}

struct moment_detail::prepared_tensor::source {
    Algebra algebra;
    Id root;
    explicit source(const amp_expression& f):root(validation_detail::import_expression(algebra,f)) {}
};
moment_detail::prepared_tensor::prepared_tensor(const amp_expression& f):p(std::make_shared<source>(f)) {}
const Algebra& moment_detail::prepared_tensor::algebra() const {return p->algebra;}
Id moment_detail::prepared_tensor::root() const {return p->root;}

static moment_detail::tensor_laurent evaluate_tensor_laurent(const moment_detail::prepared_tensor& formula,
                                          const model& sm,ew_inputs in,
                                          R s,R z,const std::map<std::string,ew_term>& shifts,
                                          std::optional<R> alpha_s={},
                                          moment_detail::tensor_tables* event=nullptr,
                                          const std::map<std::string,R>& inputs={}) {
    if (!(s>0 && std::isfinite(s) && std::abs(z)<=1) || sm.is_feynman() || sm.has_sewing_flags())
        throw std::invalid_argument("Expected a positive transfer, physical cosine and elementary model");
    Algebra a(&formula.algebra());
    const auto root=formula.root();
    validation::parameters pars;
    const auto values=alpha_s?symbolic::bindings(sm,in,*alpha_s):symbolic::bindings(sm,in);
    for (const auto& [key,x]:values) pars[key]=x;
    pars["LoopS"]=s;
    pars["LoopCosTheta"]=z;
    pars["Pi"]=std::acos(-1.L);
    moment_detail::evaluate reader{a,pars,s,in.scale*in.scale,{},{}};
    moment_detail::tensor_tables local;
    auto& tables=event?*event:local;
    auto& cache=tables.low;
    auto& higher=tables.higher;
    auto& triangles=tables.triangles;
    reader.projection=[&](const std::vector<Id>& args) {
        return moment_detail::spin_projection(reader)(args);
    };
    for (const auto& [name,value]:inputs) {
        if (name.compare(0,9,"LoopInput")!=0 || name.size()==9 || !std::isfinite(value) ||
            name.find_first_not_of("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789",9)!=name.npos ||
            pars.count(name) || shifts.count(name))
            throw std::invalid_argument("Expected a distinct finite LoopInput coefficient");
        pars[name]=value;
        reader.cache[a.atom(name)]={value};
    }
    for (auto& [name,k]:shifts) reader.cache[a.atom(name)]={k.finite,k.uv,k.ir,0,true};
    reader.tensor=[&](const std::string& head,const std::vector<R>& args) {
        if (head=="LoopPairJ0" || head=="LoopPairJLog" ||
            head=="LoopPairMassLog" || head=="LoopPairLog") {
            if (args.size()!=2 || !(args[0]>0))
                throw std::invalid_argument("Expected a mass and invariant in the photon vertex");
            const R m=args[0],q=args[1],log=2*std::log(in.scale/m);
            // A mass logarithm carries no momentum. In particular a
            // spectator at q=4 m^2 must not trigger a triangle threshold.
            if (head=="LoopPairMassLog") return moment_detail::term{log};
            auto [it,fresh]=triangles.try_emplace(std::make_pair(m,q));
            if (fresh) it->second=soft_current_triangle(m*m,m*m,q,in.scale);
            const auto& t=it->second;
            // These are individual Laurent coefficients. The pole of
            // this vertex is explicit in the symbolic expression.
            const V::number x=head=="LoopPairJ0"?2.L*t[0]:head=="LoopPairJLog"?2.L*t[1]:
                log+2.L+(q-4*m*m)*t[0];
            return moment_detail::term{x};
        }
        if (head=="LoopPairMoment") {
            if (args.size()<4) throw std::invalid_argument("Missing contracted moment indices");
            for (unsigned i=0;i<4;++i)
                if (!(args[i]>=0 && args[i]<=7 && args[i]==std::floor(args[i])))
                    throw std::invalid_argument("Invalid contracted moment index");
            const unsigned n=args[0],traces=args[2],linear=args[3];
            const auto& plan=dyad_moments::projector(n,traces,linear);
            const unsigned split=4+n*(n-1)/2,end=split+n;
            if (args[1]>1 || args.size()!=end+linear*(2*n+linear-3)/2)
                throw std::invalid_argument("Malformed contracted tensor");
            auto lookup=[&](const std::vector<R>& inv,const std::vector<R>& m,
                            unsigned rank)->const pair_moments& {
                auto key=inv;
                key.insert(key.end(),m.begin(),m.end());
                auto& table=higher[key];
                if (table.rank<rank) table=tensor_moments(inv,m,in.scale,rank);
                return table;
            };
            V::number ir2{};
            const auto x=dyad_moments::contract(lookup,{args.begin()+4,args.begin()+split},
                {args.begin()+split,args.begin()+end},std::max(2u,plan.degree),args[1]==0,
                traces,linear,{args.begin()+end,args.end()},&ir2);
            return moment_detail::term{x.finite,x.uv,x.ir,0,true,ir2};
        }
        const int n=head=="LoopPairB"?2:head=="LoopPairC"?3:4;
        const int offset=int(args.size())-n*(n+1)/2;
        const int split=offset+n*(n-1)/2;
        if (offset<2 || offset>8) throw std::invalid_argument("Malformed tensor rank");
        std::vector<R> key(args.begin()+offset,args.end());
        const auto& c=[&]() -> const pair_laurent& {
            // At a collinear end keep one table for all contractions,
            // including the scalar. These massive box moments are regular.
            const bool endpoint=n==4 && std::abs(z)==1 && args[split]>0 &&
                std::all_of(args.begin()+split,args.end(),[&](R m){return m==args[split];});
            if (offset>2 || endpoint) {
                pair_indices index{};
                int i=0;
                while (i+1<offset && args[i]==-1 && args[i+1]==-1) {
                    i+=2;
                    ++index[0];
                }
                for (;i<offset;++i) {
                    if (offset==2 && args[i]==0) continue;
                    if (!(args[i]>=1 && args[i]<n && args[i]==std::floor(args[i])))
                        throw std::invalid_argument("Malformed symmetric tensor index");
                    ++index[unsigned(args[i])];
                }
                auto& t=higher[key];
                const unsigned rank=endpoint?std::max(4u,unsigned(offset)):unsigned(offset);
                if (t.rank<rank)
                    t=tensor_moments({args.begin()+offset,args.begin()+split},
                                     {args.begin()+split,args.end()},in.scale,rank);
                return t.at(index);
            }
            if (args[0]<-1 || args[0]>=n || args[1]<-1 || args[1]>=n ||
                args[0]!=std::floor(args[0]) || args[1]!=std::floor(args[1]) ||
                ((args[0]<0)!=(args[1]<0)) || (args[0]==0 && args[1]!=0))
                throw std::invalid_argument("Malformed tensor moment");
            const int i=int(args[0]),j=int(args[1]);
            auto [it,fresh]=cache.try_emplace(key);
            if (fresh) it->second=pair_integrals({args.begin()+offset,args.begin()+split},
                                                {args.begin()+split,args.end()},in.scale);
            const auto& t=it->second;
            return i<0?t.metric:i==0?t.scalar:j==0?t.vector.at(i-1):t.tensor.at(i-1).at(j-1);
        }();
        return moment_detail::term{c.finite,c.uv,c.ir,0,true,c.double_pole};
    };
    const auto v=reader.get(root);
    if (!std::isfinite(std::abs(v.finite)+std::abs(v.uv)+std::abs(v.ir)+std::abs(v.ir2)))
        throw std::domain_error("Nonfinite pair expression");
    return {v.uv,v.ir2,v.ir,v.finite};
}

moment_detail::tensor_laurent moment_detail::tensor_event::evaluate_laurent(const prepared_tensor& f,
        const std::map<std::string,ew_term>& shifts,const std::map<std::string,R>& inputs) {
    return evaluate_tensor_laurent(f,sm,in,s,z,shifts,alpha_s,&tables,inputs);
}
moment_detail::tensor_laurent moment_detail::tensor_event::evaluate_laurent(const amp_expression& f,
        const std::map<std::string,ew_term>& shifts,const std::map<std::string,R>& inputs) {
    return evaluate_laurent(prepared_tensor(f),shifts,inputs);
}

static ct_value evaluate_tensor_expression(const moment_detail::prepared_tensor& formula,
                                          const model& sm,ew_inputs in,
                                          R s,R z,const std::map<std::string,ew_term>& shifts,
                                          std::optional<R> alpha_s={},
                                          moment_detail::tensor_tables* event=nullptr,
                                          const std::map<std::string,R>& inputs={}) {
    const auto v=evaluate_tensor_laurent(formula,sm,in,s,z,shifts,alpha_s,event,inputs);
    if (v.ir2!=V::number{}) throw std::domain_error("Use evaluate_laurent for double poles");
    return {{},v.uv,v.ir,v.finite};
}

static ct_value evaluate_tensor_expression(const amp_expression& formula,const model& sm,ew_inputs in,
                                          R s,R z,const std::map<std::string,ew_term>& shifts,
                                          std::optional<R> alpha_s={},
                                          moment_detail::tensor_tables* event=nullptr) {
    return evaluate_tensor_expression(moment_detail::prepared_tensor(formula),sm,in,s,z,shifts,alpha_s,event);
}

ct_value moment_detail::tensor_event::evaluate(const prepared_tensor& f,
        const std::map<std::string,ew_term>& shifts,const std::map<std::string,R>& inputs) {
    return evaluate_tensor_expression(f,sm,in,s,z,shifts,alpha_s,&tables,inputs);
}

ct_value evaluate_pair_nlo_expression(const amp_expression& formula,const model& sm,ew_inputs in,R s,R z) {
    return evaluate_tensor_expression(formula,sm,in,s,z,{});
}

ct_value evaluate_pair_nlo_expression(const amp_expression& formula,const model& sm,ew_inputs in,
                                      R s,R z,R alpha_s) {
    return evaluate_tensor_expression(formula,sm,in,s,z,{},alpha_s);
}

ct_value moment_detail::tensor_event::evaluate(const amp_expression& formula) {
    return evaluate_tensor_expression(formula,sm,in,s,z,{},alpha_s,&tables);
}

ct_value moment_detail::tensor_event::evaluate(const amp_expression& formula,
        const std::map<std::string,ew_term>& shifts) {
    return evaluate_tensor_expression(formula,sm,in,s,z,shifts,alpha_s,&tables);
}

static std::map<std::string,ew_term> three_pole_shifts(const model& sm,ew_inputs in,ew_sector sector) {
    const auto sub=electroweak(sm,in).on_shell(sector);
    return {
        {"DeltaWeak",sub.weak},{"DeltaCosine",sub.cosine},{"DeltaAZ",sub.az},
        {"DeltaEOverE",sub.charge},{"DeltaAA",sub.aa},{"DeltaZA",sub.za},
        {"DeltaZh",sub.hh},{"DeltaWW",sub.ww},{"DeltaZZ",sub.zz},{"DeltaV",sub.vev},
        {"DeltaMZ2",sub.mz2},{"DeltaMW2",sub.mw2}};
}

static_vector_result evaluate_static_vector(const static_vector_formula& f,const model& sm,ew_inputs in) {
    const auto shifts=three_pole_shifts(sm,in,f.sector);
    auto result=[&](const amp_expression& x) {
        return evaluate_tensor_expression(x,sm,in,in.mw*in.mw,0,shifts);
    };
    return {result(f.f1),result(f.f2),result(f.f3),result(f.dipole),result(f.quadrupole)};
}

template<class Formula>
static scalar_vector_result evaluate_three_poles(const Formula& f,const model& sm,ew_inputs in,R s) {
    const auto shifts=three_pole_shifts(sm,in,f.sector);
    const auto result=[&](const amp_expression& x) {
        return evaluate_tensor_expression(x,sm,in,s,0,shifts);
    };
    const auto born=result(f.tree);
    scalar_vector_result r;
    r.proper=result(f.proper);
    r.shift=result(f.shift);
    r.total=result(f.loop);
    r.total.tree=born.finite;
    return r;
}
scalar_vector_result evaluate_scalar_vectors(const scalar_vector_formula& f,const model& sm,ew_inputs in) {
    return evaluate_three_poles(f,sm,in,in.mh*in.mh);
}
scalar_vector_result evaluate_vector_triplet(const vector_triplet_formula& f,const model& sm,ew_inputs in) {
    return evaluate_three_poles(f,sm,in,in.mz*in.mz);
}
} // namespace hepcat::sm_loop
