#pragma once
#include "sm_pair_weak_kernel.hpp"

namespace hepcat::sm_loop::pair_detail {

// Each entry is a two-spinor insertion. A mass or a scalar flips the
// choice of external spinor. A vector preserves it.
template<class T> struct vertex_path {
    using mat=dyad<T>;
    using line=external_line<T>;
    using spin=virtual_spin<T>;
    using end=chiral_end<T>;
    bool incident,charged,scalar;
    T external,mass,boson2;
    end outer,photon{},z{},yukawa{};

    // Contract the spectator once. An insertion between the two internal
    // spin sums carries either a vector or a scalar. Only the longitudinal
    // Z changes when det(r)-m^2 or det(t)-m^2 is removed at the center.
    struct center {
        mat vector[2]{},raw[2]{};
        T scalar[2]{},raw_scalar[2]{},inverse[2]{};
    };
    center exchange(const spin& v) const {
        const line& f=incident?v.final:v.initial;
        const auto& k=v.k;
        const T e=incident?k.final_charge:k.beam_charge;
        const end g=incident?end{k.final_left,k.final_right}:end{k.beam_left,k.beam_right};
        const T y=incident?k.final_yukawa:k.beam_yukawa;
        const auto d=g.divergence(f.m,f.m);
        const mat unit{1,0,0,1};
        const T spec=(d.l*f.sandwich(0,1,unit)+d.r*f.sandwich(1,0,unit))/
                     (k.mz2*(k.s-k.mz2));
        const auto div=z.divergence(mass,mass);
        const auto direction=incident?T(-1)*v.L:v.L;
        center result{};
        for (int i:{0,1}) {
            const T a=(i?photon.r:photon.l)*e/k.s;
            const T b=(i?z.r:z.l)/(k.s-k.mz2);
            const T h=-(i?yukawa.r:yukawa.l)*y/(k.s-k.mh2);
            const T u=a+b*g.l,w=a+b*g.r;
            // Dual dyads of the spectator, with the adjugate on its
            // second chirality. Factors of two come from completeness.
            auto source=[&](mat x) {
                return 2*(u*f.sandwich(0,0,x)+w*f.sandwich(1,1,x.adj()));
            };
            const mat X{source({0,0,0,1}),-source({0,0,1,0}),
                        -source({0,1,0,0}),source({1,0,0,0})};
            result.vector[i]=X.at(i);
            result.inverse[i]=(i?z.r:z.l)*spec;
            result.raw[i]=X.at(i)+result.inverse[i]*direction.at(i);
            result.raw_scalar[i]=h*f.scalar(false);
            result.scalar[i]=result.raw_scalar[i]+(i?div.r:div.l)*spec;
        }
        return result;
    }

    // The two links give r or adj(r) for opposite spinors and m for
    // like spinors. Keep their affine slots independent until integration.
    T coefficient(const line& f,const center& c,unsigned removed,
                  T a,mat r,T b,mat t,bool projected=false) const {
        using insert=typename line::insertion;
        const mat unit{1,0,0,1};
        const mat ma=(a*mass)*unit,mb=(b*mass)*unit;
        const auto left=outer.divergence(external,mass);
        const auto right=outer.divergence(mass,external);
        auto pair=[&](const insert& A,const insert& B,bool longitudinal) {
            T sum{};
            for (int i:{0,1}) for (int j:{0,1}) {
                const int l=i^A.flips,h=j^B.flips;
                const auto X=A.g[i]*A.at(i),Y=B.g[h]*B.at(h);
                mat product{};
                for (int u:{0,1}) {
                    const auto L=X*(l==u?r.at(1-l):ma);
                    const auto R=(h==u?t.at(1-h):mb)*Y;
                    const auto opposite=(h!=u?t.at(1-h):mb)*Y;
                    if (!removed) {
                        product=product+L*(c.vector[u]*R+c.scalar[u]*opposite);
                    } else if (removed==1) {
                        // At the central end the inverse on the left
                        // carries +g. The outer left end supplies -g.
                        if (l==u) product=product+c.inverse[u]*(X*R);
                        if (longitudinal && i==u)
                            product=product-(i?outer.r:outer.l)*
                                (c.raw[u]*R+c.raw_scalar[u]*opposite);
                    } else if (removed==2) {
                        if (h==u) product=product-c.inverse[u]*(L*Y);
                        if (longitudinal)
                            product=product+(j?outer.r:outer.l)*
                                (L*(u==j?c.raw[u]:c.raw_scalar[u]*unit));
                    }
                }
                sum=sum+f.sandwich(i,j,product);
            }
            return sum;
        };
        if (removed==3) {
            if (scalar) return T{};
            // Both outer contractions have canceled their neighbor.
            // The central insertion is still the full, unprojected one.
            T sum{};
            for (int i:{0,1}) for (int j:{0,1})
                sum=sum-(i?outer.r:outer.l)*(j?outer.r:outer.l)*
                    f.sandwich(i,j,i==j?c.raw[i]:c.raw_scalar[i]*unit);
            return sum/boson2;
        }
        if (scalar) {
            const insert H{unit,{outer.l,outer.r},true};
            return -pair(H,H,false);
        }
        const T dual=trace<T>([&](mat x,mat y) {
            return pair({x,{outer.l,outer.r},false},{y,{outer.l,outer.r},false},false);
        });
        if (projected || boson2==0) return dual;
        return dual+pair({unit,{left.l,left.r},true},{unit,{right.l,right.r},true},true)/boson2;
    }

    // The two UV angular contractions of an open line multiply a
    // vector by (2-D) and a scalar by D. At D=4-2 eps a single
    // closure therefore contributes (2,-2) at order eps, a double
    // closure (-8,-16). Only the metric moment of the triangle
    // has a UV residue (1/4). No continuation of external spins.
    T angular_shift(const line& f,const center& c,mat q,mat p) const {
        const mat unit{1,0,0,1};
        const auto left=outer.divergence(external,mass);
        const auto right=outer.divergence(mass,external);
        auto g=[&](int i){return i?outer.r:outer.l;};
        T sum{};
        for (int i:{0,1}) for (int j:{0,1}) {
            // A scalar outer end interchanges the two spinors.
            const T flip=scalar?-g(i)*g(1-j):boson2==0?T{}:
                (i?left.r:left.l)*(j?right.l:right.r)/boson2;
            const auto single=i==j?c.vector[1-i].adj():(-c.scalar[1-i])*unit;
            sum=sum+flip*f.sandwich(i,j,single)/2;
            if (scalar) continue;
            const auto twice=i==j?T(-2)*c.vector[i]:(-4*c.scalar[i])*unit;
            // A canceled fermion at the central Z leaves one dual
            // contraction. The UV residues B0=1 and B1=-1/2 replace
            // the remaining insertion by p/2 or q/2. The outer
            // cancellations have no free angular contraction.
            const auto bubble=i==j?c.inverse[i]*(p-q).at(i):
                (-2*mass*(c.inverse[i]-c.inverse[j]))*unit;
            sum=sum+g(i)*g(j)*f.sandwich(i,j,twice+bubble);
        }
        return sum;
    }

    // The first chord is -q, the second -p. After cancellation the
    // surviving chord is relabeled 1. The last product has no chord.
    template<class Sink>
    T sew(const spin& v,Sink add) const {
        return sew(v,exchange(v),false,add);
    }

    template<class Sink>
    T sew(const spin& v,const center& c,bool projected,Sink add) const {
        const line& f=incident?v.initial:v.final;
        const mat q=incident?v.p-v.L:v.Q,p=incident?v.p:v.P;
        auto term=[&](unsigned mask,T a,mat x,T b,mat y) {
            return coefficient(f,c,mask,a,a*q-x,b,b*p-y,projected);
        };
        add(0,0,0,term(0,1,{},1,{}));
        add(0,-1,-1,trace<T>([&](mat x,mat y){return term(0,0,x,0,y);}));
        const mat chord[2]={T(-1)*q,T(-1)*p};
        for (int i=1;i<=2;++i) {
            const mat x=chord[i-1];
            add(0,i,0,term(0,0,x,1,{})+term(0,1,{},0,x));
            for (int j=1;j<=i;++j) {
                const mat y=chord[j-1];
                const T d=term(0,0,x,0,y);
                add(0,i,j,i==j?d:d+term(0,0,y,0,x));
            }
        }
        if (projected) return T{};
        // A massless vector has only the dual spin contraction. Its
        // dimensional angular term still multiplies the UV residue.
        if (boson2==0) return angular_shift(f,c,q,p);
        add(1,0,0,term(1,0,{},1,{}));
        add(1,1,0,term(1,0,{},0,chord[1]));
        add(2,0,0,term(2,1,{},0,{}));
        add(2,1,0,term(2,0,chord[0],0,{}));
        if (!scalar) add(3,0,0,term(3,0,{},0,{}));
        return angular_shift(f,c,q,p);
    }
};

// Group by the outer link and internal particle so that the photon,
// Z and Higgs at the center share one set of integral coefficients.
template<class T,class Convert>
std::vector<vertex_path<T>> vertex_paths(const model& sm,const std::string& beam,
        const std::string& field,Algebra& a,Convert get,
        vertex_scope scope=vertex_scope::both_weak) {
    symbolic::inputs ends(sm,a);
    loop_sewing::planner plan(sm);
    loop_sewing::options opt;
    opt.proper_only=true;
    std::vector<vertex_path<T>> paths;
    for (bool incident:{true,false}) {
        if (!incident && scope==vertex_scope::incoming_electroweak) break;
        const auto& f=sm.particle(incident?beam:field);
        std::map<std::pair<std::string,std::string>,unsigned> index;
        for (std::string boson:{"A.+","Z","h"}) {
            const std::vector<std::string> legs{f.name,f.antiname,boson};
            plan.for_each_cycle(legs,[&](const auto& cycle) {
                const auto& edge=cycle.corners.at(0).next;
                const auto& X=sm.particle(edge);
                if (X.spin2==1 || X.color!=1 ||
                    (X.mass=="0" && scope==vertex_scope::both_weak)) return true;
                if (X.mass=="0" && (X.spin2!=2 || X.name!=sm.particle("A.+").name))
                    throw std::invalid_argument("Expected a massless photon on the open lepton line");
                const auto& l=sm.particle(cycle.corners.at(2).next);
                const auto& r=sm.particle(cycle.corners.at(1).next);
                if (cycle.corners.size()!=3 || l.spin2!=1 || l.name!=r.name ||
                    f.color!=l.color || (X.spin2!=0 && X.spin2!=2))
                    throw std::invalid_argument("Unsupported fermion vertex cycle");
                auto coupling=[&](const auto& from,const auto& to,const std::string& name) {
                    const auto g=ends.coupling(from,to,name);
                    return chiral_end<T>{get(g.first),get(g.second)};
                };
                const auto key=std::make_pair(edge,l.name);
                const auto it=index.try_emplace(key,paths.size());
                if (it.second) {
                    const T M=get(ends.mass(edge));
                    paths.push_back({incident,l.name!=f.name,X.spin2==0,get(ends.mass(f.name)),
                                    get(ends.mass(l.name)),M*M,coupling(f,l,plan.conjugate(edge))});
                }
                auto& path=paths.at(it.first->second);
                auto& center=boson=="Z"?path.z:boson=="h"?path.yukawa:path.photon;
                center=coupling(l,r,boson);
                return true;
            },opt);
        }
        if (index.empty()) throw std::invalid_argument("No massive weak fermion vertex");
    }
    return paths;
}
} // namespace hepcat::sm_loop::pair_detail
