#pragma once
#include "sm_ww_current.hpp"
#include "sm_ww_kernel.hpp"
#include "sm_ww_partner.hpp"

namespace hepcat::sm_loop::ww_detail {

template<class T> T transfer(T s,T z,T mass,T mw) {
    using std::sqrt;
    const auto a=sqrt(s/4-mass*mass),b=sqrt(s/4-mw*mw);
    const auto d=(mw*mw-mass*mass)/(a+b);
    return -(d*d+2*a*b*(1-z));
}

// The external charged spinors are on shell. The other end of either
// vertex is attached to a spacelike Weyl link. Orient both products
// from the charged spinor toward that link. Reversing a product also
// reverses its matrix order, implemented by transposing every dyad.
enum class channel { fermion,charged,neutral,scalar,photon };
template<class V>
ww_vertex<V>& sector(ww_current_terms<V>& x,channel c) {
    switch (c) {
    case channel::fermion: return x.fermion;
    case channel::charged: return x.charged;
    case channel::neutral: return x.neutral;
    case channel::scalar: return x.scalar;
    case channel::photon: return x.photon;
    }
    throw std::logic_error("Invalid charged-current product");
}

template<class T> struct current_path {
    channel kind;
    T mass,A,B,left,right; // inner fermion mass, two squared link masses, end weights
};

// The charged amplitude at each end is common to the loop and tree.
// A current does not require the closed neutral cycles.
template<class T,class Get>
input<T> current_inputs(const model& sm,const std::string& beam,const std::string& partner,
                        Algebra& a,Get get) {
    auto tree=tree_inputs<T>(sm,beam,a,get);
    const auto& f=sm.particle(beam);
    const auto& n=sm.particle(partner);
    symbolic::inputs ends(sm,a);
    tree.gw2=get(ends.coupling(f,n,"W+").first)*get(ends.coupling(n,f,"W-").first);
    return tree;
}

// Attach the neutral end to either fermion or to the two bosons.
// The cycle planner counts conjugate orientations only once.
template<class T,class Get>
auto current_paths(const model& sm,const std::string& beam,const std::string& name,
                   Algebra& a,const input<T>& d,Get get) {
    symbolic::inputs ends(sm,a);
    const auto& n=sm.particle(name);
    const auto z=ends.coupling(n,n,"Z");
    if (z.second!=a.integer(0)) throw std::invalid_argument("Expected a left-handed partner");
    const T nl=get(z.first),w=d.mw*d.mw;
    std::vector<current_path<T>> out;
    loop_sewing::planner plan(sm);
    loop_sewing::options opt;
    opt.proper_only=true;
    plan.for_each_cycle({beam,n.antiname,"W+"},[&](const auto& c) {
        if (c.corners.size()!=3 || c.symmetry_divisor!=1)
            throw std::invalid_argument("Unsupported charged-current cycle");
        const auto& k=sm.particle(c.corners[0].next);
        const auto& l=sm.particle(c.corners[1].next);
        const auto& r=sm.particle(c.corners[2].next);
        auto square=[&](const auto& x){const T m=get(ends.mass(x.name));return m*m;};
        if (k.spin2!=1) {
            if (k.name!="Z" || l.name!=name || r.name!=beam)
                throw std::invalid_argument("Unsupported exchange across a charged current");
            out.push_back({channel::fermion,d.mass,square(k),0,nl*d.left,nl*d.right});
        } else if (k.name==name && l.name=="Z" && r.name=="W+") {
            out.push_back({channel::neutral,0,square(l),w,d.gz*nl,0});
        } else if (k.name==beam && l.name=="W+") {
            if (r.name=="Z")
                out.push_back({channel::charged,d.mass,w,square(r),-d.gz*d.left,-d.gz*d.right});
            else if (r.name=="h")
                out.push_back({channel::scalar,d.mass,w,square(r),-d.hww*d.ha,0});
            else if (r.mass=="0" && r.spin2==2 && r.color==1)
                out.push_back({channel::photon,d.mass,w,0,-d.e*d.charge,-d.e*d.charge});
            else throw std::invalid_argument("Unsupported neutral end in charged current");
        } else throw std::invalid_argument("Unsupported charged-current links");
        return true;
    },opt);
    if (out.empty()) throw std::invalid_argument("Missing charged-current cycles");
    return out;
}

// Denominators k^2-m0^2, (k-q)^2-m1^2, (k-p)^2-m2^2. A deleted
// determinant changes the origin and the surviving shifts. Do this
// before tensor reduction, even if only a tadpole remains.
template<class T> struct routing {
    using mat=dyad<T>;
    mat q,p;
    T t,w,e,m0,m1,m2;
    template<class F> auto integral(int mask,F get) const {
        switch (mask) {
        case 0:return get({t,w,e},{m0,m1,m2});
        case 1:return get({w},{m1,m2});
        case 2:return get({e},{m0,m2});
        case 4:return get({t},{m0,m1});
        case 3:return get({},{m2});
        case 5:return get({},{m1});
        default:throw std::logic_error("Unknown deletion in a triangle");
        }
    }
    // A product of two affine slots. a and b select their constant
    // parts. A contraction of two free slots uses the dual spinors.
    template<class Product,class Sink>
    void reduce(int mask,Product product,Sink add) const {
        mat origin{},shift[2];
        int n=0;
        if (mask&1) origin=mask&2?p:q;
        if (!(mask&3)) shift[n++]=origin-q;
        if (!(mask&4) && mask!=3) shift[n++]=origin-p;
        auto emit=[&](int i,int j,T value){if (!(value==0)) add(mask,i,j,value);};
        emit(0,0,product(1,origin,1,origin));
        if (!n) return;
        if (mask<2) emit(-1,-1,pair_detail::trace<T>([&](mat x,mat y){return product(0,x,0,y);}));
        for (int i=1;i<=n;++i) {
            const auto x=shift[i-1];
            emit(i,0,product(0,x,1,origin)+product(1,origin,0,x));
            if (mask>=2) continue; // a deleted outer link leaves at most one free slot
            for (int j=1;j<=i;++j) {
                const auto y=shift[j-1];
                const T v=product(0,x,0,y);
                emit(i,j,i==j?v:v+product(0,y,0,x));
            }
        }
    }
};

template<class T> struct current_end {
    using mat=dyad<T>;
    using line=pair_detail::external_line<T>;
    static mat transpose(mat x) {return {x.a,x.c,x.b,x.d};}
    static T dot(mat x,mat y){return point<T>::dot(x,y);}
    const line& spin;
    bool reverse;
    mat t,p,q,S,rest;
    T transfer,w,e;
    current_end(const line& f,const point<T>& v,mat beam,T mw,T cosine,bool other)
        :spin(f),reverse(other),t(beam-v.Q),p(other?beam-v.K:beam),q(t),
         S(other?transpose(v.Y):v.X),rest(other?t.adj()*v.X:v.Y*t.adj()),
         transfer(ww_detail::transfer(v.s,cosine,f.m,mw)),w(mw*mw),e(f.m*f.m) {}
    T sandwich(int j,mat x) const {
        return reverse?spin.sandwich(j,0,transpose(x)*rest):spin.sandwich(0,j,rest*x);
    }

    // Exchange across the two fermion links. Replace each adjacent
    // k adj(k) by A+d0 before expanding. The two d0 factors leave
    // k^2 after one cancellation. Use d1+2 k.q-t for that last k^2.
    T fermions(const current_path<T>& d,bool projected,int mask,T a,mat x,T b,mat y) const {
        const mat I{1,0,0,1};
        const T l=d.left,r=d.right*d.mass;
        auto left=[&](mat m){return l*sandwich(0,m);};
        auto right=[&](mat m){return r*sandwich(1,m);};
        if (mask==3) return -a*b*left(S)/d.A;
        if (mask==1) return (b*left(x*q.adj()*S+S*p.adj()*x+
                (a*(transfer-d.A)-2*dot(x,q))*S)+b*right(S*x.adj()))/d.A;
        T dual=pair_detail::trace<T>([&](mat u,mat v){
            const mat L=u*(a*q-x).adj()*S;
            return left(L*(b*p-y).adj()*v)+b*right(L*v.adj());
        });
        if (projected) return dual;
        const auto L=(x*q.adj()-(a*d.A)*I)*S;
        const auto R=p.adj()*y-(b*d.A)*I;
        return dual-(left(L*R)+right(L*y.adj()))/d.A;
    }

    // L=q-k and R=p-k. On an external transverse end S, contraction
    // of the three-vector product with L gives (w-R^2)S+(R.S)R.
    // Contracting with R as well gives w(R.S). Keep R^2-B and
    // L^2-A. This also works with one massless dual link.
    T bosons(const current_path<T>& d,bool projected,int mask,T a,mat x,T b,mat y) const {
        const mat I{1,0,0,1};
        const bool scalar=d.kind==channel::scalar;
        const T m=d.mass,u=m*m;
        const auto L=b*q-y,R=b*p-y;
        const T ls=dot(L,S);
        const auto join=[&](mat U,mat V) {
            return d.left*sandwich(0,U*x.adj()*V)+(a*m*d.right)*sandwich(1,U*V.adj());
        };
        // k^2=u+d0 also when the neighboring end is off shell.
        const bool cut=mask&1;
        const mat left=cut?(-a)*I:q*x.adj()-(a*u)*I;
        const mat right=cut?(-a)*I:x.adj()*p-(a*u)*I;
        if (scalar) {
            auto scalar_end=[&](mat V){return d.left*(a*m*sandwich(0,V)+sandwich(1,V*x.adj()));};
            const auto c=d.left*(sandwich(1,left)+(cut?T{}:m*sandwich(0,a*q-x)));
            return (cut?T{}:b*scalar_end(S))-(projected?T{}:ls*c/d.A);
        }
        const T fl=d.left*sandwich(0,left*S)+(cut?T{}:m*d.right*sandwich(1,(a*q-x)*S.adj()));
        const T fr=d.left*sandwich(0,S*right)+(cut?T{}:m*d.right*sandwich(1,S*(a*p-x).adj()));
        if (mask&4) return b*fl/d.A;
        if (mask&2) return b*fr/d.B;
        T value{};
        if (!cut) {
            const auto tr=pair_detail::trace<T>([&](mat U,mat V){return join(U,V);});
            value=dot(L+R,S)*tr+join(L-2*R,S)+join(S,R-2*L);
        }
        if (projected) return value;
        const mat tail=a*(q+p)-x;
        const auto lr=d.left*sandwich(0,cut?(-1)*tail:q*x.adj()*p-u*tail)
              +m*d.right*sandwich(1,cut?a*I:(a*q)*p.adj()-q*x.adj()-x*p.adj()+(a*u)*I);
        if (d.kind==channel::photon) return value-(b*w*fl+ls*lr)/d.A;
        return value-(b*((w-d.B)*d.B*fl+(w-d.A)*d.A*fr)+(d.A+d.B-w)*ls*lr)/(d.A*d.B);
    }

    // The epsilon coefficient of the metric contraction multiplies
    // the scalar UV residue 1/4. All external dyads stay 4-dimensional.
    T angular(const current_path<T>& d) const {
        if (d.kind==channel::scalar) return {};
        T change=-2*d.left*sandwich(0,S);
        if (d.kind==channel::fermion)
            change=change+(d.right*d.mass*sandwich(1,q*S.adj())-
                            d.left*sandwich(0,q*S.adj()*p))/(2*d.A);
        return change;
    }
    template<class Sink>
    T sew(const current_path<T>& d,Sink sink) const {
        const bool ff=d.kind==channel::fermion;
        const T u=d.mass*d.mass;
        routing<T> route{q,p,transfer,w,e,ff?d.A:u,ff?T{}:d.A,ff?u:d.B};
        auto reduce=[&](bool projected,int mask){
            route.reduce(mask,[&](T a,mat x,T b,mat y){
                return ff?fermions(d,projected,mask,a,x,b,y):bosons(d,projected,mask,a,x,b,y);
            },[&](int m,int i,int j,T coefficient){
                sink(route,projected,m,i,j,coefficient);
            });
        };
        reduce(true,0);
        reduce(false,0);
        reduce(false,1);
        if (ff) reduce(false,3);
        else if (d.kind!=channel::scalar) {
            for (int m:{4,5}) reduce(false,m);
            if (d.kind!=channel::photon) for (int m:{2,3}) reduce(false,m);
        }
        return angular(d);
    }
};

template<class T,class V,class Integral,class Finite>
void sew(ww_current_terms<V>& out,const input<T>& k,const point<T>& p,T cosine,ww_spins h,
         const std::vector<current_path<T>>& paths,T norm,Integral integral,Finite finite) {
    two_mass_parameters<T> params{};
    params.s=p.s; params.beam_mass=k.mass; params.m=k.mw;
    const pair_detail::virtual_spin<T> beam(params,cosine,{h[0],h[1],1,-1});
    for (bool other:{false,true}) {
        const current_end<T> end(beam.initial,p,beam.p,k.mw,cosine,other);
        const T factor=-k.gw2*norm/end.transfer;
        for (const auto& d:paths) {
            auto& term=sector(out,d.kind);
            const auto local=end.sew(d,[&](const auto& route,bool proj,int m,int i,int j,T coefficient){
                auto& slot=proj?term.projected:term.full;
                slot=slot+(factor*coefficient)*integral(route,m,i,j);
            });
            term.full=term.full+finite(factor*local);
        }
    }
    out.loop=out.fermion.full+out.charged.full+out.neutral.full+out.scalar.full+
             out.photon.full+out.partner.full+out.shifts;
}
} // namespace hepcat::sm_loop::ww_detail
