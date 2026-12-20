#pragma once
#include "sm_pair_weak_kernel.hpp"

namespace hepcat::sm_loop::pair_detail {

// q and p follow the fermion arrow on the left and right. The loop
// fermion carries k and the two bosons carry L=q-k and R=p-k.
// A and B are squared masses. The exchange goes to the other line.
template<class T> struct boson_path {
    using mat=dyad<T>;
    using line=external_line<T>;
    using spin=virtual_spin<T>;
    using ins=typename line::insertion;
    using end=chiral_end<T>;
    bool incident,charged,left_scalar,right_scalar;
    T external,mass,A,B;
    end left,right;
    T photon{},z{},higgs{};
    struct source {mat dual,full; T scalar;};
    source exchange(const spin& v) const {
        const auto& f=incident?v.final:v.initial;
        const auto& k=v.k;
        const T e=incident?k.final_charge:k.beam_charge;
        const T y=incident?k.final_yukawa:k.beam_yukawa;
        const T a=photon*e/k.s,b=z/(k.s-k.mz2);
        const end g=incident?end{k.final_left,k.final_right}:end{k.beam_left,k.beam_right};
        const T gl=a+b*g.l,gr=a+b*g.r;
        auto current=[&](mat x) {
            return 2*(gl*f.sandwich(0,0,x)+gr*f.sandwich(1,1,x.adj()));
        };
        const mat X{current({0,0,0,1}),-current({0,0,1,0}),
                    -current({0,1,0,0}),current({1,0,0,0})};
        // Only the axial difference contributes to the divergence.
        const T divergence=b*g.divergence(f.m,f.m).l*f.scalar(true)/k.mz2;
        return {X,X+(incident?-divergence:divergence)*v.L,
                higgs*y*f.scalar(false)/(k.s-k.mh2)};
    }

    // Apply a longitudinal momentum to its adjacent spin sum first.
    // F=det(k)-mass^2. For L the surviving insertion is +div(left);
    // for R it is -div(right). Each also gives -F times the end left
    // after deleting the spin sum. LR applies L first and leaves the
    // original R on that deletion, so there is only one power of F.
    struct joiner {
        const boson_path& c;
        const line& f;
        T a;
        mat k,R;
        bool canceled;
        ins X(mat x) const {return {x,{c.left.l,c.left.r},c.left_scalar};}
        ins Y(mat x) const {return {x,{c.right.l,c.right.r},c.right_scalar};}
        ins div(bool first) const {
            const auto g=first?c.left.divergence(c.external,c.mass):
                               c.right.divergence(c.mass,c.external);
            return {{1,0,0,1},{g.l,g.r},true};
        }
        T join(ins x,ins y) const {return f.join(x,y,k,a,c.mass);}
        T erase_left(ins y) const {
            T sum{};
            for (int i:{0,1}) sum=sum-(i?c.left.r:c.left.l)*y.g[i]*f.sandwich(i,i^y.flips,y.at(i));
            return sum;
        }
        T erase_right(ins x) const {
            T sum{};
            for (int i:{0,1}) {
                const int j=i^x.flips;
                sum=sum-x.g[i]*(j?c.right.r:c.right.l)*f.sandwich(i,j,x.at(i));
            }
            return sum;
        }
        T L(ins y) const {return canceled?a*erase_left(y):join(div(true),y);}
        T right(ins x) const {return canceled?a*erase_right(x):-join(x,div(false));}
        T both() const {
            return canceled?erase_left(Y(R))+a*erase_right(div(true)):-join(div(true),div(false));
        }
    };

    // Two independent affine slots suffice after the determinant
    // identities. Bit 0 removes F, bit 1 removes L^2-A, bit 2 removes
    // R^2-B. The dual comparison keeps the original three denominators.
    T coefficient(const spin& v,const source& src,bool dual,unsigned mask,
                  T a,mat k,T b,mat t) const {
        const mat unit{1,0,0,1};
        const auto& f=incident?v.initial:v.final;
        const mat q=incident?v.p-v.L:v.Q,p=incident?v.p:v.P,Q=q-p;
        const mat L=b*q-t,R=b*p-t;
        const mat S=dual?src.dual:src.full;
        const T H=src.scalar,s=v.k.s;
        const joiner j{*this,f,a,k,a*p-k,bool(mask&1)};
        auto dot=[](mat x,mat y){return spin::dot(x,y);};
        if (left_scalar && right_scalar)
            return mask?T{}:b*H*j.join(j.X(unit),j.Y(unit));
        if (left_scalar || right_scalar) {
            if (mask>1) return T{};
            if (left_scalar) {
                const auto x=j.X(unit);
                const T u=mask?T{}:b*j.join(x,j.Y(S));
                return dual?u:u-dot(R,S)*j.right(x)/B;
            }
            const auto y=j.Y(unit);
            const T u=mask?T{}:b*j.join(j.X(S),y);
            return dual?u:u-dot(L,S)*j.L(y)/A;
        }

        const T ls=j.L(j.Y(S)),sr=j.right(j.X(S)),lr=j.both();
        // The cubic scalar gives L.R. The cubic vector gives
        // (Q.R)(S.Q)-s(S.R), up to the ordering sign, when both
        // massive ends are longitudinal. All cubic powers cancel.
        const T half=H*lr/(2*A*B);
        if (mask&2) return b*(half+sr/B);
        if (mask&4) return b*(half+ls/A);
        T value{};
        if (!mask) {
            const T dual_pair=trace<T>([&](mat x,mat y){return j.join(j.X(x),j.Y(y));});
            value=(dot(L+R,S)+b*H)*dual_pair+
                j.join(j.X(L-2*R),j.Y(S))+j.join(j.X(S),j.Y(R-2*L));
        }
        if (dual) return value;
        const T SQ=dot(S,Q);
        value=value+b*((B-s)*ls+SQ*j.L(j.Y(Q)))/A
                   +b*((A-s)*sr+SQ*j.right(j.X(Q)))/B
                   +lr*((s-B)*dot(R,S)-A*dot(L,S)-SQ*dot(Q,R))/(A*B);
        return value-H*(j.L(j.Y(L))/A+j.right(j.X(R))/B)+b*half*(A+B-s);
    }

    // Only the triangle metric moment (UV residue 1/4) sees a
    // dimension-dependent spin contraction after the cancellations.
    // The dual trace gives 2-D around k. The two adjacent k products
    // each give D. A scalar center instead leaves the two divergences.
    T angular_shift(const spin& v,const source& src) const {
        if (left_scalar || right_scalar) return T{};
        const auto& f=incident?v.initial:v.final;
        const auto l=left.divergence(external,mass),r=right.divergence(mass,external);
        T sum{};
        for (int i:{0,1}) {
            const auto x=i?left.r:left.l,y=i?right.r:right.l;
            sum=sum-2*x*y*f.sandwich(i,i,src.full.at(i));
            const T diff=x*(i?r.r:r.l)/B-(i?l.r:l.l)*(i?right.l:right.r)/A;
            sum=sum+src.scalar*diff*f.sandwich(i,1-i,{1,0,0,1})/2;
        }
        return sum;
    }

    // Rebase on the first surviving denominator. With F absent the
    // origin is q or p, including for the one-denominator integral.
    template<class Sink> T sew(const spin& v,Sink add) const {
        return sew(v,exchange(v),add);
    }
    template<class Sink> T sew(const spin& v,const source& src,Sink add) const {
        const mat q=incident?v.p-v.L:v.Q,p=incident?v.p:v.P;
        auto moments=[&](bool dual,unsigned mask) {
            const mat origin=mask&1?(mask&2?p:q):mat{};
            mat shifts[2];
            int n=0;
            if (!(mask&1) && !(mask&2)) shifts[n++]=origin-q;
            if (!(mask&4) && mask!=3) shifts[n++]=origin-p;
            auto term=[&](T a,mat x,T b,mat y) {
                return coefficient(v,src,dual,mask,a,x,b,y);
            };
            auto emit=[&](int i,int j,T x) {if (!(x==0)) add(dual,mask,i,j,x);};
            emit(0,0,term(1,origin,1,origin));
            // The scalar-center double deletion leaves an affine
            // tadpole, whose first moment about the origin vanishes.
            if (!n) return;
            if (mask<2) emit(-1,-1,trace<T>([&](mat x,mat y){return term(0,x,0,y);}));
            for (int i=1;i<=n;++i) {
                const mat x=shifts[i-1];
                emit(i,0,term(0,x,1,origin)+term(1,origin,0,x));
                if (mask>=2) continue;
                for (int j=1;j<=i;++j) {
                    const mat y=shifts[j-1];
                    const T u=term(0,x,0,y);
                    emit(i,j,i==j?u:u+term(0,y,0,x));
                }
            }
        };
        moments(true,0);
        moments(false,0);
        if (!(left_scalar && right_scalar)) moments(false,1);
        if (!left_scalar && !right_scalar) for (unsigned mask:{2,3,4,5}) moments(false,mask);
        return angular_shift(v,src);
    }

    template<class F> auto integral(T s,unsigned mask,F eval) const {
        const T e=external*external,u=mass*mass;
        switch (mask) {
        case 0:return eval({e,s,e},{u,A,B});
        case 1:return eval({s},{A,B});
        case 2:return eval({e},{u,B});
        case 3:return eval({},{B});
        case 4:return eval({e},{u,A});
        case 5:return eval({},{A});
        default:throw std::logic_error("Invalid boson vertex deletion");
        }
    }
};

// Orient the loop at the external particle. The next edge is a
// fermion and the other two are the left and right bosons. Group the
// neutral exchanges only if the ordered internal particles agree.
template<class T,class Convert>
std::vector<boson_path<T>> boson_paths(const model& sm,const std::string& beam,
        const std::string& field,Algebra& a,Convert get,
        vertex_scope scope=vertex_scope::both_weak) {
    symbolic::inputs ends(sm,a);
    loop_sewing::planner plan(sm);
    loop_sewing::options opt;
    opt.proper_only=true;
    std::vector<boson_path<T>> result;
    for (bool incident:{true,false}) {
        if (!incident && scope==vertex_scope::incoming_electroweak) break;
        const auto& f=sm.particle(incident?beam:field);
        std::map<std::array<std::string,3>,unsigned> index;
        for (std::string middle:{"A.+","Z","h"}) {
            plan.for_each_cycle({f.name,f.antiname,middle},[&](const auto& cycle) {
                const auto& edges=cycle.corners;
                const auto& inner=sm.particle(edges.at(0).next);
                if (inner.spin2!=1) return true;
                const auto& L=edges.at(1).next;
                const auto& R=edges.at(2).next;
                const auto& x=sm.particle(L);
                const auto& y=sm.particle(R);
                if (x.mass=="0" || y.mass=="0") return true;
                if (edges.size()!=3 || f.color!=inner.color || x.color!=1 || y.color!=1 ||
                    (x.spin2!=0 && x.spin2!=2) || (y.spin2!=0 && y.spin2!=2))
                    throw std::invalid_argument("Unsupported two-boson vertex cycle");
                auto pair=index.try_emplace(std::array{inner.name,L,R},result.size());
                if (pair.second) {
                    auto coupling=[&](const auto& name) {
                        const auto g=ends.coupling(f,inner,name);
                        return chiral_end<T>{get(g.first),get(g.second)};
                    };
                    const T l=get(ends.mass(L)),r=get(ends.mass(R));
                    result.push_back({incident,inner.name!=f.name,x.spin2==0,y.spin2==0,
                        get(ends.mass(f.name)),get(ends.mass(inner.name)),l*l,r*r,
                        coupling(L),coupling(R)});
                }
                auto& c=result.at(pair.first->second);
                if (middle=="h") {
                    if (L!=R) throw std::invalid_argument("Unmatched scalar center");
                    c.higgs=c.left_scalar?get(ends.scalar(3)):-get(ends.vector_higgs(L));
                } else if (c.left_scalar || c.right_scalar) {
                    if (middle!="Z" || (c.left_scalar?R:L)!="Z" || c.left_scalar==c.right_scalar)
                        throw std::invalid_argument("Unmatched mixed center");
                    c.z=-get(ends.vector_higgs("Z"));
                } else {
                    if (L!=R || (L!="W+" && L!="W-"))
                        throw std::invalid_argument("Unsupported three-vector product");
                    (middle=="Z"?c.z:c.photon)=(L=="W-"?1:-1)*get(ends.vector_triplet(middle));
                }
                return true;
            },opt);
        }
        if (index.empty()) throw std::invalid_argument("No massive boson pair vertex");
    }
    return result;
}
} // namespace hepcat::sm_loop::pair_detail
