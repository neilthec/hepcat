#pragma once
#include "sm_boson_cycle.hpp"
#include "sm_open_gluon.hpp"

namespace hepcat::sm_loop::open_cycle {
using namespace dyad_moments;
using namespace boson_cycle;

// The open product runs from the antifermion row to the fermion column.
// Adjoints alternate. The first one is determined by the row chirality.
// Label 0 is k. Labels 1..11 are external dyads. The last labels
// represent the two occurrences of an internal spin pairing.
using chain=std::vector<label>;
using numerator=std::map<std::pair<chain,unsigned>,polynomial>;
struct reduction {
    static constexpr label internal=12,free_slot=15;
    numerator before;
    void collect(const chain& s,const polynomial& p,unsigned d) {
        auto& q=before[{s,d}];
        for (const auto& [w,n]:p.monomials) q.add(w,n);
    }

    // A adj(B) + B adj(A) = 2 A.B. Move a repeated insertion to
    // its partner. When A is a summed slot, its dot with B replaces
    // the remaining A by B and its self-contraction gives D.
    void reduce(chain s,const polynomial& poly,unsigned d) {
        if (poly.monomials.empty()) return;
        auto i=std::find_if(s.begin(),s.end(),[](label x){return x>=internal;});
        if (i==s.end()) i=std::find(s.begin(),s.end(),0);
        if (i==s.end()) return collect(s,poly,d);
        auto j=std::find(i+1,s.end(),*i);
        const label x=*i;
        if (j==s.end()) {
            if (x) throw std::logic_error("Unpaired spin in open line");
            return collect(s,poly,d);
        }
        const unsigned l=i-s.begin(),r=j-s.begin();
        auto scale=[](polynomial p,int n) {
            for (auto& a:p.monomials) a.second*=n;
            return p;
        };
        int sign=1;
        for (unsigned a=l+1;a<r;++a) {
            auto shortened=s;
            if (x) shortened[r]=s[a];
            shortened.erase(shortened.begin()+a);
            shortened.erase(shortened.begin()+l);
            auto dots=x?poly:poly.times(basis(0),basis(s[a]));
            reduce(std::move(shortened),scale(std::move(dots),2*sign),d);
            sign=-sign;
        }
        s.erase(s.begin()+r);
        s.erase(s.begin()+l);
        auto dots=x?poly:poly.times(basis(0),basis(0));
        reduce(std::move(s),scale(std::move(dots),sign),d+bool(x));
    }

    void close(const joins& graph,const std::vector<unsigned>& ordered,int weight) {
        std::array<unsigned,16> parent;
        std::iota(parent.begin(),parent.end(),0u);
        auto root=[&](unsigned x) {
            while (parent.at(x)!=x) x=parent[x];
            return x;
        };
        unsigned traces=0;
        for (auto [x,y]:graph.links) {
            auto a=root(x),b=root(y);
            if (a==b) ++traces;
            else parent[b]=a;
        }
        std::array<std::vector<pencil>,16> ends;
        for (const auto& [a,p]:graph.ends) ends[root(a)].push_back(p);
        std::array<int,16> count{};
        for (auto slot:ordered) ++count[root(slot)];
        polynomial dots;
        dots.add({},weight);
        label next=internal;
        std::vector<pencil> slots;
        for (unsigned i=0;i<16;++i) {
            auto& e=ends[i];
            if (e.empty() && !count[i]) continue;
            if (e.size()+count[i]!=2) throw std::logic_error("Bad open spin pairing");
            if (!count[i]) dots=dots.times(e[0],e[1]);
            else if (e.empty()) {
                if (next==free_slot) throw std::logic_error("Too many open spin pairs");
                e.push_back(basis(next++));
            }
        }
        for (auto slot:ordered) slots.push_back(ends[root(slot)].front());
        chain s(slots.size());
        auto expand=[&](auto& self,unsigned i,int n)->void {
            if (i==slots.size()) {
                auto p=dots;
                for (auto& a:p.monomials) a.second*=n;
                return reduce(s,p,traces);
            }
            for (auto [x,a]:slots[i]) {s[i]=x;self(self,i+1,n*a);}
        };
        expand(expand,0,1);
    }
};

// Rotate the cycle to the external particle. Choose the orientation
// in which its next link carries its fermion number. There is just
// one open fermion line, with one boson at each of its ends.
template<class T> struct path {
    std::vector<T> masses;
    std::vector<pencil> shifts;
    unsigned fermions=0,rank=2;
    gluon_order octets;
    struct piece {
        T coefficient;
        bool dual;
        unsigned row,col;
        numerator terms;
    };
    std::vector<piece> pieces;
    template<class Get>
    path(const model& sm,const symbolic::inputs& d,Get get,const loop_sewing::planner& plan,
         const loop_sewing::cycle& cycle,const std::vector<leg>& external,bool reverse_contact=false) {
        const auto& c=cycle.corners;
        const unsigned n=c.size();
        if (n<3 || n>4 || c[0].leaves!=1 || cycle.closed_fermion)
            throw std::invalid_argument("Expected an open fermion triangle or box");
        const bool reverse=sm.particle(c[0].next).spin2!=1;
        std::vector<std::string> lines;
        std::vector<loop_sewing::mask> leaves;
        for (unsigned i=0;i<n;++i) {
            leaves.push_back(c[reverse?(n-i)%n:i].leaves);
            lines.push_back(reverse?plan.conjugate(c[n-i-1].next):c[i].next);
            if (sm.particle(lines.back()).spin2==1) ++fermions;
        }
        if (!fermions || fermions==n || leaves[fermions]!=2)
            throw std::logic_error("Inconsistent open fermion flow");
        struct insertion {unsigned slot;bool scalar;T g[2];};
        std::vector<insertion> ends;
        std::vector<block> blocks;
        T coeff=get(d.a.exact(mpq_class(n%2?-1:1,cycle.symmetry_divisor)));
        joins open;
        for (auto& x:external) if (sm.particle(x.field).spin2==2)
            open.insert(x.slot,basis(x.slot));
        const auto k=basis(0);
        pencil q;
        for (unsigned i=0;i<n;++i) {
            auto& prev=lines[(i+n-1)%n];
            const auto mass=get(d.mass(prev));
            masses.push_back(mass*mass);
            if (i) shifts.push_back(q);
            std::vector<leg> ports{{prev,2*i,k+q}};
            for (unsigned j=0;j<external.size();++j) if ((leaves[i]>>j)&1) {
                ports.push_back(external[j]);
                q=q+external[j].momentum;
            }
            ports.push_back({plan.conjugate(lines[i]),2*i+1,(-1)*(k+q)});
            if (i<=fermions) {
                if (ports.size()!=3) throw std::logic_error("Expected a cubic fermion end");
                auto& b=ports[i==0?0:i==fermions?2:1];
                const bool scalar=sm.particle(b.field).spin2==0;
                if (b.slot>=8 && sm.particle(b.field).color==8) octets.on_quark.push_back(b.slot);
                auto g=d.coupling(sm.particle(i?prev:external[0].field),
                                  sm.particle(i==fermions?external[1].field:lines[i]),b.field);
                ends.push_back({b.slot,scalar,{get(g.first),get(g.second)}});
                if (scalar) coeff=-coeff;
            } else {
                blocks.emplace_back();
                if (sm.particle(prev).color==8)
                    coeff=coeff*octets.transport<T>(sm,d,get,ports,blocks.back(),reverse_contact);
                else coeff=coeff*blocks.back().prepare<T>(sm,d,get,ports);
            }
        }
        if (!q.empty()) throw std::logic_error("Open momentum routing");
        reduction fold{};
        // A fermion bit inserts a mass in place of a momentum. A vector
        // bit opens its longitudinal product. Keep the purely dual
        // answer in parallel, with the same spinors and momentum routing.
        for (unsigned mask=0;mask<(1u<<n);++mask) for (unsigned row:{0u,1u}) {
            T weight=coeff;
            bool dual=true,ok=true;
            auto joined=open;
            for (unsigned i=0;i<n;++i) {
                const auto& b=sm.particle(lines[(i+n-1)%n]);
                if (b.spin2==1) continue;
                const unsigned u=2*i,v=(2*i+2*n-1)%(2*n);
                if (mask&(1u<<i)) {
                    if (b.spin2!=2 || b.mass=="0") {ok=false;break;}
                    const auto p=i?k+shifts[i-1]:k;
                    joined.insert(u,p);joined.insert(v,p);
                    weight=weight/masses[i];
                    dual=false;
                } else if (b.spin2==2) {
                    joined.pair(u,v);
                    weight=-weight;
                }
            }
            if (!ok) continue;
            std::vector<unsigned> ordered;
            unsigned col=row;
            for (int i=int(fermions);i>=0;--i) {
                const auto& a=ends[i];
                weight=weight*a.g[col];
                if (a.scalar) col^=1;
                else ordered.push_back(a.slot);
                if (i && (mask&(1u<<i))) {
                    weight=weight*get(d.mass(lines[i-1]));
                    col^=1;
                } else if (i) {
                    const unsigned slot=11+i;
                    joined.insert(slot,k+shifts[i-1]);
                    ordered.push_back(slot);
                }
            }
            if (weight==0) continue;
            auto close=[&](auto& self,unsigned i,const joins& state,int sign)->void {
                if (i==blocks.size()) return fold.close(state,ordered,sign);
                for (const auto& c:blocks[i].choices) {
                    auto next=state;
                    for (auto link:c.product.links) next.links.push_back(link);
                    for (auto end:c.product.ends) next.ends.push_back(end);
                    self(self,i+1,next,sign*c.sign);
                }
            };
            close(close,0,joined,1);
            for (const auto& [pair,poly]:fold.before) {
                const auto& spin=pair.first;
                const unsigned free=std::count(spin.begin(),spin.end(),label(0));
                for (const auto& [dots,w]:poly.monomials) {
                    unsigned degree=free;
                    for (auto [x,y]:dots) degree+=(x==0)+(y==0);
                    rank=std::max(rank,degree);
                }
            }
            if (!fold.before.empty()) {
                pieces.push_back({weight,dual,row,col,{}});
                pieces.back().terms.swap(fold.before);
            }
        }
    }
};
} // namespace hepcat::sm_loop::open_cycle
