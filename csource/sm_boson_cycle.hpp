#pragma once
#include "loop_sewing.hpp"
#include "sm_dyad_moments.hpp"
#include "sm_symbolic_inputs.hpp"
#include <numeric>

namespace hepcat::sm_loop::boson_cycle {
using namespace dyad_moments;

// An open vector has one dotted and one undotted slot. Connect two
// such slots or close one on a specified momentum. Scalar corners
// need no slots. Every connected path gives half a two-spinor trace.
// A closed chain without endpoints gives the dimension.
struct joins {
    std::vector<std::pair<unsigned,unsigned>> links;
    std::vector<std::pair<unsigned,pencil>> ends;
    void pair(unsigned a,unsigned b){links.emplace_back(a,b);}
    void insert(unsigned a,pencil x){ends.emplace_back(a,std::move(x));}
    void close(integrate& moments,expansion& out,int weight) const {
        std::array<unsigned,16> parent;
        std::iota(parent.begin(),parent.end(),0);
        auto root=[&](unsigned i) {
            while (parent.at(i)!=i) i=parent[i];
            return i;
        };
        unsigned trace_count=0;
        for (auto [i,j]:links) {
            auto a=root(i),b=root(j);
            if (a==b) ++trace_count;
            else parent[b]=a;
        }
        std::array<const pencil*,16> start{};
        polynomial p;
        p.add({},weight);
        for (const auto& [i,x]:ends) {
            const auto j=root(i);
            if (start[j]) {
                p=p.times(*start[j],x);
                start[j]=nullptr;
            } else start[j]=&x;
        }
        for (auto x:start) if (x) throw std::logic_error("Unpaired spin in boson cycle");
        moments.add(out,p,trace_count);
    }
};

struct leg {
    std::string field;
    unsigned slot;
    pencil momentum;
};
struct choice {
    joins product;
    int sign=1;
};
struct block {
    std::vector<choice> choices;
    void paired(leg a,leg b,leg c,leg d,int weight) {
        choice x;
        x.sign=weight;
        x.product.pair(a.slot,b.slot);
        x.product.pair(c.slot,d.slot);
        choices.push_back(x);
    }
    // The cyclic three-vector product is a sum of three pairings.
    void triplet(const leg& x,const leg& y,const leg& z) {
        choice t;
        t.product.pair(x.slot,y.slot);
        t.product.insert(z.slot,x.momentum-y.momentum);
        choices.push_back(t);
    }
    template<class T,class Get>
    T prepare(const model& sm,const symbolic::inputs& d,Get get,const std::vector<leg>& ports) {
        std::vector<leg> charged,neutral;
        unsigned scalars=0;
        for (const auto& p:ports) {
            const auto& f=sm.particle(p.field);
            if (f.color!=1) throw std::invalid_argument("Expected a colorless end");
            if (f.spin2==0 && f.name=="h") ++scalars;
            else if (f.spin2==2) (f.name=="W+"?charged:neutral).push_back(p);
            else throw std::invalid_argument("Unsupported bosonic spin sum");
        }
        auto ordered=[](const leg& a,const leg& b){return a.field>b.field;};
        std::sort(charged.begin(),charged.end(),ordered); // W-, W+
        if (scalars==ports.size()) {
            choices.emplace_back();
            return -get(d.scalar(scalars));
        }
        if (scalars) {
            const auto& v=charged.empty()?neutral:charged;
            if (v.size()!=2 || scalars+2!=ports.size() || v[0].field!=sm.antiparticle(v[1].field))
                throw std::invalid_argument("Expected conjugate scalar couplings");
            choice t;
            t.product.pair(v[0].slot,v[1].slot);
            choices.push_back(t);
            const T g=get(d.vector_higgs(v[0].field));
            // The local scalar pairing comes from the two crossed mass
            // insertions in collect_cubic_sewings.
            return scalars==1?g:g/get(d.v);
        }
        if (ports.size()==3 && charged.size()==2) {
            const auto &x=charged[0],&y=charged[1],&z=neutral.at(0);
            triplet(x,y,z);triplet(y,z,x);triplet(z,x,y);
            return get(d.vector_triplet(z.field));
        }
        // The same double-curl difference that generates the open
        // contacts for tree sewing. Keep both neutral slots open,
        // including a photon which can join either helicity.
        if (ports.size()==4 && (charged.size()==2 || charged.size()==4)) {
            const bool four=charged.size()==4;
            const auto x=charged[0],y=charged[1],u=four?charged[2]:neutral.at(0),
                       v=four?charged[3]:neutral.at(1);
            paired(x,y,u,v,2);
            paired(x,u,y,v,-1);
            paired(x,v,y,u,-1);
            if (!four) return -get(d.vector_triplet(u.field))*get(d.vector_triplet(v.field));
            const T a=get(d.vector_triplet("A.+")),z=get(d.vector_triplet("Z"));
            return a*a+z*z;
        }
        throw std::invalid_argument("Unsupported boson product");
    }
};

template<class T> struct path {
    std::vector<T> masses; // squared, loop momentum link first
    std::vector<pencil> shifts;
    struct piece {
        T coefficient;
        bool dual;
        expansion terms;
    };
    std::vector<piece> pieces;
    unsigned rank=2;

    // Input momenta are all incoming, sum to zero, and contain no
    // integration momentum. The signs are those of the radial rotation
    // and the vector spin products. The momentum at the last link is k.
    template<class Get>
    path(const model& sm,const symbolic::inputs& d,Get get,const loop_sewing::planner& plan,
         const loop_sewing::cycle& cycle,const std::vector<leg>& external) {
        const auto& corners=cycle.corners;
        const unsigned n=corners.size();
        if (n<2 || n>4) throw std::invalid_argument("Expected a bubble, triangle or box");
        std::vector<block> blocks(n);
        T coefficient=get(d.a.exact(mpq_class(n%2?-1:1,cycle.symmetry_divisor)));
        pencil chord;
        joins open;
        for (const auto& arm:external)
            if (sm.particle(arm.field).spin2==2) open.insert(arm.slot,basis(arm.slot));
        const auto k=basis(0);
        for (unsigned i=0;i<n;++i) {
            const auto& port=corners[i];
            const auto& previous=corners[(i+n-1)%n].next;
            const T mass=get(d.mass(previous));
            masses.push_back(mass*mass);
            if (i) shifts.push_back(chord);
            std::vector<leg> ends{{previous,2*i,k+chord}};
            for (unsigned j=0;j<external.size();++j) if ((port.leaves>>j)&1) {
                ends.push_back(external[j]);
                chord=chord+external[j].momentum;
            }
            ends.push_back({plan.conjugate(port.next),2*i+1,(-1)*(k+chord)});
            coefficient=coefficient*blocks[i].prepare<T>(sm,d,get,ends);
        }
        if (!chord.empty()) throw std::logic_error("Open momentum routing");
        integrate moments{shifts,{}};
        for (unsigned mask=0;mask<(1u<<n);++mask) {
            auto joined=open;
            T weight=coefficient;
            bool allowed=true;
            for (unsigned i=0;i<n;++i) {
                const auto& line=sm.particle(corners[(i+n-1)%n].next);
                const unsigned a=2*i,b=(2*i+2*n-1)%(2*n);
                if (mask&(1u<<i)) {
                    if (line.spin2!=2 || line.mass=="0") {allowed=false;break;}
                    const auto p=i?k+shifts[i-1]:k;
                    joined.insert(a,p);joined.insert(b,p);
                    weight=weight/masses[i];
                } else if (line.spin2==2) {
                    joined.pair(a,b);
                    weight=-weight;
                }
            }
            if (!allowed) continue;
            piece part{weight,!mask,{}};
            auto close=[&](auto& self,unsigned i,joins& state,int sign)->void {
                if (i==n) return state.close(moments,part.terms,sign);
                for (const auto& c:blocks[i].choices) {
                    const auto size=state.links.size(),ends=state.ends.size();
                    for (auto link:c.product.links) state.links.push_back(link);
                    for (auto end:c.product.ends) state.ends.push_back(end);
                    self(self,i+1,state,sign*c.sign);
                    state.links.resize(size);state.ends.resize(ends);
                }
            };
            close(close,0,joined,1);
            for (const auto& [t,x]:part.terms) rank=std::max(rank,dyad_moments::rank(t.index));
            if (!part.terms.empty()) pieces.push_back(std::move(part));
        }
        if (rank>6) throw std::logic_error("Unreduced high-rank bosonic contraction");
    }
};
} // namespace hepcat::sm_loop::boson_cycle
