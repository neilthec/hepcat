// A coefficient calculation with no external momenta, wavefunctions,
// masses or regulator assigned. The four entries of a dyad are independent
// variables. All internal spin indices are contracted before integration.
#include "qed_loop_formula.hpp"
#include "reduce.hpp"
#include <algorithm>
#include <cmath>
#include <map>
#include <sstream>
#include <stdexcept>

namespace hepcat::qed_loop {
namespace {
using matrix=std::array<Id,4>; // also holds a pair of two-component ends
using power=std::array<unsigned char,4>;
using polynomial=std::map<power,Id>;
struct term { unsigned r; power ex; Id id; };
struct product {
    cycle c;
    std::vector<term> terms;
    Id local,A,B,Pi;
    int sign;
};
struct branch { leg type; matrix p,ends; };
int size_of(mask a) { return __builtin_popcountll(a); }
int parity(mask x,mask y) {
    int k=0;
    for (;x;x&=x-1) k+=size_of(y&((x&-x)-1));
    return k;
}
struct spin_algebra {
    Algebra a;
    Id zero=a.integer(0),one=a.integer(1),minus=a.integer(-1),m=a.atom("Me");
    matrix empty{zero,zero,zero,zero};
    Id plus(Id x,Id y) { return a.add({x,y}); }
    Id mul(Id x,Id y) { return a.mul({x,y}); }
    Id neg(Id x) { return mul(minus,x); }
    Id sub(Id x,Id y) { return plus(x,neg(y)); }
    matrix adj(const matrix& x) { return {x[3],neg(x[1]),neg(x[2]),x[0]}; }
    matrix unit(unsigned i) { auto e=empty; e.at(i)=one; return e; }
    matrix scale(matrix x,Id k) { for(auto& e:x) e=mul(e,k); return x; }
    matrix add(matrix x,const matrix& y) {
        for(int i=0;i<4;++i) x[i]=plus(x[i],y[i]);
        return x;
    }
    Id pair(const matrix& x,const matrix& y) {
        return a.add({mul(x[0],y[0]),mul(x[1],y[1]),mul(x[2],y[2]),mul(x[3],y[3])});
    }
    Id square(const matrix& x) {return sub(mul(x[0],x[3]),mul(x[1],x[2]));}
    Id dot(const matrix& x,const matrix& y) {
        return mul(a.exact(mpq_class(1,2)),pair(x,{y[3],neg(y[2]),neg(y[1]),y[0]}));
    }
    matrix insert(const matrix& p,const matrix& w,bool dual) {
        matrix result{};
        for (unsigned h:{0u,1u}) {
            const auto t=(bool(h)!=dual)?adj(p):p;
            const int base=2*(1-h);
            for (int i=0;i<2;++i) {
                const int j=dual?i:2*i;
                result[2*h+i]=plus(mul(t[j],w[base]),mul(t[j+(dual?2:1)],w[base+1]));
            }
        }
        return result;
    }
    // Invert the dyad pairing, X.J = row (X column), before continuing.
    matrix join(const matrix& row,const matrix& column) {
        matrix v;
        for(int i=0;i<4;++i) v[i]=pair(row,insert(unit(i),column,false));
        return scale({v[3],neg(v[2]),neg(v[1]),v[0]},a.integer(2));
    }
    matrix link(const matrix& p,const matrix& w,bool dual) {
        return add(scale(w,m),scale(insert(p,w,dual),dual?minus:one));
    }
    matrix external_atom(const std::string& head,unsigned i) {
        matrix x;
        for(int j=0;j<4;++j)
            x[j]=a.call(head,{a.integer(i+1),a.integer(1+j/2),a.integer(1+j%2)});
        return x;
    }
    void push(polynomial& p,power ex,Id k) {
        if(k==zero) return;
        const auto it=p.find(ex);
        if(it==p.end()) p.emplace(ex,k);
        else if((it->second=plus(it->second,k))==zero) p.erase(it);
    }
    polynomial trace(const polynomial& p) {
        // T = d00 d11 - d01 d10. One contraction removes two insertions.
        polynomial out;
        for(auto& [k,v]:p) for(int j:{0,1}) {
            auto lower=k;
            if(k[j]&&k[3-j]) {
                --lower[j]; --lower[3-j];
                push(out,lower,mul(a.integer((j?-1:1)*k[j]*k[3-j]),v));
            }
        }
        return out;
    }
};

struct builder : spin_algebra {
    mask electrons=0,positrons=0;
    std::map<mask,branch> trees;
    explicit builder(const std::vector<leg>& species) {
        if(species.size()<2 || species.size()>64)
            throw std::invalid_argument("Expected two to 64 QED legs");
        for(unsigned i=0;i<species.size();++i) {
            const auto b=mask{1}<<i;
            const leg l=species[i];
            if(l==leg::electron) electrons|=b;
            else if(l==leg::positron) positrons|=b;
            else if(l!=leg::photon) throw std::invalid_argument("Unknown QED end");
            trees.emplace(b,branch{l,external_atom("LoopP",i),
                external_atom(l==leg::photon?"LoopPolarization":"LoopWave",i)});
        }
        if(size_of(electrons)!=size_of(positrons))
            throw std::invalid_argument("Unbalanced charged QED ends");
    }
    int charge(mask a) const {return size_of(a&electrons)-size_of(a&positrons);}
    bool possible(mask a) const {return (a&(electrons|positrons)) || !(a&(a-1));}
    const branch& get(mask g) {
        auto old=trees.find(g);
        if(old!=trees.end()) return old->second;
        const int net=charge(g);
        const bool dual=net<0;
        branch t{!net?leg::photon:(dual?leg::positron:leg::electron),empty,empty};
        for(mask b=g;b;b&=b-1) t.p=add(t.p,trees.at(b&-b).p);
        Id d=square(t.p);
        if(net) d=sub(d,a.pow(m,2));
        for(mask u=(g-1)&g;u;u=(u-1)&g) {
            const mask v=g^u;
            if (charge(u)!=(dual?-1:1) || !possible(u) || !possible(v)) continue;
            const auto& x=get(u).ends;
            const auto& y=get(v).ends;
            const auto swaps=parity(u&electrons,v&electrons)+parity(u&positrons,v&positrons)+size_of(v&electrons);
            auto z=net?insert(y,x,dual):join(y,x);
            t.ends=add(t.ends,swaps%2?scale(z,minus):z);
        }
        if(net) t.ends=link(t.p,t.ends,dual);
        t.ends=scale(t.ends,a.pow(d,-1));
        return trees.emplace(g,t).first->second;
    }
    polynomial numerator(const cycle& c,bool no_shift) {
        polynomial out;
        for(int h=0;h<4;++h) {
            std::map<power,matrix> word{{{},unit(h)}};
            auto incoming=c.links.back();
            matrix shift=empty;
            for(unsigned i=0;i<c.blocks.size();++i) {
                const auto& t=get(c.blocks[i]);
                if(!no_shift) shift=add(shift,t.p);
                const auto e=c.links[i];
                bool dual=e==edge::backward;
                std::map<power,matrix> next;
                auto append=[&](power k,const matrix& w) {
                    auto [it,fresh]=next.emplace(k,w);
                    if(!fresh) it->second=add(it->second,w);
                };
                for(auto& [k,b]:word) {
                    matrix x;
                    if(incoming==edge::photon) x=insert(b,t.ends,t.type==leg::positron);
                    else if(t.type==leg::photon) x=insert(t.ends,b,incoming==edge::backward);
                    else x=incoming==edge::forward?join(t.ends,b):join(b,t.ends);
                    if(e==edge::photon) { append(k,x); continue; }
                    append(k,link(shift,x,dual));
                    for(int j=0;j<4;++j) {
                        auto raised=k;
                        ++raised[j];
                        append(raised,scale(insert(unit(j),x,dual),dual?minus:one));
                    }
                }
                word.swap(next);
                incoming=e;
            }
            for(const auto& [k,b]:word) push(out,k,b[h]);
        }
        return out;
    }
    product close(const cycle& c,const std::vector<leg>& legs) {
        product t{c,{},zero,zero,zero,zero,fermion_sign(c,legs)};
        const int n=int(c.blocks.size());
        if(n==2) {
            auto i=get(c.blocks[0]).type==leg::positron?1:0;
            const auto& x=get(c.blocks[i]);
            const auto& y=get(c.blocks[1-i]);
            if(x.type==leg::photon)
                t.Pi=sub(mul(dot(x.p,x.ends),dot(x.p,y.ends)),mul(square(x.p),dot(x.ends,y.ends)));
            else {
                t.A=pair(y.ends,insert(x.p,x.ends,false));
                t.B=mul(m,pair(y.ends,x.ends));
            }
            return t;
        }
        const bool closed=std::find(c.links.begin(),c.links.end(),edge::photon)==c.links.end();
        if(closed) t.sign=-t.sign;
        polynomial p=numerator(c,false);
        mpq_class factorial=1;
        for(int r=0;!p.empty();++r) {
            mpq_class weight=((n+r)%2?-1:1)/factorial;
            for(int j=2;j<=n-3-r;++j) weight*=j;
            for(auto& [k,v]:p) t.terms.push_back({unsigned(r),k,mul(a.exact(weight),v)});
            p=trace(p);
            factorial*=r+1;
        }
        if(n==4 && closed) {
            // The zero-shift subtraction uses the same probes and trees.
            auto at_zero=[&](const polynomial& q) {return q.count({})?q.at({}):zero;};
            const auto q=numerator(c,true);
            t.local=sub(mul(at_zero(trace(q)),a.pow(m,-2)),mul(at_zero(q),a.pow(m,-4)));
        }
        return t;
    }
};
} // namespace

struct loop_formula::data : builder {
    std::vector<leg> legs;
    std::vector<std::string> masses;
    std::vector<product> cycles;
    std::vector<Id> expressions;
    Id full;

    // Integrate the radial variable exactly. x_j are barycentric simplex
    // coordinates. The logarithm and local pieces use mu=m. Only the
    // remaining scalar parameter integration is left to LoopSimplex.
    Id integrated(const product& t) {
        const auto& c=t.c;
        const auto n=c.blocks.size();
        Id result=t.local;
        const auto ee=a.atom("EE"),pi=a.atom("Pi");
        Id overall=a.mul({a.integer(t.sign*(size_of(electrons)%2?-1:1)),
                          a.pow(ee,long(legs.size())-2)});
        if(n==2) {
            const auto q=square(get(c.blocks[0]).p);
            // These three renormalized functions already contain e^2/(16 pi^2).
            auto ff=[&](const std::string& name) {
                return a.call(name,{q,m,ee,a.atom("LoopLambda")});
            };
            return mul(overall,a.add({mul(t.A,ff("LoopRenA")),mul(t.B,ff("LoopRenB")),
                                      mul(t.Pi,ff("LoopRenPi"))}));
        }
        auto center=empty,q=empty;
        std::vector<matrix> shifts;
        std::vector<Id> xs;
        Id F=zero;
        for(unsigned i=0;i<n;++i) {
            auto x=a.call("LoopX",{a.integer(i+1)});
            auto mass=c.links[i]==edge::photon?a.atom("LoopLambda"):m;
            F=plus(F,mul(x,a.pow(mass,2)));
            q=add(q,get(c.blocks[i]).p);
            center=add(center,scale(q,neg(x)));
            for(unsigned j=0;j<i;++j)
                F=sub(F,a.mul({x,xs[j],square(add(q,scale(shifts[j],minus)))}));
            xs.push_back(x);
            shifts.push_back(q);
        }
        std::vector<std::vector<Id>> by_trace(n/2+1);
        for(const auto& u:t.terms) {
            auto x=u.id;
            for(int j=0;j<4;++j) if(u.ex[j]) x=mul(x,a.pow(center[j],u.ex[j]));
            by_trace.at(u.r).push_back(x);
        }
        for(unsigned r=0;r<by_trace.size();++r) if(!by_trace[r].empty()) {
            Id weight=r+2==n ? neg(a.call("Log",{mul(F,a.pow(m,-2))}))
                              : a.pow(F,long(r)+2-long(n));
            if(n==3 && r==1)
                weight=plus(weight,sub(a.call("LoopField",{m,a.atom("LoopLambda")}),one));
            result=plus(result,mul(weight,a.add(by_trace[r])));
        }
        return a.mul({overall,a.pow(ee,2),a.exact(mpq_class(1,16)),a.pow(pi,-2),
                      a.call("LoopSimplex",{a.integer(n),result})});
    }
    explicit data(std::vector<leg> labels):builder(labels),legs(std::move(labels)) {
        for(auto l:legs) masses.push_back(l==leg::photon?"0":"Me");
        for_each_cycle(legs,[&](const cycle& c){
            cycles.push_back(close(c,legs));
            expressions.push_back(integrated(cycles.back()));
        });
        full=a.add(expressions);
    }

    // Print every repeated non-atomic operation once. A single exact
    // component expression is still available for algebraic manipulation.
    std::string display(bool tex) const {
        Algebra out;
        std::map<Id,Id> saved;
        std::ostringstream text;
        if(!tex) text<<"Module[{HEPCATNative"<<char(96)<<"Symbols"<<char(96)<<"LoopTmp},\n";
        auto convert=[&](auto&& self,Id id)->Id {
            if(auto it=saved.find(id);it!=saved.end()) return it->second;
            const auto& n=a.node(id);
            if(!n.compound) return out.atom(n.head);
            std::vector<Id> args;
            for(Id child:n.args) args.push_back(self(self,child));
            Id rhs=out.raw(n.head,args,true);
            if(id==full || n.head=="Rational" || n.head=="LoopX" ||
               n.head=="LoopP" || n.head=="LoopPolarization" || n.head=="LoopWave")
                return rhs;
            auto label=out.call("LoopTmp",{out.integer(long(saved.size())+1)});
            amp_expression r(out,rhs,masses),l(out,label,masses);
            if(tex) text<<l.latex()<<" &= "<<r.latex()<<" \\\\[2pt]\n";
            else text<<l.mathematica(false)<<" = "<<r.mathematica(false)<<";\n";
            return saved[id]=label;
        };
        auto result=convert(convert,full);
        amp_expression last(out,result,masses);
        if(tex) text<<"\\mathcal M^{(1)} &= "<<last.latex()<<"\n";
        else text<<last.mathematica()<<"]\n";
        return text.str();
    }
};

loop_formula::loop_formula(std::vector<leg> labels):storage(std::make_shared<data>(std::move(labels))) {}
std::size_t loop_formula::cycles() const {return storage->cycles.size();}
amp_expression loop_formula::cycle_expression(std::size_t i) const {
    return amp_expression(storage->a,storage->expressions.at(i),storage->masses);
}
std::string loop_formula::latex() const {return storage->display(true);}
std::string loop_formula::mathematica() const {return storage->display(false);}

namespace {
unsigned entry(const Algebra& a,Id x) { return unsigned(std::stoul(a.node(x).head)-1); }
std::string source(const Node& n) {
    if(n.head=="LoopWave") return "wave";
    if(n.head=="LoopP") return "p";
    if(n.head=="LoopPolarization") return "polarization";
    throw std::logic_error("Unknown external loop coefficient "+n.head);
}
value element(const momentum& p,unsigned i) {
    const value I(0,1);
    return std::array<value,4>{p[0]-p[3],-p[1]+I*p[2],-p[1]-I*p[2],p[0]+p[3]}.at(i);
}
} // namespace

prepared_loop loop_formula::prepare(const one_loop& engine,const std::vector<external>& legs) const {
    const auto& d=*storage;
    if(d.legs.size()!=legs.size()) throw std::invalid_argument("Unexpected QED multiplicity");
    for(unsigned i=0;i<legs.size();++i)
        if(legs[i].type!=d.legs[i]) throw std::invalid_argument("Unexpected QED ordering");
    std::map<Id,value> cache;
    auto eval=[&](auto&& self,Id k)->value {
        if(auto it=cache.find(k);it!=cache.end()) return it->second;
        const auto& n=d.a.node(k);
        mpq_class v;
        value r;
        if(d.a.number(k,v)) r=std::stold(v.get_num().get_str())/std::stold(v.get_den().get_str());
        else if(n.head=="Me") r=engine.inputs().mass;
        else if(n.head=="Plus") { for(auto i:n.args) r+=self(self,i); }
        else if(n.head=="Times") { r=1; for(auto i:n.args) r*=self(self,i); }
        else if(n.head=="Power") {
            auto x=self(self,n.args[0]);
            int p=std::stoi(d.a.node(n.args[1]).head);
            if(x==value{} && p<0) throw std::domain_error("Tree current on a pole");
            r=std::pow(x,p);
        } else {
            const auto& l=legs.at(entry(d.a,n.args.at(0)));
            auto i=entry(d.a,n.args[1]),j=entry(d.a,n.args[2]);
            if(source(n)=="wave") r=l.wave[i][j];
            else r=element(n.head=="LoopP"?l.p:l.polarization,2*i+j);
        }
        return cache[k]=r;
    };
    std::vector<sewn_terms> reduced;
    for(const auto& t:d.cycles) {
        auto& s=reduced.emplace_back();
        s.A=eval(eval,t.A); s.B=eval(eval,t.B); s.Pi=eval(eval,t.Pi); s.local=eval(eval,t.local);
        for(const auto& term:t.terms)
            s.terms.push_back({term.r,term.ex,eval(eval,term.id)});
    }
    return integrate_formula(engine,legs,reduced);
}

// Emit only the already contracted coefficients. No numerical value or
// model table enters this step. The generated code uses the same moment
// integration and pole subtractions as the interpreted formula.
void loop_formula::write_cpp(std::ostream& out) const {
    const auto& d=*storage;
    out<<"#pragma once\n#include \"qed_loop_formula.hpp\"\n#include <stdexcept>\n"
       <<"namespace hepcat::qed_loop {\ninline prepared_loop qed_";
    for(auto l:d.legs) out<<(l==leg::electron?'e':l==leg::positron?'E':'A');
    out<<"(const one_loop& engine,const std::vector<external>& legs) {\n"
       <<"    if(legs.size()!="<<d.legs.size();
    for(unsigned i=0;i<d.legs.size();++i)
        out<<" || legs["<<i<<"].type!=leg::"<<(d.legs[i]==leg::electron?"electron":
                         d.legs[i]==leg::positron?"positron":"photon");
    out<<") throw std::invalid_argument(\"Unexpected QED legs\");\n"
       <<"    const value I(0,1);\n"
       <<"    auto dyad=[&](const momentum& p,unsigned j){return std::array<value,4>{"
       <<"p[0]-p[3],-p[1]+I*p[2],-p[1]-I*p[2],p[0]+p[3]}.at(j);};\n"
       <<"    std::vector<sewn_terms> t("<<d.cycles.size()<<");\n";
    std::map<Id,std::string> cache;
    auto emit=[&](auto&& self,Id id)->std::string {
        if(auto it=cache.find(id);it!=cache.end()) return it->second;
        const auto& n=d.a.node(id);
        std::ostringstream x;
        mpq_class v;
        if(d.a.number(id,v)) x<<"value("<<v.get_num()<<".L/"<<v.get_den()<<".L)";
        else if(n.head=="Me") x<<"value(engine.inputs().mass)";
        else if(n.head=="Plus" || n.head=="Times") {
            for(unsigned j=0;j<n.args.size();++j)
                x<<(j==0?"":n.head=="Plus"?" + ":" * ")<<self(self,n.args[j]);
        } else if(n.head=="Power")
            x<<"std::pow("<<self(self,n.args[0])<<","<<d.a.node(n.args[1]).head<<")";
        else {
            auto i=entry(d.a,n.args.at(0)),h=entry(d.a,n.args[1]),c=entry(d.a,n.args[2]);
            if(source(n)=="wave") x<<"legs["<<i<<"].wave["<<h<<"]["<<c<<"]";
            else x<<"dyad(legs["<<i<<"]."<<source(n)<<","<<2*h+c<<")";
        }
        auto label="c"+std::to_string(cache.size());
        out<<"    const value "<<label<<" = "<<x.str()<<";\n";
        return cache[id]=label;
    };
    for(unsigned i=0;i<d.cycles.size();++i) {
        const auto& c=d.cycles[i];
        for(auto item:{std::make_pair("A",c.A),{"B",c.B},{"Pi",c.Pi},{"local",c.local}}) {
            if(item.second==d.zero) continue;
            auto x=emit(emit,item.second);
            out<<"    t["<<i<<"]."<<item.first<<" = "<<x<<";\n";
        }
        for(const auto& t:c.terms) {
            auto x=emit(emit,t.id);
            out<<"    t["<<i<<"].terms.push_back({"<<t.r<<",{";
            for(unsigned j=0;j<4;++j) out<<(j?",":"")<<int(t.ex[j]);
            out<<"},"<<x<<"});\n";
        }
    }
    out<<"    return integrate_formula(engine,legs,t);\n}\n}\n";
    if(!out) throw std::runtime_error("Could not emit QED coefficients");
}
} // namespace hepcat::qed_loop
