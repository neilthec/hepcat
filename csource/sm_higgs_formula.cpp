// Reduce a sewn scalar process before assigning any numerical momenta.
// On a circuit each scalar end leaves the species unchanged.
#include "sm_higgs_runtime.hpp"
#include "sm_triangle.hpp"
#include "sm_equal_mass_limit.hpp"
#include <sstream>
#include "sm_weak_sewing.hpp"
#include "reduce.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <map>
#include <ostream>
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
using namespace loop_sewing;
using R=long double;
using C=std::complex<R>;
using ids=std::vector<Id>;
using exponents=std::array<int,4>;
using sum=std::map<exponents,Id>;
std::string mass_label(const model_particle& particle) {
    // The runtime uses a single bound SM. Remove the model scope for
    // scalar labels so a generated expression is directly printable.
    const auto& s=particle.mass;
    const auto first=s.find('"');
    if (first==std::string::npos) return s;
    return s.substr(first+1,s.find('"',first+1)-first-1);
}
constexpr R pi=3.141592653589793238462643383279502884L;
struct builder {
    Algebra& a;
    const unsigned n;
    Id z=a.integer(0),one=a.integer(1),two=a.integer(2),minus=a.integer(-1);
    Id h=a.pow(a.atom("Mh"),2),v=a.atom("vev"),D=a.atom("D");
    Id add(ids l) const { return a.add(std::move(l)); }
    Id mul(ids l) const { return a.mul(std::move(l)); }
    Id sub(Id x,Id y) const { return add({x,mul({minus,y})}); }
    Id half(Id x) const { return mul({a.exact(mpq_class(1,2)),x}); }
    Id div(Id x,Id y) const { return mul({x,a.pow(y,-1)}); }
    Id s(mask m) const {
        if (m&1) m^=(mask{1}<<n)-1;
        if (!m) return z;
        if (__builtin_popcountll(m)!=2 || n==3) return h;
        const auto complement=((mask{1}<<n)-1)^m;
        return a.atom("s1"+std::to_string(1+__builtin_ctzll(complement^1)));
    }
    Id coupling(unsigned k) const { return mul({a.integer(3),h,a.pow(v,2-int(k))}); }
    void accumulate(sum& w, exponents e,Id x) const {
        const auto it=w.find(e);
        if (it==w.end()) w.emplace(e,x);
        else it->second=add({it->second,x});
    }
};

// A loop dyad L_i has determinant d_i + m^2. Thus twice the inner
// product of two loop dyads is d_i+d_j+2m^2-s_ij. Cancel the d's before
// integration and reduce the remaining powers by symmetric integration.
struct circle : builder {
    const std::vector<corner>& c;
    Id mass,m2;
    int k;
    circle(const builder& b,const cycle& loop,Id m)
        :builder(b),c(loop.corners),mass(m),m2(a.pow(mass,2)),k(int(c.size())) {}
    Id dist(int i,int j) const { return s(c[i].shift^c[j].shift); }
    sum dot(const sum& p,int i,int j) const {
        sum out;
        const auto constant=sub(m2,half(dist(i,j)));
        for (const auto& [e,w]:p) {
            accumulate(out,e,mul({constant,w}));
            for (auto index:{i,j}) {
                auto power=e;
                ++power[index];
                accumulate(out,power,half(w));
            }
        }
        return out;
    }
    // The trace of an even word is the alternating sum over pairings,
    // obtained by commuting a dyad through the adjugates. Odd words vanish.
    void trace(sum& out,const sum& p,unsigned bits,int sign) const {
        if (bits==0) {
            for (const auto& [e,w]:p)
                accumulate(out,e,mul({a.integer(sign),w}));
            return;
        }
        const int i=__builtin_ctz(bits);
        bits^=1u<<i;
        for (auto b=bits;b;b&=b-1) {
            const int j=__builtin_ctz(b);
            trace(out,dot(p,i,j),bits^(1u<<j),sign);
            sign=-sign;
        }
    }
    sum numerator(int spin) const {
        if (spin==0) return {{{},one}};
        sum out;
        for (unsigned bits=0;bits<(1u<<k);++bits) {
            const int count=__builtin_popcount(bits);
            if (spin==1) {
                if (count%2) continue;
                trace(out,{{{},mul({a.integer(4),a.pow(mass,k-count)})}},bits,1);
            } else if (!bits) accumulate(out,{},D);
            else {
                // Trace of the ordered product of symmetric spin sums.
                sum p{{{},mul({a.integer(count%2?-1:1),a.pow(m2,-count)})}};
                int previous=31-__builtin_clz(bits);
                for (auto b=bits;b;b&=b-1) {
                    const int next=__builtin_ctz(b);
                    p=dot(p,previous,next);
                    previous=next;
                }
                for (const auto& [e,w]:p) accumulate(out,e,w);
            }
        }
        return out;
    }
    Id bubble(int i,int j) const { return a.call("LoopB0",{dist(i,j),m2,m2}); }
    Id triangle(int i,int j,int l) const {
        ids p{dist(i,j),dist(j,l),dist(l,i)};
        std::sort(p.begin(),p.end()); // equal internal masses
        p.insert(p.end(),3,m2);
        return a.call("LoopC0",p);
    }
    Id reduce(const exponents& powers) const {
        std::vector<int> kept,extra;
        for (int i=0;i<k;++i) {
            if (!powers[i]) kept.push_back(i);
            for (int j=1;j<powers[i];++j) extra.push_back(i);
        }
        if (kept.empty()) return z; // no scale after all poles cancel
        const int i=kept[0];
        const auto A=a.call("LoopTadpole",{m2});
        if (kept.size()==1) {
            if (extra.empty()) return A;
            if (extra.size()==1) return mul({dist(i,extra[0]),A});
        } else if (kept.size()==2) {
            const int j=kept[1];
            const auto B=bubble(i,j);
            if (extra.empty()) return B;
            const int l=extra[0];
            const auto x=dist(i,l),y=dist(j,l),p=dist(i,j);
            if (extra.size()==1) return add({A,mul({half(sub(add({x,y}),p)),B})});
            if (extra.size()==2) {
                const int r=extra[1];
                const auto u=dist(i,r),w=dist(j,r);
                const auto pr=half(sub(add({p,x}),y)),pt=half(sub(add({p,u}),w));
                const auto rt=half(sub(add({x,u}),dist(l,r)));
                // Retain the second parameter moment. Extracting it from
                // (parallel-transverse)/p would fail at zero transfer.
                const auto B11=a.call("LoopB2",{p,m2,m2});
                const auto parallel=add({half(A),mul({half(half(p)),B})});
                const auto transverse=div(sub(add({A,mul({m2,B})}),parallel),sub(D,one));
                return add({mul({sub(add({y,w}),p),A}),
                    mul({sub(mul({x,u}),add({mul({pr,u}),mul({pt,x})})),B}),
                    mul({a.integer(4),rt,transverse}),
                    mul({a.integer(4),pr,pt,B11})});
            }
        } else if (kept.size()==3) {
            const int j=kept[1],l=kept[2];
            const auto C0=triangle(i,j,l);
            if (extra.empty()) return C0;
            const int r=extra.at(0);
            const auto x=dist(i,j),y=dist(i,l),u=dist(i,r);
            // Shift k to the first retained line. With positive shifts
            // D_r = D_i + u + 2 k.r. Integrate k in the original two
            // directions, without inverting their scalar-product matrix.
            const auto xu=half(sub(add({x,u}),dist(j,r)));
            const auto yu=half(sub(add({y,u}),dist(l,r)));
            const auto moment=[&](int index){
                return a.call("LoopPairC",{a.integer(index),z,x,dist(j,l),y,m2,m2,m2});
            };
            return add({bubble(j,l),mul({u,C0}),mul({two,xu,moment(1)}),
                        mul({two,yu,moment(2)})});
        } else if (kept.size()==4 && extra.empty()) {
            // Four on-shell identical external particles.
            const auto x=dist(0,2),y=dist(1,3);
            return a.call("LoopD0",{h,h,h,h,std::min(x,y),std::max(x,y),m2,m2,m2,m2});
        }
        throw std::logic_error("Unexpected degree after closing the scalar ends");
    }
    Id integrated(int spin) const {
        ids words;
        for (const auto& [e,w]:numerator(spin)) words.push_back(mul({w,reduce(e)}));
        return add(words);
    }
};
} // namespace

struct higgs_formula::data {
    model sm;
    unsigned n;
    ew_sector sector;
    Algebra a;
    Id born,variation,loop,renormalized;
    std::map<std::string,Id> contributions;
    std::size_t products=0;
    data(const model& m,unsigned legs,ew_sector which):sm(m),n(legs),sector(which) {
        if (n!=3 && n!=4) throw std::invalid_argument("Scalar master basis implemented for three and four Higgs ends");
        if (which<ew_sector::bosons || which>ew_sector::full)
            throw std::invalid_argument("Invalid EW sector");
        planner generate(sm);
        const builder b{a,n};
        std::map<std::string,ids> sums;
        generate.for_each_configuration(species(n,"h"),[&](const configuration& t) {
            const auto& c=t.loop.corners;
            const auto& particle=sm.particle(c.front().next);
            if ((which==ew_sector::fermions && particle.spin2!=1) ||
                (which==ew_sector::bosons && particle.spin2==1)) return true;
            const auto mass=a.atom(mass_label(particle));
            circle words(b,t.loop,mass);
            ids factors{a.exact(mpq_class(t.sign(),16*t.loop.symmetry_divisor)),
                        a.pow(a.atom("Pi"),-2),a.integer(particle.color)};
            for (const auto& corner:c) {
                if (sm.particle(corner.next).name!=particle.name)
                    throw std::invalid_argument("Mixed scalar cycle requires unequal-mass moments");
                const unsigned ends=corner.attachment.children.size();
                switch (particle.spin2) {
                case 0: factors.push_back(b.coupling(2+ends)); break;
                case 1: factors.push_back(b.div(mass,b.v)); break;
                case 2: factors.push_back(b.mul({b.two,a.pow(mass,2),a.pow(b.v,-int(ends))})); break;
                default: throw std::invalid_argument("Unsupported scalar insertion");
                }
            }
            for (const auto& [arm,j]:t.branches) {
                if (arm->field!="h") throw std::invalid_argument("Expected scalar tree");
                factors.push_back(b.div(b.coupling(1+j->children.size()),b.sub(b.s(arm->leaves),b.h)));
            }
            factors.push_back(words.integrated(particle.spin2));
            sums[particle.name].push_back(b.mul(factors));
            ++products;
            return true;
        });
        ids all;
        for (const auto& [name,terms]:sums) {
            const auto f=b.add(terms);
            contributions[name]=f;
            all.push_back(f);
        }
        loop=b.add(all);
        // First variation of the all-incoming scalar tree. The shift of
        // the minimum acts on the potential, not on an internal pole mass.
        const auto dm=a.atom("DeltaMh2"),dz=a.atom("DeltaZh"),dv=a.atom("DeltaV");
        const auto potential=b.div(b.add({dm,b.div(a.atom("DeltaTadpole"),b.v)}),b.h);
        auto relative=[&](int k) { return b.sub(potential,b.mul({a.integer(k-2),dv})); };
        const auto g3=b.coupling(3);
        born=b.mul({b.minus,b.coupling(n)});
        variation=b.mul({born,relative(n)});
        if (n==4) for (mask pair:{3u,5u,9u}) {
            const auto pole=b.sub(b.s(pair),b.h);
            const auto exchange=b.div(b.mul({b.minus,a.pow(g3,2)}),pole);
            born=b.add({born,exchange});
            variation=b.add({variation,b.mul({exchange,b.add({b.mul({b.two,relative(3)}),b.div(dm,pole)})})});
        }
        variation=b.add({variation,b.mul({b.half(a.integer(n)),dz,born})});
        renormalized=b.add({loop,variation});
    }
    amp_expression copy(Id root) const { return amp_expression(a,root,std::vector<std::string>(n,"Mh")); }
};

higgs_formula::higgs_formula(const model& m,unsigned n,ew_sector which)
    :storage(std::make_shared<data>(m,n,which)) {}
amp_expression higgs_formula::tree() const {return storage->copy(storage->born);}
amp_expression higgs_formula::bare() const {return storage->copy(storage->loop);}
amp_expression higgs_formula::renormalized() const {return storage->copy(storage->renormalized);}
amp_expression higgs_formula::counterterm() const {return storage->copy(storage->variation);}
amp_expression higgs_formula::contribution(const std::string& name) const {
    return storage->copy(storage->contributions.at(storage->sm.particle(name).name));
}

namespace higgs_runtime {
number number::shift(const ew_term& e) {
    number x;
    x.uv=e.uv; x.ir=e.ir; x.finite=e.finite;
    return x;
}
number operator+(number x,number y) {
    x.a+=y.a; x.b+=y.b;
    x.uv+=y.uv; x.ir+=y.ir; x.finite+=y.finite;
    return x;
}
number operator*(number x,number y) {
    number p;
    p.a=x.a*y.a; p.b=x.a*y.b+x.b*y.a;
    p.uv=x.a*y.uv+x.uv*y.a; p.ir=x.a*y.ir+x.ir*y.a;
    p.finite=x.a*y.finite+x.finite*y.a+x.b*(y.uv+y.ir)+(x.uv+x.ir)*y.b;
    return p;
}
number power(number x,int n) {
    if (n<0) {
        if (x.a==C{}) throw std::domain_error("Singular scalar exchange or model input");
        if (x.uv!=C{} || x.ir!=C{} || x.finite!=C{}) throw std::logic_error("Inverse of loop integral");
        x.a=1.L/x.a;
        x.b=-x.b*x.a*x.a;
        n=-n;
    }
    number p=1;
    for (;n;n/=2,x=x*x) if (n%2) p=p*x;
    return p;
}
context::context(const model& sm,unsigned n,ew_inputs in,higgs_kinematics kin,ew_sector sector,
                 scalar_master provider,unsigned order,R deformation)
    : provide(std::move(provider)),settings{in.scale,order,deformation} {
    // Share the physical input checks with the emitted evaluator.
    const auto [s,t,u]=kin;
    if (!std::isfinite(s) || !std::isfinite(t) || !std::isfinite(u))
        throw std::invalid_argument("Nonfinite Higgs invariant");
    if (n==4 && std::abs(s+t+u-4*in.mh*in.mh)>
                1e-10L*(in.mh*in.mh+std::abs(s)+std::abs(t)+std::abs(u)))
        throw std::invalid_argument("Expected s12+s13+s14=4 Mh^2");
    const auto sub=electroweak(sm,in).on_shell(sector);
    const R cw=in.mw/in.mz;
    values={{"Pi",pi},{"D",4},{"Mh",in.mh},{"MZ",in.mz},{"MW",in.mw},
            {"s12",kin.s12},{"s13",kin.s13},{"s14",kin.s14},
            {"vev",2*in.mw*std::sqrt((1-cw)*(1+cw)/(4*pi*in.alpha))},
            {"DeltaMh2",number::shift(sub.mh2)},{"DeltaZh",number::shift(sub.hh)},
            {"DeltaV",number::shift(sub.vev)},{"DeltaTadpole",number::shift(sub.tadpole)}};
    values.at("D").b=-2;
    const char* charged[]={"t","b","c","s","u","d","e","m","l"};
    for (unsigned i=0;i<9;++i) values[mass_label(sm.particle(charged[i]))]=in.masses[i];
}
number context::parameter(const std::string& name) const { if (!values.count(name)) throw std::logic_error("Unknown loop parameter "+name); return values.at(name); }
number context::master(const std::string& head,const std::vector<number>& args) const {
    const R a=args.back().a.real(),mu2=settings.scale*settings.scale;
    if (a==0) return {}; // zero Yukawa factor for a massless circulating fermion
    number out;
    if (head=="LoopTadpole") return number::shift({a,0,a*(1+std::log(mu2/a))});
    if (head=="LoopB0" || head=="LoopB2") {
        const auto s=args[0].a.real();
        const bool second=head=="LoopB2";
        // The slope is singular at threshold but both values exist.
        // Integrate x^n log[(1-2x)^2] exactly at that point.
        if (s==4*a) {
            if (second) return number::shift({1.L/3,0,5.L/9+std::log(mu2/a)/3});
            return number::shift({1,0,2+std::log(mu2/a)});
        }
        return number::shift(sewing_detail::bubble_moments(a,a,s,mu2)[second?2:0].value);
    }
    if (head=="LoopPairC") {
        const auto j=args.at(0).a.real();
        if (args.size()!=8 || (j!=1 && j!=2) || args[1].a!=C{})
            throw std::logic_error("Expected a first triangle moment");
        const std::array<R,4> key{args[2].a.real(),args[3].a.real(),args[4].a.real(),a};
        auto it=triangles.find(key);
        if (it==triangles.end()) {
            const auto m=finite_triangle_moments(key[0],key[1],key[2],a,a,a);
            it=triangles.emplace(key,std::array<C,2>{-m[1],-m[2]}).first;
        }
        out.finite=it->second[j==1?0:1];
        return out;
    }
    const auto n=head=="LoopC0"?3u:head=="LoopD0"?6u:0u;
    if (!n) throw std::logic_error("Unknown scalar moment "+head);
    std::vector<R> s;
    for (unsigned i=0;i<n;++i) s.push_back(args[i].a.real());
    // All internal masses are equal, so a triangle permits any
    // permutation of its three external squares.
    if (n==3) std::sort(s.begin(),s.end());
    if (n==3 && s[0]==s[1] && s[0]>0 && s[2]==4*s[0]) {
        // At the equal-external threshold the parameter change
        // X=x+y, Y=x-y makes Delta=a-h X+h Y^2 linear in X.
        // After X integration only a difference of bubble logs remains.
        const auto B=[&](R t){ return master("LoopB0",{t,a,a}).finite; };
        out.finite=(B(s[0])-B(s[2]))/s[0];
    }
    else if (auto limit=equal_mass_detail::coincident_chords(s,a)) out.finite=*limit;
    else if (provide) out.finite=provide(s,a);
    else if (n==3) out.finite=finite_triangle(s[0],s[1],s[2],a,a,a);
    else out.finite=integral::moment_integral::scalar(s,a,settings).evaluate().finite;
    return out;
}
boson_loops::higgs_result context::finish(number tree,number loop,number ct,std::size_t count) const {
    const auto all=loop+ct;
    for (auto z:{tree.a,loop.uv,ct.uv,ct.ir,ct.finite,loop.finite})
        if (!std::isfinite(z.real()) || !std::isfinite(z.imag()))
            throw std::overflow_error("Nonfinite scalar amplitude");
    return {{{loop.uv,loop.finite},count},{tree.a,ct.uv,ct.ir,ct.finite},
            {tree.a,all.uv,all.ir,all.finite}};
}
} // namespace higgs_runtime

boson_loops::higgs_result higgs_formula::evaluate(ew_inputs in,higgs_kinematics k,
                                  scalar_master provider,unsigned order,R deformation) const {
    using namespace higgs_runtime;
    const auto& d=*storage;
    context runtime(d.sm,d.n,in,k,d.sector,std::move(provider),order,deformation);
    std::map<Id,number> cache;
    auto eval=[&](auto& self,Id id) -> number {
        const auto known=cache.find(id);
        if (known!=cache.end()) return known->second;
        const auto& node=d.a.node(id);
        mpq_class q;
        number x;
        if (d.a.number(id,q)) x=q.get_d();
        else if (!node.compound) x=runtime.parameter(node.head);
        else if (node.head=="Power") {
            if (!d.a.number(node.args[1],q) || q.get_den()!=1) throw std::logic_error("Nonintegral power");
            x=power(self(self,node.args[0]),int(q.get_num().get_si()));
        } else if (node.head=="Times" || node.head=="Plus") {
            const bool product=node.head=="Times";
            x=product?1:0;
            for (auto arg:node.args) x=product?x*self(self,arg):x+self(self,arg);
        } else {
            std::vector<number> args;
            for (auto arg:node.args) args.push_back(self(self,arg));
            x=runtime.master(node.head,args);
        }
        return cache[id]=x;
    };
    return runtime.finish(eval(eval,d.born),eval(eval,d.loop),eval(eval,d.variation),d.products);
}

void higgs_formula::write_cpp(std::ostream& stream) const {
    const auto& d=*storage;
    stream<<"// Generated from the symbolic HEPCAT spin sums. All external legs are on shell.\n"
          <<"#pragma once\n#include \"sm_higgs_runtime.hpp\"\n"
          <<"namespace hepcat::sm_loop {\n"
          <<"inline boson_loops::higgs_result higgs_"<<d.n<<"_loop(const model& sm,ew_inputs in,"
          <<"higgs_kinematics k,scalar_master scalar={},unsigned order=20,long double deformation=0) {\n"
          <<"    using namespace higgs_runtime;\n"
          <<"    context f(sm,"<<d.n<<",in,k,ew_sector::"<<(d.sector==ew_sector::full?"full":
                                                  d.sector==ew_sector::bosons?"bosons":"fermions")
          <<",scalar,order,deformation);\n";
    std::map<Id,std::string> cache;
    auto emit=[&](auto& self,Id id) -> std::string {
        const auto known=cache.find(id);
        if (known!=cache.end()) return known->second;
        const auto& node=d.a.node(id);
        mpq_class q;
        if (d.a.number(id,q))
            return "number("+q.get_num().get_str()+".L/"+q.get_den().get_str()+".L)";
        std::ostringstream rhs;
        if (!node.compound) rhs<<"f.parameter(\""<<node.head<<"\")";
        else if (node.head=="Power") rhs<<"power("<<self(self,node.args[0])<<","<<d.a.format(node.args[1])<<")";
        else {
            const bool master=node.head!="Times" && node.head!="Plus";
            if (master) rhs<<"f.master(\""<<node.head<<"\",{";
            for (std::size_t i=0;i<node.args.size();++i) {
                if (i) rhs<<(master?",":node.head=="Times"?" * ":" + ");
                rhs<<self(self,node.args[i]);
            }
            if (master) rhs<<"})";
        }
        auto name="c"+std::to_string(cache.size());
        stream<<"    const auto "<<name<<" = "<<rhs.str()<<";\n";
        return cache[id]=name;
    };
    auto born=emit(emit,d.born),loop=emit(emit,d.loop),ct=emit(emit,d.variation);
    stream<<"    return f.finish("<<born<<","<<loop<<","<<ct<<","<<d.products<<");\n}\n}\n";
    if (!stream) throw std::runtime_error("Failed to write scalar loop evaluator");
}

} // namespace hepcat::sm_loop
