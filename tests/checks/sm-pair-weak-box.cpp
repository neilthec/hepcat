// Independent signed helicity amplitudes, MadLoop interferences, and
// symbolic replay of the exact massive weak contributions.
#include "sm_pair_weak_box.hpp"
#include "sm_pair_integrals.hpp"
#include "sm_pair_weak_kernel.hpp"
#include "model.hpp"

#include <algorithm>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <set>
#include <sstream>
#include <tuple>

using namespace hepcat;
using namespace hepcat::sm_loop;
namespace {
using R=long double;
using C=std::complex<R>;
using spins=std::array<int,4>;

void require(bool ok,const std::string& msg) {
    if (!ok) throw std::runtime_error(msg);
}

struct error {
    R worst{};
    void add(C x,C ref,R scale,R tol,const std::string& where) {
        const auto d=std::abs(x-ref)/scale;
        if (!(scale>0 && d<=tol)) {
            std::ostringstream why;
            why<<std::setprecision(15)<<where<<" got "<<x<<" expected "<<ref<<", scaled error "<<d;
            throw std::runtime_error(why.str());
        }
        worst=std::max(worst,d);
    }
};

template<class F> void rows(const std::string& file,F read) {
    std::ifstream in(file);
    std::string line;
    require(bool(std::getline(in,line)),"Missing reference "+file);
    while (std::getline(in,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        read(row,line);
        require(!row.fail() && (row>>std::ws).eof(),"Malformed row "+line);
    }
}

struct samples {
    const model& sm;
    ew_inputs in;
    std::map<std::pair<std::string,R>,weak_box_pair> processes;
    std::map<std::tuple<std::string,R,R,R>,weak_box_result> seen;
    explicit samples(const model& table):sm(table),in(model_ew_inputs(sm)) {}
    const weak_box_result& get(const std::string& field,R m,R E,R z) {
        const auto key=std::make_tuple(field,m,E,z);
        if (auto it=seen.find(key);it!=seen.end()) return it->second;
        auto inputs=in;
        inputs.masses[6]=m;
        const auto& proc=processes.try_emplace(std::make_pair(field,m),sm,"e",field,inputs).first->second;
        return seen.emplace(key,proc.evaluate(E*E,z)).first->second;
    }
};

void conventional(samples& suite,const std::string& dir) {
    std::set<std::tuple<std::string,R,R,R,spins>> seen;
    error tree,neutral,charged;
    R max_abs=0;
    rows(dir+"/reference.csv",[&](auto& row,const auto& line) {
        std::string f;
        R m,E,z,B,N,I,W,J;
        spins h;
        row>>f>>m>>E>>z>>h[0]>>h[1]>>h[2]>>h[3]>>B>>N>>I>>W>>J;
        require(bool(row) && seen.emplace(f,m,E,z,h).second,line);
        const auto x=suite.get(f,m,E,z).helicity(h);
        tree.add(x.born,B,std::max(std::abs(B),1.e-9L),2.e-9L,line);
        neutral.add(x.neutral.finite,{N,I},std::max(std::abs(C(N,I)),1.e-7L),1.e-10L,line);
        charged.add(x.charged.finite,{W,J},std::max(std::abs(C(W,J)),1.e-7L),1.e-10L,line);
        max_abs=std::max({max_abs,std::abs(x.neutral.finite-C(N,I)),
                         std::abs(x.charged.finite-C(W,J))});
        if (f=="b" && m<1 && E==750 && h==spins{1,-1,-1,1})
            std::cout<<std::setprecision(16)<<"Bottom neutral (+--+) at 750 GeV "
                     <<x.neutral.finite<<std::setprecision(10)<<std::endl;
    });
    require(seen.size()==192 && suite.seen.size()==12,"Incomplete Feynman comparison");
    std::cout<<"192 signed helicities per sector. Max scaled difference for Born, neutral, charged "
             <<tree.worst<<" "<<neutral.worst<<" "<<charged.worst
             <<". Max absolute loop difference "<<max_abs<<std::endl;
}

void madloop(samples& suite,const std::string& dir,bool polarized,bool imaginary=false) {
    using key=std::tuple<std::string,std::string,R,R,spins>;
    std::set<key> seen;
    error born,pole,finite,physical;
    const auto read=[&](std::string name) {
        rows(dir+"/"+name+".csv",[&](auto& row,const auto& line) {
            R E,z,mu,B,P2{},P1{},V;
            std::string channel,sector=name;
            spins h{};
            if (polarized) row>>sector;
            row>>channel>>E>>z>>mu;
            if (polarized) for (auto& v:h) row>>v;
            row>>B;
            if (!imaginary) row>>P2>>P1;
            row>>V;
            require(bool(row) && seen.emplace(sector,channel,E,z,h).second &&
                    (sector=="neutral" || sector=="charged") &&
                    (channel=="et" || channel=="eb" || channel=="xt" || channel=="xb" || channel=="em")
                    && std::abs(mu-suite.in.scale)<1.e-10L,line);
            const auto f=channel.substr(1);
            const bool heavy=channel.front()=='x';
            const auto& all=suite.get(f,heavy?35.L:suite.in.masses[6],E,z);
            const bool n=sector=="neutral";
            R tree=all.born;
            ct_value v=n?all.neutral:all.charged;
            if (polarized) {
                const auto x=all.helicity(h);
                const R colors=std::abs(suite.sm.particle(f).color);
                tree=colors*x.born*x.born;
                v=(2*colors*x.born)*(n?x.neutral:x.charged);
            }
            // Divide by the spin-averaged Born square throughout, including
            // suppressed helicities. Check signed amplitudes separately above.
            born.add(tree,B,all.born,2.e-11L,line);
            pole.add(P2,0,all.born,1.e-12L,line);
            pole.add((v.ir+v.uv).real(),P1,all.born,1.e-12L,line);
            const auto value=imaginary?v.finite.imag():v.finite.real();
            const R tolerance=imaginary?2.e-11L:2.e-10L;
            finite.add(value,V,all.born,tolerance,line);
            if (!heavy) physical.add(value,V,all.born,tolerance,line);
        });
    };
    if (polarized) read(imaginary?"imaginary":"helicity");
    else {read("neutral");read("charged");}
    require(seen.size()==(imaginary?128:polarized?160:210),"Incomplete MadLoop comparison");
    if (imaginary) {
        std::cout<<seen.size()<<" imaginary projections. Max difference / averaged Born "
                 <<finite.worst<<std::endl;
        return;
    }
    std::cout<<seen.size()<<(polarized?" fixed helicity":" averaged")
             <<" MadLoop points. Max difference / averaged Born for tree, poles, finite, model finite "
             <<born.worst<<" "<<pole.worst<<" "<<finite.worst<<" "<<physical.worst<<std::endl;
}

// Use the actual invariant and mass arguments of every symbolic integral.
// The same expression must also work when the electron mass is varied.
void replay(samples& suite) {
    error worst;
    const auto& sm=suite.sm;
    for (std::string field:{"t","b","m"}) for (int j=0;j<16;++j) {
        spins h;
        for (unsigned i=0;i<4;++i) h[i]=j&(8>>i)?1:-1;
        const auto formula=sew_pair_weak_boxes(sm,"e",field,h);
        for (R m:{suite.in.masses[6],35.L}) {
            auto in=suite.in;
            in.masses[6]=m;
            const R E=500,z=.3L;
            const auto x=suite.get(field,m,E,z).helicity(h);
            Algebra a;
            validation::parameters values;
            for (auto [key,v]:symbolic::bindings(sm,in)) values[key]=v;
            values["LoopS"]=E*E;
            values["LoopCosTheta"]=z;
            values["Pi"]=std::acos(-1.L);
            auto eval=[&](Id id){return validation::evaluate_scalar(a,id,values);};
            std::map<Id,Id> memo;
            std::map<std::vector<Id>,pair_tensor> cache;
            auto bind=[&](auto& self,Id id)->Id {
                if (memo.count(id)) return memo.at(id);
                auto n=a.node(id);
                if (n.head=="LoopPairD") {
                    require(n.args.size()==12,"Wrong four-link moment");
                    auto arg=[&](unsigned i){return eval(n.args.at(i)).real();};
                    const int i=int(arg(0)),k=int(arg(1));
                    const std::vector<Id> key(n.args.begin()+2,n.args.end());
                    if (!cache.count(key))
                        cache[key]=pair_integrals({arg(2),arg(3),arg(4),arg(5),arg(6),arg(7)},
                                                  {arg(8),arg(9),arg(10),arg(11)},in.scale);
                    const auto& t=cache.at(key);
                    const auto& c=i<0?t.metric:i==0?t.scalar:k==0?t.vector.at(i-1):
                                  t.tensor.at(i-1).at(k-1);
                    const auto name="weak"+std::to_string(id);
                    values[name]=c.finite;
                    return memo[id]=a.atom(name);
                }
                if (n.args.empty() || n.head=="ModelParameter") return id;
                for (auto& child:n.args) child=self(self,child);
                return memo[id]=a.call(n.head,n.args);
            };
            auto check=[&](const amp_expression& e,C ref) {
                const auto value=eval(bind(bind,validation_detail::import_expression(a,e)));
                worst.add(value,ref,std::max(1.e-8L,std::abs(ref)),2.e-10L,"Replay "+field);
            };
            check(formula.born,x.born);
            check(formula.neutral,x.neutral.finite);
            check(formula.charged,x.charged.finite);
            check(formula.loop,x.loop.finite);
        }
    }
    std::cout<<"96 signed symbolic evaluations with varied masses. Max scaled difference "
             <<worst.worst<<std::endl;
}

// Contract a momentum at either end before putting the adjacent fermion
// on shell. Verify the mass term and the single canceled denominator
// separately. Both chiralities and both scalar/vector neighbors occur.
void longitudinal(const model& sm,const ew_inputs& in) {
    using line=pair_detail::external_line<R>;
    using mat=line::matrix;
    using insert=line::insertion;
    const pair_detail::chiral_end<R> g{.72L,-.13L};
    const mat unit{1,0,0,1},r{23,5,5,-3};
    const auto k=make_two_mass_photon(sm,"e","b",250000,in);
    error worst;
    for (unsigned j=0;j<16;++j) {
        spins h;
        for (unsigned i=0;i<4;++i) h[i]=j&(8>>i)?1:-1;
        const pair_detail::virtual_spin<R> v(k,.3L,h);
        auto test=[&](const line& l,mat L,mat P) {
            for (R m:{0.L,l.m,in.masses[0]}) for (bool scalar:{false,true}) {
                const R inverse=r.a*r.d-r.b*r.c-m*m;
                const insert other{scalar?unit:mat{.1L,-.8L,.25L,1.7L},{.3L,-.4L},scalar};
                const auto left=g.divergence(l.m,m),right=g.divergence(m,l.m);
                const auto a=l.join({L-r,{g.l,g.r},false},other,r,1,m);
                const auto b=l.join(other,{r-P,{g.l,g.r},false},r,1,m);
                R first=l.join({unit,{left.l,left.r},true},other,r,1,m);
                R second=l.join(other,{unit,{right.l,right.r},true},r,1,m);
                for (int i:{0,1}) {
                    const int o=i^scalar;
                    const R x=inverse*other.g[i]*l.sandwich(i,o,other.at(i));
                    first-=x*(i?g.r:g.l);
                    second+=x*(o?g.r:g.l);
                }
                worst.add(first,a,1+std::abs(a),5.e-10L,"Left inverse-link identity");
                worst.add(second,b,1+std::abs(b),5.e-10L,"Right inverse-link identity");
            }
        };
        test(v.initial,v.p-v.L,v.p);
        test(v.final,v.Q,v.P);
    }
    std::cout<<"384 longitudinal identities. Max scaled residual "<<worst.worst<<std::endl;
}

void controls(samples& suite) {
    auto in=suite.in;
    const auto& sm=suite.sm;
    auto shifted=in;
    shifted.scale*=2;
    error scale;
    for (const auto& channel:{"et","eb","mu","lc","ls","md","ml","le","em"}) {
        const std::string beam(1,channel[0]),field(1,channel[1]);
        const weak_box_pair a(sm,beam,field,in),b(sm,beam,field,shifted);
        const auto x=a.evaluate(250000,-.3L),y=b.evaluate(250000,-.3L);
        for (const auto& v:{x.neutral,x.charged})
            require(std::abs(v.uv)+std::abs(v.ir)<1.e-14L && std::abs(v.finite)>0,channel);
        scale.add(x.neutral.finite,y.neutral.finite,x.born,1.e-10L,channel);
        scale.add(x.charged.finite,y.charged.finite,x.born,1.e-10L,channel);
    }
    std::cout<<"Nine model channels. Scale check / Born "<<scale.worst<<std::endl;
    // The Ward decomposition leaves the pole-free part at every spin.
    // Changing the charged partner's mass affects the W pair only.
    auto changed=in;
    changed.masses[1]*=3;
    const auto baseline=suite.get("t",in.masses[6],500,.3L);
    const auto moved=weak_box_pair(sm,"e","t",changed).evaluate(250000,.3L);
    require(baseline.neutral.finite==moved.neutral.finite &&
            std::abs(baseline.charged.finite-moved.charged.finite)>1.e-10L,
            "Partner mass dependence");
    auto reject=[](auto f) {
        try {f();} catch (const std::invalid_argument&) {return;}
        throw std::runtime_error("Accepted invalid input");
    };
    const weak_box_pair tt(sm,"e","t",in);
    reject([&]{tt.evaluate(250000,1);});
    reject([&]{tt.evaluate(4*in.masses[0]*in.masses[0],0);});
    reject([&]{weak_box_pair same(sm,"e","e",in);});
    reject([&]{sew_pair_weak_boxes(sm,"e","t",{1,1,1,0});});
    reject([&]{weak_box_result{}.helicity({0,1,-1,1});});
    in.masses[6]=0;
    reject([&]{weak_box_pair(sm,"e","t",in).evaluate(250000,.3L);});
}
} // namespace

int main(int argc,char** argv) try {
    require(argc==4,"Supply model, Feynman and MadLoop directories");
    const model sm(argv[1],1,"SM",4);
    samples suite(sm);
    std::cout<<std::setprecision(10);
    longitudinal(sm,suite.in);
    conventional(suite,argv[2]);
    madloop(suite,argv[3],false);
    replay(suite);
    controls(suite);
    madloop(suite,argv[3],true);
    madloop(suite,argv[3],true,true);
    return 0;
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
