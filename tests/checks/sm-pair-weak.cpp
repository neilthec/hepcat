#include "sm-pair-weak-check.hpp"
#include "sm_pair_weak.hpp"

namespace {
using samples=weak_samples<weak_pair_result,weak_pair>;

// Compare the signed amplitudes before forming the interference. The
// second beam mass probes the terms suppressed by the electron mass.
void signed_amplitudes(samples& suite,const std::string& directory) {
    std::set<std::tuple<std::string,R,R,R,spins>> seen;
    error tree,terms,total,cancellation;
    rows(directory+"/reference.csv",[&](auto& row,const auto& line) {
        std::string field;
        R mass,E,z,B;
        spins h;
        row>>field>>mass>>E>>z>>h[0]>>h[1]>>h[2]>>h[3]>>B;
        require(bool(row) && (field=="t" || field=="b" || field=="m") &&
                (std::abs(mass-suite.in.masses[6])<1.e-15L || mass==35) &&
                ((E==400 && z==-.64L) || (E==500 && z==.3L) || (E==750 && z==.79L)) &&
                seen.emplace(field,mass,E,z,h).second,line);
        const auto x=suite.get(field,mass,E,z).helicity(h);
        tree.add(x.born,B,1,2.e-14L,line);
        auto compare=[&](const ct_value& v,error& diff,bool has_uv=true) {
            R uv=0,re,im;
            if (has_uv) row>>uv;
            row>>re>>im;
            require(bool(row),line);
            diff.add(v.uv,uv,1,2.e-12L,line);
            diff.add(v.finite,{re,im},1,2.e-12L,line);
            require(std::abs(v.ir)<1.e-14L,line);
        };
        compare(x.bosonic,terms);
        compare(x.external,terms);
        compare(x.closed,terms,false);
        compare(x.loop,total);
        cancellation.add(x.loop.uv,0,1,1.e-12L,line);
    });
    require(seen.size()==288 && suite.seen.size()==18,"Incomplete signed weak comparison");
    std::cout<<seen.size()<<" signed Feynman comparisons. Maximum absolute differences "
             <<"for Born, components and sum "<<tree.worst<<" "<<terms.worst<<" "<<total.worst
             <<". Largest UV residual "<<cancellation.worst<<std::endl;
}

// Each constituent carries its own scale dependence. The logarithms
// must cancel in the complete on-shell amplitude, spin by spin.
void change_scale(const model& sm,ew_inputs in) {
    auto high=in;
    high.scale*=2;
    error terms,sum;
    using part=weak_pair_result::spin;
    for (std::string channel:{"et","eb","em","mu","lc","ls","md","ml","le"}) {
        const auto beam=channel.substr(0,1),field=channel.substr(1);
        const auto x=weak_pair(sm,beam,field,in).evaluate(250000,-.3L);
        const auto y=weak_pair(sm,beam,field,high).evaluate(250000,-.3L);
        for (unsigned i=0;i<16;++i) {
            const auto& a=x.amplitudes[i];
            const auto& b=y.amplitudes[i];
            for (auto member:{&part::bosonic,&part::external,&part::boxes,
                              &part::fermion_vertex,&part::boson_vertex,&part::closed}) {
                const auto& u=a.*member;
                const auto& v=b.*member;
                terms.add(v.uv,u.uv,1,1.e-13L,channel);
                terms.add(v.finite-u.finite,std::log(4.L)*u.uv,1,2.e-11L,channel);
            }
            sum.add(a.loop.uv,0,1,1.e-12L,channel);
            sum.add(b.loop.uv,0,1,1.e-12L,channel);
            sum.add(a.loop.finite,b.loop.finite,1,2.e-11L,channel);
        }
    }
    std::cout<<"Nine channels, doubled scale. Maximum absolute residual for components and sum "
             <<terms.worst<<" "<<sum.worst<<std::endl;
}

// The independent MadLoop sample excludes closed fermion loops. Its
// absorptive part is also supplied in the external-state convention
// used by HEPCAT, which matters for a top pair above the W b threshold.
void madloop(samples& suite,const std::string& directory,bool fixed) {
    std::set<std::tuple<std::string,R,R,spins>> seen;
    const std::set<R> angles{-.79L,-.64L,-.3L,0,.3L,.64L,.79L};
    error born,pole,finite,imaginary;
    rows(directory+(fixed?"/helicity.csv":"/averaged.csv"),[&](auto& row,const auto& line) {
        std::string channel;
        R E,z,mu,B,P2,P1,V,raw,I;
        spins h{};
        row>>channel>>E>>z>>mu;
        if (fixed) for (auto& sign:h) row>>sign;
        row>>B>>P2>>P1>>V>>raw>>I;
        require(bool(row) && (channel=="et" || channel=="eb" || channel=="em" ||
                channel=="xt" || channel=="xb") && std::abs(mu-suite.in.scale)<1.e-10L &&
                (fixed?(E==500 && z==.3L):((E==400 || E==500 || E==750) && angles.count(z))) &&
                seen.emplace(channel,E,z,h).second,line);
        const auto field=channel.substr(1);
        const auto& x=suite.get(field,channel[0]=='x'?35.L:suite.in.masses[6],E,z);
        R tree=x.born;
        auto v=x.loop-x.closed;
        if (fixed) {
            const auto spin=x.helicity(h);
            const R colors=std::abs(suite.sm.particle(field).color);
            tree=colors*spin.born*spin.born;
            v=(2*colors*spin.born)*(spin.loop-spin.closed);
        } else {
            for (const auto& spin:x.amplitudes) {
                require(std::abs(spin.loop.uv)<1.e-12L && std::abs(spin.loop.ir)<1.e-14L,
                        "Uncanceled pole before the spin sum "+line);
            }
        }
        // A helicity-suppressed Born amplitude can be arbitrarily small.
        // Use the spin-averaged Born square at the same kinematics throughout.
        born.add(tree,B,x.born,2.e-11L,line);
        pole.add(P2,0,x.born,1.e-12L,line);
        pole.add(v.uv+v.ir,P1,x.born,2.e-10L,line);
        finite.add(v.finite.real(),V,x.born,2.e-9L,line);
        imaginary.add(v.finite.imag(),I,x.born,2.e-9L,line);
        if (channel[1]!='t') imaginary.add(I,raw,x.born,2.e-10L,line);
    });
    require(seen.size()==(fixed?80:105),"Incomplete weak MadLoop comparison");
    std::cout<<seen.size()<<(fixed?" fixed":" averaged")<<" MadLoop comparisons. Maximum discrepancy / Born "
             <<"for Born, pole, real and imaginary "<<born.worst<<" "<<pole.worst<<" "
             <<finite.worst<<" "<<imaginary.worst<<std::endl;
}
// Restore the independently renormalized closed fermion loops and
// compare the full real interference used by the generated code.
void combined(samples& suite,const std::string& directory) {
    error born,pole,finite,ordinary,stress;
    std::set<std::tuple<std::string,R,R>> seen;
    rows(directory+"/combined.csv",[&](auto& row,const auto& line) {
        std::string channel;
        R E,z,mu,B,P2,P1,V;
        row>>channel>>E>>z>>mu>>B>>P2>>P1>>V;
        const R m=channel.at(0)=='x'?35.L:suite.in.masses[6];
        require(bool(row) && (channel[0]=='x' || channel[0]=='e') &&
                suite.seen.count({channel.substr(1),m,E,z}) &&
                std::abs(mu-suite.in.scale)<1.e-10L && seen.emplace(channel,E,z).second,line);
        const auto& point=suite.get(channel.substr(1),m,E,z);
        born.add(point.born,B,B,2.e-11L,line);
        pole.add(P2,0,B,1.e-12L,line);
        pole.add(point.loop.uv+point.loop.ir,P1,B,2.e-10L,line);
        finite.add(point.loop.finite.real(),V,B,2.e-9L,line);
        (channel[0]=='x'?stress:ordinary).add(point.loop.finite.real(),V,B,2.e-9L,line);
    });
    require(seen.size()==105,"Incomplete full MadLoop comparison");
    std::cout<<seen.size()<<" combined MadLoop comparisons including closed fermions. "
             <<"Maximum discrepancy / Born for Born, pole and real interference "
             <<born.worst<<" "<<pole.worst<<" "<<finite.worst<<std::endl;
    std::cout<<"Real interference / Born, maximum difference for 63 model points and "
             <<"42 stress points "<<ordinary.worst<<" "<<stress.worst<<std::endl;
}
} // namespace

int main(int argc,char** argv) try {
    require(argc==4,"Supply models, signed reference and MadLoop directories");
    const model sm(argv[1],1,"SM",4);
    samples suite(sm);
    std::cout<<std::setprecision(10);
    auto reject=[](auto fn) {
        try {fn();} catch (const std::invalid_argument&) {return;}
        throw std::runtime_error("Invalid weak pair input was accepted");
    };
    const auto in=suite.in;
    const weak_pair pair(sm,"e","t",in);
    reject([&]{weak_pair(sm,"e","e",in);});
    reject([&]{weak_pair(sm,"u","t",in);});
    auto massless=in;
    massless.masses[6]=0;
    reject([&]{weak_pair(sm,"e","t",massless);});
    reject([&]{pair.evaluate(250000,1);});
    reject([&]{pair.evaluate(100,0);});
    reject([&]{weak_pair(sm,"e","m",in).evaluate(in.mz*in.mz,0);});
    reject([&]{weak_pair_result{}.helicity({1,-1,1,0});});
    signed_amplitudes(suite,argv[2]);
    change_scale(sm,in);
    madloop(suite,argv[3],false);
    madloop(suite,argv[3],true);
    combined(suite,argv[3]);
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
