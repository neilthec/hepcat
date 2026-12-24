// Signed checks of 21 neutral annihilation families with massive charged beams.
// Also built as a client of all exported parameter snapshots.
#include "model.hpp"
#include "sm_pair_nlo.hpp"
#include "sm_pair_spinas.hpp"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <tuple>
#include <vector>

#ifdef CHECK_SPINAS_CHARGED_GRID
#include "snapshots.hpp"
#endif

using namespace hepcat;
using namespace hepcat::sm_loop;
namespace fs=std::filesystem;
namespace {
using R=long double;
using C=std::complex<R>;
using std::string;
using spin=std::array<int,4>;
using process=std::pair<string,string>;
using point=std::tuple<string,string,int,int>; // beam, field, energy, scale/MZ
using key=std::pair<point,spin>;
struct value { R born; C ir,finite; };
using table=std::map<key,value>;
const spin summed{};
R worst=0;
process active;
std::map<process,R> errors;
std::map<process,std::array<unsigned,2>> checks;

void require(bool ok,const string& label) {
    if (!ok) throw std::runtime_error(label);
}

void check(C actual,C expected,R norm,const string& label) {
    const R error=std::abs(actual-expected)/norm;
    if (!(norm>0 && error<2.e-10L)) {
        std::ostringstream text;
        text<<std::setprecision(18)<<label<<" computed "<<actual<<" expected "<<expected
            <<" relative to tree norm "<<error;
        throw std::runtime_error(text.str());
    }
    worst=std::max(worst,error);
    errors[active]=std::max(errors[active],error);
}

std::vector<process> channels(bool inverse=false) {
    if (inverse) return {{"m","e"},{"l","e"},{"l","m"}};
    std::vector<process> list{{"e","m"},{"e","l"},{"m","l"}};
    for (string b:{"e","m","l"})
        for (string f:{"u","d","s","c","b","t"}) list.emplace_back(b,f);
    return list;
}

spin indices(unsigned i) {
    spin h{};
    for (unsigned j=0;j<4;++j) h[j]=i&(8>>j)?1:-1;
    return h;
}
R angle(int E) {return E==500?.4L:-.27L;}

table read(const fs::path& path,const ew_inputs& input,bool average=false,bool bare=false,bool inverse=false) {
    std::ifstream file(path);
    string line;
    require(bool(std::getline(file,line)),"Missing "+path.string());
    const string expected=string("beam,field,energy,cosine,mu,")+(average?"":"h1,h2,h3,h4,")
                         +(bare?"born,bare_uv,bare_ir_re,bare_ir_im,bare_re,bare_im,ct_uv,ct_ir,ct_re,uv":
                                 "born,ir_re,ir_im,re,im");
    require(line==expected,"Unexpected header in "+path.string());
    table values;
    const auto all=channels(inverse);
    while (std::getline(file,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        string b,f,extra;
        R E,x,mu,B,a,c,d,e;
        spin h{};
        row>>b>>f>>E>>x>>mu;
        active={b,f};
        if (!average) for (int& y:h) row>>y;
        if (bare) {
            R uv,duv,dir,dfin,residual;
            require(bool(row>>B>>uv>>a>>c>>d>>e>>duv>>dir>>dfin>>residual),"Missing bare entry");
            check(uv+duv,residual,1,"Bare and counterterm UV");
            check(residual,0,1,"Uncanceled Feynman UV");
            a+=dir;
            d+=dfin;
        } else row>>B>>a>>c>>d>>e;
        require(row && !(row>>extra),"Malformed record "+line);
        require(std::find(all.begin(),all.end(),process{b,f})!=all.end(),"Wrong channel "+line);
        require((E==500 || E==800) && std::abs(x-angle(int(E)))<1.e-14L,"Wrong event "+line);
        const int scale=std::abs(mu-input.scale)<1.e-11L?1:2;
        require(std::abs(mu-input.scale*scale)<1.e-11L,"Wrong scale "+line);
        for (int sign:h) require(average || sign==1 || sign==-1,"Wrong helicity "+line);
        require(values.emplace(key{{b,f,int(E),scale},h},value{B,{a,c},{d,e}}).second,
                "Duplicate record "+line);
    }
    require(values.size()==all.size()*(average?4:64),"Incomplete grid in "+path.string());
    return values;
}

#ifdef CHECK_SPINAS_CHARGED_GRID
template<class Process>
pair_nlo_result generated(const model& sm,R energy,R z) {
    Process p(sm);
    const ldouble E=energy/2,ki=std::sqrt(E*E-p.beam_mass()*p.beam_mass());
    const ldouble kf=std::sqrt(E*E-p.mass()*p.mass()),x=kf*std::sqrt(1-z*z);
    const ldouble a[]={E,0,0,ki},b[]={E,0,0,-ki},c[]={E,x,0,kf*z},d[]={E,-x,0,-kf*z};
    p.set_momenta(a,b,c,d);
    const auto event=p.ew_result();
    check(p.amp2(),event.born,event.born,"SPINAS tree");
    check(p.cosine(),z,1,"SPINAS cosine");
    return event;
}
#endif

pair_nlo_result numerical(const model& sm,const process& label,int E,int scale) {
#ifdef CHECK_SPINAS_CHARGED_GRID
    const auto all=channels();
    const int index=2*int(std::find(all.begin(),all.end(),label)-all.begin())+scale-1;
    switch (index) {
#define PROJECT(N,NAME) case N: return generated<NAME::photonic_and_closed>(sm,E,angle(E));
#include "projects.inc"
#undef PROJECT
    default: throw std::logic_error("Unknown generated project");
    }
#else
    auto in=model_ew_inputs(sm);
    in.scale*=scale;
    return evaluate_pair_nlo(weak_pair(sm,label.first,label.second,in),R(E)*E,angle(E));
#endif
}

void validate(const model& sm,const fs::path& ref,const fs::path& mg,bool symbolic,bool inverse=false) {
    const auto nominal=model_ew_inputs(sm);
    const auto signed_rows=read(ref/"reference.csv",nominal,false,false,inverse);
    const auto reconstructed=read(ref/"bare.csv",nominal,false,true,inverse);
    const bool test_mg=!mg.empty();
    const auto amplitudes=test_mg?read(mg/"helicity.csv",nominal,false,false,inverse):table{};
    const auto averages=test_mg?read(mg/"averaged.csv",nominal,true,false,inverse):table{};
    unsigned n=0,expressions=0;
    for (const auto& label:channels(inverse)) {
        active=label;
        const auto& [beam,field]=label;
        const R colors=sm.particle(field).color;
        std::map<point,pair_nlo_result> cache;
        for (int E:{500,800}) for (int scale:{1,2})
            cache.emplace(point{beam,field,E,scale},numerical(sm,label,E,scale));
        for (unsigned i=0;i<16;++i) {
            const auto h=indices(i);
            const string title=beam+" -> "+field+" spin "+std::to_string(i);
            std::optional<pair_nlo_expression> form;
            if (symbolic) {
                form=sew_pair_nlo(sm,beam,field,h);
                require(form->loop.particle_count()==4 && form->born.particle_count()==4,title+" legs");
                require(!form->loop.latex_compact().empty() &&
                        form->loop.mathematica_compact().find("Loop")!=string::npos,title+" export");
                ++expressions;
            }
            for (const auto& [p,event]:cache) {
                const int E=std::get<2>(p),scale=std::get<3>(p);
                const string tag=title+" at "+std::to_string(E)+" GeV scale "+std::to_string(scale);
                const auto x=event.helicity(h);
                const auto& row=signed_rows.at({p,h});
                const R norm=std::sqrt(event.born);
                const auto& assembled=reconstructed.at({p,h});
                check(assembled.born,row.born,norm,tag+" reference Born");
                check(assembled.ir,row.ir,norm,tag+" assembled IR");
                check(assembled.finite,row.finite,norm,tag+" assembled finite");
                check(x.born,row.born,norm,tag+" Born");
                check(x.loop.double_pole,0,norm,tag+" double pole");
                check(x.loop.single_pole,row.ir,norm,tag+" soft");
                check(x.loop.finite,row.finite,norm,tag+" finite");
                check(event.weak.helicity(h).loop.uv,0,norm,tag+" weak UV");
                if (test_mg) {
                    ++checks[active][0];
                    const auto& y=amplitudes.at({p,h});
                    const R weight=colors*x.born;
                    check(weight*x.born,y.born,event.born,tag+" MadLoop Born");
                    check(2*weight*x.loop.single_pole,y.ir,event.born,tag+" MadLoop soft");
                    check(2*weight*x.loop.finite,y.finite,event.born,tag+" MadLoop finite");
                }
                if (form) {
                    auto in=nominal;
                    in.scale*=scale;
                    auto evaluate=[&](const amp_expression& a) {
                        return evaluate_pair_nlo_expression(a,sm,in,R(E)*E,angle(E));
                    };
                    const auto result=evaluate(form->loop);
                    check(evaluate(form->born).finite,row.born,norm,tag+" symbolic Born");
                    check(result.uv,0,norm,tag+" symbolic UV");
                    check(result.ir,row.ir,norm,tag+" symbolic soft");
                    check(result.finite,row.finite,norm,tag+" symbolic finite");
                }
                ++n;
            }
        }
        for (const auto& [p,event]:cache) {
            const string tag=beam+" "+field+" average";
            C ir{},finite{};
            R born=0;
            for (unsigned i=0;i<16;++i) {
                const auto x=event.helicity(indices(i));
                const R weight=colors*x.born/4;
                born+=weight*x.born;
                ir+=2*weight*x.loop.single_pole;
                finite+=2*weight*x.loop.finite;
            }
            check(born,event.born,born,tag+" tree spin sum");
            check(ir.real(),event.virt.single_pole,born,tag+" real soft spin sum");
            check(finite.real(),event.virt.finite,born,tag+" real finite spin sum");
            if (test_mg) {
                ++checks[active][1];
                const auto& y=averages.at({p,summed});
                check(born,y.born,born,tag+" MadLoop Born");
                check(ir,y.ir,born,tag+" MadLoop soft");
                check(finite,y.finite,born,tag+" MadLoop finite");
            }
        }
        if (symbolic) std::cout<<beam<<" -> "<<field<<" symbolic helicities "<<expressions<<std::endl;
    }
    require(n==(inverse?192:1344) && (!symbolic || expressions==(inverse?48:336)),"Incomplete scan");
    if (inverse && test_mg) {
        for (const auto& k:channels(true))
            std::cout<<"Verified pair "<<k.first<<" "<<k.second<<" "
                     <<std::setprecision(17)<<errors.at(k)<<" "
                     <<checks.at(k)[0]<<" "<<checks.at(k)[1]<<"\n";
    }
    std::cout<<n<<" signed amplitudes, "<<n/16<<" spin averages, "<<expressions
             <<" symbolic expressions, max scaled error "<<worst<<'\n';
}


#ifndef CHECK_SPINAS_CHARGED_GRID
void export_all(const model& sm,const fs::path& root) {
    // Every project has its own immutable mass and scale settings. A
    // distinct namespace per snapshot lets a single client exercise all of
    // them with the same compiled SPINAS library.
    fs::create_directories(root);
    std::ofstream header(root/"snapshots.hpp"),list(root/"projects.inc");
    unsigned n=0;
    for (const auto& [beam,field]:channels()) for (int scale:{1,2}) {
        auto in=model_ew_inputs(sm);
        in.scale*=scale;
        const string name="snapshot_"+std::to_string(n);
        write_pair_spinas(sm,beam,field,root/name,in);
        header<<"#define pair_project "<<name<<"\n#include \""<<name
              <<"/pair_closed.hpp\"\n#undef pair_project\n";
        list<<"PROJECT("<<n<<","<<name<<")\n";
        ++n;
    }
    require(n==42 && header && list,"Failed SPINAS export");
}
#endif
} // namespace

int main(int argc,char** argv) try {
    require(argc>=4,"Pass models and a test mode");
    const model sm(argv[1],1,"SM",4);
    const string mode=argv[2];
    if (mode=="--compare" && (argc==4 || argc==5))
        validate(sm,argv[3],argc==5?fs::path(argv[4]):fs::path{},false);
#ifndef CHECK_SPINAS_CHARGED_GRID
    else if (mode=="--compare-inverse" && argc==5) validate(sm,argv[3],argv[4],true,true);
    else if (mode=="--symbolic" && argc==4) validate(sm,argv[3],{},true);
    else if (mode=="--export" && argc==4) export_all(sm,argv[3]);
#endif
    else throw std::invalid_argument("Expected --compare REF [MG], --symbolic REF or --export DIR");
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
