#include "sm_static_spinas.hpp"
#include "sm_gluon_cut.hpp"
#include "sm_symbolic_inputs.hpp"
#ifdef CHECK_STATIC_PROJECT
#include "moment.hpp"
#endif
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>

using namespace hepcat;
using namespace hepcat::sm_loop;
using R=long double;
using C=std::complex<R>;
using std::string;

namespace {
R maximum=0,charge_error=0;
void check(bool ok,const string& name) {
    if (!ok) throw std::runtime_error(name);
}
void near(C value,C expected,const string& name,R scale=0) {
    if (!scale) scale=std::abs(expected);
    if (!scale) scale=1;
    const R d=std::abs(value-expected)/scale;
    if (!(d<2.e-11L)) {
        std::cerr<<name<<" yielded "<<value<<", expected "<<expected<<" scaled "<<d<<'\n';
        throw std::logic_error(name);
    }
    maximum=std::max(maximum,d);
}
template<class F> void rejected(F call) {
    try {call();} catch(const std::invalid_argument&) {return;}
    throw std::logic_error("Accepted a singular input");
}
void spacelike_limit(const model& sm,const char* file) {
    std::ifstream input(file);
    std::string line;
    check(std::getline(input,line) &&
          line=="field,mass,ew_re,ew_im,gluon_re,gluon_im,ew_spread,gluon_spread",
          "Missing MadLoop spacelike extrapolations");
    auto pars=validation::model_parameters(sm);
    const auto fields=static_charged_fields(sm);
    std::set<string> remaining(fields.begin(),fields.end());
    R ew=0,qcd=0;
    while (std::getline(input,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        string name;
        R m,a,b,c,d,u,v;
        check(bool(row>>name>>m>>a>>b>>c>>d>>u>>v) && remaining.erase(name)==1 &&
              (row>>std::ws).eof(),"Bad or duplicate MadLoop entry");
        near(pars.at(sm.particle(name).mass),m,"MadLoop mass");
        const auto x=evaluate_static_moment(sew_static_moment(sm,name),sm);
        const R e=std::abs(x.total-x.gluon-C(a,b)),g=std::abs(x.gluon-C(c,d));
        check(e<1.e-12L && g<1.e-12L && u>=0 && u<1.e-12L && v>=0 && v<1.e-12L,
              "Unstable or inconsistent spacelike limit for "+name);
        ew=std::max(ew,e);
        qcd=std::max(qcd,g);
    }
    check(remaining.empty() && input.eof(),"Incomplete spacelike limit");
    std::cout<<"MadLoop spacelike limits, maximum absolute EW difference "<<ew
             <<", QCD "<<qcd<<'\n';
}
void moments() {
    const R pi=std::acos(-1.L);
    near(static_moment_integral(1,1,0,1,1),1.L/6,"Constant denominator");
    near(static_moment_integral(1,2,1,1,0),.5L,"Endpoint removable");
    near(static_moment_integral(0,1,2,1,0),C(0,pi/2),"Endpoint cut");
    near(static_moment_integral(0,0,5,1,1).imag(),2*pi/std::sqrt(5.L),"Two roots");
    for (const R s:{.1L,1.1L,3.5L,42.L,30100.L}) {
        for (unsigned i=0;i<=3;++i) for (unsigned j=0;i+j<=3;++j) {
            const auto u=static_moment_integral(i,j,s,9,1);
            near(u,static_moment_integral(j,i,s,1,9),"Parameter reflection");
        }
        auto x=[&](unsigned i,unsigned j){return static_moment_integral(i,j,s,9,1);};
        near(9.L*x(0,1)+x(1,0)-s*x(1,1),1,"Denominator cancellation");
    }
    rejected([]{static_moment_integral(0,0,4,1,1);});
    rejected([]{static_moment_integral(0,0,0,0,1);});
    rejected([]{static_moment_integral(1,3,1,1,1);});
    rejected([]{static_moment_integral(0,1,1,1,0);});
}

// p=m 1, p'=p+k. A nilpotent k allows nonzero complex three-point
// momenta with real mass parameters. Check both photon branches and the
// Ward replacement without conjugating a complex analytic spinor.
void spinors(const model& sm,const static_moment_formula& f,R m,R eQ,C F2) {
    const auto full=static_spinors(sm,f);
    check(full.loop.mathematica_compact().find("LoopStatic")!=string::npos,"Missing static integral");
    Algebra a;
    const auto tree=validation_detail::import_expression(a,full.born);
    const auto dipole=validation_detail::import_expression(a,full.loop);
    validation::parameters pars;
    for (const auto& [name,v]:symbolic::bindings(sm,model_ew_inputs(sm),model_alpha_s(sm)))
        pars[name]=v;
    auto get=[&](auto& self,Id id)->C {
        const auto& n=a.node(id);
        if (n.head=="LoopP" || n.head=="LoopPolarization" || n.head=="LoopWave")
            return pars.at(a.format(id));
        if (n.head=="LoopStatic") {
            auto arg=[&](unsigned i){return self(self,n.args.at(i)).real();};
            return static_moment_integral(unsigned(arg(0)),unsigned(arg(1)),arg(2),arg(3),arg(4));
        }
        if (n.head=="Plus" || n.head=="Times") {
            const bool add=n.head=="Plus";
            C value=add?0:1;
            for (auto k:n.args) value=add?value+self(self,k):value*self(self,k);
            return value;
        }
        return validation::evaluate_scalar(a,id,pars);
    };
    auto bind=[&](const string& name,int leg,int i,int j,C value) {
        const auto id=a.call(name,{a.integer(leg),a.integer(i+1),a.integer(j+1)});
        pars[a.format(id)]=value;
    };
#ifdef CHECK_STATIC_PROJECT
    using namespace static_project;
    const current p(sm,f.field);
    near(p.mass(),m,"Project mass");
    near(p.charge(),eQ,"Project coupling");
#endif
    unsigned nonzero=0;
    for (int l:{0,1}) for (int r:{0,1}) for (int dual:{0,1}) for (int mode:{0,1,2}) {
        const C k0=m*C(.65L,-.3L);
        const C k[2][2]={{0,dual?k0:C{}},{dual?C{}:k0,0}};
        const C z[2][2]={{mode==0?2:0,mode==2?k[0][1]:C{}},
                          {mode==2?k[1][0]:C{},mode==1?2:0}};
        const R x=std::sqrt(m);
        C u[2]{},v[2]{},w[2]{};
        u[l]=x; v[r]=x;
        for (int j:{0,1}) w[j]=v[j]+k[r][j]/x;
        for (int i:{0,1}) for (int j:{0,1}) {
            bind("LoopWave",1,i,j,u[j]); bind("LoopWave",2,i,j,i?w[j]:v[j]);
            bind("LoopP",3,i,j,k[i][j]); bind("LoopPolarization",3,i,j,z[i][j]);
        }
        const C B=get(get,tree);
        const C M=get(get,dipole)/F2;
        const C S=(v[l]+w[l])*x;
        near(M,B-eQ*(z[0][0]+z[1][1])*S/2.L,"Gordon",m);
        if (mode==2) {near(B,0,"Tree Ward",m);near(M,0,"Loop Ward",m);}
        nonzero+=std::abs(M)>m*1.e-6L;
#ifdef CHECK_STATIC_PROJECT
        const spinor in{cvector(u),cvector(u)},out{cvector(v),cvector(w)};
        const auto result=p.amp(in,out,{0,k[0][1],k[1][0],0},{z[0][0],z[0][1],z[1][0],z[1][1]});
        near(result.born,B,"Exported tree",m);
        near(result.loop,M*F2,"Exported F2",m*std::abs(F2));
#endif
    }
    check(nonzero>0,"Vacuous dipole");
}
} // namespace

int main(int argc,char** argv) try {
    check(argc==3 || argc==4,"Supply model directory and independent moment reference");
    moments();
    const model sm(argv[1],1,"SM",4);
    const auto fields=static_charged_fields(sm);
    std::set<string> remaining(fields.begin(),fields.end());
    check(remaining.size()==9,"Charged inventory");
    auto pars=validation::model_parameters(sm);
    auto in=model_ew_inputs(sm);
    const auto alpha_s=model_alpha_s(sm);
    std::ifstream input(argv[2]);
    string line;
    check(std::getline(input,line) && line.find("field,mass,partner_mass,charge,")==0,"Missing reference");
    while (std::getline(input,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        string name;
        R m,n,Q,A,G,H,Z,F,I,V,J,E,K;
        check(bool(row>>name>>m>>n>>Q>>A>>G>>H>>Z>>F>>I>>V>>J>>E>>K) &&
              remaining.erase(name)==1 && (row>>std::ws).eof(),"Malformed or duplicate field");
        const auto f=sew_static_moment(sm,name);
        const auto& partner=sm.particle(f.partner);
        near(pars.at(sm.particle(name).mass),m,"Mass");
        near(partner.mass=="0"?C{}:pars.at(partner.mass),n,"Partner");
        check(f.total.latex_compact().find("J_{")!=string::npos,"Missing static moment notation");
        const auto x=evaluate_static_moment(f,sm);
        near(x.photon,A,name+" photon"); near(x.gluon,G,name+" gluon");
        near(x.h,H,name+" Higgs"); near(x.z,Z,name+" neutral vector");
        near(x.w_fermion+x.w_vector,{F+V,I+J},name+" charged products");
        near(x.total-G,{E,K},name+" electroweak");
        near(x.total,{E+G,K},name+" full");
        const auto eQ=std::sqrt(4*std::acos(-1.L)*in.alpha)*Q;
        spinors(sm,f,m,eQ,{E+G,K});
        const auto original=in.scale;
        in.scale*=2;
        const auto y=evaluate_static_moment(f,sm,in,alpha_s);
        in.scale=original;
        near(y.total,x.total,"Scale");
        charge_error=std::max({charge_error,std::abs(x.charge_loop),std::abs(y.charge_loop)});
        check(f.charge_loop.plain_text()=="0" && std::abs(x.charge_vertex)>0,"Charge subtraction");
    }
    check(remaining.empty() && input.eof(),"Missing reference field");
    if (argc==4) spacelike_limit(sm,argv[3]);
    rejected([&]{sew_static_moment(sm,"ne");});
    std::cout<<"Nine Feynman magnetic projections and 216 complex spin tests. Maximum scaled error "
             <<maximum<<", maximum charge residual "<<charge_error<<'\n';
} catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
