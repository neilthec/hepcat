// test_sm_static_gluon models reference.csv [madloop/moments.csv]
#ifdef CHECK_STATIC_GLUON_PROJECT
#include "static_gluon.hpp"
#endif
#include "sm_static_gluon.hpp"
#include "sm_gluon_cut.hpp"
#include "sm_symbolic_inputs.hpp"
#include "validation_color.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>

using namespace hepcat;
using namespace hepcat::sm_loop;
namespace {
using R=long double;
using C=std::complex<R>;
using std::string;
R worst=0;
void check(bool ok,const string& msg) {
    if (!ok) throw std::runtime_error(msg);
}
void near(C x,C y,const string& msg,R norm=1) {
    const R error=std::abs(x-y)/norm;
    if (!(error<3.e-11L)) {
        std::cerr<<msg<<" got "<<x<<" expected "<<y<<" scaled difference "<<error<<'\n';
        throw std::runtime_error(msg);
    }
    worst=std::max(worst,error);
}

C generator(unsigned i,unsigned j,unsigned a) {
    const auto& basis=validation_detail::color_basis::instance();
    const auto z=basis.b[a][i][j];
    return C(z.real(),z.imag())/(a==7?2*std::sqrt(3.L):2.L);
}
void colors() {
    for (unsigned i=0;i<3;++i) for (unsigned j=0;j<3;++j) for (unsigned a=0;a<8;++a) {
        const auto t=generator(i,j,a);
        C line{},commutator{};
        for (unsigned b=0;b<8;++b) for (unsigned r=0;r<3;++r) for (unsigned s=0;s<3;++s) {
            const auto x=generator(i,r,b);
            const auto y=generator(s,j,b);
            line+=x*generator(r,s,a)*y;
            commutator+=x*(generator(r,s,b)*generator(s,j,a)-generator(r,s,a)*y);
        }
        near(line,-t/6.L,"Quark insertion");
        near(commutator,1.5L*t,"Adjoint insertion");
#ifdef CHECK_STATIC_GLUON_PROJECT
        near(static_gluon_project::generator(i,j,a),t,"Exported color generator");
#endif
    }
}

// Independent two-component Gordon projection for P=m I, P'=P+k,
// k nilpotent. Both dyads and their Ward replacements are tested.
// Insert the already checked scalar coefficients into the symbolic spin
// formula before comparing with the generated matrix calculation.
void spinors(const model& sm,const static_gluon_formula& f,const static_gluon_result& value,
             ew_inputs in,R mass,R gg) {
    const auto full=static_gluon_spinors(sm,f);
    const auto text=full.loop.mathematica_compact();
    check(text.find("ColorGenerator")!=string::npos && text.find("LoopEpsilon")!=string::npos &&
          text.find("LoopStatic")!=string::npos,"Incomplete symbolic color projection");
    Algebra a;
    auto read=[&](const auto& expr){return validation_detail::import_expression(a,expr);};
    const auto tree=read(full.born),loop=read(full.loop),F1=read(f.charge_loop),F2=read(f.total);
    validation::parameters pars;
    for (const auto& [name,v]:symbolic::bindings(sm,in,model_alpha_s(sm))) pars[name]=v;
    std::map<Id,C> spin;
    auto bind=[&](const char* name,int leg,int i,int j,C z) {
        spin[a.call(name,{a.integer(leg),a.integer(i+1),a.integer(j+1)})]=z;
    };
    auto slot=[&](int i){return a.call("ColorIndex",{a.integer(i)});};
    const auto color=a.call("ColorGenerator",{slot(2),slot(1),slot(3)});
    // Pick an imaginary generator with distinct row and column so a
    // transpose is detectable. The full generator basis is checked above.
    spin[color]=generator(1,0,1);
    auto get=[&](auto& self,Id i)->C {
        if (spin.count(i)) return spin.at(i);
        const auto& n=a.node(i);
        if (n.head=="Plus" || n.head=="Times") {
            C x=n.head=="Plus"?0:1;
            for (Id k:n.args) x=n.head=="Plus"?x+self(self,k):x*self(self,k);
            return x;
        }
        return validation::evaluate_scalar(a,i,pars);
    };
#ifdef CHECK_STATIC_GLUON_PROJECT
    using namespace static_gluon_project;
    current client(sm,f.field,in,model_alpha_s(sm));
    near(client.mass(),mass,"Exported mass",mass);
#endif
    bool active=false;
    for (int l:{0,1}) for (int r:{0,1}) for (bool dual:{false,true}) for (int mode:{0,1,2}) {
        const C k0=mass*C(.65L,-.3L);
        const C k[2][2]={{0,dual?k0:C{}},{dual?C{}:k0,0}};
        const C z[2][2]={{mode==0?2:0,mode==2?k[0][1]:C{}},
                         {mode==2?k[1][0]:C{},mode==1?2:0}};
        const R x=std::sqrt(mass);
        C u[2]{},v[2]{},w[2]{};
        u[l]=x; v[r]=x;
        for (int j:{0,1}) w[j]=v[j]+k[r][j]/x;
        for (int i:{0,1}) for (int j:{0,1}) {
            bind("LoopWave",1,i,j,u[j]); bind("LoopWave",2,i,j,i?w[j]:v[j]);
            bind("LoopP",3,i,j,k[i][j]); bind("LoopPolarization",3,i,j,z[i][j]);
        }
        const auto b=get(get,tree);
        const C magnetic=b-gg*spin[color]*(z[0][0]+z[1][1])*(v[l]+w[l])*x/2.L;
        spin[F1]=value.charge_loop.finite;
        spin[F2]=value.total.finite;
        const auto finite=get(get,loop);
        near(finite,b*spin[F1]+magnetic*spin[F2],"Finite spin projection",mass);
        spin[F1]=value.charge_loop.ir;
        spin[F2]=value.total.ir;
        const auto ir=get(get,loop);
        near(ir,magnetic*spin[F2],"Pole spin projection",mass);
        if (mode==2) {
            near(b,0,"Tree Ward",mass);
            near(ir,0,"IR Ward",mass);
            near(finite,0,"Finite Ward",mass);
        }
        active|=std::abs(ir)>mass*1.e-6L;
#ifdef CHECK_STATIC_GLUON_PROJECT
        const spinor initial{cvector(u),cvector(u)},final{cvector(v),cvector(w)};
        const auto ret=client.amp(initial,final,{0,k[0][1],k[1][0],0},
                                  {z[0][0],z[0][1],z[1][0],z[1][1]},0,1,1);
        near(ret.born,b,"Exported Born",mass);
        near(ret.uv,0,"Exported UV",mass);
        near(ret.ir,ir,"Exported IR",mass);
        near(ret.finite,finite,"Exported finite part",mass);
#endif
    }
    check(active,"Vacuous magnetic projection");
}
void spacelike(const model& sm,const string& path) {
    std::ifstream data(path);
    string line;
    check(std::getline(data,line) &&
          line=="field,mass,ew_re,ew_im,gluon_re,gluon_im,ew_spread,gluon_spread",
          "Missing MadLoop color-current limit");
    const auto pars=symbolic::bindings(sm,model_ew_inputs(sm),model_alpha_s(sm));
    std::set<string> fields;
    R max_ew=0,max_abelian=0;
    while (std::getline(data,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        string field;
        R mass,re,im,ar,ai,sw,sg;
        check((row>>field>>mass>>re>>im>>ar>>ai>>sw>>sg) &&
              (row>>std::ws).eof() && fields.insert(field).second,"Malformed color-current limit");
        near(pars.at(sm.particle(field).mass),mass,"Mass",mass);
        const auto x=evaluate_static_gluon(sew_static_gluon(sm,field),sm);
        const C ew=x.photon.finite+x.z.finite+x.h.finite+x.w.finite;
        const R de=std::abs(ew-C(re,im)),dg=std::abs(x.abelian.finite-C(ar,ai));
        // The two-gluon term has no finite limit in this projection.
        check(de<2.e-11L && dg<2.e-11L && sw>=0 && sw<2.e-11L && sg>=0 && sg<2.e-11L,
              "Inconsistent MadLoop spacelike limit for "+field);
        max_ew=std::max(max_ew,de);
        max_abelian=std::max(max_abelian,dg);
    }
    check(fields.size()==6,"Incomplete MadLoop limits");
    std::cout<<"Six MadLoop spacelike limits, maximum absolute difference EW "<<max_ew
             <<", Abelian "<<max_abelian<<". Adjoint term excluded.\n";
}
} // namespace

int main(int argc,char** argv) try {
    check(argc==3 || argc==4,"Supply models and signed reference");
    const model sm(argv[1],1,"SM",4);
    auto in=model_ew_inputs(sm);
    const R pi=std::acos(-1.L),alpha=model_alpha_s(sm),gg=std::sqrt(4*pi*alpha);
    const auto pars=symbolic::bindings(sm,in,alpha);
    colors();
    std::set<std::pair<string,int>> cases;
    std::ifstream data(argv[2]);
    string line;
    check(std::getline(data,line) && line.find("field,mu,A,Z,h,")==0,"Missing static reference");
    while (std::getline(data,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        string name;
        R mu,A,Z,H,wr,wi,Q,Gir,G,qUV,qIR,qFin,eUV,eIR,er,ei;
        check((row>>name>>mu>>A>>Z>>H>>wr>>wi>>Q>>Gir>>G>>qUV>>qIR>>qFin>>eUV>>eIR>>er>>ei) &&
              (row>>std::ws).eof(),"Malformed static reference");
        const int scale=mu>1.5L*in.mz?2:1;
        near(mu/in.mz,scale,"Scale");
        check(cases.emplace(name,scale).second,"Duplicate sample");
        in.scale=mu;
        const auto f=sew_static_gluon(sm,name);
        const auto v=evaluate_static_gluon(f,sm,in,alpha);
        const R m=pars.at(sm.particle(name).mass);
        near(v.photon.finite,A,name+" photon",std::abs(A));
        near(v.z.finite,Z,name+" Z",std::abs(Z));
        near(v.h.finite,H,name+" Higgs",std::abs(H));
        near(v.w.finite,C(wr,wi),name+" W",std::abs(C(wr,wi)));
        near(v.abelian.finite,Q,name+" quark",std::abs(Q));
        near(v.adjoint.ir,Gir,name+" adjoint pole");
        near(v.adjoint.finite,G,name+" adjoint finite");
        near(v.total.uv,0,name+" magnetic UV");
        near(v.total.ir,3*alpha/(4*pi),name+" magnetic IR");
        near(v.total.finite,C(A+Z+H+wr+Q+G,wi),name+" magnetic finite");
        near(v.vertex_qcd.uv,qUV,name+" QCD vertex UV");
        near(v.vertex_qcd.ir,qIR,name+" QCD vertex IR");
        near(v.vertex_qcd.finite,qFin,name+" QCD vertex finite");
        near(v.vertex_ew.uv,eUV,name+" EW vertex UV");
        near(v.vertex_ew.ir,eIR,name+" EW vertex IR");
        near(v.vertex_ew.finite,C(er,ei),name+" EW vertex finite");
        near(v.charge_loop.uv,0,name+" renormalized color UV");
        near(v.charge_loop.ir,0,name+" renormalized color IR");
        near(v.charge_loop.finite,C(0,ei),name+" real color subtraction");
        spinors(sm,f,v,in,m,gg);
    }
    check(cases.size()==12,"Missing quark or scale");
    bool reject=false;
    try {sew_static_gluon(sm,"e");} catch(const std::invalid_argument&) {reject=true;}
    check(reject,"Accepted a colorless state");
    if (argc==4) spacelike(sm,argv[3]);
    std::cout<<"12 signed Laurent samples and 288 complex spin projections, maximum scaled error "
             <<worst<<'\n';
} catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
