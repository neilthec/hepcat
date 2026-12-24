#include <algorithm>
#include "sm_neutrino_boson.hpp"
#include "sm_neutrino_boson_links.hpp"
#include "sm_ww_partner.hpp"
#include "sm_massive_exchange.hpp"
#include "sm_boson_fermion_line.hpp"

namespace hepcat::sm_loop {
namespace {
using S=photon_detail::scalar;
using mat=pair_detail::dyad<S>;
using boson_fermion::open_projection;

using namespace neutrino_detail;
std::string species(char c) {return c=='A'?"A.+":std::string(1,c);}
const mat unit{1,0,0,1};
struct doublet {
    S norm,row0,row1,col0,col1;
    S operator()(mat m) const {
        return norm*(row0*(m.a*col0+m.b*col1)+row1*(m.c*col0+m.d*col1));
    }
    S operator()(unsigned,unsigned,mat x) const {return (*this)(x);}
    mat dual() const {
        return 2*mat{(*this)({0,0,0,1}),-(*this)({0,0,1,0}),
                     -(*this)({0,1,0,0}),(*this)({1,0,0,0})};
    }
};

struct kinematics {
    Algebra& a;
    const model& sm;
    const std::string& field;
    symbolic::inputs d;
    S get(Id id) const {return {a,id};}
    S read(const std::string& name) const {return get(a.atom(name));}
    S s=read("LoopS"),z=read("LoopCosTheta"),E=sqrt(s);
    S mz=get(d.mass("Z")),mz2=mz*mz,H=get(d.vector_higgs("Z"));
    S g=get(d.coupling(sm.particle(field),sm.particle(field),"Z").first);
    S half_c=sqrt((1+z)/2),half_s=sqrt((1-z)/2);
    doublet spin{E,-1*half_s,half_c,half_c,half_s};
    mat K=E*unit;
    mat p3=(E/2)*mat{1+z,sqrt(1-z*z),sqrt(1-z*z),1-z};
    mat p=p3-K,q=-1*p3;
    struct state {std::string field;S square;mat k,v;};
    state incoming(char name,char pol,S energy,S momentum,int dir) const {
        const auto f=species(name);
        const auto m=get(d.mass(f));
        if (polarizations(name).find(pol)==std::string::npos)
            throw std::invalid_argument("Unsupported neutral polarization");
        mat v{};
        // The common factor i for y is applied once after integration.
        if (pol=='x') v={0,1,1,0};
        if (pol=='y') v={0,-1,1,0};
        if (pol=='L') v={(momentum+dir*energy)/m,0,0,(momentum-dir*energy)/m};
        return {f,m*m,{energy+dir*momentum,0,0,energy-dir*momentum},v};
    }

    S boxes(const state& X,const state& Y,S t,S u) {
        open_projection<doublet> line{a,sm,field,spin,unit,unit,{},0,0,s,X.square,t,u};
        line.ends[1]=p;line.ends[2]=q;line.ends[3]=X.k;
        line.ends[8]=X.v;line.ends[9]=Y.v;
        return line.integrate(X.field,Y.field);
    }

    S vertex(const state& X,S col2,S row2,mat col,mat row,mat left,mat right) {
        open_projection<doublet> line{a,sm,field,spin,left,right,{},col2,row2,X.square,0,0,0};
        line.ends[1]=col;line.ends[2]=row;line.ends[8]=X.v;
        return line.integrate(X.field);
    }
    S closed(const state& X,const state& Y) {
        // The spin transfer for a closed path reads the complementary
        // dyad so that a left end sees the matrix used by the open line.
        auto components=[&](mat m) {
            auto n=m.adj();
            return std::array<Id,4>{n.a.get(a),n.b.get(a),n.c.get(a),n.d.get(a)};
        };
        std::array<ew_detail::triplet_leg,3> legs;
        int i=0;
        for (auto l:{X,Y,state{"Z",s,-1*K,spin.dual()}})
            legs[i++]={l.field,components(l.k),components(l.v),l.square.get(a)};
        return -g*get(ew_detail::proper_triplet(sm,a,legs))/(s-mz2);
    }

    std::pair<S,S> channel(const state& X,const state& Y,S t) {
        // The momentum entering X from the open line. Keep its full
        // square in the vertices, including h insertions at a single end.
        const mat r=p+Y.k;
        const mat left=X.v*r.adj(),right=r.adj()*Y.v;
        S b=0,v=0;
        if (Y.field=="Z") v=v-g*vertex(X,t,0,r,q,unit,right)/t;
        if (X.field=="Z") v=v-g*vertex(Y,0,t,p,-1*r,left,unit)/t;
        if (X.field=="Z" && Y.field=="Z") {
            b=-g*g*spin(X.v*right)/t;
            v=v+b*ww_detail::partner_factor(a,sm,field,t);
        } else if ((X.field=="Z" || Y.field=="Z") &&
                    (X.field=="A.+" || Y.field=="A.+")) {
            v=v-read("DeltaZA")*g*g*spin(X.v*right)/(2*t);
        }
        return {b,v};
    }

    std::pair<S,S> project(std::string pair,char first,char second,neutrino_channel channel) {
        if (channel!=neutrino_channel::pair) {
            // X + nu -> Y + nu, with all momenta flowing in. The
            // neutrino spinors point opposite the two boson directions.
            // Keep the beam energy in LoopS, but the current carries the
            // spacelike transfer (X-Y)^2. The crossed pair is ordered
            // only after its states and both invariants have been built.
            const bool anti=channel==neutrino_channel::anti_scattering;
            const auto m=get(d.mass(species(pair[0]))),n=get(d.mass(species(pair[1])));
            const S k=(s-m*m)/(2*E),l=(s-n*n)/(2*E),ey=(s+n*n)/(2*E);
            const S r=2*sqrt(k*l),x=sqrt(1-z*z);
            auto X=incoming(pair[0],first,(s+m*m)/(2*E),k,1);
            auto Y=incoming(pair[1],second,ey,l,1);
            Y.k=-1*mat{ey+l*z,l*x,l*x,ey-l*z};
            if (second=='x') Y.v={-1*x,z,z,x};
            if (second=='L') Y.v={(l+ey*z)/n,ey*x/n,ey*x/n,(l-ey*z)/n};
            const mat in{0,0,0,2*k},out=-1*l*mat{1-z,-1*x,-1*x,1+z};
            spin=anti?doublet{r,1,0,half_c,half_s}:doublet{r,half_c,half_s,1,0};
            p=anti?out:in;
            q=anti?in:out;
            K=X.k+Y.k;
            const S other=m*m-2*l*(E-k+k*z);
            S t=anti?s:other,u=anti?other:s;
            s=-2*k*l*(1-z);
            if (pair[1]<pair[0]) {
                std::swap(pair[0],pair[1]);
                std::swap(X,Y);
                std::swap(t,u);
                std::swap(first,second);
            }
            return project_links(pair,first,second,X,Y,t,u);
        }
        const auto m=get(d.mass(species(pair[0]))),n=get(d.mass(species(pair[1])));
        const S k=sqrt((s-(m+n)*(m+n))*(s-(m-n)*(m-n)))/(2*E);
        const auto X=incoming(pair[0],first,(s+m*m-n*n)/(2*E),k,1);
        const auto Y=incoming(pair[1],second,(s+n*n-m*m)/(2*E),k,-1);
        const S t=(m*m+n*n-s)/2+E*k*z,u=(m*m+n*n-s)/2-E*k*z;
        return project_links(pair,first,second,X,Y,t,u);
    }

    std::pair<S,S> project_links(const std::string& pair,char first,char second,
                                 const state& X,const state& Y,S t,S u) {
        const auto [bt,vt]=channel(X,Y,t);
        const auto [bu,vu]=channel(Y,X,u);
        S b=bt+bu,v=boxes(X,Y,t,u)+vt+vu;
        // Two identical transverse photons or scalars cannot supply a
        // spin-one end. The scalar neutrino current vanishes on shell.
        if (pair!="AA" && pair!="hh") v=v+closed(X,Y);
        if (pair=="Zh" || pair=="ZZ") {
            const auto f=sew_fermion(sm,field,fermion_sector::weak);
            const S residue=get(validation_detail::import_expression(a,f.left_ct));
            const S weak=read("DeltaWeak")-read("DeltaCosine");
            if (pair=="ZZ") v=v+b*(2*weak+read("DeltaZZ")+residue);
            else {
                b=-g*H*spin(X.v)/(s-mz2);
                const S ms=read("DeltaMZ2");
                const auto vacuum=exchange_detail::closed_fermions(a,sm,s.get(a));
                const auto boson=exchange_detail::closed_bosons(a,sm,s.get(a));
                const S shift=weak+ms/mz2-read("DeltaV")+residue
                           +(read("DeltaZZ")+read("DeltaZh"))/2-(get(vacuum.zt)+get(boson.zt))/(s-mz2);
                v=v+b*shift-H*vertex({"Z",s,K,X.v},0,0,p,q,unit,unit)/(s-mz2);
            }
        } else if (pair=="Ah") v=v-read("DeltaZA")*g*H*spin(X.v)/(2*(s-mz2));
        for (char c:{first,second}) if (c=='y') {
            b=b*read("I");
            v=v*read("I");
        }
        return {b,v};
    }
};
} // namespace

neutrino_boson_expression sew_neutrino_boson(const model& sm,const std::string& pair,
                                            const std::string& field,char first,char second,
                                            neutrino_channel channel) {
    auto order=pair;
    if (channel!=neutrino_channel::pair) std::sort(order.begin(),order.end());
    check(sm,order,field);
    Algebra a(&sm.algebra());
    kinematics k{a,sm,field,symbolic::inputs(sm,a)};
    const auto [tree,loop]=k.project(pair,first,second,channel);
    std::vector<std::string> masses{sm.particle(species(pair[0])).mass,
                                    sm.particle(species(pair[1])).mass,"0","0"};
    if (channel!=neutrino_channel::pair) std::swap(masses[1],masses[2]);
    auto formula=[&](S f){return amp_expression(a,f.get(a),masses);};
    return {formula(tree),formula(loop)};
}
} // namespace hepcat::sm_loop
