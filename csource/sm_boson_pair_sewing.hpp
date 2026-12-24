#pragma once
#include "sm_boson_pair_internal.hpp"
#include "sm_massive_exchange.hpp"
#include "sm_fermion_symbolic.hpp"
#include "sm_pair_virtual_spin.hpp"
#include "sm_boson_fermion_line.hpp"
#include "sm_yukawa.hpp"
#include <functional>
#include <set>

namespace hepcat::sm_loop::boson_pair_detail {
using S=photon_detail::scalar;
using mat=pair_detail::dyad<S>;
using projection=std::function<S(unsigned,unsigned,mat)>;
using open_line=boson_fermion::open_projection<projection>;
using ends=pair_detail::external_line<S>;
using coupling=std::array<S,2>;
inline const mat unit{1,0,0,1};
struct state {
    std::string field;
    S square;
    mat k,v;
    bool scalar() const {return field=="h";}
    mat at(int i) const {return scalar()?unit:v.at(i);}
};

struct input {
    Algebra& a;
    const model& sm;
    const process& mode;
    symbolic::inputs d;
    S get(Id id) const {return {a,id};}
    S read(const std::string& name) const {return get(a.atom(name));}
    S mass(const std::string& field) const {return get(d.mass(field));}
    S square(const std::string& f) const {const auto m=mass(f);return m*m;}
    S s=read("LoopS"),z=read("LoopCosTheta"),E=sqrt(s);
    S mr=mass(mode.row),mc=mass(mode.column),r2=mr*mr,c2=mc*mc;
    S mz2=square("Z"),mh2=square("h");
    S kf=sqrt((s-(mr+mc)*(mr+mc))*(s-(mr-mc)*(mr-mc)))/(2*E);
    S Er=(s+r2-c2)/(2*E),Ec=(s-r2+c2)/(2*E),dir=mode.reversed?-1:1;
    mat K=E*unit;
    mat row_p={Er+dir*kf*z,dir*kf*sqrt(1-z*z),dir*kf*sqrt(1-z*z),Er-dir*kf*z};
    mat p=row_p-K,q=-1*row_p;
    ends spin{};
    void set_spin(S fermion,S anti) {
        // Rotate the two Pauli directions together for the reaction
        // with the outgoing antifermion first. Keep m/(E+k)^(1/2)
        // so even helicity-suppressed amplitudes use the model mass.
        const auto c=sqrt((1+z)/2),w=sqrt((1-z)/2);
        const auto x=mode.reversed?-w:c,y=mode.reversed?c:w;
        const auto h=mode.reversed?anti:fermion,j=mode.reversed?fermion:anti;
        auto direction=[&](S sign) {
            return std::array<S,2>{sign*x-(1-sign)*y,sign*y+(1-sign)*x};
        };
        const auto u=sqrt(Er+kf),v=mr/u,l=sqrt(Ec+kf),n=mc/l;
        spin.left={h*v+(1-h)*u,h*u+(1-h)*v};
        spin.right={j*l+(1-j)*n,-j*n-(1-j)*l};
        spin.row=direction(h);
        spin.col=direction(j);
    }
    coupling couplings(const std::string& row,const std::string& col,const std::string& name) const {
        const auto& f=sm.particle(col);
        if (row==col && f.mass=="0" && name!="Z") return {};
        const auto c=d.coupling(f,sm.particle(row),name);
        return {get(c.first),get(c.second)};
    }
    coupling couplings(const std::string& name) const {return couplings(mode.row,mode.column,name);}
    S dot(mat x,mat y) const {
        auto u=x*y.adj();
        return get(a.exact(mpq_class(1,2)))*(u.a+u.d);
    }
    state incoming(const std::string& f,char pol,S energy,S momentum,int direction) const {
        const auto m=mass(f);
        if (pol!='*' && polarizations(f).find(pol)==std::string::npos)
            throw std::invalid_argument("Invalid incident polarization");
        mat w{};
        if (pol=='*' && f!="h") {
            const std::string prefix=direction==1?"LoopInputFirst":"LoopInputSecond";
            const auto x=read(prefix+"X"),y=read(prefix+"Y");
            w={0,x-y,x+y,0};
            if (!(m==0)) w=w+(read(prefix+"L")/m)*mat{momentum+direction*energy,0,0,momentum-direction*energy};
        }
        if (pol=='x') w={0,1,1,0};
        if (pol=='y') w={0,-1,1,0};
        if (pol=='L') w={(momentum+direction*energy)/m,0,0,(momentum-direction*energy)/m};
        return {f,m*m,{energy+direction*momentum,0,0,energy-direction*momentum},w};
    }

    S vector(const coupling& g,mat x) const {
        return g[0]*spin.sandwich(0,0,x)+g[1]*spin.sandwich(1,1,x.adj());
    }
    mat dual(const coupling& g) const {
        return 2*mat{vector(g,{0,0,0,1}),-vector(g,{0,0,1,0}),
                     -vector(g,{0,1,0,0}),vector(g,{1,0,0,0})};
    }
    ew_detail::triplet_leg leg(const state& x) const {
        auto components=[&](mat m) {
            auto n=m.adj();
            return std::array<Id,4>{n.a.get(a),n.b.get(a),n.c.get(a),n.d.get(a)};
        };
        return {x.field,components(x.k),components(x.v),x.square.get(a)};
    }
    S triplet(const state& X,const state& Y,const std::string& field,mat x={}) const {
        const auto external=charged(field)?sm.antiparticle(field):field;
        return get(ew_detail::proper_triplet(sm,a,{leg(X),leg(Y),leg({external,s,-1*K,x})}));
    }
    S closed(const state& X,const state& Y) const {
        auto attach=[&](const std::string& field) {
            const auto g=couplings(field);
            if (g[0]==0 && g[1]==0) return S(0);
            if (field=="h") return g[0]*spin.scalar(false)*triplet(X,Y,field)/(s-mh2);
            auto current=dual(g);
            const auto m=square(field);
            if (!(m==0)) current=current-(dot(current,K)/m)*K;
            return -triplet(X,Y,field,current)/(s-m);
        };
        if (mode.column!=mode.row) return attach(charged(mode.first)?mode.first:mode.second);
        return attach("Z")+attach("h")+attach("A.+");
    }
};

// One real on-shell scheme per sector. The residues appear only at
// external ends. Each exchange keeps its entire off-shell pencil.
struct dressing {
    input& k;
    bool strong;
    std::map<std::string,fermion_pencil> cache;
    const running_yukawas* yukawa=nullptr;
    const auto& pencil(const std::string& name) {
        auto it=cache.find(name);
        if (it==cache.end()) it=cache.emplace(name,sew_fermion(k.sm,name,
                      strong?fermion_sector::qcd:fermion_sector::electroweak)).first;
        return it->second;
    }
    S get(const amp_expression& x) const {return k.get(validation_detail::import_expression(k.a,x));}
    S read(const std::string& name) const {return strong?S(0):k.read(name);}
    S dv=read("DeltaV"),de=read("DeltaEOverE"),dw=read("DeltaWeak"),dc=read("DeltaCosine");
    coupling residue(const std::string& name) {
        const auto& f=pencil(name);
        return {get(f.left_ct),get(f.right_ct)};
    }
    S external(const state& x) const {
        if (x.field=="G.+") return 0;
        return read(charged(x.field)?"DeltaWW":x.scalar()?"DeltaZh":x.field=="Z"?"DeltaZZ":"DeltaAA");
    }
    S variation(const std::string& row,const std::string& col,const std::string& name,int i,
                S g,bool external) {
        if (name=="G.+") return 0;
        if (charged(name)) return dw*g;
        if (k.mass(col)==0 && name=="h") return 0;
        if (name=="h") {
            // Only the scalar vertex changes scheme. Apply the product
            // rule to both ends of an exchange, leaving mass_ct intact.
            S shift=get(pencil(col).mass_ct)/k.mass(col)-dv;
            if (strong && yukawa)
                shift=shift+k.get(k.a.exact(mpq_class(double(yukawa->quarks.at(col).delta))));
            return g*shift;
        }
        const S e=k.couplings(row,col,"A.+")[i];
        if (name=="Z") return g*(dw-dc)-2*k.get(k.d.e)/k.get(k.d.gz)*(de-dw)*e
                              +(external?e*read("DeltaAZ")/2:S(0));
        return e*de+(external?k.couplings(row,col,"Z")[i]*read("DeltaZA")/2:S(0));
    }
    S transfer(const amp_expression& x,S t) const {
        auto& a=k.a;
        std::map<Id,Id> memo{{a.atom("LoopS"),t.get(a)}};
        auto bind=[&](auto&& self,Id i)->Id {
            const auto it=memo.find(i);
            if (it!=memo.end()) return it->second;
            const auto& n=a.node(i);
            if (n.args.empty() || n.head=="ModelParameter") return i;
            auto args=n.args;
            for (auto& j:args) j=self(self,j);
            const Id out=args==n.args?i:a.call(n.head,std::move(args));
            memo.emplace(i,out);
            return out;
        };
        return k.get(bind(bind,get(x).get(a)));
    }
    S boxes(const state& X,const state& Y,S t,S u,unsigned color=1) const {
        const projection fold=[&](unsigned i,unsigned j,mat m){return k.spin.sandwich(i,j,m);};
        open_line line{k.a,k.sm,k.mode.column,fold,unit,unit,{},k.c2,k.r2,k.s,X.square,t,u};
        line.left_only=false;line.gluon=strong;
        line.ends[1]=k.p;line.ends[2]=k.q;line.ends[3]=X.k;
        line.ends[8]=X.v;line.ends[9]=Y.v;
        return line.integrate(X.field,Y.field,k.mode.row,color);
    }
    S vertex(const state& X,const std::string& row,const std::string& col,
             S col2,S row2,mat col_p,mat row_p,const projection& fold) const {
        open_line line{k.a,k.sm,col,fold,unit,unit,{},col2,row2,X.square,0,0,0};
        line.left_only=false;line.gluon=strong;
        line.ends[1]=col_p;line.ends[2]=row_p;line.ends[8]=X.v;
        return line.integrate(X.field,"",row);
    }
    std::pair<S,S> channel(const state& X,const state& Y,S t) {
        // Determine a permitted intermediate charge and flavor. A
        // neutral end may be induced even when its tree is zero.
        const auto& row=k.mode.row;
        const auto& col=k.mode.column;
        std::string name;
        if (!charged(X.field)) name=row;
        else if (!charged(Y.field)) name=col;
        else {
            for (auto& v:k.sm.vertices()) {
                const auto& l=v.legs;
                if (l.size()!=3 || l[2]!=X.field || l[1]!=k.sm.antiparticle(row)) continue;
                if (!name.empty()) throw std::invalid_argument("Expected diagonal charged currents");
                name=l[0];
            }
            if (name.empty()) return {};
        }
        const mat r=k.p+Y.k;
        const auto x=k.couplings(row,name,X.field),y=k.couplings(name,col,Y.field);
        const auto m=k.mass(name),den=t-m*m;
        const auto& f=pencil(name);
        const S factors[2]={transfer(f.left,t),transfer(f.right,t)};
        const auto mass=transfer(f.scalar,t)+get(f.mass_ct);
        auto link=[&](int i,int j){return i==j?r.at(i^1):m*unit;};
        const auto rho=residue(row),sigma=residue(col);
        S b=0,v=0;
        for (int i:{0,1}) for (int j:{0,1}) {
            const int u=i^X.scalar(),w=j^Y.scalar();
            auto chain=[&](mat a){return -k.spin.sandwich(i,j,X.at(i)*a*Y.at(w))/den;};
            const S pole=chain(link(u,w));
            b=b+x[i]*y[w]*pole;
            v=v+(variation(row,name,X.field,i,x[i],true)*y[w]
                 +x[i]*variation(name,col,Y.field,w,y[w],true)
                 +x[i]*y[w]*(rho[i]+sigma[j])/2)*pole;
            for (int l:{0,1}) for (int n:{0,1}) {
                const auto middle=l==n?factors[l]*r.at(l):mass*unit;
                v=v+x[i]*y[w]*chain(link(u,l)*middle*link(n,w))/den;
            }
        }
        if (!(y[0]==0 && y[1]==0))
            v=v-vertex(X,row,name,t,k.r2,r,k.q,[&](unsigned i,unsigned u,mat a) {
                S sum=0;
                for (int j:{0,1}) {
                    const int w=j^Y.scalar();
                    sum=sum+y[w]*k.spin.sandwich(i,j,a*link(u,w)*Y.at(w));
                }
                return sum;
            })/den;
        if (!(x[0]==0 && x[1]==0))
            v=v-vertex(Y,name,col,k.c2,t,k.p,-1*r,[&](unsigned w,unsigned j,mat a) {
                S sum=0;
                for (int i:{0,1}) sum=sum+x[i]*k.spin.sandwich(i,j,X.at(i)*link(i^X.scalar(),w)*a);
                return sum;
            })/den;
        return {b,v};
    }
    std::pair<S,S> central(const state& X,const state& Y,bool only_tree=false) {
        S total=0,loop=0;
        const auto s=k.s;
        const auto& r=k.mode.row;
        const auto& c=k.mode.column;
        const auto rho=residue(r),sigma=residue(c);
        const projection fold=[&](unsigned i,unsigned j,mat m){return k.spin.sandwich(i,j,m);};
        const auto sources=ew_detail::tree_branches(k.sm,k.a,{k.leg(X),k.leg(Y)});
        if (sources.empty()) return {};
        exchange_detail::projection f{},w{};
        if (!strong && !only_tree) {
            f=exchange_detail::closed_fermions(k.a,k.sm,s.get(k.a));
            w=exchange_detail::closed_bosons(k.a,k.sm,s.get(k.a));
        }
        const auto vacuum=[&](Id exchange_detail::projection::*m) {
            return strong?S(0):k.get(f.*m)+k.get(w.*m);
        };
        for (const auto& x:sources) {
            const auto& field=x.field;
            const auto a=k.get(x.strength),m=k.square(field),den=s-m;
            const auto local=strong?S(0):k.get(x.relative);
            const auto g=k.couplings(field);
            S born=0,v=0;
            if (field=="h") {
                if (g[0]==0) continue;
                born=a*g[0]*k.spin.scalar(false)/den;
                if (!only_tree) {
                    const S shifted=variation(r,c,field,0,g[0],false);
                    for (int i:{0,1})
                        v=v+a*(shifted+g[0]*(rho[i]+sigma[1-i])/2)*k.spin.sandwich(i,1-i,unit)/den;
                    v=v+a*vertex({field,s,k.K,{}},r,c,k.c2,k.r2,k.p,k.q,fold)/den
                          -born*vacuum(&exchange_detail::projection::higgs)/den;
                }
            } else {
                const auto& y=x.polarization;
                const auto source=mat{k.get(y[0]),k.get(y[1]),k.get(y[2]),k.get(y[3])}.adj();
                // Photon sources join two equal-mass physical ends. The
                // divergence vanishes there and at a fermion photon end.
                const auto along=k.dot(source,k.K);
                const auto full=m==0?source:source-(along/m)*k.K;
                const exchange_detail::massive_link<S> link{s,m,-a*k.vector(g,source),
                                                              -a*along*k.vector(g,k.K)};
                born=m==0?link.A/den:link.born();
                if (!only_tree) {
                    coupling delta;
                    for (int i:{0,1}) delta[i]=variation(r,c,field,i,g[i],false)+g[i]*(rho[i]+sigma[i])/2;
                    v=-a*(k.vector(delta,full)+vertex({field,s,k.K,full},r,c,k.c2,k.r2,k.p,k.q,fold))/den;
                    if (m==0) v=v-born*vacuum(&exchange_detail::projection::photon_h);
                    else {
                        const auto T=charged(field)?&exchange_detail::projection::wt:&exchange_detail::projection::zt;
                        const auto H=charged(field)?&exchange_detail::projection::wh:&exchange_detail::projection::zh;
                        v=v+link.insertion(vacuum(T),vacuum(H));
                    }
                    if (!charged(field))
                        v=v+a*k.vector(k.couplings(m==0?"Z":"A.+"),source)*
                                vacuum(&exchange_detail::projection::mixed_h)/(s-k.mz2);
                }
            }
            total=total+born;
            if (!only_tree) loop=loop+v+born*local;
        }
        return {total,loop};
    }
    S mixing(state X,const state& Y) {
        if (strong || (X.field!="Z" && X.field!="A.+")) return 0;
        const bool z=X.field=="Z";
        X.field=z?"A.+":"Z";
        return read(z?"DeltaAZ":"DeltaZA")*central(X,Y,true).first/2;
    }
    std::pair<S,S> project(const state& X,const state& Y,S t,S u) {
        const auto [bt,vt]=channel(X,Y,t);
        const auto [bu,vu]=channel(Y,X,u);
        const auto [bs,vs]=central(X,Y);
        const auto b=bt+bu+bs;
        const auto v=boxes(X,Y,t,u)+vt+vu+vs+(strong?S(0):k.closed(X,Y))
                          +b*(external(X)+external(Y))/2+mixing(X,Y)+mixing(Y,X);
        return {b,v};
    }
};

} // namespace hepcat::sm_loop::boson_pair_detail
