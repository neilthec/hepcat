#include "qed_nlo.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>
#include <vector>
#include <limits>
#include <cstdio>
#include <cstdlib>
namespace hepcat::qed_nlo {
namespace {
constexpr double pi=3.14159265358979323846;
using p4=std::array<double,4>;
double dot3(const p4& a,const p4& b){return a[1]*b[1]+a[2]*b[2]+a[3]*b[3];}
double norm3(const p4& a){return std::sqrt(dot3(a,a));}
double sq(double x){return x*x;}
double speed_ratio(double v) { return v<1e-7 ? 1+v*v/3 : std::atanh(v)/v; }
void require(bool ok,const char* why){ if(!ok)throw std::runtime_error(why); }
double momentum(double E,double a,double b){
    return std::sqrt(std::max(0.,(E-a-b)*(E+a+b)*(E-a+b)*(E+a-b)))/(2*E);
}
// The polar integral for a pair of velocities leaves a single smooth
// Feynman parameter on [0,1]. Evaluate it independently of the loop.
const auto& gauss(){
    static const auto nodes=[](){
        std::vector<std::pair<double,double>> out;
        constexpr int n=64;
        for(int i=0;i<n;++i){
            double x=std::cos(pi*(i+.75)/(n+.5)),slope=0;
            for(int j=0;j<20;++j){
                double u=0,v=1;
                for(int k=1;k<=n;++k){
                    double t=((2*k-1)*x*v-(k-1)*u)/k;u=v;v=t;
                }
                slope=n*(x*v-u)/(x*x-1);
                x-=v/slope;
                if(std::abs(v/slope)<1e-15)break;
            }
            out.emplace_back((1+x)/2,1/((1-x*x)*slope*slope));
        }
        return out;
    }();
    return nodes;
}
struct pair_weight {double B=0,C=0;};
}
struct integrand::impl {
    settings cfg;
    mutable matrix amplitudes;
    std::string radiation;
    double E,alpha,delta,p_in,p_out,symmetry;
    std::array<double,max_real_legs> m{},charge{};
    unsigned n,photons=0;
    double mass_sum=0,threshold=0,dimensional=1;
    bool light;
    diagnostics info;
    std::vector<pair_weight> grid;
    impl(const std::string& path,settings input):
        cfg(std::move(input)),amplitudes(path,1/cfg.inverse_alpha),radiation(cfg.legs+"a"),
        E(cfg.roots/cfg.mass),alpha(1/cfg.inverse_alpha),light(cfg.legs=="aaaa") {
        const auto& l=cfg.legs;
        require(l.size()>=4 && l.size()<=max_born_legs && l.find_first_not_of("eEa")==std::string::npos,
                "Expected four to seven e, E or a legs");
        n=unsigned(l.size());
        light=l.find_first_not_of('a')==std::string::npos;
        require(cfg.mass>0 && std::isfinite(cfg.mass) && E>0 && std::isfinite(E)
                && alpha>0 && std::isfinite(alpha),"Invalid mass, energy or coupling");
        require(cfg.max_abs_cos>0 && cfg.max_abs_cos<=1 && cfg.profile>0 && cfg.profile<1,
                "Invalid angular acceptance or subtraction range");
        int total=0;
        symmetry=1;
        unsigned counts[3]{};
        for(unsigned i=0;i<n;++i){
            m[i]=l[i]!='a';
            charge[i]=(l[i]=='e'?-1:l[i]=='E'?1:0)*(i<2?-1:1);
            total+=int(charge[i]);
            if(i>=2){
                mass_sum+=m[i];
                symmetry/=++counts[l[i]=='a'?0:l[i]=='e'?1:2];
            }
        }
        require(total==0,"QED charge imbalance");
        photons=counts[0];
        if(m[0]+m[1]==2 && mass_sum>=2)require(cfg.max_abs_cos<1,"Elastic beams need an angular cut");
        if(!mass_sum)require(cfg.max_abs_cos==1,"Acceptance applies only to final charged legs");
        require(E>std::max(m[0]+m[1],mass_sum),"Below or at threshold");
        if(n>4 && photons){
            require(cfg.photon_fraction>0 && cfg.photon_fraction*photons<1,"Invalid resolved photon energy cut");
            threshold=cfg.photon_fraction*(E-mass_sum);
        }
        dimensional=std::pow(cfg.mass,8-2*int(n));
        p_in=momentum(E,m[0],m[1]);
        p_out=momentum(E,m[2],m[3]);
        delta=cfg.profile*(E*E-sq(mass_sum))/(2*E);
        if(n==4)fit();
    }
    event point(double z)const{
        double x=p_out*std::sqrt(std::max(0.,1-z*z));
        return {{{std::hypot(m[0],p_in),0,0,p_in},{std::hypot(m[1],p_in),0,0,-p_in},
                 {std::hypot(m[2],p_out),x,0,z*p_out},{std::hypot(m[3],p_out),-x,0,-z*p_out},{}}};
    }
    std::pair<double,double> soft(const event& p)const {
        double pole=0,finite=0;
        for(unsigned i=0;i<n;++i)for(unsigned j=0;j<=i;++j){
            if(!charge[i]||!charge[j])continue;
            const double vi=dot3(p[i],p[i])/sq(p[i][0]),vj=dot3(p[j],p[j])/sq(p[j][0]);
            const double ij=dot3(p[i],p[j])/(p[i][0]*p[j][0]);
            const double pref=-(i==j?1:2)*charge[i]*charge[j]*(1-ij)*alpha/(2*pi);
            for(auto [x,w]:gauss()){
                double v2=x*x*vi+sq(1-x)*vj+2*x*(1-x)*ij;
                double a=w*pref/(1-v2);
                pole+=a;
                finite+=2*a*(std::log(2*delta)-1-speed_ratio(std::sqrt(std::max(0.,v2))));
            }
        }
        return {pole,finite};
    }
    pair_weight exact(double z,double* err=nullptr)const{
        auto p=point(z);
        auto v=amplitudes.evaluate(cfg.legs,p);
        auto [pole,soft_finite]=soft(p);
        double residual=std::abs(v.pole-v.born*pole)/std::max(v.born,std::abs(v.finite));
        require(std::isfinite(residual)&&residual<1.e-8,"Real and virtual infrared pole coefficients disagree");
        if(err)*err=std::max(*err,residual);
        return {v.born,v.finite+soft_finite*v.born};
    }
    pair_weight interpolate(double z)const{
        double x=z/cfg.max_abs_cos;
        pair_weight a{},b{};
        for(int j=int(grid.size())-1;j>0;--j){
            pair_weight t={2*x*b.B-a.B+grid[j].B,2*x*b.C-a.C+grid[j].C};a=b;b=t;
        }
        return {x*b.B-a.B+grid[0].B,x*b.C-a.C+grid[0].C};
    }
    void fit(){
        // Independent interior check points. Fail closed if the expansion
        // cannot resolve the angular dependence at this energy or cut.
        constexpr int count=17;
        pair_weight checks[count];double z[count];
        for(int j=0;j<count;++j){
            z[j]=cfg.max_abs_cos*std::cos(pi*(j+.31)/count);
            checks[j]=exact(z[j],&info.pole_error);
        }
        for(int order=24;order<=384;order*=2){
            const int n=order;
            grid.assign(n,{});
            for(int j=0;j<n;++j){
                double t=pi*(j+.5)/n;
                auto v=exact(cfg.max_abs_cos*std::cos(t),&info.pole_error);
                for(int k=0;k<n;++k){
                    double w=(k?2.:1.)/n*std::cos(k*t);
                    grid[k].B+=w*v.B;grid[k].C+=w*v.C;
                }
            }
            double worst=0;
            for(int j=0;j<count;++j){
                auto v=interpolate(z[j]),r=checks[j];
                double scale=light?std::abs(r.C):r.B;
                double e=std::max(std::abs(v.B-r.B),std::abs(v.C-r.C))/scale;
                require(std::isfinite(e)&&scale>0,"Nonfinite angular grid");
                worst=std::max(worst,e);
            }
            info.nodes=n;info.interpolation_error=worst;
            if(worst<1e-9)return;
        }
        throw std::runtime_error("Angular interpolation failed validation");
    }
    // Keep the full shape of the recoiling system in its own rest frame.
    // A common spatial scale puts it back on the Born energy surface.
    // The Jacobian follows from the radial energy delta function in dPhi.
    double project(const event& p,event& q) const {
        const auto& photon=p[n];
        const double k=photon[0], M=std::sqrt(E*(E-2*k));
        require(M>mass_sum,"Singular recoil invariant");
        double r2[max_real_legs]{},rest[max_real_legs]{};
        q[0]=p[0];q[1]=p[1];
        for(unsigned j=2;j<n;++j){
            rest[j]=((E-k)*p[j][0]+dot3(photon,p[j]))/M;
            const double boost=(p[j][0]+rest[j])/(E-k+M);
            for(int i=1;i<=3;++i)q[j][i]=p[j][i]+photon[i]*boost;
            r2[j]=dot3(q[j],q[j]);
        }
        // The sum is increasing and convex. Newton from the tangent at
        // one approaches the unique physical solution from above.
        double lambda=1;
        for(int iteration=0;;++iteration){
            double sum=0,slope=0;
            for(unsigned j=2;j<n;++j){
                const double energy=std::sqrt(sq(m[j])+sq(lambda)*r2[j]);
                require(energy>0,"Degenerate recoil momentum");
                sum+=energy;
                slope+=lambda*r2[j]/energy;
            }
            if(std::abs(sum-E)<2e-15*E)break;
            require(slope>0 && iteration<20,"Failed recoil projection");
            lambda+=(E-sum)/slope;
        }
        double jac=std::pow(lambda,int(3*(n-2))-5);
        double before=0,after=0;
        for(unsigned j=2;j<n;++j){
            q[j][0]=std::sqrt(sq(m[j])+sq(lambda)*r2[j]);
            for(int i=1;i<=3;++i)q[j][i]*=lambda;
            before+=r2[j]/rest[j];
            after+=r2[j]/q[j][0];
            jac*=rest[j]/q[j][0];
        }
        return jac*before/after;
    }
    bool accept(const event& p,bool radiative=false)const{
        unsigned resolved=0;
        for(unsigned j=2;j<n+unsigned(radiative);++j){
            if(m[j]){
                if(std::abs(p[j][3])>cfg.max_abs_cos*norm3(p[j]))return false;
            }else if(p[j][0]>=threshold)++resolved;
        }
        return resolved>=photons;
    }
    double real_part(const event& p)const{
        require(!light,"Pure photons have no real tree contribution");
        const double k=p[n][0];
        require(k>0,"Zero or negative real photon energy");
        // Integrate the exact tree over the sector in which the last
        // photon is softest. Its multiplicity cancels the extra factorial.
        bool tagged=true;
        for(unsigned j=2;j<n;++j)if(!m[j] && p[j][0]<k)tagged=false;
        double r=tagged&&accept(p,true)?amplitudes.real(radiation,p):0;
        if(k<delta){
            event q{};
            const double jac=project(p,q);
            if(accept(q)){
                p4 current{};
                for(unsigned j=0;j<n;++j)if(charge[j]){
                    double f=charge[j]/(k*q[j][0]-dot3(q[j],p[n]));
                    for(int i=0;i<4;++i)current[i]+=f*q[j][i];
                }
                const double born=amplitudes.born(cfg.legs,q);
                r-=4*pi*alpha*born*(dot3(current,current)-sq(current[0]))*jac*(1-k/delta);
            }
        }
        return symmetry*dimensional*r/sq(cfg.mass);
    }
    double body(term mode,const event& p)const{
        if(light && (mode==term::born || mode==term::born_integrated || n%2))return 0;
        if(mode==term::born || mode==term::born_integrated){
            double b=amplitudes.born(cfg.legs,p);
            return mode==term::born?b:b*(1+soft(p).second);
        }
        auto w=amplitudes.evaluate(cfg.legs,p);
        auto [pole,finite]=soft(p);
        if(!light){
            double err=std::abs(w.pole-w.born*pole)/std::max(w.born,std::abs(w.finite));
#ifdef HEPCAT_NLO_REFERENCE
            if(!(err<1.e-7) && std::getenv("HEPCAT_NLO_MG_RESCUE")){
                extern weight repeat_madloop(const std::string&,const event&);
                w=repeat_madloop(cfg.legs,p);
                err=std::abs(w.pole-w.born*pole)/std::max(w.born,std::abs(w.finite));
            }
#else
            if(!(err<1.e-7)) {
                // An accurate pole alone need not imply a stable finite
                // term. Use the second reduction backend and check both
                // projections before and after translating the loop momentum.
                const double first=err;
                w=amplitudes.evaluate_spins(cfg.legs,p,-1,nullptr,matrix::reduction::alternate);
                const double scale=std::max(w.born,std::abs(w.finite));
                err=std::abs(w.pole-w.born*pole)/scale;
                if(err<1.e-7) {
                    auto shifted=amplitudes.evaluate_spins(
                        cfg.legs,p,-1,nullptr,matrix::reduction::translated);
                    const double pole_check=std::abs(shifted.pole-shifted.born*pole)/scale;
                    const double finite_check=std::abs(shifted.finite-w.finite)/scale;
                    std::fprintf(stderr,"HEPCAT %s: IR residual %.9g, alternate %.9g, "
                                 "translated %.9g, finite difference %.9g\n",
                                 cfg.legs.c_str(),first,err,pole_check,finite_check);
                    require(pole_check<1.e-7 && finite_check<1.e-7,
                            "Unstable virtual correction after tensor reduction retry");
                }
            }
#endif
            require(err<1.e-7,"Radiation and virtual infrared poles disagree");
        }
        if(mode==term::finite_virtual)return w.finite;
        return w.finite+w.born*(finite+(mode==term::two_body?1:0));
    }

    double eval(term mode,event p,bool direct)const{
        require(mode>=term::born&&mode<=term::finite_virtual,"Unknown contribution");
        const unsigned size=n+(mode==term::real_subtracted);
        for(unsigned i=0;i<size;++i)for(auto& x:p[i]){
            x/=cfg.mass;require(std::isfinite(x),"Nonfinite momentum");
        }
        require(std::abs(p[0][0]+p[1][0]-E)<1.e-7*E && std::abs(p[0][3]-p_in)<1.e-7*E
            && std::abs(p[1][3]+p_in)<1.e-7*E,"Expected fixed CM beams on the z axis");
        p4 balance{};
        for(unsigned i=0;i<size;++i){
            const double mass=m[i];
            require(p[i][0]>0 && std::abs(sq(p[i][0])-dot3(p[i],p[i])-sq(mass))<1.e-7*sq(E),
                    "Expected on-shell particles with positive energies");
            if(i<2)require(std::hypot(p[i][1],p[i][2])<1.e-7*E,"Non-collinear beam");
            for(int j=0;j<4;++j)balance[j]+=(i<2?1:-1)*p[i][j];
        }
        for(double x:balance)require(std::abs(x)<1.e-7*E,"Momentum conservation failed");
        if(size>n)return real_part(p);
        if(!accept(p))return 0;
        if(n>4 || mode>=term::born_integrated)return symmetry*dimensional*body(mode,p);
        double z=std::clamp(p[2][3]/p_out,-1.,1.);
        auto w=direct?exact(z):interpolate(z);
        return symmetry*(mode==term::born?w.B:mode==term::virtual_subtracted?w.C:w.B+w.C);
    }
};
integrand::integrand(const std::string& p,settings input):data_(new impl(p,std::move(input))){}
integrand::~integrand()=default;
integrand::integrand(integrand&&) noexcept=default;
integrand& integrand::operator=(integrand&&) noexcept=default;
double integrand::operator()(term mode,const event& p) const{return data_->eval(mode,p,false);}
double integrand::direct_two_body(term mode,const event& p)const{
    require(mode!=term::real_subtracted,"Expected two-body contribution");
    require(data_->n==4,"Expected exactly four legs");
    return data_->eval(mode,p,true);
}
diagnostics integrand::checks()const{return data_->info;}
}
namespace {
std::unique_ptr<hepcat::qed_nlo::integrand> active;
std::string error;
std::size_t legs_count=0;
}
extern "C" const char* hepcat_nlo_error(){return error.c_str();}
extern "C" int hepcat_nlo_init(const char* path,const char* legs,double mass,double energy,
                                double inv,double angle,double profile){
    using namespace hepcat::qed_nlo;
    active.reset();error.clear();
    try{
        if(!path||!legs)throw std::invalid_argument("Null path or process");
#ifndef HEPCAT_NLO_REFERENCE
        if(std::getenv("HEPCAT_NLO_MG"))throw std::invalid_argument("Use the separate validation provider for MadGraph");
#endif
        legs_count=std::string(legs).size();
        active.reset(new integrand(path,{legs,mass,energy,inv,angle,profile}));
        auto d=active->checks();
        std::fprintf(stderr,"HEPCAT %s: %d nodes, interpolation %.3g, pole residual %.3g\n",
                     legs,d.nodes,d.interpolation_error,d.pole_error);
        return 0;
    }catch(const std::exception& e){error=e.what();return 1;}
}
extern "C" double hepcat_nlo_weight(int mode,const double* p){
    using namespace hepcat::qed_nlo;
    try{
        if(!active||!p)throw std::invalid_argument("Uninitialized provider or null event");
        event point{};
        for(std::size_t i=0;i<legs_count+(mode==2);++i)std::copy_n(p+i*4,4,point[i].begin());
        const auto w=(*active)(static_cast<term>(mode),point);
        if(std::isfinite(w))return w;
        error="Nonfinite matrix element";
    }catch(const std::exception& e){error=e.what();}
    return std::numeric_limits<double>::quiet_NaN();
}
