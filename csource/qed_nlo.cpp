#include "qed_nlo.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>
#include <vector>
#include <limits>
#include <cstdio>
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
    std::array<double,4> m{},charge{};
    bool light;
    diagnostics info;
    std::vector<pair_weight> grid;
    impl(const std::string& path,settings input):
        cfg(std::move(input)),amplitudes(path,1/cfg.inverse_alpha),radiation(cfg.legs+"a"),
        E(cfg.roots/cfg.mass),alpha(1/cfg.inverse_alpha),light(cfg.legs=="aaaa") {
        const auto& l=cfg.legs;
        require(l=="aaeE"||l=="eEaa"||l=="eaea"||l=="eeee"||l=="eEeE"||light,
                "Unknown channel. Use canonical physical leg order");
        require(cfg.mass>0 && std::isfinite(cfg.mass) && E>0 && std::isfinite(E)
                && alpha>0 && std::isfinite(alpha),"Invalid mass, energy or coupling");
        require(cfg.max_abs_cos>0 && cfg.max_abs_cos<=1 && cfg.profile>0 && cfg.profile<1,
                "Invalid angular acceptance or subtraction range");
        for(int i=0;i<4;++i){
            m[i]=l[i]!='a';
            charge[i]=(l[i]=='e'?-1:l[i]=='E'?1:0)*(i<2?-1:1);
        }
        if(l=="eeee"||l=="eEeE")require(cfg.max_abs_cos<1,"Coulomb pole requires an angular cut");
        if(!m[2]&&!m[3])require(cfg.max_abs_cos==1,"Acceptance applies only to final charged legs");
        require(E>std::max(m[0]+m[1],m[2]+m[3]),"Below or at threshold");
        symmetry=l[2]==l[3]?.5:1.;
        p_in=momentum(E,m[0],m[1]);p_out=momentum(E,m[2],m[3]);
        delta=cfg.profile*(E*E-sq(m[2]+m[3]))/(2*E);
        fit();
    }
    event point(double z)const{
        double x=p_out*std::sqrt(std::max(0.,1-z*z));
        return {{{std::hypot(m[0],p_in),0,0,p_in},{std::hypot(m[1],p_in),0,0,-p_in},
                 {std::hypot(m[2],p_out),x,0,z*p_out},{std::hypot(m[3],p_out),-x,0,-z*p_out},{}}};
    }
    std::pair<double,double> soft(const event& p)const {
        double pole=0,finite=0;
        for(int i=0;i<4;++i)for(int j=0;j<=i;++j){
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
        for(int n=24;n<=384;n*=2){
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
    bool accept(const event& p)const{
        for(int i:{2,3})if(m[i] && std::abs(p[i][3])>cfg.max_abs_cos*norm3(p[i]))return false;
        return true;
    }
    double real_part(const event& p)const{
        require(!light,"Light by light is loop induced");
        const double k=p[4][0];
        require(k>0,"Zero or negative real photon energy");
        // Choose the softest final photon as the radiation coordinate.
        // Its multiplicity cancels the extra factorial in the real rate.
        bool tagged=true;
        for(int j:{2,3})if(!m[j] && p[j][0]<k)tagged=false;
        double r=tagged&&accept(p)?amplitudes.real(radiation,p):0;
        if(k<delta){
            const double M=std::sqrt(E*(E-2*k));
            double recoil=momentum(M,m[2],m[3]);
            double boost=(p[2][0]+std::hypot(m[2],recoil))/(E-k+M);
            event q=point(0);
            for(int i=1;i<=3;++i){
                q[2][i]=p_out*(p[2][i]+p[4][i]*boost)/recoil;
                q[3][i]=-q[2][i];
            }
            if(accept(q)){
                p4 current{};
                for(int j=0;j<4;++j)if(charge[j]){
                    double f=charge[j]/(k*q[j][0]-dot3(q[j],p[4]));
                    for(int i=0;i<4;++i)current[i]+=f*q[j][i];
                }
                // The projected Born is evaluated directly. A fitted Born
                // here would leave a tiny, nonintegrable soft remainder.
                const double born=amplitudes.born(cfg.legs,q);
                double jac=(p_out/E)/(recoil/M);
                r-=4*pi*alpha*born*(dot3(current,current)-sq(current[0]))*jac*(1-k/delta);
            }
        }
        return symmetry*r/sq(cfg.mass);
    }
    double eval(term mode,event p,bool direct)const{
        require(mode>=term::born&&mode<=term::virtual_subtracted,"Unknown contribution");
        int n=mode==term::real_subtracted?5:4;
        for(int i=0;i<n;++i)for(auto& x:p[i]){
            x/=cfg.mass;require(std::isfinite(x),"Nonfinite momentum");
        }
        require(std::abs(p[0][0]+p[1][0]-E)<1.e-7*E && std::abs(p[0][3]-p_in)<1.e-7*E
            && std::abs(p[1][3]+p_in)<1.e-7*E,"Expected fixed CM beams on the z axis");
        p4 balance{};
        for(int i=0;i<n;++i){
            const double mass=i==4?0:m[i];
            require(p[i][0]>0 && std::abs(sq(p[i][0])-dot3(p[i],p[i])-sq(mass))<1.e-7*sq(E),
                    "Expected on-shell particles with positive energies");
            if(i<2)require(std::hypot(p[i][1],p[i][2])<1.e-7*E,"Non-collinear beam");
            for(int j=0;j<4;++j)balance[j]+=(i<2?1:-1)*p[i][j];
        }
        for(double x:balance)require(std::abs(x)<1.e-7*E,"Momentum conservation failed");
        if(n==5)return real_part(p);
        if(!accept(p))return 0;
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
    return data_->eval(mode,p,true);
}
diagnostics integrand::checks()const{return data_->info;}
}
namespace {
std::unique_ptr<hepcat::qed_nlo::integrand> active;
std::string error;
}
extern "C" const char* hepcat_nlo_error(){return error.c_str();}
extern "C" int hepcat_nlo_init(const char* path,const char* legs,double mass,double energy,
                                double inv,double angle,double profile){
    using namespace hepcat::qed_nlo;
    active.reset();error.clear();
    try{
        if(!path||!legs)throw std::invalid_argument("Null path or process");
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
        for(int i=0;i<(mode==2?5:4);++i)std::copy_n(p+i*4,4,point[i].begin());
        const auto w=(*active)(static_cast<term>(mode),point);
        if(std::isfinite(w))return w;
        error="Nonfinite matrix element";
    }catch(const std::exception& e){error=e.what();}
    return std::numeric_limits<double>::quiet_NaN();
}
