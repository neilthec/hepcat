#include "sm_scalar_vectors.hpp"
#ifdef CHECK_SPINAS_AWW
#include "aww.hpp"
#endif
#include <algorithm>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <set>
#include <tuple>
#include <stdexcept>

using namespace hepcat::sm_loop;
using R=long double;
using C=ct_value::number;

namespace {
R worst=0;
std::string spin;
void require(bool ok,const std::string& why) { if (!ok) throw std::runtime_error(why+" "+spin); }
void near(C value,C expected) {
    const auto d=std::abs(value-expected);
    if (!(d<2.e-11L)) {
        std::cerr<<spin<<" obtained "<<value<<" expected "<<expected<<'\n';
        throw std::runtime_error("Vector projection mismatch");
    }
    worst=std::max(worst,d);
}
using key=std::pair<int,int>;
#ifdef CHECK_SPINAS_AWW
ct_value projection(const aww_project::vertex& p,R m,const std::string& axes,C l) {
    using aww_project::matrix;
    const C i(0,1);
    const matrix q(m,2*m*l,0,m),r(-m,0,0,-m);
    const matrix x(0,1,1,0),y(0,-i,i,0),z(1,0,0,-1),k(0,2.L*l,0,0),t(1,0,0,1);
    const matrix X(l,1.L+l*l,1,l),Y(i*l,i*(l*l-1.L),i,i*l);
    return p.amp(q,r,axes[0]=='k'?k:axes[0]=='t'?t:z,
                 axes[1]=='x'?X:axes[1]=='y'?Y:z,
                 axes[2]=='x'?x:axes[2]=='y'?y:z);
}
#endif
// A real decay at zero transfer is impossible. Read the two subtracted
// ratios of three independent MadLoop spin projections at nonzero
// spacelike transfers. Eliminate both tau and tau*log(tau) in the limit.
void madloop(const std::filesystem::path& path,R mz,
             const std::map<int,static_vector_result>& expected) {
    using point=std::array<C,2>;
    std::map<key,point> grid;
    std::ifstream in(path);
    std::string line;
    require(std::getline(in,line) && line.find("mu,tau,q2,")==0,"Missing MadLoop scan");
    while (std::getline(in,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        R mu,tau,s,discard,a,b,c,d;
        require(bool(row>>mu>>tau>>s) && s<0 && tau>0,"Invalid spacelike sample");
        for (unsigned j=0;j<15;++j) require(bool(row>>discard),"Missing MadLoop spin");
        require(bool(row>>a>>b>>c>>d),"Missing MadLoop ratios");
        const int n=mu>1.5L*mz?2:1,j=int(std::lround(-std::log2(tau)));
        require(j>=11 && j<=30 && tau==std::ldexp(1.L,-j),"Unexpected transfer");
        near(mu,n*mz);
        require(grid.emplace(key{n,j},point{C(a,b),C(c,d)}).second,"Duplicate transfer");
    }
    require(grid.size()==40 && in.eof(),"Incomplete MadLoop transfer grid");
    for (int n:{1,2}) for (int h:{0,1}) {
        const auto& f=expected.at(n);
        auto x=[&](int j){return grid.at({n,j})[h];};
        C limit{};
        for (int j=(h?21:27);j<=(h?24:30);++j)
            limit+=x(j-2)/4.L-x(j-1)+x(j);
        const auto err=std::abs(limit-(h?f.quadrupole:f.dipole).finite);
        std::cout<<"MadLoop "<<(h?"quadrupole":"dipole")<<" at "<<n<<" MZ, discrepancy "<<err<<'\n';
        require(err<(h?1.e-9L:2.e-11L),"Static MadLoop extrapolation failed");
    }
}
} // namespace

int main(int argc,char** argv) try {
    require(argc==3,"Supply models and the static W reference directory");
    const hepcat::model sm(argv[1],1,"SM",4);
    auto in=model_ew_inputs(sm);
    const auto root=std::filesystem::path(argv[2]);
    std::set<std::tuple<std::string,int,int>> seen;
    std::set<key> moments;
    std::map<int,static_vector_result> full;
#ifdef CHECK_SPINAS_AWW
    std::map<key,aww_project::vertex> vertices;
#endif
    for (bool vertex:{false,true}) {
        std::ifstream input(root/(vertex?"reference.csv":"moments.csv"));
        std::string line;
        require(std::getline(input,line) && line.find("sector,mu,")!=line.npos,"Missing reference table");
        while (std::getline(input,line)) {
            std::replace(line.begin(),line.end(),',',' ');
            std::istringstream row(line);
            std::string sector;
            if (vertex) row>>spin;
            R mu;
            require(bool(row>>sector>>mu),"Missing sector");
            const int n=mu>in.mz*1.5L?2:1;
            in.scale=n*in.mz;
            near(mu,in.scale);
            const auto s=sector=="full"?ew_sector::full:sector=="bosons"?ew_sector::bosons:ew_sector::fermions;
            require(s!=ew_sector::fermions || sector=="fermions","Bad sector");
            const key id{int(s),n};
            C ref[8];
            for (int j=0;j<(vertex?8:5);++j) {
                R re,im;
                require(bool(row>>re>>im),"Missing coefficient");
                ref[j]={re,im};
            }
            require((row>>std::ws).eof(),"Extra coefficients");
            if (!vertex) {
                require(moments.insert(id).second,"Duplicate moment");
#ifdef CHECK_SPINAS_AWW
                const auto& p=vertices.try_emplace(id,sm,in,s).first->second;
                const auto& f=p.shifts();
#else
                const auto f=evaluate_static_vector(sew_static_vector(sm,s),sm,in);
#endif
                if (s==ew_sector::full) full.emplace(n,f);
                int j=0;
                for (auto x:{f.f1,f.f2,f.f3,f.dipole,f.quadrupole}) {
                    near(x.finite,ref[j++]);near(x.uv,0);near(x.ir,0);
                }
                for (char a:std::string("xyz")) for (char b:std::string("xyz")) {
                    spin={'k',a,b};
#ifdef CHECK_SPINAS_AWW
                    const auto K=projection(p,in.mw,spin,C(.31L,.29L));
#else
                    const auto K=evaluate_vector_triplet(sew_photon_triplet(sm,spin,s),sm,in).total;
#endif
                    near(K.tree,0);near(K.finite,0);near(K.uv,0);near(K.ir,0);
                }
                continue;
            }
            require(seen.emplace(spin,int(s),n).second,"Duplicate spin");
#ifdef CHECK_SPINAS_AWW
            const auto& p=vertices.at(id);
            const auto x=projection(p,in.mw,spin,.5L);
#else
            const auto a=evaluate_vector_triplet(sew_photon_triplet(sm,spin,s),sm,in);
            near(a.proper.uv,ref[1]);near(a.proper.finite,ref[2]);
            near(a.shift.uv,ref[3]);near(a.shift.finite,ref[4]);
            const auto& x=a.total;
#endif
            near(x.tree,ref[0]);near(x.uv,ref[5]);near(x.ir,ref[6]);near(x.finite,ref[7]);
        }
        require(input.eof(),"Unable to read reference");
    }
    require(seen.size()==108 && moments.size()==6,"Incomplete W grid");
    madloop(root.parent_path()/"static-ww-madloop"/"transfers.csv",in.mz,full);
    std::cout<<"108 signed Feynman projections, 54 Ward projections and 30 form factors and moments. "
             <<"Largest absolute difference "<<worst<<'\n';
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
