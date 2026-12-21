#include "sm_gluon_current_point.hpp"
#include "sm_gluon_cut.hpp"
#include "sm_tensor_event.hpp"
#ifdef CHECK_SPINAS_GLUON_CURRENT
#include "gluon_current.hpp"
#endif
#include <fstream>
#include <iostream>
#include <algorithm>
#include <set>
#include <sstream>
#include <stdexcept>

namespace {
using namespace hepcat::sm_loop;
using R=long double;
using C=std::complex<R>;
using color=std::array<C,2>;
using spins=std::array<int,4>;
struct helicity {color reference{},madloop{};R square=-1;};
struct point {
    std::map<std::string,color> linear;
    std::map<spins,helicity> circular;
    R average=-1;
};
void check(bool ok,const std::string& why) { if (!ok) throw std::runtime_error(why); }
std::map<std::string,std::map<std::pair<R,R>,point>> read(const std::filesystem::path& dir,R scale) {
    std::map<std::string,std::map<std::pair<R,R>,point>> result;
    for (std::string name:{"reference","circular","coefficients","helicity","averaged"}) {
        const auto path=dir/(name=="reference" || name=="circular"?"gluon-current-reference":
                              "gluon-current-madloop")/(name+".csv");
        std::ifstream file(path);
        std::string line;
        check(bool(std::getline(file,line)),"Missing "+path.string());
        std::set<std::string> rows;
        while (std::getline(file,line)) {
            std::replace(line.begin(),line.end(),',',' ');
            std::istringstream row(line);
            std::string pair;
            R e,z,mu;
            row>>pair>>e>>z>>mu;
            check(row && std::abs(mu-scale)<1e-10L,"Invalid input");
            auto& q=result[pair][{e,z}];
            auto tag=pair+std::to_string(e);
            auto coeff=[&](R sign) {
                color c;
                for (C& v:c) {
                    R x,y;
                    row>>x>>y;
                    check(bool(row),"Missing complex field");
                    v=sign*C(x,y);
                }
                return c;
            };
            if (name=="averaged") row>>q.average;
            else if (name=="reference") {
                std::string basis(4,' ');
                for (char& k:basis) row>>k;
                tag+=basis;
                q.linear[basis]=coeff(1);
            } else {
                spins h{};
                for (int& i:h) { row>>i;tag+=std::to_string(i); }
                auto& item=q.circular[h];
                if (name=="circular") item.reference=coeff(1);
                else if (name=="helicity") row>>item.square;
                else item.madloop=coeff(pair=="gh"?-1:1);
            }
            check(row && rows.insert(tag).second,"Invalid comparison "+tag);
        }
        check(rows.size()==(name=="averaged"?9:144),"Incomplete "+name);
    }
    return result;
}
}

int main(int argc,char** argv) {
    check(argc==3,"Supply model and checks directories");
    const hepcat::model sm(argv[1],1,"SM",4);
    const auto in=model_ew_inputs(sm);
    const auto alpha=model_alpha_s(sm);
    R linear=0,circular=0,madloop=0,squares=0,averages=0,ward=0;
    unsigned total=0,nw=0;
    for (const auto& entry:read(argv[2],in.mz)) {
        const auto& pair=entry.first;
        const auto& rows=entry.second;
        check(rows.size()==3,"Expected three energies");
        std::vector<std::pair<R,R>> grid;
        for (const auto& row:rows) grid.push_back(row.first);
#ifdef CHECK_SPINAS_GLUON_CURRENT
        const auto samples=gluon_current_project::evaluate(sm,pair,grid);
#else
        const auto samples=evaluate_gluon_current(sm,pair,grid,in,alpha);
        if (pair=="gA") {
            const auto q=sew_gluon_current(sm,pair,"xxtt");
            check(q.antisymmetric.str()=="0" && q.box.str()=="0" && q.joined.str()=="0",
                  "A vector end retained a forbidden three-gluon color coefficient");
        } else if (pair=="gh") {
            check(sew_gluon_current(sm,pair,"xxth").symmetric.str()=="0",
                  "A scalar end retained a forbidden three-gluon color coefficient");
        }
        if (pair=="gZ") {
            // The axial triangle is transverse after summing the complete
            // quark multiplets. Its sewn transfer must cancel before the
            // two adjacent gluons become collinear.
            const auto q=sew_gluon_current(sm,pair,"xxty");
            const R s=500.L*500;
            for (int sign:{1,-1}) {
                auto value=[&](R z) {
                    moment_detail::tensor_event event(sm,in,s,sign*z,alpha);
                    auto x=event.evaluate(q.joined);
                    check(std::abs(x.uv)+std::abs(x.ir)<1.e-15L && std::isfinite(std::abs(x.finite)),
                          "Axial join has a singular limit");
                    return x.finite;
                };
                const auto endpoint=value(1);
                const auto close=value(1-1.e-12L),closer=value(1-1.e-14L);
                check(std::abs(endpoint)>1.e-5L &&
                      std::abs(closer-endpoint)<.03L*std::abs(close-endpoint),
                      "Axial join does not approach its collinear limit");
            }
        }
        // Test the Ward cancellation between the two color-odd products.
        // Check every massless leg, including the outgoing photon.
        const auto axes=fusion_axes(pair);
        moment_detail::tensor_event event(sm,in,grid[0].first*grid[0].first,grid[0].second,alpha);
        for (unsigned j=0;j<4;++j) if (axes[j].size()==2) {
            std::string key=pair=="gZ"?"xytL":pair=="gh"?"xxth":"xyty";
            key[j]='q';
            const auto q=sew_gluon_current(sm,pair,key);
            for (const auto* c:{&q.symmetric,&q.antisymmetric}) {
                auto v=event.evaluate(*c);
                ward=std::max(ward,std::abs(v.finite)+std::abs(v.uv)+std::abs(v.ir));
            }
            ++nw;
        }
#endif
        if (pair=="gZ") {
            std::ifstream file(std::filesystem::path(argv[2])/"gluon-current-reference/forward.csv");
            std::string line;
            check(bool(std::getline(file,line)),"Missing forward reference");
            std::vector<std::pair<R,R>> points;
            std::vector<C> expected;
            while (std::getline(file,line)) {
                std::replace(line.begin(),line.end(),',',' ');
                std::istringstream row(line);
                R energy,z,u,v,shift;
                check(bool(row>>energy>>z>>u>>v>>shift) && shift<=2.e-8L*std::abs(C(u,v)),
                      "Invalid forward reference");
                points.emplace_back(energy,z);
                expected.emplace_back(u,v);
            }
            check(points.size()==6,"Incomplete collinear test");
            points.emplace_back(500,1);
            points.emplace_back(500,-1);
#ifdef CHECK_SPINAS_GLUON_CURRENT
            const auto close=gluon_current_project::evaluate(sm,pair,points);
#else
            const auto close=evaluate_gluon_current(sm,pair,points,in,alpha);
#endif
            R largest=0;
            for (unsigned i=0;i<expected.size();++i) {
                const auto v=close.at(i).antisymmetric.linear.at("xxty");
                const auto err=std::abs(v-expected[i]);
                check(err<2.e-8L*std::abs(expected[i]),"Forward or backward axial current mismatch");
                largest=std::max(largest,err);
            }
            const auto right=close.at(6).antisymmetric.linear.at("xxty");
            const auto left=close.at(7).antisymmetric.linear.at("xxty");
            check(std::abs(right)>.1L && std::abs(right+left)<1.e-7L*std::abs(right),
                  "Collinear gZ exchange symmetry failed");
            for (const auto& projection:{&close.at(6),&close.at(7)})
                check(std::isfinite(projection->averaged()),"Nonfinite endpoint spin sum");
            std::cout<<"Six signed near-collinear gZ checks, largest absolute error "<<largest
                     <<", endpoint exchange residual "<<std::abs(right+left)<<std::endl;
        }
        for (std::size_t i=0;i<grid.size();++i) {
            const auto& pt=samples.at(i);
            const auto& ref=rows.at(grid[i]);
            check(ref.average>0 && ref.linear.size()==pt.symmetric.linear.size() &&
                  ref.circular.size()==ref.linear.size(),"Missing grid data");
            const auto norm=std::sqrt(ref.average);
            auto compare=[&](R& peak,R err,R scale) {
                check(std::isfinite(err) && err<2e-8L*scale,"Mismatch in "+pair+" at "+
                      std::to_string(grid[i].first)+" GeV");
                peak=std::max(peak,err/scale);
            };
            for (auto& [spin,c]:ref.linear) {
                compare(linear,std::abs(pt.symmetric.linear.at(spin)-c[0]),norm);
                compare(linear,std::abs(pt.antisymmetric.linear.at(spin)-c[1]),norm);
            }
            R sum=0;
            for (const auto& [h,w]:ref.circular) {
                const auto v=pt.helicity(h);
                for (int j=0;j<2;++j) {
                    compare(circular,std::abs(v[j]-w.reference[j]),norm);
                    compare(madloop,std::abs(v[j]-w.madloop[j]),norm);
                }
                auto square=gluon_current_point::color_sum(v);
#ifdef CHECK_SPINAS_GLUON_CURRENT
                const gluon_current_project::state state(v);
                R full=0;
                for (unsigned a=0;a<8;++a) for (unsigned b=0;b<8;++b) for (unsigned c=0;c<8;++c)
                    full+=std::norm(state.amp(a,b,c));
                compare(squares,std::abs(full-state.color_sum()),ref.average);
                square=full;
#endif
                compare(squares,std::abs(square-w.square),ref.average);
                sum+=square/256;
                ++total;
            }
            compare(averages,std::abs(pt.averaged()-ref.average),ref.average);
            compare(averages,std::abs(sum-ref.average),ref.average);
            std::cout<<pair<<" "<<grid[i].first<<" GeV  average "<<sum<<std::endl;
        }
    }
    check(total==144 && ward<1e-10L,"Ward check or spin count");
    std::cout<<total<<" linear and circular checks "<<linear<<" "<<circular
             <<", MadLoop complex "<<madloop<<", squares "<<squares<<", 9 averages "<<averages
             <<", "<<nw<<" Ward tests "<<ward<<'\n';
}
