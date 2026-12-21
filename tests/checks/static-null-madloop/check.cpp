// Absolute static amplitudes. Compare the unsquared null projections
// before taking ratios or discarding the phase of an unstable state.
#include "model.hpp"
#include "sm_fermion_loop.hpp"
#include "sm_scalar_vectors.hpp"
#include "sm_static_gluon.hpp"
#include "sm_static_moment.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>

namespace {
using namespace hepcat::sm_loop;
using R=long double;
using C=ct_value::number;
using std::string;
using path=std::filesystem::path;
R worst=0,small=0;
string where;

void require(bool ok,const string& what) {
    if (!ok) throw std::runtime_error(where+": "+what);
}

void near(C x,C y) {
    const R d=std::abs(x-y);
    if (!(d<2.e-11L)) {
        std::cerr<<"Got "<<x<<" expected "<<y<<'\n';
        throw std::runtime_error(where+": static projection");
    }
    worst=std::max(worst,d);
}

void magnetic(C x,C y) {
    // Even the smallest Yukawa term must be resolved.
    if (std::abs(y)==0) {
        near(x,y);
        return;
    }
    const R d=std::abs(x-y)/std::abs(y);
    if (!(d<2.e-10L)) {
        std::cerr<<"Got "<<x<<" expected "<<y<<" relative "<<d<<'\n';
        throw std::runtime_error(where+": magnetic coefficient");
    }
    small=std::max(small,d);
}

C read(std::istream& row) {
    R x,y;
    require(bool(row>>x>>y) && std::isfinite(x) && std::isfinite(y),"Malformed complex entry");
    return {x,y};
}

template<class F>
void records(const path& file,F f) {
    string line;
    std::ifstream stream(file);
    require(bool(std::getline(stream,line)),"Missing "+file.string());
    while (std::getline(stream,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        f(row);
        require(row && (row>>std::ws).eof(),"Unexpected coefficient");
    }
    require(stream.eof(),"Read error");
}

int scale(ew_inputs& in,R mu) {
    const int n=mu>1.5L*in.mz?2:1;
    in.scale=n*in.mz;
    near(mu,in.scale);
    return n;
}

void vector_rows(const hepcat::model& sm,const path& dir,ew_inputs in) {
    const std::map<string,ew_sector> sectors{{"full",ew_sector::full},
        {"bosons",ew_sector::bosons},{"fermions",ew_sector::fermions}};
    std::set<std::tuple<string,int,string>> found;
    records(dir/"vector.csv",[&](std::istream& row){
        string sector,spin;
        R mu;
        require(bool(row>>sector>>mu>>spin),"Bad sector");
        where=sector+" "+spin;
        const int n=scale(in,mu);
        require(found.emplace(sector,n,spin).second,"Duplicate vector slot");
        const auto result=evaluate_vector_triplet(sew_photon_triplet(sm,spin,sectors.at(sector)),sm,in);
        const auto B=read(row),u=read(row),i=read(row),v=read(row),r2=read(row);
        const auto du=read(row),di=read(row),dv=read(row),total=read(row);
        near(result.total.tree,B);
        near(result.total.uv,u+du);
        near(result.total.ir,i+di);
        near(result.total.finite,total);
        near(total,v+dv);
        near(u+du,0);
        near(i+di,0);
        if (spin[0]=='k') {near(B,0);near(r2,0);near(total,0);}
        // The closed fermions use the same current in either vector prescription.
        if (sector=="fermions") {
            near(result.proper.finite,v);
            near(result.proper.uv,u);
            near(result.shift.finite,dv);
        }
    });
    require(found.size()==162,"Missing vector projections");
}

void fermions(const hepcat::model& sm,const path& dir,ew_inputs in) {
    const R alpha=model_alpha_s(sm);
    std::set<std::tuple<string,string,string,int>> found;
    std::map<std::pair<string,int>,C> charge,pauli;
    records(dir/"fermions.csv",[&](std::istream& row){
        string current,f,sector;
        R mu,u,i,r2,du,odd_ct;
        require(bool(row>>current>>f>>sector>>mu>>u>>i>>r2>>du>>odd_ct),"Malformed fermion row");
        where=current+" "+f+" "+sector;
        const int n=scale(in,mu);
        const bool ew=sector=="ew",color=current=="G";
        require((ew || (sector=="qcd" && !color)) && (current=="A" || color) &&
                found.emplace(current,f,sector,n).second,"Unexpected fermion slot");
        const auto v=read(row),dv=read(row),odd=read(row),A=read(row),Z=read(row),
                   H=read(row),W=read(row),partner=read(row),gluon=read(row),F2=read(row);
        near(odd.real()+odd_ct,0);
        if (f!="t" || !ew) {near(odd.imag(),0);near(v.imag(),0);near(dv.imag(),0);}
        require(std::isfinite(r2),"Invalid rational coefficient");
        near(F2,A+Z+H+W+partner+gluon);
        const auto shift=fermion_loop(sm,in,alpha).on_shell(
            f,ew?fermion_sector::electroweak:fermion_sector::qcd);
        near(u+du,-(shift.left.uv+shift.right.uv)/2);
        near(i,-(shift.left.ir+shift.right.ir)/2);
        near((v+dv).real(),-(shift.left.finite+shift.right.finite)/2.L);
        if (color) {
            const auto result=evaluate_static_gluon(sew_static_gluon(sm,f),sm,in,alpha);
            near(result.vertex_ew.uv,u+du);
            near(result.vertex_ew.ir,i);
            near(result.vertex_ew.finite,v+dv);
            near(result.charge_loop.finite,C(0,(v+dv).imag()));
            magnetic(result.photon.finite,A);
            magnetic(result.z.finite,Z);
            magnetic(result.h.finite,H);
            magnetic(result.w.finite,partner);
            magnetic(result.total.finite-result.adjoint.finite-result.abelian.finite,F2);
            near(W,0);near(gluon,0);
            return;
        }
        const auto result=evaluate_static_moment(sew_static_moment(sm,f),sm,in,alpha);
        magnetic(result.gluon*(ew?0.L:1.L),gluon);
        if (ew) {
            magnetic(result.photon,A);
            magnetic(result.z,Z);
            magnetic(result.h,H);
            magnetic(result.w_vector,W);
            magnetic(result.w_fermion,partner);
        } else {
            near(A,0);near(Z,0);near(H,0);near(W,0);near(partner,0);
        }
        charge[{f,n}]+=(v+dv).real();
        pauli[{f,n}]+=F2;
    });
    require(found.size()==42 && charge.size()==18,"Incomplete static-current set");
    for (auto& [key,value]:charge) {
        const auto& [f,n]=key;
        where=f+" combined";
        in.scale=n*in.mz;
        const auto result=evaluate_static_moment(sew_static_moment(sm,f),sm,in,alpha);
        near(result.charge_vertex,value);
        near(result.charge_counterterm,-value);
        near(result.charge_loop,0);
        magnetic(result.total,pauli.at(key));
    }
}
} // namespace

int main(int argc,char** argv) try {
    require(argc==3,"Supply models and static-null-madloop paths");
    const hepcat::model sm(argv[1],1,"SM",4);
    const auto in=model_ew_inputs(sm);
    vector_rows(sm,argv[2],in);
    fermions(sm,argv[2],in);
    std::cout<<"162 W projections and 42 charged-fermion sector comparisons. "
             <<"Max absolute "<<worst<<", magnetic relative "<<small<<'\n';
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
