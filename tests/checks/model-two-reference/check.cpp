// Independent signed reference. See model-two-reference/README.md.
#include "model.hpp"
#include "sm_ew.hpp"
#include "sm_fermion_loop.hpp"
#include "sm_gluon_cut.hpp"
#ifdef CHECK_SPINAS_TWO
#include "two.hpp"
#endif

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

namespace {
using namespace hepcat::sm_loop;
using R = long double;
using C = std::complex<R>;
using std::string;
using FS = fermion_sector;
using ES = ew_sector;
using CH = ew_channel;

struct errors {
    unsigned n = 0;
    R largest = 0;
    string location;
    bool failed = false;
    void compare(C got, C expected, const string& where) {
        const R error = std::abs(got-expected)/std::max(1.L, std::abs(expected));
        ++n;
        if (!std::isfinite(error)) throw std::runtime_error("Nonfinite result for "+where);
        if (error>largest) { largest=error; location=where; }
        // At 500 GeV the longitudinal projection subtracts large terms
        // from the unitary massive vector products. The Ward sum may be zero.
        const bool cancelling=where.find(" high P ")!=string::npos;
        if (error>(cancelling ? 5.e-10L : 1.e-12L)) {
            failed=true;
            std::cerr<<where<<"   "<<got<<" vs "<<expected<<" diff "<<error<<'\n';
        }
    }
    void compare(const ew_term& got, const ew_term& ref, const string& where) {
        compare(got.uv,ref.uv,where+" UV");
        compare(got.ir,ref.ir,where+" IR");
        compare(got.finite,ref.finite,where+" finite");
    }
    void report(const string& tag, unsigned count) const {
        std::cout<<tag<<"   "<<n/3<<" coefficients   max "<<largest<<"   "<<location<<'\n';
        if (n!=count*3 || failed)
            throw std::runtime_error("Incomplete or inconsistent two-point coefficients");
    }
};

ew_term component(const fermion_self_energy& line, const string& key) {
    const ew_function* part = nullptr;
    if (key=="L" || key=="dL") part=&line.left;
    if (key=="R" || key=="dR") part=&line.right;
    if (key=="S" || key=="dS") part=&line.scalar;
    if (!part || !line.slope_defined) throw std::runtime_error("Invalid matter key "+key);
    return key[0]=='d' ? part->slope : part->value;
}

void run(const hepcat::model& sm, const string& file) {
    const auto p=model_ew_inputs(sm);
    const electroweak ew(sm,p);
    const fermion_loop matter(sm,p,model_alpha_s(sm));
    const std::map<string,FS> fs{{"weak",FS::weak},{"qed",FS::qed},{"qcd",FS::qcd},{"full",FS::full}};
    const std::map<string,ES> es{{"fermions",ES::fermions},{"bosons",ES::bosons},{"full",ES::full}};
    const std::map<string,CH> ch{{"AA",CH::aa},{"AZ",CH::az},{"ZZ",CH::zz},{"WW",CH::ww},{"HH",CH::hh}};
    std::map<string,R> mass{{"AA",0},{"AZ",p.mz},{"ZZ",p.mz},{"WW",p.mw},{"HH",p.mh},
                            {"ne",0},{"nm",0},{"nl",0}};
    unsigned idx=0;
    for (const auto* f:{"t","b","c","s","u","d","e","m","l"}) mass[f]=p.masses.at(idx++);
    errors closed,open;
#ifdef CHECK_SPINAS_TWO
    const two_project::insertions exported(sm);
    errors exported_errors;
#endif
    std::ifstream input(file);
    string line;
    std::getline(input,line);
    if (!line.empty() && line.back()=='\r') line.pop_back();
    if (line!="kind,field,sector,point,s,projection,uv,ir,re,im")
        throw std::runtime_error("Missing or invalid model-1 two-point reference");
    std::set<string> seen;
    while (std::getline(input,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        string kind,f,sector,point,k;
        R s,uv,ir,re,im;
        if (!(row>>kind>>f>>sector>>point>>s>>k>>uv>>ir>>re>>im))
            throw std::runtime_error("Bad row "+line);
        const string key=f+" "+sector+" "+point+" "+k;
        if (!seen.insert(key).second) throw std::runtime_error("Duplicate "+key);
        const ew_term ref{uv,ir,{re,im}};
        if (point=="pole") {
            // Do not drift off a soft shell by rounding the squared pole twice.
            const R m=mass.at(f), exact=m*m;
            if (std::abs(exact-s)>2.e-14L*std::abs(s))
                throw std::runtime_error("Wrong pole mass "+key);
            s=exact;
        }
        const bool shift=k=="ZL" || k=="ZR" || k=="dm";
        if (kind=="open") {
            const auto which=fs.at(sector);
            if (shift) {
                const auto c=matter.on_shell(f,which);
                open.compare(k=="ZL"?c.left:k=="ZR"?c.right:c.mass,ref,key);
            } else open.compare(component(matter.self_energy(f,s,which),k),ref,key);
        } else if (kind=="ew") {
            const auto a=ew.self_energy(ch.at(f),s,es.at(sector));
            if (k!="T" && k!="P" && k!="dT" && k!="dP")
                throw std::runtime_error("Invalid projection "+k);
            const auto& b=k.back()=='T'?a.transverse:a.parallel;
            closed.compare(k.front()=='d'?b.slope:b.value,ref,key);
        } else throw std::runtime_error("Invalid family "+kind);
#ifdef CHECK_SPINAS_TWO
        // Two physical null spinors, sum for s>0, difference otherwise.
        // The generated vector projection exposes values, not derivatives.
        if (sector!="full" || shift || (kind=="ew" && k.size()!=1)) continue;
        const R E=s==0?20.L:std::sqrt(std::abs(s))/2;
        const R p1[]={E,0,0,E},p2[]={E,0,0,s==0?E:-E};
        spinas::particle a(p1,0),b(p2,0);
        using dir=two_project::crossing;
        const two_project::transfer x(a,b,s>0?dir::sum:dir::difference);
        if (x.s!=s) throw std::runtime_error("Lost pole or transfer in exported code "+key);
        if (kind=="open") exported_errors.compare(component(exported.fermion(f,x),k),ref,key);
        else {
            const auto v=exported.boson(ch.at(f),x);
            exported_errors.compare(k=="T"?v.transverse:v.parallel,ref,key);
        }
#endif
    }
    open.report("Matter",1053);
    closed.report("Bosons",228);
#ifdef CHECK_SPINAS_TWO
    exported_errors.report("SPINAS",326);
#endif
}
}

int main(int argc,char** argv) try {
    if (argc!=3) throw std::invalid_argument("Supply model directory and two.csv");
    std::cerr<<std::setprecision(16);
    run(hepcat::model(argv[1],1,"SM",4),argv[2]);
} catch (const std::exception& ex) {std::cerr<<ex.what()<<'\n';return 1;}
