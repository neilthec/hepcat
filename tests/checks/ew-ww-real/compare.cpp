// Compare the generated SPINAS library with the independent MadGraph trees.
// A physical helicity receives no initial-state average.
#include "process.hpp"
#include "sm_ww_real_phase.hpp"
#include <algorithm>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>

namespace {
using process = hepcat_generated::ww_real;
using spins = process::Spins;
using point = std::pair<char,std::array<ldouble,5>>;

struct reference {
    ldouble average{};
    std::map<spins,ldouble> polarized;
};

std::map<point,reference> read(const std::string& path) {
    std::map<point,reference> data;
    for (bool polarized : {false,true}) {
        const std::string name = path + (polarized ? "/helicity.csv" : "/averaged.csv");
        std::ifstream file(name);
        std::string line;
        std::getline(file,line);
        if (line != std::string("beam,energy,r,c,z,phi,")+(polarized ? "h1,h2,h3,h4,h5," : "")+"born")
            throw std::runtime_error("Missing or invalid input "+name);
        while (std::getline(file,line)) {
            std::replace(line.begin(),line.end(),',',' ');
            std::istringstream in(line);
            point key;
            in >> key.first;
            for (auto& x : key.second) in >> x;
            spins h{};
            if (polarized) for (auto& v : h) in >> v;
            ldouble squared;
            std::string tail;
            if (!(in>>squared) || (in>>tail) || !(squared>0 && std::isfinite(squared)))
                throw std::runtime_error("Invalid reference "+line);
            if (polarized) {
                if (!data.at(key).polarized.emplace(h,squared).second)
                    throw std::runtime_error("Duplicate spin state");
            } else {
                if (!data.emplace(key,reference{squared,{}}).second)
                    throw std::runtime_error("Duplicate point");
            }
        }
    }
    return data;
}

ldouble residual(ldouble a, ldouble b) {
    const ldouble diff = std::abs(a/b-1);
    if (!std::isfinite(diff)) throw std::runtime_error("Nonfinite discrepancy");
    return diff;
}

// The analytic lepton expression uses its mass in both Yukawa and
// kinematics. The extra 35 GeV row stresses the chirality-flip terms.
void choose_mass(process& p,ldouble mass) {
    auto values=p.default_parameters();
    const auto base=process().masses()[0];
    auto pos=std::find(values.begin(),values.end(),cdouble(base,0));
    if (pos==values.end() || std::count(values.begin(),values.end(),*pos)!=1)
        throw std::runtime_error("Could not identify a unique beam mass parameter");
    *pos=mass;
    p.set_parameters(values);
    if (p.masses()[0]!=mass || p.masses()[1]!=mass)
        throw std::runtime_error("Incorrect beam masses");
}
// Project onto a fixed Born scattering angle with two different photon
// directions. Reference amplitudes enter the comparison only.
void check_soft(process& p,const std::string& path,const std::map<char,ldouble>& beams) {
    std::ifstream file(path);
    std::string line;
    if (!std::getline(file,line) || line.find("beam,energy,cosine,born,")!=0)
        throw std::runtime_error("Missing Born soft-limit reference");
    unsigned count=0;
    ldouble peak=0;
    while (std::getline(file,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream in(line);
        char beam;
        ldouble energy,angle,born;
        if (!(in>>beam>>energy>>angle>>born))
            throw std::runtime_error("Invalid Born entry");
        choose_mass(p,beams.at(beam));
        const ldouble m=p.masses()[0],w=p.masses()[2];
        for (ldouble c : {0.L,0.25L}) {
            const ldouble z=-c/2;
            const auto phi=std::acos((angle-c*z)/std::sqrt((1-c*c)*(1-z*z)));
            const auto target=born*hepcat::sm_loop::ww_real_soft(m,w,energy,ldouble(0.31333),c,z,phi);
            const auto scaled=[&](ldouble r) {
                const auto event=hepcat::sm_loop::radiative_pair(m,w,energy,r,c,z,phi);
                p.set_momenta(event.momenta);
                const auto k=event.momenta[4][0];
                return p.amp2()*k*k;
            };
            // Quadratic extrapolation removes the first two powers of r.
            const ldouble r=1.e-4L;
            const auto limit=(8*scaled(r)-6*scaled(2*r)+scaled(4*r))/3;
            peak=std::max(peak,residual(limit,target));
            ++count;
        }
    }
    std::cout << count << " soft limits, maximum relative error " << peak << '\n';
    if (count!=36 || peak>1.e-7L) throw std::runtime_error("Radiation soft limit failed");
}
} // namespace

int main(int argc, char** argv) try {
    if (argc != 3) throw std::invalid_argument("Supply the radiation directory and Born CSV");
    const auto data=read(argv[1]);
    const std::map<char,ldouble> beams{{'e',0.0005L},{'m',0.105L},{'l',1.777L},{'x',35.L}};
    std::map<char,unsigned> seen;
    ldouble worst_average=0,worst_spin=0,worst_sum=0;
    process p;
    p.set_widths_enabled(false);
    check_soft(p,argv[2],beams);
    for (const auto& [key,ref] : data) {
        const auto [beam,angles]=key;
        const auto [energy,r,c,z,phi]=angles;
        ++seen[beam];
        choose_mass(p,beams.at(beam));
        const auto event=hepcat::sm_loop::radiative_pair(p.masses()[0],p.masses()[2],energy,r,c,z,phi);
        p.set_momenta(event.momenta);
        const auto avg=p.amp2();
        worst_average=std::max(worst_average,residual(avg,ref.average));
        ldouble sum=0;
        if (ref.polarized.size()!=72) throw std::runtime_error("Incomplete spin assignment");
        for (int i : {-1,1}) for (int j : {-1,1}) for (int l : {-2,0,2})
            for (int v : {-2,0,2}) for (int a : {-2,2}) {
                const spins h{i,j,l,v,a};
                const auto amp=p.amp(hepcat::sm_loop::ww_real_spins(h));
                const auto square=std::norm(amp);
                worst_spin=std::max(worst_spin,residual(square,ref.polarized.at(h)));
                sum+=square;
            }
        worst_sum=std::max(worst_sum,residual(sum/4,avg));
    }
    for (const auto& row : beams)
        if (seen.at(row.first)!=6) throw std::runtime_error("Incomplete beam scan");
    std::cout << data.size() << " MadGraph spin averages, maximum relative error " << worst_average
              << "\n" << 72*data.size() << " fixed spins, maximum relative error " << worst_spin
              << "\nExplicit spin sum vs optimized evaluator " << worst_sum << '\n';
    if (worst_average>1.e-10L || worst_spin>1.e-8L || worst_sum>1.e-10L)
        throw std::runtime_error("W-pair radiation check failed");
} catch (const std::exception& ex) {
    std::cerr << ex.what() << '\n';
    return 1;
}
