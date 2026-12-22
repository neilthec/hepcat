// Check the optimized three-parton selection against sequential anti-kt
// clustering and vary the infrared slicing parameters for each measurement.
#include "gluon_jets.hpp"
#include <functional>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

using namespace hepcat::sm_loop::gluon_jets;

namespace {
int cluster(const settings& s,const event& p) {
    // Eq. (1) of Cacciari, Salam and Soyez, arXiv:0802.1189, with p=-1.
    // Retain the full recombined momentum and reconstruct every jet.
    std::vector<momentum> parts(p.begin()+2,p.end());
    std::vector<real> jets;
    while (!parts.empty()) {
        real smallest=1/pt2(parts[0]);
        std::size_t a=0,b=0;
        for (std::size_t i=0;i<parts.size();++i) {
            const auto& u=parts[i];
            const auto beam=1/pt2(u);
            if (beam<smallest) { smallest=beam; a=b=i; }
            for (std::size_t j=0;j<i;++j) {
                const auto& v=parts[j];
                const auto dy=.5L*std::log((u[0]+u[3])*(v[0]-v[3])/((u[0]-u[3])*(v[0]+v[3])));
                const auto phi=std::remainder(std::atan2(u[2],u[1])-std::atan2(v[2],v[1]),2*pi);
                const auto d=std::min(beam,1/pt2(v))*(dy*dy+phi*phi)/(s.radius*s.radius);
                if (d<smallest) { smallest=d; a=i; b=j; }
            }
        }
        if (a==b) jets.push_back(std::sqrt(pt2(parts[a])));
        else for (int i=0;i<4;++i) parts[b][i]+=parts[a][i];
        parts.erase(parts.begin()+a);
    }
    const auto threshold=std::sqrt(1-s.cut*s.cut);
    if (s.count_jets)
        return std::count_if(jets.begin(),jets.end(),[&](real t){return t>threshold;});
    std::sort(jets.begin(),jets.end(),std::greater<>());
    return jets.size()>=2 && jets[0]>threshold && jets[1]>threshold*s.second_jet_fraction;
}

void check(settings s) {
    s.check();
    std::mt19937_64 rng(7128);
    std::uniform_real_distribution<real> r(.00001L,.99999L);
    for (unsigned i=0;i<10000;++i) {
        const real x=r(rng),y=r(rng),u=r(rng),phi=2*pi*r(rng);
        auto p=momenta(x,y,u,phi);
        std::shuffle(p.begin()+2,p.end(),rng);
        if (jet_weight(s,p)!=cluster(s,p))
            throw std::runtime_error("Anti-kt measurement mismatch");
    }
    // At fixed Born angle all soft and collinear limits have the same
    // multiplicity as the Born measurement, including the beam splitting.
    for (const auto& p : {momenta(1.e-8L,.25L,.4L,pi/2),
                         momenta(.2L,1.e-10L,.5L,1),
                         momenta(.4L,.5L,1.e-10L,.7L)})
        if (jet_weight(s,p)!=s.born_weight()) throw std::runtime_error("Noninclusive limit");
    auto b=correlated_born(s.alpha_s,.2L);
    const auto ct=counterterm(s,.2L,b);
    b.qcd_single=-ct.ir;
    b.qcd_double=-ct.ir2;
    b.qcd_finite=-42;
    auto base=s;
    base.count_jets=false;
    const auto ref=inclusive(base,.2L,b,0);
    if (std::abs(inclusive(s,.2L,b,0)-s.born_weight()*ref)>1.e-9L)
        throw std::runtime_error("Two-body normalization mismatch");
    const auto resolved=inclusive(s,.2L,b,mean_born(s))-inclusive(s,.2L,b,0);
    if (std::abs(resolved-b.born)>1.e-9L)
        throw std::runtime_error("Resolved weight counted twice");
}

void scan(settings s,unsigned draws) {
    unsigned seed=17381;
    const auto factor=s.cut*389379338.L/(32*pi*s.roots*s.roots);
    const auto B=s.born_weight()*mean_born(s);
    for (auto pair : {std::pair<real,real>{.001L,1.e-6L},{.0005L,1.e-6L},
                      {.001L,5.e-7L},{.0005L,2.5e-7L}}) {
        s.soft=pair.first;
        s.collinear=pair.second;
        const auto U=s.born_weight()*mean_counterterm(s);
        const auto H=hard(s,draws,seed);
        std::cout<<std::setprecision(13)<<(s.count_jets?"count":"dijet")<<'\t'
                 <<s.roots/2*std::sqrt(1-s.cut*s.cut)<<'\t'<<s.second_jet_fraction<<'\t'
                 <<s.radius<<'\t'<<s.soft<<'\t'<<s.collinear<<'\t'<<seed<<'\t'<<draws<<'\t'
                 <<B*factor<<'\t'<<U*factor<<'\t'<<H.value*factor<<'\t'
                 <<(B+U+H.value)*factor<<'\t'<<error_pb(s,H)<<std::endl;
        seed+=147;
    }
}
} // namespace

int main(int argc,char** argv) {
    if (argc>2) throw std::invalid_argument("Optional argument is the number of resolved draws");
    if (argc==2)
        std::cout<<"measure\tpt_GeV\tsecond_fraction\tR\tdelta_s\tdelta_c\tseed\tdraws"
                   "\tborn_pb\tunresolved_pb\thard_pb\tsum_without_virtual_pb\terror_pb\n";
    const auto measurement=[](real leading,real radius,real ratio=1,bool count=false) {
        settings s{500,std::sqrt(1-sq(leading/250)),.0992879358956919L,
                   91.29214308315318L,91.29214308315318L};
        s.radius=radius;
        s.second_jet_fraction=ratio;
        s.count_jets=count;
        return s;
    };
    for (const auto& invalid : {measurement(150,.6L,.3L),measurement(150,.6L,1.3L),
                                measurement(150,.6L,.7L,true)}) {
        try {
            invalid.check();
            throw std::runtime_error("Accepted conflicting or out-of-range jet selection");
        } catch (const std::invalid_argument&) {}
    }
    for (const auto& s : {measurement(150,.4L),measurement(150,.6L),
                          measurement(150,.6L,2.L/3),measurement(150,.6L,1,true),
                          measurement(100,.6L),measurement(100,.6L,.6L)}) {
        check(s);
        if (argc==2) scan(s,std::stoul(argv[1]));
    }
}
