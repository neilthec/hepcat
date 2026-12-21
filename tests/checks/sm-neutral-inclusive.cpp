// Integrate all massive s-channel neutrino-beam rates. The host multiplies
// the Born distribution by the real correction. Here we separately integrate
// the weak part and obtain the complete photon correction from the decay.
#include "model.hpp"
#include "sm_massive_photon.hpp"
#include "sm_neutral_pair.hpp"
#include "loop_integral.hpp"
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
using namespace hepcat;
using namespace hepcat::sm_loop;
using R=long double;

int main(int argc, char** argv) try {
    if (argc<2 || argc>3) throw std::invalid_argument("Supply models and optional quadrature order");
    const unsigned order=argc==3?std::stoul(argv[2]):4;
    const model sm(argv[1],1,"SM",4);
    const auto ew=model_ew_inputs(sm);
    const auto grid=loop_sewing::integral::unit_rule(order);
    const R s=500.L*500,pi=std::acos(-1.L);
    unsigned count=0;
    std::cout<<std::setprecision(15)<<"beam,field,real_over_born,born_pb,inclusive_pb\n";
    for (std::string field:{"e","m","l","d","u","s","c","b","t"}) {
        const auto f=sew_massive_photon(sm,field,"Z");
        const auto r=evaluate_massive_photon_at(f,sm,s,ew);
        const auto alt=evaluate_massive_photon_at(f,sm,s,ew,.45L);
        if (!(std::abs(r.inclusive_width-alt.inclusive_width)<1e-9L*r.born_width))
            throw std::runtime_error("Unstable soft split for "+field);
        const auto soft=r.real.single_pole/r.born, radiation=r.real.finite/r.born;
        for (std::string beam:{"ne","nm","nl"}) {
            if (beam=="n"+field) continue; // An additional charged-current exchange is possible.
            const neutral_pair process(sm,beam,field,ew);
            R born=0,weak=0,virt=0;
            for (auto [x,w]:grid) {
                const auto point=process.evaluate(s,2*x-1);
                if (!(std::abs(point.virt.ir.real()+soft*point.born)<1.e-8L*point.born))
                    throw std::runtime_error("Uncancelled pole "+beam+" "+field);
                born+=w*point.born;
                virt+=w*point.virt.finite.real();
                for (const auto& spin:point.amplitudes)
                    weak+=2*w*spin.born*spin.weak.finite.real()*std::abs(sm.particle(field).color);
            }
            const R total=born*r.inclusive_width/r.born_width+weak;
            if (!(std::abs(total-(born*(1+radiation)+virt))<1.e-9L*born))
                throw std::runtime_error("Spin-averaged photon correction mismatch for "+beam+" "+field);
            const R beta=std::sqrt(1-4*process.mass()*process.mass()/s);
            const R flux=389379338.L*beta/(16*pi*s);
            std::cout<<beam<<','<<field<<','<<radiation<<','<<born*flux<<','<<total*flux<<std::endl;
            ++count;
        }
    }
    if (count!=24) throw std::runtime_error("Missing final states");
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
