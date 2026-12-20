// The MG5 standalone files contain fixed-helicity squares. All external
// gluons are incoming in HEPCAT. Negate outgoing helicities on crossing.
#include "sm_gluon_loop.hpp"
#include "model.hpp"
#include <iostream>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <cmath>
#include <algorithm>

using namespace hepcat;
using namespace sm_loop;
int main(int argc,char** argv) try {
    if (argc!=3) throw std::invalid_argument("Expected model directory and gluon CSV");
    model sm(argv[1],1,"SM",4);
    const auto plus=sew_gluon_scattering(sm,6),minus=sew_gluon_scattering(sm,6,-1);
    // For SU(3), the symmetrized fundamental trace is proportional to
    // the product of two deltas. Check the cancellation before squaring.
    for (unsigned nf:{0u,1u,3u,5u,9u}) {
        const auto amp=sew_gluon_scattering(sm,nf);
        if (amp.color_norm!=3*8*(8+2)*(9-nf)*(9-nf))
            throw std::runtime_error("Single and double trace weights disagree");
    }
    std::ifstream f(argv[2]);
    std::string row;
    std::getline(f,row);
    unsigned pos=0,neg=0;
    long double worst=0,poles=0;
    while (std::getline(f,row)) {
        std::replace(row.begin(),row.end(),',',' ');
        std::istringstream line(row);
        int nf,hel;
        long double E,x,mu,as,raw,sum,single,doub;
        if (!(line>>nf>>E>>x>>mu>>as>>hel>>raw>>sum>>single>>doub) || nf!=6 ||
            (hel!=4 && hel!=13) || !(E>0 && mu>0 && std::abs(x)<1 && raw>0 && sum>0))
            throw std::runtime_error("Invalid helicity scan");
        if (hel==4) ++neg;
        else ++pos;
        const auto calc=(hel==4?minus:plus).square(as);
        const auto err=std::max(std::abs(calc/sum-1),std::abs(calc/(128*raw)-1));
        if (!(err<2.e-11L)) {
            std::cerr<<"Square "<<calc<<" reference "<<sum<<" color norm "<<plus.color_norm<<'\n';
            throw std::runtime_error("Color-summed gluon square mismatch");
        }
        worst=std::max(worst,err);
        poles=std::max({poles,std::abs(single/raw),std::abs(doub/raw)});
    }
    if (pos!=9 || neg!=9 || poles>1.e-11L) throw std::runtime_error("Incomplete or singular gluon scan");
    std::cout<<"Four gluons, 18 MadLoop squares, max relative error "<<worst
             <<", max pole slot/finite "<<poles<<'\n';
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
