// Read an exported project and evaluate its public SPINAS client at each point.
#include "charged_boson.hpp"
#include <fstream>
#include <iomanip>
#include <iostream>

int main(int argc,char** argv) {
    if (argc!=4) throw std::invalid_argument("Supply models, physical bosons and output path");
    std::ofstream table(argv[3]);
    table.exceptions(std::ios::failbit|std::ios::badbit);
    using namespace hepcat::sm_loop;
    const hepcat::model sm(argv[1],1,"SM",4);
    const auto in=model_ew_inputs(sm);
    const charged_boson_kernel kernel(sm,argv[2],in);
    table<<std::setprecision(18);
    table<<"energy cosine h1 h2 h3 h4 born ir_re ir_im finite_re finite_im\n";
    long double e,z;
    while (std::cin>>e>>z) {
        const charged_boson_project::process client(kernel,e,z);
        const auto& axes=client.point.born.axes;
        auto spins=[](const auto& axis) {
            if (axis=="h") return std::vector<int>{0};
            if (axis.size()==2) return std::vector<int>{-2,2};
            return std::vector<int>{-2,0,2};
        };
        for (auto a:spins(axes[0])) for (auto b:spins(axes[1]))
        for (auto c:spins(axes[2])) for (auto d:spins(axes[3])) {
            const auto v=client.amp({a,b,c,d});
            const auto k=2.L*std::conj(v.born),u=k*v.ir,t=k*v.loop;
            table<<e<<' '<<z<<' '<<a<<' '<<b<<' '<<c<<' '<<d<<' '
                     <<std::norm(v.born)<<' '<<u.real()<<' '<<u.imag()<<' '
                     <<t.real()<<' '<<t.imag()<<'\n';
        }
        const auto avg=client.average();
        table<<e<<' '<<z<<" 9 9 9 9 "<<avg.born<<' '
                 <<avg.ir.real()<<' '<<avg.ir.imag()<<' '
                 <<avg.interference.real()<<' '<<avg.interference.imag()<<std::endl;
    }
}
