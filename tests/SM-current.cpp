// From the root, configure CMake with -S csource -B tests/results/current,
// then cmake --build tests/results/current --target hepcat-sm-current
// tests/results/current/hepcat-sm-current models zup 91.188 80.41900244575616 0.0075467711139788835 0.118
#include "model.hpp"
#include "sm_current.hpp"
#include <iomanip>
#include <iostream>
#include <map>

int main(int argc,char** argv) try {
    if (argc<7 || argc>9)
        throw std::invalid_argument("Supply models channel MZ MW alpha alpha_s [--terms [mu]]");
    const std::map<std::string,std::pair<std::string,std::string>> channels{
        {"zup",{"u","u"}},{"zdown",{"d","d"}},{"zcharm",{"c","c"}},
        {"zstrange",{"s","s"}},{"wud",{"d","u"}},{"wcs",{"s","c"}}
    };
    const auto [first,second]=channels.at(argv[2]);
    const long double z=std::stold(argv[3]),w=std::stold(argv[4]);
    const auto r=hepcat::sm_loop::quark_current(hepcat::model(argv[1],1,"SM",3),
        first,second,{argc==9?std::stold(argv[8]):(first==second?z:w),std::stold(argv[5]),std::stold(argv[6]),z,w});
    std::cout<<std::setprecision(18)<<r.squared<<' '<<r.width;
    if (argc>=8) {
        if (std::string(argv[7])!="--terms") throw std::invalid_argument("Expected --terms");
        std::cout<<' '<<r.born;
        for (auto t:{r.interference,r.integrated_dipoles})
            std::cout<<' '<<t.double_pole<<' '<<t.single_pole<<' '<<t.finite;
        std::cout<<' '<<r.real_remainder;
    }
    std::cout<<'\n';
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n'; return 1;
}
