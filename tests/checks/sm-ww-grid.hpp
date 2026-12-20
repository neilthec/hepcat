#pragma once
// Shared input grid for the two open ends, in the native and generated clients.
#include "sm_ww_current.hpp"
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <tuple>

namespace ww_checks {
using namespace hepcat;
using namespace hepcat::sm_loop;
using R=long double;
using C=ct_value::number;
using event=std::tuple<char,int,R>;
inline void require(bool ok,const std::string& note) {if (!ok) throw std::runtime_error(note);}
struct errors {
    R max{};
    void compare(C x,C y,const std::string& context,R unit=1,R tol=5.e-11L) {
        const R d=std::abs(x-y)/unit;
        if (!(unit>0 && d<tol)) {
            std::ostringstream line;
            line<<std::setprecision(17)<<context<<" got "<<x<<" expected "<<y<<" difference "<<d;
            throw std::runtime_error(line.str());
        }
        max=std::max(max,d);
    }
    void check(ct_value x,ct_value y,const std::string& label) {
        compare(x.uv,y.uv,label+" UV");
        compare(x.ir,y.ir,label+" IR");
        compare(x.finite,y.finite,label+" finite");
    }
};
template<class F> void rows(const std::string& name,unsigned sectors,bool fixed,unsigned columns,F read) {
    std::ifstream input(name);
    std::string line;
    require(bool(std::getline(input,line)),"Missing table "+name);
    std::set<std::tuple<std::string,event,ww_spins>> seen;
    while (std::getline(input,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        std::string channel;
        if (sectors) row>>channel;
        char b;
        R E,z;
        row>>b>>E>>z;
        ww_spins h{};
        if (fixed) for (int& x:h) row>>x;
        require(row && (b=='e' || b=='x') && (E==400 || E==500 || E==750) &&
                (z==-.64L || z==.3L || z==.79L),"Invalid event "+line);
        const event key{b,int(E),z};
        require(seen.emplace(channel,key,h).second,"Duplicate comparison "+line);
        std::vector<R> values;
        R x;
        while (row>>x) values.push_back(x);
        require(row.eof() && values.size()==columns,"Incomplete comparison "+line);
#ifdef CHECK_WW_SPINAS
        if (b!='e') continue;
#endif
        read(key,h,channel,values,line.substr(0,52));
    }
    require(seen.size()==18*(fixed?36:1)*(sectors?sectors:1),"Missing comparisons "+name);
}
} // namespace ww_checks
