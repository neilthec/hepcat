#pragma once
#include <algorithm>
#include <array>
#include <stdexcept>
#include <string>

namespace hepcat::sm_loop::charged_detail {
// Read the physical beams and outgoing particles. Cross the two outgoing
// charges for sewing, leaving the external spin and momentum slots alone.
struct order {
    std::string code;
    std::array<unsigned,4> slots;

    explicit order(const std::string& key) {
        for (std::size_t i=0;i<key.size();++i) {
            const auto field=key[i];
            if (field=='A' || field=='Z' || field=='h') code+=field;
            else if (field=='W' && i+1<key.size() && (key[i+1]=='+' || key[i+1]=='-')) {
                const bool plus=(key[++i]=='+')==(code.size()<2);
                code+=plus?'W':'w';
            } else throw std::invalid_argument("Invalid charged boson channel");
        }
        if (code.size()!=4) throw std::invalid_argument("Expected four bosons");
        // The contact term and its variations have canonical all-incoming
        // slots (neutral,neutral,W-,W+) or (W+,W-,W-,W+).
        auto sorted=code;
        std::sort(sorted.begin(),sorted.end());
        if (sorted=="WWww") sorted="WwwW";
        else {
            const auto pos=sorted.find('W');
            if (pos==std::string::npos || std::count(code.begin(),code.end(),'W')!=1 ||
                std::count(code.begin(),code.end(),'w')!=1)
                throw std::invalid_argument("Expected charge conservation and a W pair");
            sorted.erase(pos,1);
            sorted+='W';
        }
        auto remaining=code;
        for (unsigned i=0;i<4;++i) {
            const auto j=remaining.find(sorted[i]);
            slots[i]=static_cast<unsigned>(j);
            remaining.at(j)=' ';
        }
    }

    std::array<std::string,4> axes() const {
        std::array<std::string,4> result;
        for (unsigned i=0;i<4;++i)
            result[i]=code[i]=='h'?"h":std::string(i<2?"xy":"ty")+(code[i]=='A'?"":"L");
        return result;
    }
};
} // namespace hepcat::sm_loop::charged_detail
