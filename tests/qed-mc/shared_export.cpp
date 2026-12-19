// Additional paired test using the actual optimized static library from a
// generated project. This does not replace a CalcHEP or MadEvent integration.
#include "process.hpp"
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

int main(int argc, char** argv) try {
    using Process = hepcat_generated::PROCESS_CLASS;
    constexpr auto n = Process::leg_count;
    if (argc != 4) throw std::invalid_argument("shared_export PAIRS MOMENTA OUTPUT");
    const auto k = std::stoul(argv[1]);
    if (k < 1 || 2*k > n) throw std::invalid_argument("Invalid charged-pair count");
    std::ifstream in(argv[2], std::ios::binary);
    std::ofstream out(argv[3], std::ios::binary);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    Process process;
    Process::Momenta p{};
    std::array<double, 4*n> v{};
    std::size_t count = 0;
    while (in.read(reinterpret_cast<char*>(v.data()), sizeof(v))) {
        for (std::size_t i=0; i<n; ++i) {
            // export.cpp crosses e,E to E,e for each final pair when k >= 3.
            const auto src = (i>=2 && i<2*k && k>=3) ? (i^1) : i;
            for (int j=0; j<4; ++j) p[i][j]=v[4*src+j];
        }
        process.set_momenta(p);
        const double value=process.amp2();
        if (!(value>0 && std::isfinite(value)))
            throw std::runtime_error("Invalid exported rate at accepted point "+std::to_string(count));
        out.write(reinterpret_cast<const char*>(&value), sizeof(value));
        ++count;
    }
    if (!count || !in.eof() || in.gcount()) throw std::runtime_error("Empty or incomplete input");
    std::cout << count << " accepted events evaluated by the exported library\n";
} catch(const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
