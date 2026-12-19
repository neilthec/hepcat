// Directly evaluate the publication's compiled model rows at physical momenta.
// Input order is e-,e+ (beams), alternating final e-,e+ pairs, then photons.
#include "evaluate.hpp"
#include <dlfcn.h>
#include <fstream>
#include <iostream>
#include <string>

int main(int argc, char** argv) try {
    if (argc != 6) throw std::invalid_argument("shared_model N K INPUT OUTPUT MODEL_LIBRARY");
    const int n = std::stoi(argv[1]), k = std::stoi(argv[2]);
    void *lib = dlopen(argv[5], RTLD_LOCAL | RTLD_NOW);
    if (!lib) throw std::runtime_error(dlerror());
    auto words = static_cast<const int*>(dlsym(lib,"model_words"));
    auto constants = static_cast<const ldouble*>(dlsym(lib,"model_constants"));
    if (!words || !constants) throw std::runtime_error("Missing compiled HEPCAT model data");
    qed_rate::family family(n,k,words,constants);
    qed_rate::point p{};
    p.momenta.resize(n);
    p.masses.assign(n,0);
    std::fill_n(p.masses.begin(),2*k,1);
    p.scalar_products.resize(n*n);
    // The model-rate generator sets Me=1 and EE=1/3. Convert the input
    // momenta to electron-mass units, then restore the charge and the
    // dimension of the spin-summed squared amplitude in GeV.
    constexpr long double mass = .0005L, charge = .31333L;
    const auto scale = std::pow(3*charge,2*(n-2))*std::pow(mass,2*(4-n));
    std::ifstream in(argv[3],std::ios::binary);
    std::ofstream out(argv[4],std::ios::binary);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    std::vector<double> v(4*n);
    std::size_t count = 0;
    while (in.read(reinterpret_cast<char*>(v.data()),4*n*sizeof(double))) {
        for (int i=0; i<n; ++i) {
            // For k>=3 the all-incoming fermions alternate e,E, so their
            // outgoing charges are reversed. k=2 rows use e,E,E,e.
            const int src = (i>=2 && i<2*k && k>=3) ? i^1 : i;
            for (int j=0; j<4; ++j)
                p.momenta[i][j] = (i<2?1:-1)*v[4*src+j]/mass;
            for (int j=0; j<=i; ++j) {
                const auto &a=p.momenta[i], &b=p.momenta[j];
                auto dot = i==j ? p.masses[i]*p.masses[i] :
                    a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3];
                p.scalar_products[i*n+j]=p.scalar_products[j*n+i]=dot;
            }
        }
        double value=family.rate(p)*scale;
        if (!(value>0 && std::isfinite(value)))
            throw std::runtime_error("Invalid squared amplitude at accepted point "+std::to_string(count));
        out.write(reinterpret_cast<const char*>(&value),sizeof(value));
        ++count;
    }
    if (!count || !in.eof() || in.gcount()) throw std::runtime_error("Bad momentum file");
    out.close();
    return 0;
} catch(const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
