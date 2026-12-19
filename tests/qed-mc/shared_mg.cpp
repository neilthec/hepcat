// Native MadGraph standalone driver for the shared sample, prepared by shared_mg.py.
// Input doubles [point][leg][E,px,py,pz], e-,e+ beams then e-,e+ pairs then photons.
// Output doubles [point], spin-averaged, with final-state symmetry factor, no flux.
#include <algorithm>
#include <cmath>
#include <complex>
#include <dlfcn.h>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace fs = std::filesystem;
template<class T> T symbol(void* lib, const char* name) {
    auto p = dlsym(lib, name);
    if (!p) throw std::runtime_error(dlerror());
    return reinterpret_cast<T>(p);
}

int main(int argc, char** argv) try {
    if (argc != 5) throw std::runtime_error("Usage: shared_mg n k input output");
    const int n = std::stoi(argv[1]), k = std::stoi(argv[2]);
    if (n < 4 || n > 9 || k < 1 || k > n/2) throw std::invalid_argument("Invalid family");
    const auto root = fs::canonical(argv[0]).parent_path();
    const std::string tag = std::to_string(n)+"-"+std::to_string(k);
    std::ifstream meta(root/("mg-"+tag+".txt"));
    meta.exceptions(std::ios::failbit|std::ios::badbit);
    std::string library;
    std::getline(meta,library);
    std::vector<int> order(n);
    std::vector<bool> seen(n);
    for (int& j: order) {
        meta >> j;
        if (j < 0 || j >= n || seen[j]) throw std::runtime_error("Invalid MG leg order");
        seen[j] = true;
    }

    const auto bytes = fs::file_size(argv[3]);
    const auto record = 4*n*sizeof(double);
    if (!bytes || bytes % record) throw std::runtime_error("Incomplete or empty sample");
    std::ifstream data(argv[3],std::ios::binary);
    data.exceptions(std::ios::failbit|std::ios::badbit);
    const auto cards = root/"native"/tag;
    const auto card = (root/("card-"+tag+".dat")).string();
    if (!fs::is_regular_file(card) || !fs::is_regular_file(cards/"ident_card.dat"))
        throw std::runtime_error("Missing MadGraph cards");
    void* lib = dlopen((root/library).c_str(),RTLD_NOW|RTLD_LOCAL);
    if (!lib) throw std::runtime_error(dlerror());
    int quiet = 0;
    symbol<void(*)(int*)>(lib,"setparamlog_")(&quiet);
    // MadGraph looks up ident_card.dat in its working directory.
    const auto launch = fs::current_path();
    fs::current_path(cards);
    symbol<void(*)(const char*,std::size_t)>(lib,"setpara_")(card.c_str(),card.size());
    fs::current_path(launch);
    auto matrix = symbol<void(*)(double*,int*,double*)>(lib,"hepcat_mg_evaluate");
    auto coupling = symbol<std::complex<double>*>(lib,"couplings_");
    if (!(std::abs(std::abs(*coupling)-.31333)<1.e-13))
        throw std::runtime_error("Incorrect MG coupling");

    int divisor=4;
    for (int j=2;j<=n-2*k;j++) divisor*=j;
    for (int j=2;j<k;j++) divisor*=j*j;
    std::vector<double> raw(4*n), p(4*n);
    std::vector<int> helicities(n);
    const std::string temp = std::string(argv[4])+".part";
    std::ofstream output(temp,std::ios::binary);
    output.exceptions(std::ios::failbit|std::ios::badbit);
    for (std::size_t t=0;t<bytes/record;t++) {
        data.read(reinterpret_cast<char*>(raw.data()),record);
        for (int i=0;i<n;i++) {
            std::copy_n(raw.data()+4*order[i],4,p.data()+4*i);
            if (!(p[4*i]>0)) throw std::runtime_error("Expected physical energies");
        }
        long double sum=0.;
        for (int h=0;h<(1<<n);h++) {
            for (int i=0;i<n;i++) helicities[i]=(h>>i)&1 ? 1 : -1;
            double value;
            matrix(p.data(),helicities.data(),&value);
            if (!(value>=0 && std::isfinite(value)))
                throw std::runtime_error("Invalid native MG result at point "+std::to_string(t));
            sum+=value;
        }
        double value=double(sum/divisor);
        if (!std::isfinite(value)) throw std::runtime_error("Nonfinite MG sum");
        output.write(reinterpret_cast<const char*>(&value),sizeof(value));
    }
    output.close();
    fs::rename(temp,argv[4]);
    return 0;
} catch(const std::exception& e) { std::cerr<<e.what()<<"\n"; return 1; }
