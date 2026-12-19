// Generate full-helicity SPINAS projects from the publication model files.
// Run from the HEPCAT root. See README.md for the command line and prerequisites.
#include "hepcat.hpp"
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <string>

namespace fs = std::filesystem;
using namespace hepcat;

int main(int argc, char** argv) try {
    if (argc != 6) throw std::invalid_argument("export LEGS PAIRS MODEL OUTDIR MG_PYTHON");
    const int n = std::stoi(argv[1]), k = std::stoi(argv[2]), m = std::stoi(argv[3]);
    if (n<4 || n>9 || k<1 || 2*k>n || (m!=4 && m!=5))
        throw std::invalid_argument("Expected a four- to nine-leg QED family and model 4 or 5");
    const fs::path root = fs::current_path(), code = root.parent_path();
    const auto out = fs::absolute(argv[4]);
    if (fs::exists(out)) throw std::runtime_error("Output already exists: "+out.string());
    const model vertices(root/"models",3), catalog(root/"models",m);
    std::vector<std::string> legs;
    for (int i=0;i<k;++i){
        legs.push_back(k==2 && i==1 ? "E":"e");
        legs.push_back(k==2 && i==1 ? "e":"E");
    }
    std::vector<spinas_component> components;
    for(int neg=0;neg<=n-2*k;++neg){
        auto row=legs;
        row.insert(row.end(), n-2*k-neg, "A.+");
        row.insert(row.end(), neg, "A.-");
        components.push_back({row, catalog.retrieve_amplitude(row)});
    }
    spinas_export_options o;
    o.name=std::string(2*k,'e')+std::string(n-2*k,'A');
    o.spinas_directory=code/"spinas";
    o.code_style=spinas_code_style::optimized;
    const auto project=write_spinas_process(out,vertices,components,o);
    external_options b;
    b.allowed_pdgs={11,22};
    b.calchep_directory=code/"CalcHEP/calchep_3.9.2";
    b.calchep_model_directory=root/"models/reference/calchep";
    b.calchep_model_number=2;
    b.madgraph_directory=code/"MadGraph";
    b.madgraph_model="sm-full";
    b.python_executable=argv[5];
    write_external_project(project,vertices,b);
    std::ofstream(out/"READY") << n << " " << k << " " << m << "\n";
    std::cout << out << " " << fs::file_size(out/"process.cpp") << " bytes\n";
} catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
