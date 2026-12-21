// Run from the HEPCAT root. No beam energy, model parameters or event file.
// cmake -S csource -B tests/results/formulas -DCMAKE_BUILD_TYPE=Release
// cmake --build tests/results/formulas --target hepcat-loop-formulas -j2
// f=tests/results/formulas/hepcat-loop-formulas
// "$f" models qed F2 latex
// "$f" models qed eEA mathematica > tests/results/vertex.wl
// "$f" models qed AAAA cpp > tests/results/qed4.hpp
// "$f" models sm Z.b.L.vertex latex
// "$f" models sm W-.ne.e.ct mathematica
// "$f" models sm photon.W-.u.d.square latex
// "$f" models sm closed.e.t.-+-+.loop mathematica > tests/results/closed.wl
// "$f" models sm ewpair.e.t.-+-+.loop latex > tests/results/ew-virtual.tex
// "$f" models sm ww.e.-+00.loop mathematica > tests/results/ww.wl
// "$f" models sm wwcurrent.e.-+00.loop latex > tests/results/current.tex
// "$f" models sm neutralpair.ne.t.-+-+.loop mathematica > tests/results/ne-t.wl
// For ewpair choose tree, photonic, weak or loop for a single helicity.
// "$f" models sm weakpair.e.t.-+-+.loop latex > tests/results/weak-pair.tex
// For weakpair, replace loop by born, bosonic, external, boxes,
// fermion_vertex, boson_vertex or closed to see an individual term.
// "$f" models sm bosonvertex.e.t.-+-+.continued mathematica
// "$f" models sm vertex.e.t.-+-+.total latex > tests/results/weak-vertex.tex
// "$f" models sm weak.e.t.-+-+.total mathematica > tests/results/weak.wl
// "$f" models sm weakbox.e.t.-+-+.loop latex > tests/results/weak-box.tex
// "$f" models sm jets.open latex
// "$f" models sm beam.gq.ii plain
// "$f" models sm b.Z.vector latex
// "$f" models sm b.t.W+.axialMomentum mathematica
// "$f" models sm gluon.box latex
// "$f" models sm t.mass latex
// "$f" models sm hhh.t latex
// "$f" models sm hhhh.ct mathematica > tests/results/counterterm.wl
// "$f" models sm hhhh cpp > tests/results/higgs4.hpp

#include "qed_loop_formula.hpp"
#include "qed_loop_symbolic.hpp"
#include "sm_loop_formula.hpp"
#include "sm_higgs_formula.hpp"
#include "reduce.hpp"
#include <iostream>
#include <set>
#include <stdexcept>

using hepcat::amp_expression;
using hepcat::model;

namespace {
// Report each distinct inverse once, before either compact printer
// introduces temporary names. Also inspect arguments of integral heads.
// A negative exponent alone does not establish a singularity.
void denominators(const amp_expression& amp) {
    hepcat::Algebra algebra;
    const auto root=hepcat::validation_detail::import_expression(algebra,amp);
    std::set<unsigned> seen;
    auto inspect=[&](auto& self,unsigned k)->void {
        if (!seen.insert(k).second) return;
        const auto& node=algebra.node(k);
        mpq_class exponent;
        if (node.head=="Power" && algebra.number(node.args[1],exponent) && exponent<0)
            std::cout<<exponent<<'\t'<<algebra.format(node.args[0])<<'\n';
        for (auto child:node.args) self(self,child);
    };
    inspect(inspect,root);
}
void print(const amp_expression& a,const std::string& fmt) {
    if (fmt=="denominators") return denominators(a);
    // A wrapped line in the expanded representation is still one TeX
    // math list. Bound large lists before converting the expression to text.
    constexpr std::size_t expanded_tex_limit = 4096;
    if(fmt=="latex") std::cout<<(a.leaf_count() > expanded_tex_limit ?
                                a.latex_compact() : a.latex())<<'\n';
    else if(fmt=="mathematica") std::cout<<a.mathematica()<<'\n';
    else if(fmt=="plain") std::cout<<a.plain_text()<<'\n';
    else throw std::invalid_argument("Use plain, latex or mathematica for this coefficient");
}

void qed(const std::string& path,const std::string& what,const std::string& fmt) {
    using namespace hepcat::qed_loop;
    model cubic(path,3,"QED",3);
    if(what=="F1" || what=="F2") {
        const auto f=sew_form_factors(cubic);
        return print(what=="F2"?f.F2:f.F1_minus_one,fmt);
    }
    if(what=="A" || what=="B" || what=="Pi" || what=="delta2" || what=="delta3") {
        const auto f=sew_two_point(cubic);
        if(what=="delta2") return print(f.delta2,fmt);
        if(what=="delta3") return print(f.delta3,fmt);
        return print(what=="Pi"?f.on_shell.Pi:what=="A"?f.on_shell.A:f.on_shell.B,fmt);
    }
    std::vector<leg> types;
    for(char x:what) {
        if(x=='e') types.push_back(leg::electron);
        else if(x=='E') types.push_back(leg::positron);
        else if(x=='A') types.push_back(leg::photon);
        else throw std::invalid_argument("Use e, E and A for the all-incoming QED ends");
    }
    const loop_formula f(types);
    if(fmt=="cpp") f.write_cpp(std::cout);
    else if(fmt=="latex") std::cout<<f.latex();
    else if(fmt=="mathematica") std::cout<<f.mathematica();
    else throw std::invalid_argument("Use latex, mathematica or cpp for a QED process");
}

void sm(const std::string& path,const std::string& what,const std::string& fmt) {
    const model table(path,1,"SM",4);
    if (fmt=="cpp" && (what=="hhh" || what=="hhhh"))
        return hepcat::sm_loop::higgs_formula(table,unsigned(what.size())).write_cpp(std::cout);
    const auto result = hepcat::sm_loop::sew_coefficient(table,what);
    if (fmt=="denominators") return denominators(result.expression);
    if (fmt=="latex") std::cout << result.latex() << '\n';
    else if (fmt=="mathematica") std::cout << result.mathematica() << '\n';
    else if (fmt=="plain") std::cout << result.plain_text() << '\n';
    else throw std::invalid_argument("Choose plain, latex, mathematica or denominators");
}
}

int main(int argc,char** argv) try {
    if(argc!=5) throw std::invalid_argument("Usage: hepcat-loop-formulas models qed|sm expression format");
    const std::string theory=argv[2];
    if(theory=="qed") qed(argv[1],argv[3],argv[4]);
    else if(theory=="sm") sm(argv[1],argv[3],argv[4]);
    else throw std::invalid_argument("Choose qed or sm");
    if(!std::cout) throw std::runtime_error("Output failed");
} catch(const std::exception& e) { std::cerr<<e.what()<<'\n'; return 1; }
