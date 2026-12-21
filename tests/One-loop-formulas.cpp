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
#include "sm_boson_formula.hpp"
#include "sm_two_point_spinas.hpp"
#include "sm_neutral_decay_spinas.hpp"
#include "sm_closed_pair.hpp"
#include "sm_decay_current.hpp"
#include "sm_radiative_higgs.hpp"
#include "sm_three_zero.hpp"
#include "sm_static_spinas.hpp"
#include "sm_static_gluon.hpp"
#include "sm_gluon_triplet.hpp"
#include "sm_gluon_lepton.hpp"
#include "sm_gluon_fusion.hpp"
#include "sm_four_gluon.hpp"
#include "sm_charged_boson.hpp"
#include "sm_neutral_elastic.hpp"
#include "sm_neutral_boson.hpp"
#include "sm_gluon_current.hpp"
#include "sm_pair_gluon.hpp"
#include "sm_neutral_pair.hpp"
#include "sm_boson_pair.hpp"
#include "sm_gluon_quark.hpp"
#include "sm_neutrino_boson.hpp"
#include "sm_quark_pair.hpp"
#include "sm_elastic_pair.hpp"
#include "sm_semileptonic_current.hpp"
#include "sm_leptonic_current.hpp"
#include "sm_pair_exchange.hpp"
#include "sm_fermion_symbolic.hpp"
#include "sm_scalar_vectors.hpp"
#include "sm_higgs_formula.hpp"
#include "sm_open_line.hpp"
#include "sm_real_pair.hpp"
#include "sm_gluon_loop.hpp"
#include "sm_gluon_box.hpp"
#include "sm_dipoles.hpp"
#include "sm_ew_current.hpp"
#include "sm_four_fermion.hpp"
#include <algorithm>
#include "sm_massive_current.hpp"
#include "sm_pair_photon.hpp"
#include "sm_pair_virtual.hpp"
#include "sm_pair_closed.hpp"
#include "sm_pair_weak_box.hpp"
#include "sm_pair_weak_vertex.hpp"
#include "sm_pair_boson_vertex.hpp"
#include "sm_pair_weak.hpp"
#include "sm_pair_nlo.hpp"
#include "sm_ww_closed.hpp"
#include "sm_ww_neutral.hpp"
#include "sm_ww_outgoing.hpp"
#include "sm_ww_virtual.hpp"
#include "sm_charged_photon.hpp"
#include <sstream>
#include "sm_initial.hpp"
#include "sm_three_jet.hpp"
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

// Shared subexpressions can otherwise occupy hundreds of MB when printed.
void compact(const amp_expression& a,const std::string& fmt) {
    if (fmt=="denominators") return denominators(a);
    if (fmt=="latex") std::cout<<a.latex_compact()<<'\n';
    else if (fmt=="mathematica") std::cout<<a.mathematica_compact()<<'\n';
    else if (fmt=="plain") std::cout<<a.plain_text_compact()<<'\n';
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
    using namespace hepcat::sm_loop;
    const model table(path,1,"SM",4);
    const auto end=what.find('.');
    const auto field=what.substr(0,end);
    const auto part=end==std::string::npos?"":what.substr(end+1);
    if (field=="bosonpair" || field=="gluonquark") {
        std::istringstream source(part);
        std::string pair,f,pol,spins,kind;
        if (!std::getline(source,pair,'.') || !std::getline(source,f,'.') ||
            !std::getline(source,pol,'.') || !std::getline(source,spins,'.') || !std::getline(source,kind) ||
            pol.size()!=2 || spins.size()!=2 || spins.find_first_not_of("+-")!=spins.npos ||
            (kind!="ew" && kind!="tree" && kind!="qcd"))
            throw std::invalid_argument("Use bosonpair.Ah.b.xh.-+.qcd or bosonpair.ZZ.e.xy.+-.ew");
        const int h=spins[0]=='+'?1:-1,j=spins[1]=='+'?1:-1;
        const auto x=[&]() {
            if (field=="bosonpair") return sew_boson_pair(table,pair,f,pol[0],pol[1],h,j);
            if (pair.size()<3 || pair.back()<'1' || pair.back()>'3')
                throw std::invalid_argument("Use gluonquark.GG2.t.xy.+-.qcd with color 1, 2 or 3");
            const unsigned component=pair.back()-'1';
            pair.pop_back();
            auto terms=sew_gluon_quark(table,pair,f,pol[0],pol[1],h,j);
            if (component>=terms.size()) throw std::invalid_argument("One incident gluon has color 1 only");
            return std::move(terms[component]);
        }();
        return compact(kind=="tree"?x.tree:kind=="ew"?x.ew:x.qcd,fmt);
    }
    if (field=="neutrinoboson") {
        std::istringstream source(part);
        std::string pair,nu,pol,kind;
        if (!std::getline(source,pair,'.') || !std::getline(source,nu,'.') ||
            !std::getline(source,pol,'.') || !std::getline(source,kind) ||
            pol.size()!=2 || (kind!="loop" && kind!="tree"))
            throw std::invalid_argument("Use neutrinoboson.Zh.ne.Lh.loop or neutrinoboson.ZZ.nm.xy.tree");
        const auto x=sew_neutrino_boson(table,pair,nu,pol[0],pol[1]);
        return compact(kind=="tree"?x.tree:x.loop,fmt);
    }
    if (field=="quarkpair" || field=="quarkcurrent") {
        std::istringstream source(part);
        std::string beam,q,spins,kind,color;
        if (!std::getline(source,beam,'.') || !std::getline(source,q,'.') ||
            !std::getline(source,spins,'.') || !std::getline(source,kind,'.') ||
            !std::getline(source,color) || spins.size()!=4 || spins.find_first_not_of("+-")!=spins.npos ||
            (color!="1" && color!="8") ||
            (kind!="bornEW" && kind!="bornGG" && kind!="ew" && kind!="mixed" && kind!="qcd"))
            throw std::invalid_argument("Use quarkpair.u.c.-+-+.qcd.8 or quarkcurrent.u.t.-+-+.mixed.1");
        std::array<int,4> h;
        for (int j=0;j<4;++j) h[j]=spins[j]=='+'?1:-1;
        const auto mode=field=="quarkpair"?quark_channel::neutral:quark_channel::charged;
        const auto x=sew_quark_pair(table,beam,q,h,mode);
        const auto& m=kind=="bornEW"?x.electroweak:kind=="bornGG"?x.strong:
                      kind=="ew"?x.ew:kind=="mixed"?x.mixed:x.qcd;
        return compact(color=="1"?m.singlet:m.octet,fmt);
    }
    if (field=="elastic") {
        std::istringstream source(part);
        std::string beam,spins,kind;
        if (!std::getline(source,beam,'.') || !std::getline(source,spins,'.') ||
            !std::getline(source,kind) || spins.size()!=4 || spins.find_first_not_of("+-")!=spins.npos ||
            (kind!="born" && kind!="loop" && kind!="direct" && kind!="exchange"))
            throw std::invalid_argument("Use elastic.e.-+-+.loop, with born, loop, direct or exchange");
        std::array<int,4> h;
        for (int j=0;j<4;++j) h[j]=spins[j]=='+'?1:-1;
        const auto x=sew_elastic_pair(table,beam,h);
        return compact(kind=="born"?x.born:kind=="direct"?x.direct:kind=="exchange"?x.exchange:x.loop,fmt);
    }
    if (field=="semileptonic" || field=="leptonic" || field=="gluonpair" || field=="neutralpair" || field=="exchangepair") {
        std::istringstream source(part);
        std::string beam,q,spins,kind;
        if (!std::getline(source,beam,'.') || !std::getline(source,q,'.') ||
            !std::getline(source,spins,'.') || !std::getline(source,kind) ||
            spins.size()!=4 || spins.find_first_not_of("+-")!=spins.npos ||
            (kind!="loop" && kind!="born" &&
             !(field=="semileptonic" && (kind=="ew" || kind=="qcd")) &&
             !(field=="neutralpair" && (kind=="weak" || kind=="photonic")) &&
             !(field=="exchangepair" && (kind=="direct" || kind=="exchange"))))
            throw std::invalid_argument("Use semileptonic.e.t.-+-+.ew, leptonic.e.m.-+-+.loop, gluonpair.e.b.-+-+.loop, neutralpair.ne.t.-+-+.loop or exchangepair.ne.ne.-+-+.loop");
        std::array<int,4> helicity;
        for (int j=0;j<4;++j) helicity[j]=spins[j]=='+'?1:-1;
        if (field=="semileptonic") {
            const auto x=sew_semileptonic_current(table,beam,q,helicity);
            return compact(kind=="born"?x.born:kind=="ew"?x.ew:kind=="qcd"?x.qcd:x.loop,fmt);
        }
        if (field=="leptonic") {
            const auto x=sew_leptonic_current(table,beam,q,helicity);
            return compact(kind=="born"?x.born:x.loop,fmt);
        }
        if (field=="exchangepair") {
            const auto x=sew_exchange_pair(table,beam,q,helicity);
            return compact(kind=="born"?x.born:kind=="direct"?x.direct:kind=="exchange"?x.exchange:x.loop,fmt);
        }
        if (field=="neutralpair") {
            const auto x=sew_neutral_pair(table,beam,q,helicity);
            return compact(kind=="born"?x.born:kind=="weak"?x.weak:kind=="photonic"?x.photonic:x.loop,fmt);
        }
        const auto x=sew_pair_gluon(table,beam,q,helicity);
        return compact(kind=="born"?x.born:x.loop,fmt);
    }
    if (field=="gluoncurrent") {
        const auto dot=part.find('.');
        if (dot==part.npos || part.size()<dot+7 || part[dot+5]!='.')
            throw std::invalid_argument("Use gluoncurrent.gZ.xxty.f");
        const auto x=sew_gluon_current(table,part.substr(0,dot),part.substr(dot+1,4));
        const auto kind=part.substr(dot+6);
        if (kind=="d") return compact(x.symmetric,fmt);
        if (kind=="f") return compact(x.antisymmetric,fmt);
        if (kind=="box") return compact(x.box,fmt);
        if (kind=="joined") return compact(x.joined,fmt);
        throw std::invalid_argument("Choose d, f, box or joined");
    }
    if (field=="neutralboson") {
        if (part.size()<11 || part[4]!='.' || part[9]!='.')
            throw std::invalid_argument("Use neutralboson.AAZh.xyLh.loop");
        const auto kind=part.substr(10);
        const auto x=sew_neutral_bosons(table,part.substr(0,4),part.substr(5,4),kind=="expanded");
        if (kind=="cycle") return compact(x.cycle,fmt);
        if (kind=="joined") return compact(x.joined,fmt);
        if (kind=="loop" || kind=="expanded") return compact(x.amplitude,fmt);
        throw std::invalid_argument("Choose cycle, joined, loop or expanded");
    }
    if (field=="neutralelastic") {
        if (part.size()<11 || part[4]!='.' || part[9]!='.')
            throw std::invalid_argument("Use neutralelastic.ZZhh.LLhh.loop");
        const auto kind=part.substr(10);
        const auto x=sew_neutral_elastic(table,part.substr(0,4),part.substr(5,4),kind=="expanded");
        if (kind=="born") return compact(x.born,fmt);
        if (kind=="insertion") return compact(x.insertion,fmt);
        if (kind=="local") return compact(x.local,fmt);
        if (kind=="cycle") return compact(x.cycle,fmt);
        if (kind=="joined") return compact(x.joined,fmt);
        if (kind=="loop" || kind=="expanded") return compact(x.loop,fmt);
        throw std::invalid_argument("Choose born, cycle, joined, insertion, local, loop or expanded");
    }
    if (field=="chargedboson") {
        if (part.find('.')==std::string::npos || part.size()<=part.find('.')+6 ||
            part[part.find('.')+5]!='.')
            throw std::invalid_argument("Use chargedboson.AZW+W-.xLtt.loop");
        const auto cut=part.find('.');
        const auto kind=part.substr(cut+6);
        const auto x=sew_charged_bosons(table,part.substr(0,cut),part.substr(cut+1,4),kind=="expanded");
        if (kind=="born") return compact(x.born,fmt);
        if (kind=="insertion") return compact(x.insertion,fmt);
        if (kind=="local") return compact(x.local,fmt);
        if (kind=="cycle") return compact(x.cycle,fmt);
        if (kind=="joined") return compact(x.joined,fmt);
        if (kind=="loop" || kind=="expanded") return compact(x.loop,fmt);
        throw std::invalid_argument("Choose born, cycle, joined, insertion, local, loop or expanded");
    }
    if (field=="fourgluon") {
        if (part.size()<11 || part[4]!='.' || part[9]!='.')
            throw std::invalid_argument("Use fourgluon.xxtt.1234.loop");
        const auto x=sew_four_gluons(table,part.substr(0,4));
        const auto label=part.substr(5,4);
        unsigned i=0;
        while (i<3 && label!=four_gluon_order[i]) ++i;
        if (i==3) throw std::invalid_argument("Use 1234, 1324 or 1243");
        const auto kind=part.substr(10);
        if (kind=="born") return compact(x[i].born,fmt);
        if (kind=="adjoint") return compact(x[i].adjoint,fmt);
        if (kind=="quarks") return compact(x[i].quarks,fmt);
        if (kind=="local") return compact(x[i].local,fmt);
        if (kind=="loop") return compact(x[i].loop,fmt);
        throw std::invalid_argument("Choose born, adjoint, quarks, local or loop");
    }
    if (field=="gluonfusion") {
        const auto dot=part.find('.');
        if (dot==part.npos || part.size()<dot+7 || part[dot+5]!='.')
            throw std::invalid_argument("Use gluonfusion.Zh.xyLh.loop");
        const auto x=sew_gluon_fusion(table,part.substr(0,dot),part.substr(dot+1,4));
        const auto kind=part.substr(dot+6);
        if (kind=="box") return compact(x.box,fmt);
        if (kind=="higgs") return compact(x.higgs,fmt);
        if (kind=="axial") return compact(x.axial,fmt);
        if (kind=="loop") return compact(x.amplitude,fmt);
        throw std::invalid_argument("Choose box, higgs, axial or loop");
    }
    if (field=="gluonlepton") {
        const auto dot=part.find('.');
        if (dot==part.npos || part.size()!=dot+10 || part.substr(dot+5)!=".loop" ||
            part.substr(dot+1,4).find_first_not_of("+-")!=part.npos)
            throw std::invalid_argument("Use gluonlepton.e.--++.loop");
        std::array<int,4> h{};
        for (int j=0;j<4;++j) h[j]=(part[dot+1+j]=='+'?1:-1)*(j<2?2:1);
        return compact(gluon_leptons(table,part.substr(0,dot)).amplitude(h),fmt);
    }
    if (field=="ggg") {
        if (part.find('.')!=3 || part.substr(0,3).find_first_not_of("pm")!=std::string::npos)
            throw std::invalid_argument("Use ggg.ppm.tree or ggg.ppp.loop");
        const auto which=part.substr(4);
        std::array<int,3> h{};
        for (unsigned i=0;i<3;++i) h[i]=part[i]=='p'?1:-1;
        const auto f=gluon_triplet_spinors(sew_gluon_triplet(table),h);
        if (which=="tree") return compact(f.tree,fmt);
        if (which=="proper") return compact(f.proper,fmt);
        if (which=="shift") return compact(f.shift,fmt);
        if (which=="loop") return compact(f.loop,fmt);
        throw std::invalid_argument("Choose tree, proper, shift or loop");
    }
    if (field=="staticgluon") {
        const auto dot=part.find('.');
        if (dot==part.npos) throw std::invalid_argument("Use staticgluon.u.F2 or staticgluon.t.loop");
        const auto f=sew_static_gluon(table,part.substr(0,dot));
        const auto which=part.substr(dot+1);
        if (which=="F2") return compact(f.total,fmt);
        if (which=="F1") return compact(f.charge_loop,fmt);
        if (which=="abelian") return compact(f.abelian,fmt);
        if (which=="adjoint") return compact(f.adjoint,fmt);
        if (which=="loop") return compact(static_gluon_spinors(table,f).loop,fmt);
        if (which=="born") return compact(static_gluon_spinors(table,f).born,fmt);
        throw std::invalid_argument("Use F2, F1, abelian, adjoint, loop or born");
    }
    if (field=="static") {
        const auto dot=part.find('.');
        if (dot==part.npos) throw std::invalid_argument("Use static.e.F2 or static.t.loop");
        const auto f=sew_static_moment(table,part.substr(0,dot));
        const auto which=part.substr(dot+1);
        if (which=="F2") return compact(f.total,fmt);
        if (which=="charge") return compact(f.charge_loop,fmt);
        if (which=="vertex") return compact(f.charge_vertex,fmt);
        if (which=="ct") return compact(f.charge_counterterm,fmt);
        if (which=="loop") return compact(static_spinors(table,f).loop,fmt);
        if (which=="born") return compact(static_spinors(table,f).born,fmt);
        throw std::invalid_argument("Use F2, charge, vertex, ct, loop or born");
    }
    if (field=="projection") {
        cubic_legs labels;
        std::istringstream source(part);
        if (!std::getline(source,labels[0],'.') || !std::getline(source,labels[1],'.') ||
            !std::getline(source,labels[2]) || labels[2].find('.')!=std::string::npos)
            throw std::invalid_argument("Use projection.A.Z.Z");
        const auto x=project_cubic(table,labels);
        if (!x.zero) throw std::invalid_argument("No exclusion applies to these external states");
        return compact(*x.zero,fmt);
    }
    if (field=="radiative") {
        const auto dot=part.find('.');
        const radiative_higgs f(table,part.substr(0,dot));
        if (dot==part.npos) return compact(f.coefficient(),fmt);
        std::istringstream source(part.substr(dot+1));
        int i=0,j=0;
        if (!(source>>i) || source.get()!='.' || !(source>>j) || source.peek()!=EOF)
            throw std::invalid_argument("Use radiative.za.2.2 or radiative.za");
        return compact(f.amplitude(i,j),fmt);
    }
    if (field=="closedpair") {
        std::istringstream source(part);
        std::string p,a,name;
        int h=0,j=0;
        if (!std::getline(source,p,'.') || !std::getline(source,a,'.')
            || !(source>>h) || source.get()!='.' || !(source>>j) || source.get()!='.' ||
            !std::getline(source,name) || (name!="born" && name!="ew" && name!="qcd"))
            throw std::invalid_argument("Use closedpair.Z.t.-1.1.ew for continued spins");
        const auto f=sew_closed_pair(table,p,a);
        if (!f.qcd && name=="qcd") throw std::invalid_argument("There is no open colored line");
        const auto y=closed_pair_helicity(f,table,h,j);
        return compact(name=="born"?y.born:name=="ew"?y.ew:y.qcd,fmt);
    }
    if (field=="current") {
        std::istringstream source(part);
        std::string p,a,b,name;
        int h=0,j=0;
        if (!std::getline(source,p,'.') || !std::getline(source,a,'.') || !std::getline(source,b,'.')
            || !(source>>h) || source.get()!='.' || !(source>>j) || source.get()!='.' ||
            !std::getline(source,name) || (name!="born" && name!="ew" && name!="qcd"))
            throw std::invalid_argument("Use current.Z.b.B.-1.1.ew for physical daughter spins");
        const auto f=sew_decay_current(table,p,a,b);
        if (!f.qcd && name=="qcd") throw std::invalid_argument("There is no open colored line");
        const auto y=decay_current_helicity(f,table,h,j);
        return compact(name=="born"?y.born:name=="ew"?y.ew:y.qcd,fmt);
    }
    if (field=="decay") {
        std::istringstream source(part);
        std::string parent,first,second;
        if (!std::getline(source,parent,'.') || !std::getline(source,first,'.') ||
            !std::getline(source,second) || second.find('.')!=second.npos)
            throw std::invalid_argument("Use decay.Z.ne.loop or decay.h.ne.Ne");
        if (parent=="Z" && (second=="born" || second=="vertex" || second=="shift" || second=="loop")) {
            const auto f=sew_neutral_decay(table,first);
            return compact(second=="born"?f.born:second=="loop"?f.loop:
                           second=="shift"?f.shift:f.vertex,fmt);
        }
        const auto selection=select_decay(table,parent,first,second);
        if (selection.zero) return print(*selection.zero,fmt);
        throw std::invalid_argument("Spin and exchange allow the decay. Specify an amplitude.");
    }
    if (field=="two") return compact(two_point_formula(table,part),fmt);
    if (field=="ww" || field=="wwcurrent" || field=="wwneutral" || field=="wwoutgoing" || field=="wwvirtual") {
        std::istringstream source(part);
        std::string beam,spin,piece;
        if (!std::getline(source,beam,'.') || !std::getline(source,spin,'.') ||
            !std::getline(source,piece,'.') || !source.eof() || spin.size()!=4 ||
            spin.substr(0,2).find_first_not_of("+-")!=std::string::npos ||
            spin.substr(2).find_first_not_of("+-0")!=std::string::npos)
            throw std::invalid_argument("Use ww.e.-+00.loop, wwcurrent.e.-+00.loop, wwneutral.e.-+00.loop, wwoutgoing.e.-+00.loop or wwvirtual.e.-+00.loop");
        ww_spins h{};
        for (unsigned i=0;i<4;++i) h[i]=(i<2?1:2)*(spin[i]=='+'?1:spin[i]=='-'?-1:0);
        if (field=="wwvirtual") {
            const auto v=sew_ww_virtual(table,beam,h);
            if (piece=="born") return compact(v.born,fmt);
            if (piece=="loop") return compact(v.loop,fmt);
            if (piece=="boxes") return compact(v.boxes,fmt);
            for (auto [name,part]:{std::pair{"one",&v.one},{"two",&v.two},
                    {"three",&v.three},{"contact",&v.contact}}) {
                if (piece==name) return compact(part->full,fmt);
                if (piece==std::string(name)+"_dual") return compact(part->projected,fmt);
            }
            throw std::invalid_argument("Choose born, loop, boxes, one, two, three or contact");
        }
        if (field=="wwoutgoing") {
            const auto v=sew_ww_outgoing(table,beam,h);
            if (piece=="born") return print(v.born,fmt);
            if (piece=="loop") return print(v.loop,fmt);
            for (auto [name,part]:{std::pair{"photon",&v.photon},{"weak",&v.weak},
                    {"mixed",&v.mixed},{"pair",&v.pair},{"single",&v.single}}) {
                if (piece==name) return print(part->full,fmt);
                if (piece==std::string(name)+"_dual") return print(part->projected,fmt);
            }
            throw std::invalid_argument("Choose born, loop, photon, weak, mixed, pair or single");
        }
        if (field=="wwneutral") {
            const auto v=sew_ww_neutral(table,beam,h);
            if (piece=="born") return print(v.born,fmt);
            if (piece=="exchange") return print(v.exchange,fmt);
            if (piece=="bosonic") return print(v.bosonic,fmt);
            if (piece=="external") return print(v.external,fmt);
            if (piece=="loop") return print(v.loop,fmt);
            for (auto [name,part]:{std::pair{"fermion",&v.fermion},{"boson",&v.boson},{"photon",&v.photon}}) {
                if (piece==name) return print(part->full,fmt);
                if (piece==std::string(name)+"_dual") return print(part->projected,fmt);
            }
            throw std::invalid_argument("Choose born, exchange, bosonic, external, loop or a neutral vertex product");
        }
        if (field=="wwcurrent") {
            const auto v=sew_ww_current(table,beam,h);
            if (piece=="born") return print(v.born,fmt);
            if (piece=="exchange") return print(v.exchange,fmt);
            if (piece=="shifts") return print(v.shifts,fmt);
            if (piece=="loop") return print(v.loop,fmt);
            auto show=[&](const auto& sector,const std::string& name){
                if (piece==name) {print(sector.full,fmt);return true;}
                if (piece==name+"_dual") {print(sector.projected,fmt);return true;}
                return false;
            };
            if (show(v.fermion,"fermion") || show(v.charged,"charged") ||
                show(v.neutral,"neutral") || show(v.scalar,"scalar") ||
                show(v.photon,"photon") || show(v.partner,"partner")) return;
            throw std::invalid_argument("Choose born, exchange, shifts, loop or a charged-current product");
        }
        const auto w=sew_ww_closed(table,beam,h);
        if (piece=="born") return print(w.born,fmt);
        if (piece=="triangles") return print(w.triangles,fmt);
        if (piece=="shifts") return print(w.shifts,fmt);
        if (piece=="loop") return print(w.loop,fmt);
        throw std::invalid_argument("Choose born, triangles, shifts or loop");
    }
    if (field=="radiation" || field=="masslessBeam") {
        std::istringstream source(part);
        std::string beam,final,piece;
        if (!std::getline(source,beam,'.') || !std::getline(source,final,'.') ||
            !std::getline(source,piece,'.') || !source.eof())
            throw std::invalid_argument("Use radiation.e.t.interference");
        auto show=[&](const auto& x) {
            if (piece=="total") return print(x.total,fmt);
            if (piece=="initial") return print(x.initial,fmt);
            if (piece=="final") return print(x.final,fmt);
            if (piece=="interference") return print(x.interference,fmt);
            throw std::invalid_argument("Choose initial, final, interference or total");
        };
        if (field=="masslessBeam") return show(sew_pair_photon(sew_massive_pair(table,beam,final),table));
        const auto x=sew_two_mass_photon(table,beam,final);
        if (piece=="born") return print(x.born,fmt);
        if (piece=="pole") return print(x.soft_pole,fmt);
        return show(x.real);
    }
    if (field=="pair" || field=="photonic" || field=="closed" || field=="ewpair" || field=="weakpair" ||
        field=="weakbox" || field=="weak" || field=="vertex" || field=="bosonvertex") {
        // Twice the physical helicities, in initial then final order.
        std::istringstream source(part);
        std::string beam,final,spin,piece;
        if (!std::getline(source,beam,'.') || !std::getline(source,final,'.') ||
            !std::getline(source,spin,'.') || !std::getline(source,piece,'.') ||
            !source.eof() || spin.size()!=4 || spin.find_first_not_of("+-")!=std::string::npos)
            throw std::invalid_argument(field=="weakpair"?"Use weakpair.e.t.-+-+.loop":"Use pair.ne.t.-+-+.loop");
        std::array<int,4> h;
        for (unsigned i=0;i<4;++i) h[i]=spin[i]=='+'?1:-1;
        if (field=="ewpair") {
            const auto x=sew_pair_nlo(table,beam,final,h);
            if (piece=="born" || piece=="tree") return print(x.born,fmt);
            if (piece=="photonic") return print(x.photonic,fmt);
            if (piece=="weak") return print(x.weak,fmt);
            if (piece=="loop") return print(x.loop,fmt);
            throw std::invalid_argument("Choose tree, photonic, weak or loop");
        }
        if (field=="weakpair") {
            const auto x=sew_pair_weak(table,beam,final,h);
            if (piece=="born" || piece=="tree") return print(x.born,fmt);
            if (piece=="bosonic") return print(x.bosonic,fmt);
            if (piece=="external") return print(x.external,fmt);
            if (piece=="boxes") return print(x.boxes,fmt);
            if (piece=="fermion_vertex") return print(x.fermion_vertex,fmt);
            if (piece=="boson_vertex") return print(x.boson_vertex,fmt);
            if (piece=="closed") return print(x.closed,fmt);
            if (piece=="loop") return print(x.loop,fmt);
            throw std::invalid_argument("Choose born, bosonic, external, boxes, fermion_vertex, boson_vertex, closed or loop");
        }
        if (field=="bosonvertex") {
            const auto x=sew_pair_boson_vertices(table,beam,final,h);
            if (piece=="tree") return print(x.born,fmt);
            if (piece=="incident") return print(x.incident.total,fmt);
            if (piece=="outgoing") return print(x.outgoing.total,fmt);
            if (piece=="neutral") return print(x.neutral.total,fmt);
            if (piece=="charged") return print(x.charged.total,fmt);
            if (piece=="projected") return print(x.loop.projected,fmt);
            if (piece=="rational") return print(x.loop.rational,fmt);
            if (piece=="continued") return print(x.loop.continued,fmt);
            if (piece=="total") return print(x.loop.total,fmt);
            throw std::invalid_argument("Choose tree, incident, outgoing, neutral, charged, projected, total, rational or continued");
        }
        if (field=="vertex") {
            const auto x=sew_pair_weak_vertices(table,beam,final,h);
            if (piece=="tree") return print(x.born,fmt);
            if (piece=="incident") return print(x.incident.total,fmt);
            if (piece=="outgoing") return print(x.outgoing.total,fmt);
            if (piece=="neutral") return print(x.neutral.total,fmt);
            if (piece=="charged") return print(x.charged.total,fmt);
            if (piece=="projected") return print(x.loop.projected,fmt);
            if (piece=="rational") return print(x.loop.rational,fmt);
            if (piece=="continued") return print(x.loop.continued,fmt);
            if (piece=="first") return print(x.loop.first,fmt);
            if (piece=="second") return print(x.loop.second,fmt);
            if (piece=="both") return print(x.loop.both,fmt);
            if (piece=="total") return print(x.loop.total,fmt);
            throw std::invalid_argument("Choose tree, incident, outgoing, neutral, charged, projected, first, second, both, total, rational or continued");
        }
        if (field=="weak") {
            const auto x=sew_pair_weak_products(table,beam,final,h);
            if (piece=="tree") return print(x.born,fmt);
            if (piece=="neutral") return print(x.neutral.total,fmt);
            if (piece=="charged") return print(x.charged.total,fmt);
            if (piece=="four") return print(x.loop.four,fmt);
            if (piece=="upper") return print(x.loop.upper,fmt);
            if (piece=="lower") return print(x.loop.lower,fmt);
            if (piece=="both") return print(x.loop.both,fmt);
            if (piece=="total") return print(x.loop.total,fmt);
            throw std::invalid_argument("Choose tree, neutral, charged, four, upper, lower, both or total");
        }
        if (field=="weakbox") {
            const auto x=sew_pair_weak_boxes(table,beam,final,h);
            if (piece=="tree") return print(x.born,fmt);
            if (piece=="neutral") return print(x.neutral,fmt);
            if (piece=="charged") return print(x.charged,fmt);
            if (piece=="loop") return print(x.loop,fmt);
            throw std::invalid_argument("Choose tree, neutral, charged or loop");
        }
        if (field=="closed") {
            const auto x=sew_pair_closed(table,beam,final,h);
            if (piece=="tree") return print(x.born,fmt);
            if (piece=="photon") return print(x.photon,fmt);
            if (piece=="mixing") return print(x.mixing,fmt);
            if (piece=="weak") return print(x.weak,fmt);
            if (piece=="longitudinal") return print(x.longitudinal,fmt);
            if (piece=="higgs") return print(x.higgs,fmt);
            if (piece=="loop") return print(x.loop,fmt);
            throw std::invalid_argument("Choose tree, photon, mixing, weak, longitudinal, higgs or loop");
        }
        if (field=="photonic") {
            const auto x=sew_pair_virtual(table,beam,final,h);
            if (piece=="tree") return print(x.born,fmt);
            if (piece=="initial") return print(x.initial,fmt);
            if (piece=="final") return print(x.final,fmt);
            if (piece=="boxes") return print(x.interference,fmt);
            if (piece=="loop") return print(x.loop,fmt);
            throw std::invalid_argument("Choose tree, initial, final, boxes or loop");
        }
        const auto f=sew_massive_pair(table,beam,final);
        const auto x=massive_pair_helicity(f,table,h);
        if (piece=="tree") return print(x.tree,fmt);
        if (piece=="vertices") return print(x.vertices,fmt);
        if (piece=="exchange") return print(x.exchange,fmt);
        if (piece=="boxes") return print(x.boxes,fmt);
        if (piece=="loop") return print(x.loop,fmt);
        throw std::invalid_argument("Choose tree, vertices, exchange, boxes or loop");
    }
    if(field=="four") {
        // Particle fields in physical order, before conjugating 2 and 4.
        std::istringstream source(part);
        std::array<std::string,4> legs;
        for (auto& leg:legs)
            if(!std::getline(source,leg,'.') || leg.empty())
                throw std::invalid_argument("Use four.ne.ne.m.m.LL.boxes");
        std::string spin,piece;
        if(!std::getline(source,spin,'.') || !std::getline(source,piece,'.') || !source.eof())
            throw std::invalid_argument("Supply channel and coefficient");
        const auto f=sew_four_fermion(table,legs);
        if(spin=="rate") {
            auto r=sew_final_photon(f,table);
            if(piece=="born") return print(r.born,fmt);
            if(piece=="double") return print(r.double_pole,fmt);
            if(piece=="single") return print(r.single_pole,fmt);
            if(piece=="real") return print(r.finite,fmt);
            throw std::invalid_argument("Choose born, double, single or real");
        }
        const std::array<std::string,6> labels{"LL","LR","RL","RR","XLR","XRL"};
        const auto it=std::find(labels.begin(),labels.end(),spin);
        if(it==labels.end()) throw std::invalid_argument("Choose LL, LR, RL, RR, XLR or XRL");
        const auto& x=f.channels[it-labels.begin()];
        if(piece=="tree") return print(x.tree_amplitude(),fmt);
        if(piece=="loop") return print(x.loop_amplitude(),fmt);
        if(piece=="spinor") return print(x.spinor,fmt);
        if(piece=="vertices") return print(x.vertices,fmt);
        if(piece=="exchange") return print(x.exchange,fmt);
        if(piece=="boxes") return print(x.boxes,fmt);
        if(piece=="double") return print(x.photon_double,fmt);
        if(piece=="single") return print(x.photon_single,fmt);
        if(piece=="photon") return print(x.photon_finite,fmt);
        throw std::invalid_argument("Unknown four-fermion term");
    }
    if(field=="massive") {
        // All-incoming boson, two particle labels, projection, coefficient.
        std::istringstream source(part);
        std::string boson,f,g,projection,name;
        for (auto* key:{&boson,&f,&g,&projection,&name})
            if(!std::getline(source,*key,'.') || key->empty())
                throw std::invalid_argument("Use massive.Z.b.b.L.vertex or massive.W+.b.t.R.momentum");
        if(!source.eof()) throw std::invalid_argument("Extra massive current selector");
        if (projection=="decay" || projection=="crossed") {
            auto emit=[&](const auto& x) {
                if(name=="born") return print(x.born,fmt);
                if(name=="square") return print(x.square,fmt);
                if(name=="single") return print(x.real.single_density,fmt);
                if(name=="soft") return print(x.real.soft_density,fmt);
                if(name=="remainder") return print(x.real.remainder_density,fmt);
                throw std::invalid_argument("Choose born, square, single, soft or remainder");
            };
            if(f!=g) return emit(sew_charged_photon(table,f,g,boson,projection=="crossed"));
            if(projection=="crossed") throw std::invalid_argument("Only charged crossings are supported");
            return emit(sew_massive_photon(table,f,boson));
        }
        const auto x=sew_massive_current(table,f,g,boson);
        if(projection=="photon" && x.photon) {
            if(name=="single") return print(x.photon->single_pole,fmt);
            if(name=="finite") return print(x.photon->finite,fmt);
            throw std::invalid_argument("Choose single or finite");
        }
        if(projection!="L" && projection!="R")
            throw std::invalid_argument("Choose L, R, decay, crossed or a diagonal photon");
        const auto& end=projection=="L"?x.left:x.right;
        if(name=="tree") return print(end.tree,fmt);
        if(name=="vertex") return print(end.vertex,fmt);
        if(name=="momentum") return print(end.momentum,fmt);
        if(name=="ct") return print(end.counterterm,fmt);
        throw std::invalid_argument("Choose tree, vertex, momentum or ct");
    }
    if (field=="AWW" && part.find('.')==std::string::npos) {
        const auto f=sew_static_vector(table);
        if (part=="f1") return compact(f.f1,fmt);
        if (part=="f2") return compact(f.f2,fmt);
        if (part=="f3") return compact(f.f3,fmt);
        if (part=="dipole") return compact(f.dipole,fmt);
        if (part=="quadrupole") return compact(f.quadrupole,fmt);
        throw std::invalid_argument("Choose f1, f2, f3, dipole or quadrupole");
    }
    if (field=="ZWW" || field=="AWW") {
        std::istringstream source(part);
        std::string spin,kind;
        if (!std::getline(source,spin,'.') || !std::getline(source,kind))
            throw std::invalid_argument("Use ZWW.zLL.loop or AWW.txx.proper");
        const auto f=field=="ZWW"?sew_vector_triplet(table,spin):sew_photon_triplet(table,spin);
        if (kind=="tree") return compact(f.tree,fmt);
        if (kind=="proper") return compact(f.proper,fmt);
        if (kind=="ct") return compact(f.shift,fmt);
        if (kind=="loop") return compact(f.loop,fmt);
        throw std::invalid_argument("Choose tree, proper, ct or loop");
    }
    if (field=="hWW" || field=="hZZ") {
        std::istringstream source(part);
        std::string spin,kind;
        if (!std::getline(source,spin,'.') || !std::getline(source,kind) ||
            (spin!="LL" && spin!="TT" && spin!="PP"))
            throw std::invalid_argument("Use hWW.LL.loop, hZZ.TT.proper or hZZ.PP.loop");
        const auto v=field=="hZZ"?"Z":"W+";
        const auto f=spin=="PP"?sew_scalar_vector_momentum(table,v):sew_scalar_vectors(table,v,spin=="LL");
        if (kind=="tree") return compact(f.tree,fmt);
        if (kind=="proper") return compact(f.proper,fmt);
        if (kind=="ct") return compact(f.shift,fmt);
        if (kind=="loop") return compact(f.loop,fmt);
        throw std::invalid_argument("Choose tree, proper, ct or loop");
    }
    if(field=="hhh" || field=="hhhh") {
        const higgs_formula f(table,unsigned(field.size()));
        if(fmt=="cpp" && part.empty()) return f.write_cpp(std::cout);
        if(part=="ct") return print(f.counterterm(),fmt);
        if(part=="tree") return print(f.tree(),fmt);
        if(part=="bare") return print(f.bare(),fmt);
        if(part=="loop") return print(f.renormalized(),fmt);
        if(part.empty()) throw std::invalid_argument("Specify .tree, .bare, .ct, .loop or a circulating particle");
        return print(f.contribution(part),fmt);
    }
    if(field=="hAA") {
        const boson_formula f(table,{"h","A.+","A.+"},ew_sector::full,part);
        return print(f.finite(),fmt);
    }
    if(field=="photon") {
        // e.g. photon.W-.ne.e.square or photon.Z.e.e.finite
        const auto i=part.find('.'),j=part.rfind('.');
        const auto k=part.find('.',i+1);
        if(i==std::string::npos || k>=j)
            throw std::invalid_argument("Use photon.W-.ne.e.square");
        const auto x=sew_radiative_current(table,part.substr(i+1,k-i-1),
                                            part.substr(k+1,j-k-1),part.substr(0,i));
        const auto name=part.substr(j+1);
        if(name=="square") return print(x.square,fmt);
        if(name=="double") return print(x.double_pole,fmt);
        if(name=="single") return print(x.single_pole,fmt);
        if(name=="finite") return print(x.finite,fmt);
        throw std::invalid_argument("Choose square, double, single or finite");
    }
    if(field=="jets") {
        const auto x=symbolic_three_jet();
        if(part=="tree") return print(x.tree,fmt);
        if(part=="open") return print(x.finite_open,fmt);
        if(part=="axial") return print(x.finite_axial,fmt);
        throw std::invalid_argument("Specify .tree, .open or .axial");
    }
    if(field=="beam") {
        using namespace initial;
        const auto sep=part.find('.');
        const auto type=part.substr(0,sep);
        const auto piece=sep==std::string::npos?"":part.substr(sep+1);
        if(type!="qq" && type!="qg" && type!="gq" && type!="gg")
            throw std::invalid_argument("Specify a beam transition qq, qg, gq or gg");
        const auto split=type=="qq"?transition::qq:type=="qg"?transition::qg:
                         type=="gq"?transition::gq:transition::gg;
        if(piece=="ii") return print(local_formula(topology::initial_initial,split),fmt);
        if(piece=="if") return print(local_formula(topology::initial_final,split),fmt);
        const auto k=pdf_formula(split);
        if(piece=="regular") return print(k.splitting.regular,fmt);
        if(piece=="plus") return print(k.splitting.plus,fmt);
        if(piece=="delta") return print(k.splitting.delta,fmt);
        throw std::invalid_argument("Specify ii, if, regular, plus or delta");
    }
    if(field=="Z" || field=="W+" || field=="W-") {
        const auto first=part.find('.'),last=part.rfind('.');
        if(first==last || !first)
            throw std::invalid_argument("Use Z.b.L.vertex or W-.ne.e.vertex");
        const auto fermion=part.substr(0,first);
        const auto other=part.substr(first+1,last-first-1),piece=part.substr(last+1);
        if(field=="Z") {
            if(other!="L" && other!="R") throw std::invalid_argument("Choose L or R");
            const auto f=sew_neutral_current(table,fermion);
            const auto& x=other=="L"?f.left:f.right;
            if(piece=="tree") return print(x.tree,fmt);
            if(piece=="vertex") return print(x.vertex,fmt);
            if(piece=="ct") return print(x.counterterm,fmt);
            if(piece=="double") return print(x.photon_double,fmt);
            if(piece=="single") return print(x.photon_single,fmt);
            if(piece=="photon") return print(x.photon_finite,fmt);
            throw std::invalid_argument("Choose tree, vertex, ct, double, single or photon");
        }
        const auto x=sew_charged_current(table,fermion,other,field);
        if(piece=="tree") return print(x.tree,fmt);
        if(piece=="vertex") return print(x.vertex,fmt);
        if(piece=="ct") return print(x.counterterm,fmt);
        throw std::invalid_argument("Choose tree, vertex or ct");
    }
    if(field=="gluon") {
        if(part=="box") return print(same_helicity_box().finite,fmt);
        if(part=="beta0") return print(symbolic_gluon_cut(table).beta0,fmt);
        if(part=="split") return print(dipoles::local_formula(dipoles::splitting::gg),fmt);
        throw std::invalid_argument("Specify .box, .beta0 or .split");
    }
    if(field=="real") {
        const auto spin=symbolic_real_pair();
        if(part=="vector") return print(spin.vector,fmt);
        if(part=="axial") return print(spin.axial,fmt);
        if(part=="scalar") return print(spin.scalar,fmt);
        throw std::invalid_argument("Specify .vector, .axial or .scalar");
    }
    const auto split=part.rfind('.');
    if(split!=std::string::npos) {
        const auto insertion=part.substr(0,split),coefficient=part.substr(split+1);
        const auto sep=insertion.find('.');
        const auto line=sep==std::string::npos?sew_open_line(table,field,insertion):
            sew_open_line(table,field,insertion.substr(0,sep),insertion.substr(sep+1));
        if(coefficient=="pole") return print(line.primary.single_pole,fmt);
        if(coefficient=="axial") return print(line.axial.finite,fmt);
        if(coefficient=="momentum") return print(line.momentum.finite,fmt);
        if(coefficient=="axialMomentum") return print(line.axial_momentum.finite,fmt);
        if(coefficient==(line.scalar?"scalar":"vector")) return print(line.primary.finite,fmt);
        throw std::invalid_argument("Unknown open-line coefficient");
    }
    const auto f=sew_fermion(table,field);
    if(part=="mass") return print(f.mass_ct,fmt);
    if(part=="L") return print(f.left,fmt);
    if(part=="R") return print(f.right,fmt);
    if(part=="S") return print(f.scalar,fmt);
    if(part=="ZL") return print(f.left_ct,fmt);
    if(part=="ZR") return print(f.right_ct,fmt);
    throw std::invalid_argument("Specify .L, .R, .S, .mass, .ZL or .ZR for the fermion");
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
