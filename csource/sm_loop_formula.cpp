#include "sm_loop_formula.hpp"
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
#include "sm_quark_leptons.hpp"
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

namespace hepcat::sm_loop {
std::string coefficient::latex() const {
    return compact || expression.leaf_count() > 4096 ? expression.latex_compact() : expression.latex();
}
std::string coefficient::mathematica() const {
    return compact ? expression.mathematica_compact() : expression.mathematica();
}
std::string coefficient::plain_text() const {
    return compact ? expression.plain_text_compact() : expression.plain_text();
}

coefficient sew_coefficient(const model& table, const std::string& what) {
    if (table.is_feynman()) throw std::invalid_argument("Loop coefficients require a constructive model");
    const auto end=what.find('.');
    const auto field=what.substr(0,end);
    const auto part=end==std::string::npos?"":what.substr(end+1);
    if (field=="bosontransfer" || field=="gluontransfer") {
        std::istringstream source(part);
        std::string pair,f,h,kind;
        if (!std::getline(source,pair,'.') || !std::getline(source,f,'.') ||
            !std::getline(source,h,'.') || !std::getline(source,kind) ||
            pair.find('_')==pair.npos || h.size()!=4 ||
            (h[1]!='+' && h[1]!='-') || (h[3]!='+' && h[3]!='-') ||
            (kind!="ew" && kind!="tree" && kind!="qcd"))
            throw std::invalid_argument("Use bosontransfer.A_A.e.x-t-.ew");
        const int i=h[1]=='+'?1:-1,j=h[3]=='+'?1:-1;
        const auto x=[&]() {
            if (field=="bosontransfer") return sew_boson_pair(table,pair,f,h[0],h[2],i,j);
            if (pair.back()<'1' || pair.back()>'3')
                throw std::invalid_argument("Expected one of the gluon transfer color projections");
            const unsigned component=pair.back()-'1';
            pair.pop_back();
            auto terms=sew_gluon_quark(table,pair,f,h[0],h[2],i,j);
            if (component>=terms.size()) throw std::invalid_argument("A single gluon has only color 1");
            return std::move(terms[component]);
        }();
        return {kind=="tree"?x.tree:kind=="ew"?x.ew:x.qcd,true};
    }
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
        return {kind=="tree"?x.tree:kind=="ew"?x.ew:x.qcd,true};
    }
    if (field=="neutrinoboson" || field=="neutrinotransfer") {
        std::istringstream source(part);
        std::string pair,nu,pol,kind;
        if (!std::getline(source,pair,'.') || !std::getline(source,nu,'.') ||
            !std::getline(source,pol,'.') || !std::getline(source,kind) ||
            pol.size()!=2 || (kind!="loop" && kind!="tree"))
            throw std::invalid_argument("Use neutrinoboson.Zh.ne.Lh.loop or neutrinoboson.ZZ.nm.xy.tree");
        auto channel=neutrino_channel::pair;
        if (field=="neutrinotransfer") {
            const auto& f=table.particle(nu);
            const bool anti=f.name!=nu;
            if (anti && f.antiname!=nu) throw std::invalid_argument("Invalid neutrino label");
            channel=anti?neutrino_channel::anti_scattering:neutrino_channel::scattering;
            nu=f.name;
        }
        const auto x=sew_neutrino_boson(table,pair,nu,pol[0],pol[1],channel);
        return {kind=="tree"?x.tree:x.loop,true};
    }
    if (field=="quarkpair" || field=="quarkcurrent" || field=="quarktransfer" || field=="weaktransfer") {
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
        const auto mode=field=="weaktransfer"?quark_channel::weak_transfer:
                        field=="quarktransfer"?quark_channel::transfer:
                        field=="quarkpair"?quark_channel::neutral:quark_channel::charged;
        const auto x=sew_quark_pair(table,beam,q,h,mode);
        const auto& m=kind=="bornEW"?x.electroweak:kind=="bornGG"?x.strong:
                      kind=="ew"?x.ew:kind=="mixed"?x.mixed:x.qcd;
        return {color=="1"?m.singlet:m.octet,true};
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
        return {kind=="born"?x.born:kind=="direct"?x.direct:kind=="exchange"?x.exchange:x.loop,true};
    }
    if (field=="quarkleptons" || field=="neutraltransfer" || field=="semileptonic" || field=="leptonic" || field=="gluonpair" || field=="neutralpair" || field=="exchangepair") {
        std::istringstream source(part);
        std::string beam,q,spins,kind;
        if (!std::getline(source,beam,'.') || !std::getline(source,q,'.') ||
            !std::getline(source,spins,'.') || !std::getline(source,kind) ||
            spins.size()!=4 || spins.find_first_not_of("+-")!=spins.npos ||
            (kind!="loop" && kind!="born" &&
             !((field=="semileptonic" || field=="quarkleptons" || field=="neutraltransfer") && (kind=="ew" || kind=="qcd")) &&
             !(field=="neutralpair" && (kind=="weak" || kind=="photonic")) &&
             !(field=="exchangepair" && (kind=="direct" || kind=="exchange"))))
            throw std::invalid_argument("Use semileptonic.e.t.-+-+.ew, leptonic.e.m.-+-+.loop, gluonpair.e.b.-+-+.loop, neutralpair.ne.t.-+-+.loop or exchangepair.ne.ne.-+-+.loop");
        std::array<int,4> helicity;
        for (int j=0;j<4;++j) helicity[j]=spins[j]=='+'?1:-1;
        if (field=="quarkleptons")
            return {quark_lepton_coefficient(table,beam,q,helicity,kind),true};
        if (field=="neutraltransfer") {
            const auto x=sew_neutral_transfer(table,beam,q,helicity);
            if (kind=="loop") throw std::invalid_argument("Choose born, ew or qcd for neutraltransfer");
            return {kind=="born"?x.born:kind=="qcd"?x.gluon:x.loop,true};
        }
        if (field=="semileptonic") {
            const auto x=sew_semileptonic_current(table,beam,q,helicity);
            return {kind=="born"?x.born:kind=="ew"?x.ew:kind=="qcd"?x.qcd:x.loop,true};
        }
        if (field=="leptonic") {
            const auto x=sew_leptonic_current(table,beam,q,helicity);
            return {kind=="born"?x.born:x.loop,true};
        }
        if (field=="exchangepair") {
            const auto x=sew_exchange_pair(table,beam,q,helicity);
            return {kind=="born"?x.born:kind=="direct"?x.direct:kind=="exchange"?x.exchange:x.loop,true};
        }
        if (field=="neutralpair") {
            const auto x=sew_neutral_pair(table,beam,q,helicity);
            return {kind=="born"?x.born:kind=="weak"?x.weak:kind=="photonic"?x.photonic:x.loop,true};
        }
        const auto x=sew_pair_gluon(table,beam,q,helicity);
        return {kind=="born"?x.born:x.loop,true};
    }
    if (field=="gluoncurrent") {
        const auto dot=part.find('.');
        if (dot==part.npos || part.size()<dot+7 || part[dot+5]!='.')
            throw std::invalid_argument("Use gluoncurrent.gZ.xxty.f");
        const auto x=sew_gluon_current(table,part.substr(0,dot),part.substr(dot+1,4));
        const auto kind=part.substr(dot+6);
        if (kind=="d") return {x.symmetric,true};
        if (kind=="f") return {x.antisymmetric,true};
        if (kind=="box") return {x.box,true};
        if (kind=="joined") return {x.joined,true};
        throw std::invalid_argument("Choose d, f, box or joined");
    }
    if (field=="neutralboson") {
        if (part.size()<11 || part[4]!='.' || part[9]!='.')
            throw std::invalid_argument("Use neutralboson.AAZh.xyLh.loop");
        const auto kind=part.substr(10);
        const auto x=sew_neutral_bosons(table,part.substr(0,4),part.substr(5,4),kind=="expanded");
        if (kind=="cycle") return {x.cycle,true};
        if (kind=="joined") return {x.joined,true};
        if (kind=="loop" || kind=="expanded") return {x.amplitude,true};
        throw std::invalid_argument("Choose cycle, joined, loop or expanded");
    }
    if (field=="neutralelastic") {
        if (part.size()<11 || part[4]!='.' || part[9]!='.')
            throw std::invalid_argument("Use neutralelastic.ZZhh.LLhh.loop");
        const auto kind=part.substr(10);
        const auto x=sew_neutral_elastic(table,part.substr(0,4),part.substr(5,4),kind=="expanded");
        if (kind=="born") return {x.born,true};
        if (kind=="insertion") return {x.insertion,true};
        if (kind=="local") return {x.local,true};
        if (kind=="cycle") return {x.cycle,true};
        if (kind=="joined") return {x.joined,true};
        if (kind=="loop" || kind=="expanded") return {x.loop,true};
        throw std::invalid_argument("Choose born, cycle, joined, insertion, local, loop or expanded");
    }
    if (field=="chargedboson") {
        if (part.find('.')==std::string::npos || part.size()<=part.find('.')+6 ||
            part[part.find('.')+5]!='.')
            throw std::invalid_argument("Use chargedboson.AZW+W-.xLtt.loop");
        const auto cut=part.find('.');
        const auto kind=part.substr(cut+6);
        const auto x=sew_charged_bosons(table,part.substr(0,cut),part.substr(cut+1,4),kind=="expanded");
        if (kind=="born") return {x.born,true};
        if (kind=="insertion") return {x.insertion,true};
        if (kind=="local") return {x.local,true};
        if (kind=="cycle") return {x.cycle,true};
        if (kind=="joined") return {x.joined,true};
        if (kind=="loop" || kind=="expanded") return {x.loop,true};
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
        if (kind=="born") return {x[i].born,true};
        if (kind=="adjoint") return {x[i].adjoint,true};
        if (kind=="quarks") return {x[i].quarks,true};
        if (kind=="local") return {x[i].local,true};
        if (kind=="loop") return {x[i].loop,true};
        throw std::invalid_argument("Choose born, adjoint, quarks, local or loop");
    }
    if (field=="gluonfusion") {
        const auto dot=part.find('.');
        if (dot==part.npos || part.size()<dot+7 || part[dot+5]!='.')
            throw std::invalid_argument("Use gluonfusion.Zh.xyLh.loop");
        const auto x=sew_gluon_fusion(table,part.substr(0,dot),part.substr(dot+1,4));
        const auto kind=part.substr(dot+6);
        if (kind=="box") return {x.box,true};
        if (kind=="higgs") return {x.higgs,true};
        if (kind=="axial") return {x.axial,true};
        if (kind=="loop") return {x.amplitude,true};
        throw std::invalid_argument("Choose box, higgs, axial or loop");
    }
    if (field=="gluonlepton") {
        const auto dot=part.find('.');
        if (dot==part.npos || part.size()!=dot+10 || part.substr(dot+5)!=".loop" ||
            part.substr(dot+1,4).find_first_not_of("+-")!=part.npos)
            throw std::invalid_argument("Use gluonlepton.e.--++.loop");
        std::array<int,4> h{};
        for (int j=0;j<4;++j) h[j]=(part[dot+1+j]=='+'?1:-1)*(j<2?2:1);
        return {gluon_leptons(table,part.substr(0,dot)).amplitude(h),true};
    }
    if (field=="ggg") {
        if (part.find('.')!=3 || part.substr(0,3).find_first_not_of("pm")!=std::string::npos)
            throw std::invalid_argument("Use ggg.ppm.tree or ggg.ppp.loop");
        const auto which=part.substr(4);
        std::array<int,3> h{};
        for (unsigned i=0;i<3;++i) h[i]=part[i]=='p'?1:-1;
        const auto f=gluon_triplet_spinors(sew_gluon_triplet(table),h);
        if (which=="tree") return {f.tree,true};
        if (which=="proper") return {f.proper,true};
        if (which=="shift") return {f.shift,true};
        if (which=="loop") return {f.loop,true};
        throw std::invalid_argument("Choose tree, proper, shift or loop");
    }
    if (field=="staticgluon") {
        const auto dot=part.find('.');
        if (dot==part.npos) throw std::invalid_argument("Use staticgluon.u.F2 or staticgluon.t.loop");
        const auto f=sew_static_gluon(table,part.substr(0,dot));
        const auto which=part.substr(dot+1);
        if (which=="F2") return {f.total,true};
        if (which=="F1") return {f.charge_loop,true};
        if (which=="abelian") return {f.abelian,true};
        if (which=="adjoint") return {f.adjoint,true};
        if (which=="loop") return {static_gluon_spinors(table,f).loop,true};
        if (which=="born") return {static_gluon_spinors(table,f).born,true};
        throw std::invalid_argument("Use F2, F1, abelian, adjoint, loop or born");
    }
    if (field=="static") {
        const auto dot=part.find('.');
        if (dot==part.npos) throw std::invalid_argument("Use static.e.F2 or static.t.loop");
        const auto f=sew_static_moment(table,part.substr(0,dot));
        const auto which=part.substr(dot+1);
        if (which=="F2") return {f.total,true};
        if (which=="charge") return {f.charge_loop,true};
        if (which=="vertex") return {f.charge_vertex,true};
        if (which=="ct") return {f.charge_counterterm,true};
        if (which=="loop") return {static_spinors(table,f).loop,true};
        if (which=="born") return {static_spinors(table,f).born,true};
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
        return {*x.zero,true};
    }
    if (field=="radiative") {
        const auto dot=part.find('.');
        const radiative_higgs f(table,part.substr(0,dot));
        if (dot==part.npos) return {f.coefficient(),true};
        std::istringstream source(part.substr(dot+1));
        int i=0,j=0;
        if (!(source>>i) || source.get()!='.' || !(source>>j) || source.peek()!=EOF)
            throw std::invalid_argument("Use radiative.za.2.2 or radiative.za");
        return {f.amplitude(i,j),true};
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
        return {name=="born"?y.born:name=="ew"?y.ew:y.qcd,true};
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
        return {name=="born"?y.born:name=="ew"?y.ew:y.qcd,true};
    }
    if (field=="decay") {
        std::istringstream source(part);
        std::string parent,first,second;
        if (!std::getline(source,parent,'.') || !std::getline(source,first,'.') ||
            !std::getline(source,second) || second.find('.')!=second.npos)
            throw std::invalid_argument("Use decay.Z.ne.loop or decay.h.ne.Ne");
        if (parent=="Z" && (second=="born" || second=="vertex" || second=="shift" || second=="loop")) {
            const auto f=sew_neutral_decay(table,first);
            return {second=="born"?f.born:second=="loop"?f.loop:
                           second=="shift"?f.shift:f.vertex,true};
        }
        const auto selection=select_decay(table,parent,first,second);
        if (selection.zero) return {*selection.zero,false};
        throw std::invalid_argument("Spin and exchange allow the decay. Specify an amplitude.");
    }
    if (field=="two") return {two_point_formula(table,part),true};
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
            if (piece=="born") return {v.born,true};
            if (piece=="loop") return {v.loop,true};
            if (piece=="boxes") return {v.boxes,true};
            for (auto [name,part]:{std::pair{"one",&v.one},{"two",&v.two},
                    {"three",&v.three},{"contact",&v.contact}}) {
                if (piece==name) return {part->full,true};
                if (piece==std::string(name)+"_dual") return {part->projected,true};
            }
            throw std::invalid_argument("Choose born, loop, boxes, one, two, three or contact");
        }
        if (field=="wwoutgoing") {
            const auto v=sew_ww_outgoing(table,beam,h);
            if (piece=="born") return {v.born,false};
            if (piece=="loop") return {v.loop,false};
            for (auto [name,part]:{std::pair{"photon",&v.photon},{"weak",&v.weak},
                    {"mixed",&v.mixed},{"pair",&v.pair},{"single",&v.single}}) {
                if (piece==name) return {part->full,false};
                if (piece==std::string(name)+"_dual") return {part->projected,false};
            }
            throw std::invalid_argument("Choose born, loop, photon, weak, mixed, pair or single");
        }
        if (field=="wwneutral") {
            const auto v=sew_ww_neutral(table,beam,h);
            if (piece=="born") return {v.born,false};
            if (piece=="exchange") return {v.exchange,false};
            if (piece=="bosonic") return {v.bosonic,false};
            if (piece=="external") return {v.external,false};
            if (piece=="loop") return {v.loop,false};
            for (auto [name,part]:{std::pair{"fermion",&v.fermion},{"boson",&v.boson},{"photon",&v.photon}}) {
                if (piece==name) return {part->full,false};
                if (piece==std::string(name)+"_dual") return {part->projected,false};
            }
            throw std::invalid_argument("Choose born, exchange, bosonic, external, loop or a neutral vertex product");
        }
        if (field=="wwcurrent") {
            const auto v=sew_ww_current(table,beam,h);
            if (piece=="born") return {v.born,false};
            if (piece=="exchange") return {v.exchange,false};
            if (piece=="shifts") return {v.shifts,false};
            if (piece=="loop") return {v.loop,false};
            const auto channel = piece.substr(0, piece.find('_'));
            const auto* sector = channel=="fermion" ? &v.fermion : channel=="charged" ? &v.charged :
                                 channel=="neutral" ? &v.neutral : channel=="scalar" ? &v.scalar :
                                 channel=="photon" ? &v.photon : channel=="partner" ? &v.partner : nullptr;
            if (sector && piece==channel) return {sector->full,false};
            if (sector && piece==channel+"_dual") return {sector->projected,false};
            throw std::invalid_argument("Choose born, exchange, shifts, loop or a charged-current product");
        }
        const auto w=sew_ww_closed(table,beam,h);
        if (piece=="born") return {w.born,false};
        if (piece=="triangles") return {w.triangles,false};
        if (piece=="shifts") return {w.shifts,false};
        if (piece=="loop") return {w.loop,false};
        throw std::invalid_argument("Choose born, triangles, shifts or loop");
    }
    if (field=="radiation" || field=="masslessBeam") {
        std::istringstream source(part);
        std::string beam,final,piece;
        if (!std::getline(source,beam,'.') || !std::getline(source,final,'.') ||
            !std::getline(source,piece,'.') || !source.eof())
            throw std::invalid_argument("Use radiation.e.t.interference");
        auto show=[&](const auto& x) -> coefficient {
            if (piece=="total") return {x.total,false};
            if (piece=="initial") return {x.initial,false};
            if (piece=="final") return {x.final,false};
            if (piece=="interference") return {x.interference,false};
            throw std::invalid_argument("Choose initial, final, interference or total");
        };
        if (field=="masslessBeam") return show(sew_pair_photon(sew_massive_pair(table,beam,final),table));
        const auto x=sew_two_mass_photon(table,beam,final);
        if (piece=="born") return {x.born,false};
        if (piece=="pole") return {x.soft_pole,false};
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
            if (piece=="born" || piece=="tree") return {x.born,false};
            if (piece=="photonic") return {x.photonic,false};
            if (piece=="weak") return {x.weak,false};
            if (piece=="loop") return {x.loop,false};
            throw std::invalid_argument("Choose tree, photonic, weak or loop");
        }
        if (field=="weakpair") {
            const auto x=sew_pair_weak(table,beam,final,h);
            if (piece=="born" || piece=="tree") return {x.born,false};
            if (piece=="bosonic") return {x.bosonic,false};
            if (piece=="external") return {x.external,false};
            if (piece=="boxes") return {x.boxes,false};
            if (piece=="fermion_vertex") return {x.fermion_vertex,false};
            if (piece=="boson_vertex") return {x.boson_vertex,false};
            if (piece=="closed") return {x.closed,false};
            if (piece=="loop") return {x.loop,false};
            throw std::invalid_argument("Choose born, bosonic, external, boxes, fermion_vertex, boson_vertex, closed or loop");
        }
        if (field=="bosonvertex") {
            const auto x=sew_pair_boson_vertices(table,beam,final,h);
            if (piece=="tree") return {x.born,false};
            if (piece=="incident") return {x.incident.total,false};
            if (piece=="outgoing") return {x.outgoing.total,false};
            if (piece=="neutral") return {x.neutral.total,false};
            if (piece=="charged") return {x.charged.total,false};
            if (piece=="projected") return {x.loop.projected,false};
            if (piece=="rational") return {x.loop.rational,false};
            if (piece=="continued") return {x.loop.continued,false};
            if (piece=="total") return {x.loop.total,false};
            throw std::invalid_argument("Choose tree, incident, outgoing, neutral, charged, projected, total, rational or continued");
        }
        if (field=="vertex") {
            const auto x=sew_pair_weak_vertices(table,beam,final,h);
            if (piece=="tree") return {x.born,false};
            if (piece=="incident") return {x.incident.total,false};
            if (piece=="outgoing") return {x.outgoing.total,false};
            if (piece=="neutral") return {x.neutral.total,false};
            if (piece=="charged") return {x.charged.total,false};
            if (piece=="projected") return {x.loop.projected,false};
            if (piece=="rational") return {x.loop.rational,false};
            if (piece=="continued") return {x.loop.continued,false};
            if (piece=="first") return {x.loop.first,false};
            if (piece=="second") return {x.loop.second,false};
            if (piece=="both") return {x.loop.both,false};
            if (piece=="total") return {x.loop.total,false};
            throw std::invalid_argument("Choose tree, incident, outgoing, neutral, charged, projected, first, second, both, total, rational or continued");
        }
        if (field=="weak") {
            const auto x=sew_pair_weak_products(table,beam,final,h);
            if (piece=="tree") return {x.born,false};
            if (piece=="neutral") return {x.neutral.total,false};
            if (piece=="charged") return {x.charged.total,false};
            if (piece=="four") return {x.loop.four,false};
            if (piece=="upper") return {x.loop.upper,false};
            if (piece=="lower") return {x.loop.lower,false};
            if (piece=="both") return {x.loop.both,false};
            if (piece=="total") return {x.loop.total,false};
            throw std::invalid_argument("Choose tree, neutral, charged, four, upper, lower, both or total");
        }
        if (field=="weakbox") {
            const auto x=sew_pair_weak_boxes(table,beam,final,h);
            if (piece=="tree") return {x.born,false};
            if (piece=="neutral") return {x.neutral,false};
            if (piece=="charged") return {x.charged,false};
            if (piece=="loop") return {x.loop,false};
            throw std::invalid_argument("Choose tree, neutral, charged or loop");
        }
        if (field=="closed") {
            const auto x=sew_pair_closed(table,beam,final,h);
            if (piece=="tree") return {x.born,false};
            if (piece=="photon") return {x.photon,false};
            if (piece=="mixing") return {x.mixing,false};
            if (piece=="weak") return {x.weak,false};
            if (piece=="longitudinal") return {x.longitudinal,false};
            if (piece=="higgs") return {x.higgs,false};
            if (piece=="loop") return {x.loop,false};
            throw std::invalid_argument("Choose tree, photon, mixing, weak, longitudinal, higgs or loop");
        }
        if (field=="photonic") {
            const auto x=sew_pair_virtual(table,beam,final,h);
            if (piece=="tree") return {x.born,false};
            if (piece=="initial") return {x.initial,false};
            if (piece=="final") return {x.final,false};
            if (piece=="boxes") return {x.interference,false};
            if (piece=="loop") return {x.loop,false};
            throw std::invalid_argument("Choose tree, initial, final, boxes or loop");
        }
        const auto f=sew_massive_pair(table,beam,final);
        const auto x=massive_pair_helicity(f,table,h);
        if (piece=="tree") return {x.tree,false};
        if (piece=="vertices") return {x.vertices,false};
        if (piece=="exchange") return {x.exchange,false};
        if (piece=="boxes") return {x.boxes,false};
        if (piece=="loop") return {x.loop,false};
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
            if(piece=="born") return {r.born,false};
            if(piece=="double") return {r.double_pole,false};
            if(piece=="single") return {r.single_pole,false};
            if(piece=="real") return {r.finite,false};
            throw std::invalid_argument("Choose born, double, single or real");
        }
        const std::array<std::string,6> labels{"LL","LR","RL","RR","XLR","XRL"};
        const auto it=std::find(labels.begin(),labels.end(),spin);
        if(it==labels.end()) throw std::invalid_argument("Choose LL, LR, RL, RR, XLR or XRL");
        const auto& x=f.channels[it-labels.begin()];
        if(piece=="tree") return {x.tree_amplitude(),false};
        if(piece=="loop") return {x.loop_amplitude(),false};
        if(piece=="spinor") return {x.spinor,false};
        if(piece=="vertices") return {x.vertices,false};
        if(piece=="exchange") return {x.exchange,false};
        if(piece=="boxes") return {x.boxes,false};
        if(piece=="double") return {x.photon_double,false};
        if(piece=="single") return {x.photon_single,false};
        if(piece=="photon") return {x.photon_finite,false};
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
            auto emit=[&](const auto& x) -> coefficient {
                if(name=="born") return {x.born,false};
                if(name=="square") return {x.square,false};
                if(name=="single") return {x.real.single_density,false};
                if(name=="soft") return {x.real.soft_density,false};
                if(name=="remainder") return {x.real.remainder_density,false};
                throw std::invalid_argument("Choose born, square, single, soft or remainder");
            };
            if(f!=g) return emit(sew_charged_photon(table,f,g,boson,projection=="crossed"));
            if(projection=="crossed") throw std::invalid_argument("Only charged crossings are supported");
            return emit(sew_massive_photon(table,f,boson));
        }
        const auto x=sew_massive_current(table,f,g,boson);
        if(projection=="photon" && x.photon) {
            if(name=="single") return {x.photon->single_pole,false};
            if(name=="finite") return {x.photon->finite,false};
            throw std::invalid_argument("Choose single or finite");
        }
        if(projection!="L" && projection!="R")
            throw std::invalid_argument("Choose L, R, decay, crossed or a diagonal photon");
        const auto& end=projection=="L"?x.left:x.right;
        if(name=="tree") return {end.tree,false};
        if(name=="vertex") return {end.vertex,false};
        if(name=="momentum") return {end.momentum,false};
        if(name=="ct") return {end.counterterm,false};
        throw std::invalid_argument("Choose tree, vertex, momentum or ct");
    }
    if (field=="AWW" && part.find('.')==std::string::npos) {
        const auto f=sew_static_vector(table);
        if (part=="f1") return {f.f1,true};
        if (part=="f2") return {f.f2,true};
        if (part=="f3") return {f.f3,true};
        if (part=="dipole") return {f.dipole,true};
        if (part=="quadrupole") return {f.quadrupole,true};
        throw std::invalid_argument("Choose f1, f2, f3, dipole or quadrupole");
    }
    if (field=="ZWW" || field=="AWW") {
        std::istringstream source(part);
        std::string spin,kind;
        if (!std::getline(source,spin,'.') || !std::getline(source,kind))
            throw std::invalid_argument("Use ZWW.zLL.loop or AWW.txx.proper");
        const auto f=field=="ZWW"?sew_vector_triplet(table,spin):sew_photon_triplet(table,spin);
        if (kind=="tree") return {f.tree,true};
        if (kind=="proper") return {f.proper,true};
        if (kind=="ct") return {f.shift,true};
        if (kind=="loop") return {f.loop,true};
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
        if (kind=="tree") return {f.tree,true};
        if (kind=="proper") return {f.proper,true};
        if (kind=="ct") return {f.shift,true};
        if (kind=="loop") return {f.loop,true};
        throw std::invalid_argument("Choose tree, proper, ct or loop");
    }
    if(field=="hhh" || field=="hhhh") {
        const higgs_formula f(table,unsigned(field.size()));
        if(part=="ct") return {f.counterterm(),false};
        if(part=="tree") return {f.tree(),false};
        if(part=="bare") return {f.bare(),false};
        if(part=="loop") return {f.renormalized(),false};
        if(part.empty()) throw std::invalid_argument("Specify .tree, .bare, .ct, .loop or a circulating particle");
        return {f.contribution(part),false};
    }
    if(field=="hAA") {
        const boson_formula f(table,{"h","A.+","A.+"},ew_sector::full,part);
        return {f.finite(),false};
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
        if(name=="square") return {x.square,false};
        if(name=="double") return {x.double_pole,false};
        if(name=="single") return {x.single_pole,false};
        if(name=="finite") return {x.finite,false};
        throw std::invalid_argument("Choose square, double, single or finite");
    }
    if(field=="jets") {
        const auto x=symbolic_three_jet();
        if(part=="tree") return {x.tree,false};
        if(part=="open") return {x.finite_open,false};
        if(part=="axial") return {x.finite_axial,false};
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
        if(piece=="ii") return {local_formula(topology::initial_initial,split),false};
        if(piece=="if") return {local_formula(topology::initial_final,split),false};
        const auto k=pdf_formula(split);
        if(piece=="regular") return {k.splitting.regular,false};
        if(piece=="plus") return {k.splitting.plus,false};
        if(piece=="delta") return {k.splitting.delta,false};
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
            if(piece=="tree") return {x.tree,false};
            if(piece=="vertex") return {x.vertex,false};
            if(piece=="ct") return {x.counterterm,false};
            if(piece=="double") return {x.photon_double,false};
            if(piece=="single") return {x.photon_single,false};
            if(piece=="photon") return {x.photon_finite,false};
            throw std::invalid_argument("Choose tree, vertex, ct, double, single or photon");
        }
        const auto x=sew_charged_current(table,fermion,other,field);
        if(piece=="tree") return {x.tree,false};
        if(piece=="vertex") return {x.vertex,false};
        if(piece=="ct") return {x.counterterm,false};
        throw std::invalid_argument("Choose tree, vertex or ct");
    }
    if(field=="gluon") {
        if(part=="box") return {same_helicity_box().finite,false};
        if(part=="beta0") return {symbolic_gluon_cut(table).beta0,false};
        if(part=="split") return {dipoles::local_formula(dipoles::splitting::gg),false};
        throw std::invalid_argument("Specify .box, .beta0 or .split");
    }
    if(field=="real") {
        const auto spin=symbolic_real_pair();
        if(part=="vector") return {spin.vector,false};
        if(part=="axial") return {spin.axial,false};
        if(part=="scalar") return {spin.scalar,false};
        throw std::invalid_argument("Specify .vector, .axial or .scalar");
    }
    const auto split=part.rfind('.');
    if(split!=std::string::npos) {
        const auto insertion=part.substr(0,split),coefficient=part.substr(split+1);
        const auto sep=insertion.find('.');
        const auto line=sep==std::string::npos?sew_open_line(table,field,insertion):
            sew_open_line(table,field,insertion.substr(0,sep),insertion.substr(sep+1));
        if(coefficient=="pole") return {line.primary.single_pole,false};
        if(coefficient=="axial") return {line.axial.finite,false};
        if(coefficient=="momentum") return {line.momentum.finite,false};
        if(coefficient=="axialMomentum") return {line.axial_momentum.finite,false};
        if(coefficient==(line.scalar?"scalar":"vector")) return {line.primary.finite,false};
        throw std::invalid_argument("Unknown open-line coefficient");
    }
    const auto f=sew_fermion(table,field);
    if(part=="mass") return {f.mass_ct,false};
    if(part=="L") return {f.left,false};
    if(part=="R") return {f.right,false};
    if(part=="S") return {f.scalar,false};
    if(part=="ZL") return {f.left_ct,false};
    if(part=="ZR") return {f.right_ct,false};
    throw std::invalid_argument("Specify .L, .R, .S, .mass, .ZL or .ZR for the fermion");
}
} // namespace hepcat::sm_loop
