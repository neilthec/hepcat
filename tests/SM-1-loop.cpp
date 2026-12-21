// From the repository root
// cmake -S csource -B tests/results/higgs -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
// cmake --build tests/results/higgs --target hepcat-sm-loop test_higgs_two_photons -j2
// tests/results/higgs/hepcat-sm-loop models
// ctest --test-dir tests/results/higgs -R '^higgs_two_photons$' --output-on-failure
//
// Supply only the models directory for the original top and W calculation.
// Append cycles h A.+ A.- to enumerate a process in all-incoming order.
// Add --list after cycles to print each signed tree product and its links.
// Append qcd for inclusive bottom and top widths and the four-gluon square.
// Append currents for virtual electroweak terms and inclusive W and Z widths.
// Append four for 17 scattering examples and five inclusive cross sections.
// Add -DHEPCAT_SM_PAIR=ON -DCOLLIER_ROOT=/path/to/collier for the pairs example.
// For bare vertices with one or two massive internal bosons, use
// pairs --weak-vertices or pairs --boson-vertices, respectively.
// Append pairs for the model-mass calculation or pairs --benchmark for
// the separate massless-beam MadLoop comparison. To generate SPINAS use
// pairs --spinas DIR (model masses) or pairs --spinas-massless DIR.
// Use ww for the closed fermion contribution to W pair production.
// Use ww --full for the renormalized virtual correction, including its IR pole.
// Use ww --outgoing for the proper bosonic vertices at the W end.
// Use ww --neutral for the incoming neutral vertices, insertions and shifts.
// Use ww --current for the open charged-current contribution including its poles.
// Use ww --spinas DIR for the linked SPINAS project with both contributions.
// Use pairs --ew-rate for the integrated electroweak calculation with one photon.
// tests/results/higgs/hepcat-sm-loop models pairs --ew-rate
// Use pairs --weak for the combined virtual weak correction, including
// closed fermion loops. Evaluate e E -> t T, b B and m M at fixed angle.
// tests/results/higgs/hepcat-sm-loop models pairs --weak
// Use pairs --weak-products to include both cancellations and report the UV pole.
// Use pairs --weak-boxes with HEPCAT_SM_PAIR to inspect the massive
// weak four-link interference separately, before lower-link corrections.
// Use pairs --closed for the closed-fermion contribution and the partial
// sum with the photonic result when HEPCAT_SM_PAIR is enabled.
// Append massive for Z and h decays to bottom quarks and for top decay.
// Append static-vector --spinas DIR for the W electromagnetic moments.
// Append vector-triplet --spinas DIR for the Z W- W+ vertex.
// Append scalar-vectors --spinas DIR for the hZZ and hWW vertices.
// Append four-higgs --spinas DIR for physical hh scattering.
// Append cubic-scalar --spinas DIR for the on-shell Higgs self-coupling.
// Append closed-pairs --spinas DIR for the analytic h and Z top vertices.
// Append quark-pair u c --spinas DIR or quark-current u t --spinas DIR.
// Append elastic-pair --spinas DIR for elastic charged-lepton scattering.
// Append semileptonic-current --spinas DIR for both charges and massive quark doublets.
// Append leptonic-current --spinas DIR for distinct neutrino and antilepton doublets.
// Append exchange-pair --spinas DIR for neutrinos and their charged partners.
// Append neutral-pair --spinas DIR for neutrino pairs into a distinct species.
// Append pair-gluon --spinas DIR for virtual QCD with colorless beams.
// Append gluon-current --spinas DIR for gA, gZ and gh in the final state.
// Append neutral-boson --spinas DIR for twelve induced neutral channels.
// Append neutral-elastic --spinas DIR for two ZZ scattering channels.
// Append charged-boson --spinas DIR for seven W pair production channels.
// Append four-gluon --spinas DIR for four-gluon scattering.
// Append gluon-fusion --spinas DIR for the seven colorless boson pairs.
// Append gluon-lepton --spinas DIR for gg to charged or neutral lepton pairs.
// Append three-gluon --spinas DIR for both null branches of the gluon vertex.
// Append static-gluon --spinas DIR for massive quark color currents at k^2=0.
// Append static-moments --spinas DIR for the charged electromagnetic vertices.
// Append cubic-zeros --spinas DIR for exact spin and color exclusions.
// Append radiative-higgs --spinas DIR for h -> AA, GG and ZA.
// Append charged-decays --spinas DIR for decays with massive fermion ends.
// Append neutral-decays --spinas DIR for Z decays to neutrinos and the five spin exclusions.
// Append two --spinas DIR for all model-1 two-point products and symbolic formulas.
// Append ew for the two-point calculation and its on-shell counterterms.
// For summed squared amplitudes and widths, append aa, gg or za and optionally
// mh mw mz vev alpha alpha_s mt mb mc ms mu md me mmu mtau (masses in GeV).
// Zero fermion masses remove the corresponding terms. Internal widths vanish.
#include "higgs_decay.hpp"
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
#include "higgs_top.hpp"
#include "higgs_vector.hpp"
#include "loop_sewing.hpp"
#include "model.hpp"
#include "sm_ew.hpp"
#include "sm_ew_current.hpp"
#include "sm_four_fermion.hpp"
#include "sm_charged_pair.hpp"
#include "sm_pair_spinas.hpp"
#include "sm_ww_spinas.hpp"
#include "sm_two_point_spinas.hpp"
#include "sm_neutral_decay_spinas.hpp"
#include "sm_scalar_vectors.hpp"
#include "sm_four_higgs_spinas.hpp"
#include "sm_cubic_scalar_spinas.hpp"
#include "sm_closed_pair_spinas.hpp"
#include "sm_decay_current_spinas.hpp"
#include "sm_ww_closed.hpp"
#include "sm_ww_neutral.hpp"
#include "sm_ww_outgoing.hpp"
#include "sm_ww_virtual.hpp"
#include "sm_pair_radiation.hpp"
#include "sm_pair_virtual.hpp"
#include "sm_pair_closed.hpp"
#include "sm_pair_weak_box.hpp"
#include "sm_pair_weak_vertex.hpp"
#include "sm_pair_boson_vertex.hpp"
#include "sm_pair_weak.hpp"
#include "sm_pair_nlo.hpp"
#include <algorithm>
#include "sm_massive_current.hpp"
#include "sm_open_line.hpp"
#include "sm_gluon_loop.hpp"

#include <array>
#include <cmath>
#include <map>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace {
void inventory(const hepcat::model& sm, int argc, char** argv) {
    using namespace hepcat::loop_sewing;
    options opt;
    bool list=false;
    species legs;
    for (int i=3; i<argc; ++i) {
        const std::string arg=argv[i];
        if (arg=="--list") list=true;
        else if (arg=="--proper") opt.proper_only=true;
        else if (arg=="--external") opt.amputate_external=false;
        else if (arg=="--one-point") opt.include_one_point_insertions=true;
        else legs.push_back(arg);
    }
    if (legs.empty()) throw std::invalid_argument("Supply external particles after cycles");
    std::cout<<"All incoming";
    for (const auto& field:legs) std::cout<<' '<<field;
    std::cout<<"\nLoop configurations before spin and color contractions\n";

    // The .+ member of an internal polarization pair denotes the whole
    // species. Keep helicity suffixes on the actual external states.
    auto internal=[&](const std::string& field) {
        const auto& f=sm.particle(field);
        if (f.spin2==2 && f.mass=="0" && field.size()>2 && field.substr(field.size()-2)==".+")
            return field.substr(0,field.size()-2);
        return field;
    };
    auto print_current=[&](const current* branch) {
        std::cout<<' '<<(branch->terms.empty()?branch->field:internal(branch->field))<<'(';
        bool comma=false;
        for (unsigned i=0; i<legs.size(); ++i) {
            if (branch->leaves & (mask{1}<<i)) {
                if (comma) std::cout<<',';
                std::cout<<i+1;
                comma=true;
            }
        }
        std::cout<<')';
    };
    std::map<std::size_t,std::array<mpz_class,3>> bins;
    planner(sm).for_each_configuration(legs,[&](const configuration& term) {
        const auto& loop=term.loop;
        auto& bin=bins[loop.corners.size()];
        ++bin[0];
        if (loop.symmetry_divisor==2) ++bin[1];
        if (loop.closed_fermion) ++bin[2];
        if (list) {
            std::cout<<(term.sign()<0 ? "-1" : "+1");
            if (loop.symmetry_divisor==2) std::cout<<"/2";
            std::cout<<"  "<<internal(loop.corners.back().next);
            for (const auto& c:loop.corners) {
                std::cout<<" [";
                for (const auto* arm:c.attachment.children) print_current(arm);
                std::cout<<" ] -> "<<internal(c.next);
            }
            std::cout<<'\n';
            for (const auto& [root,product]:term.branches) {
                std::cout<<"   ";
                print_current(root);
                std::cout<<" <-";
                for (const auto* arm:product->children) print_current(arm);
                std::cout<<'\n';
            }
        }
        return true;
    },opt);
    std::cout<<"Links     Configurations     Half weight     Closed fermion loop\n";
    mpz_class total=0;
    for (const auto& [length,b]:bins) {
        std::cout<<std::setw(5)<<length<<std::setw(19)<<b[0]<<std::setw(16)<<b[1]
                 <<std::setw(24)<<b[2]<<'\n';
        total+=b[0];
    }
    std::cout<<"Total  "<<total<<'\n';
}

void two_points(const hepcat::model& sm) {
    using namespace hepcat::sm_loop;
    const electroweak ew(sm);
    const auto& p=ew.inputs();
    const auto d=ew.on_shell();
    std::cout<<"Sewn electroweak two-point products, on-shell subtractions\n"
             <<"MW = "<<p.mw<<", MZ = "<<p.mz<<", Mh = "<<p.mh
             <<", scale = "<<p.scale<<" GeV. Inverse alpha = "<<1/p.alpha<<".\n"
             <<std::left<<std::setw(21)<<"Counterterm"<<std::right
             <<std::setw(18)<<"UV pole"<<std::setw(18)<<"IR pole"
             <<std::setw(18)<<"Finite part"<<'\n'<<std::setprecision(10);
    auto show=[](const char* label,ew_term a) {
        std::cout<<std::left<<std::setw(21)<<label<<std::right<<std::setw(18)<<(a.uv+0.L)
                 <<std::setw(18)<<(a.ir+0.L)<<std::setw(18)<<a.finite.real()<<'\n';
    };
    show("t (GeV^3)",d.tadpole);
    show("MW^2 (GeV^2)",d.mw2); show("MZ^2 (GeV^2)",d.mz2); show("Mh^2 (GeV^2)",d.mh2);
    show("Z_AA",d.aa); show("Z_AZ",d.az); show("Z_ZA",d.za);
    show("Z_ZZ",d.zz); show("Z_WW",d.ww); show("Z_hh",d.hh);
    show("e (relative)",d.charge); show("sin W (relative)",d.sine);
    show("cos W (relative)",d.cosine); show("v (relative)",d.vev);
    show("g (relative)",d.weak); show("g' (relative)",d.isospin_y);
    show("lambda (relative)",d.quartic);
}

void qcd_examples(const hepcat::model& sm) {
    using namespace hepcat::sm_loop;
    auto in=model_ew_inputs(sm);
    const auto alpha_s=model_alpha_s(sm);
    auto report=[](const char* name,const pair_rate& p) {
        std::cout<<"\n"<<name<<"\n  Born width      "<<p.born_width<<" GeV"
                 <<"\n  Inclusive width "<<p.width<<" GeV"
                 <<"\n  Ratio           "<<p.width/p.born_width
                 <<"\n  Virtual "<<p.virtual_finite<<"   Soft "<<p.soft_finite
                 <<"   Real minus soft "<<p.real_remainder<<'\n';
    };
    std::cout<<std::setprecision(10)
             <<"QCD corrections at fixed alpha_s = "<<alpha_s<<" with pole masses\n"
             <<"Scale = parent mass. Finite coefficients multiply C_F alpha_s/(2 pi).\n";
    in.scale=in.mh;
    report("h -> b B (+ gluon)",inclusive_pair(sew_open_line(sm,"b","h"),sm,in.mh*in.mh,in,alpha_s));
    in.scale=in.mz;
    report("Z -> b B (+ gluon)",inclusive_pair(sew_open_line(sm,"b","Z"),sm,in.mz*in.mz,in,alpha_s));
    in.scale=in.masses[0];
    const auto current=sew_open_line(sm,"b","t","W+");
    report("t -> b W+ (+ gluon)",inclusive_transition(current,sm,in.mw*in.mw,true,in,alpha_s));
    const auto g=sew_gluon_scattering(sm,6);
    std::cout<<"\nFour positive-helicity gluons, all incoming, six massless quarks\n"
             <<"  Color-summed one-loop square "<<g.square(alpha_s)<<"\n";
}

void weak_currents(const hepcat::model& sm) {
    using namespace hepcat::sm_loop;
    ew_inputs in; // Explicit MadLoop benchmark inputs with massless light flavors.
    in.masses.fill(0);
    in.masses[0]=173;
    in.mw=80.419L;
    std::cout<<"Electroweak decay to massless fermions. Born and virtual terms in GeV^2\n"
             <<"MZ = mu = "<<in.mz<<", MW = "<<in.mw<<", MH = "<<in.mh
             <<", mt = "<<in.masses[0]<<", 1/alpha = "<<1/in.alpha<<"\n"
             <<"Virtual columns exclude real photons. Inclusive widths include real photons.\n\n"
             <<std::left<<std::setw(16)<<"Decay"<<std::right;
    for (auto label:{"Born","1/eps^2","1/eps","Finite","|UV| (ampl.)","Width (GeV)"})
        std::cout<<std::setw(17)<<label;
    std::cout<<'\n'<<std::setprecision(9);
    auto row=[](const std::string& label,const auto& x,long double uv) {
        std::cout<<std::left<<std::setw(16)<<label<<std::right;
        for (auto y:{x.born,x.double_pole,x.single_pole,x.finite,uv,x.inclusive_width}) std::cout<<std::setw(17)<<y;
        std::cout<<'\n';
    };
    for (const auto& field:{"ne","e","u","d","b"}) {
        const auto f=sew_neutral_current(sm,field);
        const auto x=evaluate_neutral_current(f,sm,in);
        row("Z -> "+f.field+" "+sm.particle(field).antiname,x,
            std::max(std::abs(x.left.weak.uv),std::abs(x.right.weak.uv)));
    }
    for (const auto& f:{sew_charged_current(sm,"ne","e","W-"),sew_charged_current(sm,"u","d","W-")}) {
        const auto x=evaluate_charged_current(f,sm,in);
        row("W+ -> "+f.field+" "+sm.particle(f.partner).antiname,x,std::abs(x.left.uv));
    }
}

void massive_currents(const hepcat::model& sm) {
    using namespace hepcat::sm_loop;
    ew_inputs in; // Explicit MadLoop benchmark inputs with massless light flavors.
    in.masses.fill(0);
    in.masses[0]=173;
    in.masses[1]=4.7L;
    in.mw=80.419L;
    // The reference subtracts the light charged flavors, including b, at MZ.
    const massive_current_options options{{"b"}};
    std::cout<<"Electroweak decays with massive fermions and one inclusive photon\n"
             <<"mu = MZ = "<<in.mz<<", MW = "<<in.mw<<", MH = "<<in.mh
             <<", mt = "<<in.masses[0]<<", mb = "<<in.masses[1]<<" GeV\n"
             <<"1/alpha = "<<1/in.alpha<<", diagonal mixing, no QCD correction\n"
             <<"Born and loop interferences in GeV^2. Inclusive widths in GeV.\n\n"
             <<std::left<<std::setw(16)<<"Decay"<<std::right;
    for (auto name:{"Born","Virtual pole","Virtual finite","Real finite","Net pole","Width"})
        std::cout<<std::setw(17)<<name;
    std::cout<<'\n'<<std::setprecision(9);
    auto decay=[&](const char* label,const massive_current_formula& f) {
        const auto x=evaluate_massive_current(f,sm,in,options);
        std::cout<<std::left<<std::setw(16)<<label<<std::right;
        for (auto y:{x.born,x.single_pole,x.finite,x.real.finite,
                     x.single_pole+x.real.single_pole,x.inclusive_width})
            std::cout<<std::setw(17)<<y;
        std::cout<<'\n';
    };
    decay("Z -> b B",sew_massive_current(sm,"b","Z"));
    decay("h -> b B",sew_massive_current(sm,"b","h"));
    decay("t -> b W+",sew_massive_current(sm,"b","t","W+"));
}

#ifdef HEPCAT_SM_PAIR
void massive_pairs(const hepcat::model& sm) {
    using namespace hepcat::sm_loop;
    ew_inputs in; // Explicit MadLoop benchmark inputs with massless light flavors.
    in.masses.fill(0);
    in.masses[0]=173;
    in.mw=80.419L;
    constexpr long double s=500*500, z=.3L;
    std::cout<<"MadLoop comparison with massless incident leptons at 500 GeV\n"
             <<"Zero widths, mt = 173 GeV, mu = MZ. The bottom is massive only in the b B channel.\n"
             <<"\n"<<std::flush;
    bool header=true;
    for (auto beam:{"ne","e"}) {
        for (auto field:{"t","b"}) {
            const bool charged=std::string(beam)=="e",bottom=std::string(field)=="b";
            if (charged && bottom) continue;
            in.masses[1]=bottom?4.7L:0;
            massive_current_options opt;
            if (bottom) opt.charge_at_mz={"b"};
            auto f=sew_massive_pair(sm,beam,field);
            auto x=evaluate_massive_pair(f,sm,s,z,in,opt);
            if (header) {
                std::cout<<"Virtual interference at cos(theta) = 0.3, physical spin averages\n\n"
                         <<std::left<<std::setw(18)<<"Channel"<<std::right;
                for(auto text:{"Born","Double pole","Single pole","Finite","Max |UV|"})
                    std::cout<<std::setw(17)<<text;
                std::cout<<'\n'<<std::setprecision(8);
                header=false;
            }
            long double uv=0;
            for(const auto& y:x.channels) uv=std::max(uv,std::abs(y.coefficient.uv));
            std::cout<<std::left<<std::setw(18)<<(charged?"e E -> t T":bottom?"ne Ne -> b B":"ne Ne -> t T")
                     <<std::right;
            for (auto y:{x.born,x.double_pole,x.single_pole,x.finite})
                std::cout<<std::setw(17)<<y*(charged?.25L:1.L);
            std::cout<<std::setw(17)<<uv<<'\n';
        }
    }
    std::cout<<"\nInclusive neutrino rates in pb. All final photons included. No QCD.\n"
             <<std::left<<std::setw(18)<<"Channel"<<std::right;
    for(auto text:{"Born","Virtual","Real","Inclusive","Net pole/Born"})
        std::cout<<std::setw(17)<<text;
    std::cout<<'\n';
    for (auto field:{"t","b"}) {
        const bool bottom=std::string(field)=="b";
        in.masses[1]=bottom?4.7L:0;
        massive_current_options opt;
        if(bottom) opt.charge_at_mz={"b"};
        auto f=sew_massive_pair(sm,"ne",field);
        auto x=integrate_massive_pair(f,sm,s,in,bottom?256:64,opt);
        std::cout<<std::left<<std::setw(18)<<(bottom?"ne Ne -> b B":"ne Ne -> t T")<<std::right;
        for(auto y:{x.born,x.virt.finite,x.real.finite,x.inclusive})std::cout<<std::setw(17)<<y*389379338.L;
        std::cout<<std::setw(17)<<std::abs(x.virt.single_pole+x.real.single_pole)/x.born<<'\n';
    }
    in.masses[1]=0;
    auto rate=integrate_charged_pair(sew_massive_pair(sm,"e","t"),sm,s,in);
    std::cout<<"\nMassless charged beams, MS-bar hard coefficient in pb, muF = 500 GeV.\n"
             <<"Real includes radiation from both pairs, interference and beam subtraction.\n"
             <<std::left<<std::setw(18)<<"e E -> t T"<<std::right;
    for (auto y:{rate.born,rate.virt.finite,rate.real.finite,rate.inclusive})
        std::cout<<std::setw(17)<<y*389379338.L;
    std::cout<<std::setw(17)<<std::max(std::abs(rate.virt.double_pole+rate.real.double_pole),
                      std::abs(rate.virt.single_pole+rate.real.single_pole))/rate.born<<'\n';
}
#endif

void four_fermions(const hepcat::model& sm) {
    using namespace hepcat::sm_loop;
    ew_inputs in; // Explicit MadLoop benchmark inputs with massless light flavors.
    in.masses.fill(0);
    in.masses[0]=173;
    in.mw=80.419L;
    const long double s=200*200,t=-.35L*s;
    std::cout<<"Massless light-flavor benchmark. Electroweak four-fermion scattering at 200 GeV and cos(theta) = 0.3\n"
             <<"All external masses and widths vanish. mt = 173, MW = 80.419, MZ = mu = 91.188 GeV\n"
             <<"1/alpha = 132.507. Final spins and colors summed. Only charged incident leptons averaged.\n"
             <<"Virtual interference before adding a photon\n\n"
             <<std::left<<std::setw(23)<<"Process"<<std::right;
    for (auto label:{"Born","Double pole","Single pole","Finite","Max |s UV|"})
        std::cout<<std::setw(17)<<label;
    std::cout<<'\n'<<std::setprecision(8);
    auto point=[&](const std::string& name,const four_fermion_formula& f,
                   long double weight,bool crossed=false) {
        const auto result=evaluate_four_fermion(f,sm,crossed?t:s,crossed?-s-t:t,in);
        std::cout<<std::left<<std::setw(23)<<name<<std::right;
        for (auto x:{result.born,result.double_pole,result.single_pole,result.finite})
            std::cout<<std::setw(17)<<x*weight;
        long double uv=0;
        for (const auto& spin:result.channels) uv=std::max(uv,s*std::abs(spin.coefficient.uv));
        std::cout<<std::setw(17)<<uv<<'\n';
    };
    for (std::string first:{"ne","e"}) {
        for (std::string second:{"nm","m","u","d","b","ne","e"}) {
            const auto label=first+" "+sm.particle(first).antiname+" -> "+
                             second+" "+sm.particle(second).antiname;
            point(label,sew_four_fermion(sm,first,second),first=="ne"?1:.25L);
        }
    }
    point("ne nm -> ne nm",sew_four_fermion(sm,"ne","nm"),1,true);
    point("ne E -> nm M",sew_four_fermion(sm,{"ne","e","nm","m"}),.5L);
    point("ne E -> u D",sew_four_fermion(sm,{"ne","e","u","d"}),.5L);

    std::cout<<"\nTotal cross sections in pb, including unrestricted final photon radiation\n"
             <<"The virtual and real columns give the separate finite terms.\n\n"
             <<std::left<<std::setw(23)<<"Process"<<std::right;
    for (auto label:{"Born","Virtual","Real","Inclusive","Net pole/Born"})
        std::cout<<std::setw(17)<<label;
    std::cout<<'\n';
    for (std::string field:{"nm","m","u","d","b"}) {
        const auto f=sew_four_fermion(sm,"ne",field);
        const auto x=integrate_four_fermion(f,sm,s,in,48);
        std::cout<<std::left<<std::setw(23)<<("ne Ne -> "+field+" "+sm.particle(field).antiname)
                 <<std::right;
        for (auto v:{x.born,x.virt.finite,x.real.finite,x.inclusive})
            std::cout<<std::setw(17)<<v*389379338.L;
        const auto pole=std::max(std::abs(x.virt.double_pole+x.real.double_pole),
                                 std::abs(x.virt.single_pole+x.real.single_pole));
        std::cout<<std::setw(17)<<pole/x.born<<'\n';
    }
}
} // namespace

int main(int argc, char** argv) {
    try {
        if (argc>2 && std::string(argv[2])=="cubic-zeros") {
            if (argc!=5 || std::string(argv[3])!="--spinas")
                throw std::invalid_argument("Use cubic-zeros --spinas DIR");
            const hepcat::model sm(argv[1],1,"SM",4);
            std::vector<hepcat::sm_loop::cubic_legs> rows{
                {"A","A","A"},{"A","G","G"},{"A","Z","Z"},{"A","h","h"},
                {"Z","Z","Z"},{"Z","h","h"},{"G","W+","W-"}};
            for (const auto& f:sm.particles()) if (f.spin2==1 && f.color==1) {
                rows.push_back({ "G",f.name,f.antiname });
                if (f.mass=="0") rows.push_back({ "A",f.name,f.antiname });
            }
            for (const std::string i:{"A","Z","h"}) for (const std::string j:{"A","Z","h"})
                if (i<=j) rows.push_back({ "G",i,j });
            hepcat::sm_loop::write_cubic_zero_spinas(sm,rows,argv[4]);
            std::cout<<rows.size()<<" projected three-point families in "<<argv[4]<<'\n';
            return 0;
        }
        if (argc>2 && (std::string(argv[2])=="boson-pair" || std::string(argv[2])=="gluon-quark")) {
            if (argc!=7 || std::string(argv[5])!="--spinas")
                throw std::invalid_argument("Use boson-pair AZ e --spinas DIR or gluon-quark GG u --spinas DIR");
            const hepcat::model sm(argv[1],1,"SM",4);
            if (std::string(argv[2])=="gluon-quark")
                hepcat::sm_loop::export_gluon_quark_spinas(sm,argv[3],argv[4],argv[6]);
            else hepcat::sm_loop::export_boson_pair_spinas(sm,argv[3],argv[4],argv[6]);
            std::cout<<"Boson fusion, all linear states and a linked SPINAS evaluator in "<<argv[6]<<'\n';
            return 0;
        }
        if (argc>2 && std::string(argv[2])=="neutrino-boson") {
            if (argc!=7 || std::string(argv[5])!="--spinas")
                throw std::invalid_argument("Use neutrino-boson AZ ne --spinas DIR");
            const hepcat::model sm(argv[1],1,"SM",4);
            hepcat::sm_loop::export_neutrino_boson_spinas(sm,argv[3],argv[4],argv[6]);
            std::cout<<"Neutrino amplitudes, linear polarizations and SPINAS client in "<<argv[6]<<'\n';
            return 0;
        }
        if (argc>2 && (std::string(argv[2])=="quark-pair" || std::string(argv[2])=="quark-current")) {
            if (argc!=7 || std::string(argv[5])!="--spinas")
                throw std::invalid_argument("Use quark-pair u c --spinas DIR or quark-current u t --spinas DIR");
            using namespace hepcat::sm_loop;
            const hepcat::model sm(argv[1],1,"SM",4);
            const auto mode=std::string(argv[2])=="quark-pair"?quark_channel::neutral:quark_channel::charged;
            write_quark_pair_spinas(sm,argv[6],argv[3],argv[4],mode);
            std::cout<<"Four-quark SPINAS and signed color coefficients in "<<argv[6]<<'\n';
            return 0;
        }
        if (argc>2 && std::string(argv[2])=="elastic-pair") {
            if (argc!=5 || std::string(argv[3])!="--spinas")
                throw std::invalid_argument("Use elastic-pair --spinas DIR");
            const hepcat::model sm(argv[1],1,"SM",4);
            hepcat::sm_loop::write_elastic_pair_spinas(sm,argv[4]);
            std::cout<<"Elastic lepton scattering, SPINAS and symbolic EW amplitudes in "<<argv[4]<<'\n';
            return 0;
        }
        if (argc>2 && std::string(argv[2])=="semileptonic-current") {
            if (argc!=5 || std::string(argv[3])!="--spinas")
                throw std::invalid_argument("Use semileptonic-current --spinas DIR");
            const hepcat::model sm(argv[1],1,"SM",4);
            hepcat::sm_loop::write_semileptonic_current_spinas(sm,argv[4]);
            std::cout<<"Semileptonic charged currents, SPINAS and symbolic EW and QCD amplitudes in "<<argv[4]<<'\n';
            return 0;
        }
        if (argc>2 && std::string(argv[2])=="leptonic-current") {
            if (argc!=5 || std::string(argv[3])!="--spinas")
                throw std::invalid_argument("Use leptonic-current --spinas DIR");
            const hepcat::model sm(argv[1],1,"SM",4);
            hepcat::sm_loop::write_leptonic_current_spinas(sm,argv[4]);
            std::cout<<"Leptonic charged currents, SPINAS and symbolic EW amplitudes in "<<argv[4]<<'\n';
            return 0;
        }
        if (argc>2 && std::string(argv[2])=="exchange-pair") {
            if (argc!=5 || std::string(argv[3])!="--spinas")
                throw std::invalid_argument("Use exchange-pair --spinas DIR");
            const hepcat::model sm(argv[1],1,"SM",4);
            hepcat::sm_loop::write_exchange_pair_spinas(sm,argv[4]);
            std::cout<<"Neutrino annihilation with exchange, SPINAS and symbolic EW amplitudes in "<<argv[4]<<'\n';
            return 0;
        }
        if (argc>2 && std::string(argv[2])=="neutral-pair") {
            if (argc!=5 || std::string(argv[3])!="--spinas")
                throw std::invalid_argument("Use neutral-pair --spinas DIR");
            const hepcat::model sm(argv[1],1,"SM",4);
            hepcat::sm_loop::write_neutral_pair_spinas(sm,argv[4]);
            std::cout<<"Neutrino annihilation, SPINAS and symbolic EW amplitudes in "<<argv[4]<<'\n';
            return 0;
        }
        if (argc>2 && std::string(argv[2])=="pair-gluon") {
            if (argc!=5 || std::string(argv[3])!="--spinas")
                throw std::invalid_argument("Use pair-gluon --spinas DIR");
            const hepcat::model sm(argv[1],1,"SM",4);
            hepcat::sm_loop::write_pair_gluon_spinas(sm,argv[4]);
            std::cout<<"One-gluon corrections to lepton annihilation, SPINAS and symbolic amplitudes in "<<argv[4]<<'\n';
            return 0;
        }
        if (argc>2 && std::string(argv[2])=="gluon-current") {
            if (argc!=5 || std::string(argv[3])!="--spinas")
                throw std::invalid_argument("Use gluon-current --spinas DIR");
            const hepcat::model sm(argv[1],1,"SM",4);
            hepcat::sm_loop::write_gluon_current_spinas(sm,argv[4]);
            std::cout<<"Gluon fusion with one final gluon, SPINAS and symbolic amplitudes in "<<argv[4]<<'\n';
            return 0;
        }
        if (argc>2 && std::string(argv[2])=="neutral-boson") {
            if (argc!=5 || std::string(argv[3])!="--spinas")
                throw std::invalid_argument("Use neutral-boson --spinas DIR");
            const hepcat::model sm(argv[1],1,"SM",4);
            hepcat::sm_loop::write_neutral_boson_spinas(sm,argv[4]);
            std::cout<<"Neutral boson scattering, SPINAS and symbolic amplitudes in "<<argv[4]<<'\n';
            return 0;
        }
        if (argc>2 && std::string(argv[2])=="neutral-elastic") {
            if (argc!=5 || std::string(argv[3])!="--spinas")
                throw std::invalid_argument("Use neutral-elastic --spinas DIR");
            const hepcat::model sm(argv[1],1,"SM",4);
            hepcat::sm_loop::write_neutral_elastic_spinas(sm,argv[4]);
            std::cout<<"ZZ scattering, SPINAS and symbolic amplitudes in "<<argv[4]<<'\n';
            return 0;
        }
        if (argc>2 && std::string(argv[2])=="charged-boson") {
            if (argc!=5 || std::string(argv[3])!="--spinas")
                throw std::invalid_argument("Use charged-boson --spinas DIR");
            const hepcat::model sm(argv[1],1,"SM",4);
            hepcat::sm_loop::write_charged_boson_spinas(sm,argv[4]);
            std::cout<<"W pair production, SPINAS and symbolic amplitudes in "<<argv[4]<<'\n';
            return 0;
        }
        if (argc>2 && std::string(argv[2])=="four-gluon") {
            if (argc!=5 || std::string(argv[3])!="--spinas")
                throw std::invalid_argument("Use four-gluon --spinas DIR");
            const hepcat::model sm(argv[1],1,"SM",4);
            hepcat::sm_loop::write_four_gluon_spinas(sm,argv[4]);
            std::cout<<"Four-gluon scattering, SPINAS and symbolic amplitudes in "<<argv[4]<<'\n';
            return 0;
        }
        if (argc>2 && std::string(argv[2])=="gluon-fusion") {
            if (argc!=5 || std::string(argv[3])!="--spinas")
                throw std::invalid_argument("Use gluon-fusion --spinas DIR");
            const hepcat::model sm(argv[1],1,"SM",4);
            hepcat::sm_loop::write_gluon_fusion_spinas(sm,argv[4]);
            std::cout<<"Gluon fusion into boson pairs, SPINAS and symbolic amplitudes in "<<argv[4]<<'\n';
            return 0;
        }
        if (argc>2 && std::string(argv[2])=="gluon-lepton") {
            if (argc!=5 || std::string(argv[3])!="--spinas")
                throw std::invalid_argument("Use gluon-lepton --spinas DIR");
            const hepcat::model sm(argv[1],1,"SM",4);
            hepcat::sm_loop::write_gluon_lepton_spinas(sm,argv[4]);
            std::cout<<"Gluon fusion into lepton pairs, SPINAS and symbolic amplitudes in "<<argv[4]<<'\n';
            return 0;
        }
        if (argc>2 && std::string(argv[2])=="three-gluon") {
            if (argc!=5 || std::string(argv[3])!="--spinas")
                throw std::invalid_argument("Use three-gluon --spinas DIR");
            const hepcat::model sm(argv[1],1,"SM",4);
            hepcat::sm_loop::write_gluon_triplet_spinas(sm,argv[4]);
            std::cout<<"Three-gluon pole projections, SPINAS and symbolic amplitudes in "<<argv[4]<<'\n';
            return 0;
        }
        if (argc>2 && std::string(argv[2])=="static-gluon") {
            if (argc!=5 || std::string(argv[3])!="--spinas")
                throw std::invalid_argument("Use static-gluon --spinas DIR");
            const hepcat::model sm(argv[1],1,"SM",4);
            hepcat::sm_loop::write_static_gluon_spinas(sm,argv[4]);
            std::cout<<"Static color currents, SPINAS and symbolic Laurent amplitudes in "<<argv[4]<<'\n';
            return 0;
        }
        if (argc>2 && std::string(argv[2])=="static-moments") {
            if (argc!=5 || std::string(argv[3])!="--spinas")
                throw std::invalid_argument("Use static-moments --spinas DIR");
            const hepcat::model sm(argv[1],1,"SM",4);
            hepcat::sm_loop::write_static_spinas(sm,argv[4]);
            std::cout<<"Massive electromagnetic currents, SPINAS and symbolic amplitudes in "<<argv[4]<<'\n';
            return 0;
        }
        if (argc>2 && std::string(argv[2])=="radiative-higgs") {
            if (argc!=5 || std::string(argv[3])!="--spinas")
                throw std::invalid_argument("Use radiative-higgs --spinas DIR");
            const hepcat::model sm(argv[1],1,"SM",4);
            hepcat::sm_loop::write_radiative_higgs_spinas(sm,argv[4]);
            std::cout<<"Radiative Higgs decays, SPINAS and symbolic amplitudes in "<<argv[4]<<'\n';
            return 0;
        }
        if (argc>2 && std::string(argv[2])=="scalar-vectors") {
            if (argc!=5 || std::string(argv[3])!="--spinas")
                throw std::invalid_argument("Use scalar-vectors --spinas DIR");
            const hepcat::model sm(argv[1],1,"SM",4);
            hepcat::sm_loop::write_scalar_vectors_spinas(sm,argv[4]);
            std::cout<<"Scalar and two vector poles, SPINAS and symbolic amplitudes in "<<argv[4]<<'\n';
            return 0;
        }
        if (argc>2 && std::string(argv[2])=="vector-triplet") {
            if (argc!=5 || std::string(argv[3])!="--spinas")
                throw std::invalid_argument("Use vector-triplet --spinas DIR");
            const hepcat::model sm(argv[1],1,"SM",4);
            hepcat::sm_loop::write_vector_triplet_spinas(sm,argv[4]);
            std::cout<<"Z W- W+ vertex, SPINAS and symbolic amplitudes in "<<argv[4]<<'\n';
            return 0;
        }
        if (argc>2 && std::string(argv[2])=="static-vector") {
            if (argc!=5 || std::string(argv[3])!="--spinas")
                throw std::invalid_argument("Use static-vector --spinas DIR");
            const hepcat::model sm(argv[1],1,"SM",4);
            hepcat::sm_loop::write_static_vector_spinas(sm,argv[4]);
            std::cout<<"Static W vertex and moments, SPINAS and symbolic amplitudes in "<<argv[4]<<'\n';
            return 0;
        }
        if (argc>2 && std::string(argv[2])=="four-higgs") {
            if (argc!=5 || std::string(argv[3])!="--spinas")
                throw std::invalid_argument("Use four-higgs --spinas DIR");
            const hepcat::model sm(argv[1],1,"SM",4);
            hepcat::sm_loop::write_four_higgs_spinas(sm,argv[4]);
            std::cout<<"Higgs scattering, SPINAS and symbolic amplitudes in "<<argv[4]<<'\n';
            return 0;
        }
        if (argc>2 && std::string(argv[2])=="cubic-scalar") {
            if (argc!=5 || std::string(argv[3])!="--spinas")
                throw std::invalid_argument("Use cubic-scalar --spinas DIR");
            const hepcat::model sm(argv[1],1,"SM",4);
            hepcat::sm_loop::write_cubic_scalar_spinas(sm,argv[4]);
            std::cout<<"On-shell three-Higgs vertex, SPINAS and symbolic amplitudes in "<<argv[4]<<'\n';
            return 0;
        }
        if (argc>2 && std::string(argv[2])=="closed-pairs") {
            if (argc!=5 || std::string(argv[3])!="--spinas")
                throw std::invalid_argument("Use closed-pairs --spinas DIR");
            const hepcat::model sm(argv[1],1,"SM",4);
            hepcat::sm_loop::write_closed_pair_spinas(sm,argv[4]);
            std::cout<<"Continued h and Z vertices, SPINAS and symbolic amplitudes in "<<argv[4]<<'\n';
            return 0;
        }
        if (argc>2 && std::string(argv[2])=="charged-decays") {
            if (argc!=5 || std::string(argv[3])!="--spinas")
                throw std::invalid_argument("Use charged-decays --spinas DIR");
            const hepcat::model sm(argv[1],1,"SM",4);
            hepcat::sm_loop::write_decay_current_spinas(sm,argv[4]);
            std::cout<<"Charged fermion decays, SPINAS and symbolic amplitudes in "<<argv[4]<<'\n';
            return 0;
        }
        if (argc>2 && std::string(argv[2])=="neutral-decays") {
            if (argc!=5 || std::string(argv[3])!="--spinas")
                throw std::invalid_argument("Use neutral-decays --spinas DIR");
            const hepcat::model sm(argv[1],1,"SM",4);
            hepcat::sm_loop::write_neutral_decay_spinas(sm,argv[4]);
            std::cout<<"Chiral neutral decays, SPINAS and symbolic amplitudes in "<<argv[4]<<'\n';
            return 0;
        }
        if (argc>2 && std::string(argv[2])=="two") {
            if (argc!=5 || std::string(argv[3])!="--spinas")
                throw std::invalid_argument("Use two --spinas DIR");
            const hepcat::model sm(argv[1],1,"SM",4);
            hepcat::sm_loop::write_two_point_spinas(sm,argv[4]);
            std::cout<<"Two-point SPINAS project, LaTeX and Mathematica formulas in "<<argv[4]<<'\n';
            return 0;
        }
        if (argc>2 && std::string(argv[2])=="ww") {
            using namespace hepcat::sm_loop;
            const hepcat::model sm(argv[1],1,"SM",4);
            const auto in=model_ew_inputs(sm);
            if (argc==5 && std::string(argv[3])=="--spinas") {
                write_ww_spinas(sm,"e",argv[4],in);
                std::cout<<"Wrote the linked W pair SPINAS project to "<<argv[4]<<"\n";
                return 0;
            }
#ifdef HEPCAT_SM_PAIR
            if (argc==4 && std::string(argv[3])=="--full") {
                const ww_virtual process(sm,"e",in);
                std::cout<<"e- e+ -> W- W+, renormalized electroweak virtual amplitude, zero widths\n"
                         <<"Complex spin averages of 2 B*V before flux. Soft pole retained. Excludes real emission.\n"
                         <<"Energy (GeV)   cos(theta)           Born          UV pole"
                         <<"             IR pole (Re, Im)               Finite (Re, Im)\n"<<std::setprecision(9);
                for (int E:{400,500,750}) for (long double z:{-.64L,.30L,.79L}) {
                    const auto r=process.evaluate(E*E,z);
                    std::cout<<std::setw(10)<<E<<std::setw(13)<<z<<std::setw(16)<<r.born
                             <<std::setw(17)<<r.loop.uv.real()<<std::setw(32)<<r.loop.ir
                             <<std::setw(32)<<r.loop.finite<<"\n";
                }
                return 0;
            }
            if (argc==4 && std::string(argv[3])=="--outgoing") {
                const ww_outgoing process(sm,"e",in);
                std::cout<<"e- e+ -> W- W+, proper bosonic W pair vertices, zero widths\n"
                         <<"Complex spin averages of 2 B*V before flux. Other virtual terms and radiation remain.\n"
                         <<"Energy (GeV)   cos(theta)           Born          UV pole"
                         <<"             IR pole (Re, Im)               Finite (Re, Im)\n"<<std::setprecision(9);
                for (int E:{400,500,750}) for (long double z:{-.64L,.30L,.79L}) {
                    const auto r=process.evaluate(E*E,z);
                    std::cout<<std::setw(10)<<E<<std::setw(13)<<z<<std::setw(16)<<r.born
                             <<std::setw(17)<<r.loop.uv.real()<<std::setw(32)<<r.loop.ir
                             <<std::setw(32)<<r.loop.finite<<"\n";
                }
                return 0;
            }
            if (argc==4 && std::string(argv[3])=="--neutral") {
                const ww_neutral process(sm,"e",in);
                std::cout<<"e- e+ -> W- W+, incoming neutral end and shifts, zero widths\n"
                         <<"Complex spin averages of 2 B*V before flux. Other virtual terms and radiation remain.\n"
                         <<"Energy (GeV)   cos(theta)           Born          UV pole"
                         <<"             IR pole (Re, Im)               Finite (Re, Im)\n"<<std::setprecision(9);
                for (int E:{400,500,750}) for (long double z:{-.64L,.30L,.79L}) {
                    const auto r=process.evaluate(E*E,z);
                    std::cout<<std::setw(10)<<E<<std::setw(13)<<z<<std::setw(16)<<r.born
                             <<std::setw(17)<<r.loop.uv.real()<<std::setw(32)<<r.loop.ir
                             <<std::setw(32)<<r.loop.finite<<"\n";
                }
                return 0;
            }
            if (argc==4 && std::string(argv[3])=="--current") {
                const ww_current process(sm,"e",in);
                std::cout<<"e- e+ -> W- W+, charged current only, zero widths\n"
                         <<"Spin averages of 2 B*V before flux. Other virtual terms and real radiation remain.\n"
                         <<"Energy (GeV)   cos(theta)           Born          UV pole          IR pole"
                         <<"       Re finite       Im finite\n"<<std::setprecision(9);
                for (int E:{400,500,750}) for (long double z:{-.64L,.30L,.79L}) {
                    const auto r=process.evaluate(E*E,z);
                    std::cout<<std::setw(10)<<E<<std::setw(13)<<z<<std::setw(16)<<r.born
                             <<std::setw(17)<<r.loop.uv.real()<<std::setw(17)<<r.loop.ir.real()
                             <<std::setw(17)<<r.loop.finite.real()<<std::setw(16)<<r.loop.finite.imag()<<"\n";
                }
                return 0;
            }
#endif
            if (argc!=3) throw std::invalid_argument("Use ww, ww --current, ww --neutral, ww --outgoing, ww --full or ww --spinas DIR");
#ifdef HEPCAT_SM_PAIR
            const closed_ww process(sm,"e",in);
            std::cout<<"e- e+ -> W- W+ with model 1 masses, zero widths\n"
                     <<"Closed fermion contribution only. Spin averages before flux.\n"
                     <<"Energy (GeV)   cos(theta)       Born square          2 Re(B*V)          2 Im(B*V)\n"
                     <<std::setprecision(11);
            for (int E:{400,500,750}) for (long double z:{-.64L,.30L,.79L}) {
                const auto r=process.evaluate(E*E,z);
                std::cout<<std::setw(10)<<E<<std::setw(13)<<z<<std::setw(20)<<r.born
                         <<std::setw(20)<<r.loop.finite.real()<<std::setw(20)<<r.loop.finite.imag()<<"\n";
            }
            std::cout<<"\nFull angles, stable W bosons. This is a partial correction.\n"
                     <<"Energy (GeV)      Born (pb)       Closed fermion (pb)\n";
            for (int E:{400,500,750}) {
                const auto r=process.integrate(E*E);
                std::cout<<std::setw(10)<<E<<std::setw(19)<<389379338.L*r.born
                         <<std::setw(19)<<389379338.L*r.interference<<"\n";
            }
            return 0;
#else
            throw std::runtime_error("Configure HEPCAT_SM_PAIR to evaluate W pairs");
#endif
        }
        if (argc>2 && std::string(argv[2])=="cycles") {
            inventory(hepcat::model(argv[1],1,"SM",4),argc,argv);
            return 0;
        }
        if (argc==5 && std::string(argv[2])=="pairs" && std::string(argv[3])=="--spinas") {
            using namespace hepcat::sm_loop;
            const hepcat::model sm(argv[1],1,"SM",4);
            write_pair_spinas(sm,"e","t",argv[4],model_ew_inputs(sm));
            std::cout<<"Wrote the model-mass SPINAS project to "<<argv[4]<<'\n';
            return 0;
        }
        if (argc==5 && std::string(argv[2])=="pairs" && std::string(argv[3])=="--spinas-massless") {
            using namespace hepcat::sm_loop;
            const hepcat::model sm(argv[1],1,"SM",4);
            ew_inputs in;
            in.masses.fill(0);
            in.masses[0]=173;
            in.mw=80.419L;
            write_pair_spinas(sew_massive_pair(sm,"e","t"),sm,argv[4],in);
            std::cout<<"Wrote the charged-pair SPINAS project to "<<argv[4]<<'\n';
            return 0;
        }
        if (argc==4 && std::string(argv[2])=="pairs" && std::string(argv[3])=="--ew-rate") {
#ifdef HEPCAT_SM_PAIR
            using namespace hepcat::sm_loop;
            const hepcat::model sm(argv[1],1,"SM",4);
            const auto in=model_ew_inputs(sm);
            constexpr long double pb=389379338.L;
            constexpr unsigned order=48;
            std::cout<<"Electroweak NLO, model 1, zero widths, scale "<<in.scale<<" GeV\n"
                     <<"E and minimum outgoing pair mass in GeV. Cross sections in pb.\n"
                     <<"All angles. One real photon is included. No QCD or weak radiation.\n"
                     <<"Weak includes the closed fermion loops. Virtual and real photon terms"
                     <<" are the finite coefficients.\n\n"
                     <<std::left<<std::setw(11)<<"Final pair"<<std::right
                     <<std::setw(5)<<"E"<<std::setw(8)<<"M min"
                     <<std::setw(16)<<"Born"<<std::setw(16)<<"Virtual photon"
                     <<std::setw(16)<<"Real photon"<<std::setw(16)<<"Weak"
                     <<std::setw(16)<<"NLO"<<'\n';
            long double worst=0;
            for (std::string f:{"t","b","m"}) {
                const weak_pair proc(sm,"e",f,in);
                const auto label=f=="t"?"t T":f=="b"?"b B":"mu- mu+";
                // For light pairs exclude return to both neutral poles.
                const auto cut=f=="t"?0.L:200.L;
                for (long double e:{400.L,500.L,750.L}) {
                    auto x=integrate_pair_nlo(proc,e*e,order,cut);
                    const auto mmin=cut>0?cut:2*proc.kinematics(e*e).m;
                    std::cout<<std::left<<std::setw(11)<<label<<std::right
                             <<std::fixed<<std::setprecision(0)<<std::setw(5)<<e<<std::setw(8)<<mmin;
                    for (auto y:{x.born,x.photonic.finite,x.real.finite,x.weak,x.inclusive})
                        std::cout<<std::setprecision(10)<<std::setw(16)<<pb*y;
                    std::cout<<std::endl;
                    worst=std::max(worst,(std::abs(x.virt.single_pole+x.real.single_pole)
                               +std::abs(x.virt.double_pole+x.real.double_pole))/x.born);
                }
            }
            std::cout<<"Maximum residual IR poles / Born "<<std::scientific<<worst<<'\n';
            return 0;
#else
            throw std::invalid_argument("Enable HEPCAT_SM_PAIR for electroweak rates");
#endif
        }
        if (argc==4 && std::string(argv[2])=="pairs" && std::string(argv[3])=="--weak") {
#ifdef HEPCAT_SM_PAIR
            using namespace hepcat::sm_loop;
            const hepcat::model sm(argv[1],1,"SM",4);
            const auto in=model_ew_inputs(sm);
            std::ostringstream report;
            report<<"Model 1 at 500 GeV, cos(theta) = 0.3, scale = "<<in.scale<<" GeV\n"
                  <<"Combined weak correction, including closed fermion loops once.\n"
                  <<"Spin-averaged 2 B*V. The interference is the real part.\n"
                  <<"No photonic corrections on open lines, real emission or QCD.\n"
                  <<std::scientific<<std::setprecision(8);
            for (std::string field:{"t","b","m"}) {
                const auto x=weak_pair(sm,"e",field,in).evaluate(500.L*500.L,.3L);
                report<<"\ne E -> "<<field<<" "<<sm.particle(field).antiname
                      <<", Born square = "<<x.born<<'\n'
                      <<std::left<<std::setw(26)<<"Contribution"<<std::right
                      <<std::setw(17)<<"UV pole"<<std::setw(17)<<"Real"
                      <<std::setw(17)<<"Imaginary"<<'\n';
                auto row=[&](const char* name,const ct_value& v) {
                    report<<std::left<<std::setw(26)<<name<<std::right<<std::setw(17)<<v.uv.real()
                          <<std::setw(17)<<v.finite.real()<<std::setw(17)<<v.finite.imag()<<'\n';
                };
                row("Bosonic two-point + shifts",x.bosonic);
                row("External fields + masses",x.external);
                row("Two weak exchanges",x.boxes);
                row("Two-fermion vertices",x.fermion_vertex);
                row("Two-boson vertices",x.boson_vertex);
                row("Closed fermion loops",x.closed);
                row("Combined weak",x.loop);
                long double uv=0,ir=0;
                for (const auto& spin:x.amplitudes) {
                    const auto& v=spin.loop;
                    if (!std::isfinite(std::abs(v.uv)) || !std::isfinite(std::abs(v.ir)) ||
                        !std::isfinite(std::abs(v.finite)))
                        throw std::runtime_error("Nonfinite weak correction for final field "+field);
                    uv=std::max(uv,std::abs(v.uv));
                    ir=std::max(ir,std::abs(v.ir));
                }
                report<<"Over all 16 helicities, max |UV| = "<<uv<<", max |IR| = "<<ir<<'\n';
            }
            std::cout<<report.str();
            return 0;
#else
            throw std::invalid_argument("Build with HEPCAT_SM_PAIR=ON for the combined weak correction");
#endif
        }
        if (argc==4 && std::string(argv[2])=="pairs" &&
            (std::string(argv[3])=="--weak-vertices" || std::string(argv[3])=="--boson-vertices")) {
#ifdef HEPCAT_SM_PAIR
            using namespace hepcat::sm_loop;
            const hepcat::model sm(argv[1],1,"SM",4);
            const auto in=model_ew_inputs(sm);
            const bool bosons=std::string(argv[3])=="--boson-vertices";
            std::ostringstream report;
            report<<"Model 1 at 500 GeV and cos(theta) = 0.3. Spin-averaged 2 B*V.\n"
                  <<(bosons?"Two massive bosons and one fermion. ":"Two fermions and one massive boson. ")
                  <<"Bare vertices only.\n"
                  <<" Final                Part              UV            Real       Imaginary\n"
                  <<std::scientific<<std::setprecision(8);
            for (std::string field:{"b","t","m"}) {
                auto show=[&](const char* name,const ct_value& v) {
                    report<<std::setw(5)<<field<<std::setw(21)<<name<<std::setw(17)<<v.uv.real()
                          <<std::setw(17)<<v.finite.real()<<std::setw(17)<<v.finite.imag()<<'\n';
                };
                auto display=[&](const auto& result) {
                    const auto& v=result.loop;
                    show("projected neutral",result.neutral.projected);
                    show("projected charged",result.charged.projected);
                    show("projected sum",v.projected);
                    if constexpr (std::is_same_v<std::decay_t<decltype(v)>,weak_vertex_terms>) {
                        show("left removed",v.first);
                        show("right removed",v.second);
                        show("both removed",v.both);
                    }
                    show("total",v.total);
                    show("angular shift",v.rational);
                    show("continued",v.continued);
                };
                if (bosons) display(boson_vertex_pair(sm,"e",field,in).evaluate(250000,.3L));
                else display(weak_vertex_pair(sm,"e",field,in).evaluate(250000,.3L));
            }
            std::cout<<report.str();
            return 0;
#else
            throw std::invalid_argument("Build with HEPCAT_SM_PAIR=ON for weak vertex integrals");
#endif
        }
        if (argc==4 && std::string(argv[2])=="pairs" && std::string(argv[3])=="--weak-products") {
#ifdef HEPCAT_SM_PAIR
            using namespace hepcat::sm_loop;
            const hepcat::model sm(argv[1],1,"SM",4);
            const auto in=model_ew_inputs(sm);
            std::cout<<"Model 1, 500 GeV, cos(theta) = 0.3. Spin-averaged 2 B*V.\n"
                     <<"Unsubtracted weak products. The total still needs other weak corrections.\n"
                     <<" Final     Denominators           UV             Real        Imaginary\n"
                     <<std::scientific<<std::setprecision(8);
            for (std::string field:{"b","t"}) {
                const auto x=weak_box_pair(sm,"e",field,in).products(250000,.3L);
                const auto show=[&](const char* name,const ct_value& v) {
                    std::cout<<std::setw(4)<<field<<std::setw(19)<<name<<std::setw(17)<<v.uv.real()
                             <<std::setw(17)<<v.finite.real()<<std::setw(17)<<v.finite.imag()<<'\n';
                };
                show("four",x.loop.four);
                show("incident removed",x.loop.upper);
                show("outgoing removed",x.loop.lower);
                show("both removed",x.loop.both);
                show("total",x.loop.total);
            }
            return 0;
#else
            throw std::invalid_argument("Build with HEPCAT_SM_PAIR=ON for weak product integrals");
#endif
        }
        if (argc==4 && std::string(argv[2])=="pairs" && std::string(argv[3])=="--weak-boxes") {
#ifdef HEPCAT_SM_PAIR
            using namespace hepcat::sm_loop;
            const hepcat::model sm(argv[1],1,"SM",4);
            const auto in=model_ew_inputs(sm);
            const weak_box_pair loop(sm,"e","t",in);
            std::ostringstream table;
            table<<"Model 1, e E -> t T at cos(theta) = 0.3. Spin-averaged interference.\n"
                 <<"Weak four-link terms alone depend on the separation from lower products.\n"
                 <<"   GeV             Born          Neutral          Charged              Sum\n"
                 <<std::scientific<<std::setprecision(8);
            for (int energy:{400,500,750}) {
                const auto r=loop.evaluate(energy*energy,.3L);
                table<<std::setw(6)<<energy<<std::setw(17)<<r.born
                     <<std::setw(17)<<r.neutral.finite.real()<<std::setw(17)<<r.charged.finite.real()
                     <<std::setw(17)<<r.loop.finite.real()<<'\n';
            }
            std::cout<<table.str();
            return 0;
#else
            throw std::invalid_argument("Build with HEPCAT_SM_PAIR=ON for weak box integrals");
#endif
        }
        if (argc==4 && std::string(argv[2])=="pairs" && std::string(argv[3])=="--closed") {
            using namespace hepcat::sm_loop;
            const hepcat::model sm(argv[1],1,"SM",4);
            const auto in=model_ew_inputs(sm);
            const closed_pair loop(sm,"e","t",in);
            std::ostringstream table;
            table<<"Model 1, e E -> t T, closed fermion loops with on-shell charge and masses.\n"
                     <<"Cross sections in pb. Other weak loops and QCD are excluded.\n"
                     <<"   GeV          Born        Closed";
#ifdef HEPCAT_SM_PAIR
            table<<"      Photonic       Partial sum";
#endif
            table<<'\n';
            for (int e:{400,500,750}) {
                const auto k=make_two_mass_photon(sm,"e","t",e*e,in);
                const auto closed=loop.integrate(k.s);
                constexpr long double pb=389379338.L;
                table<<std::setprecision(9)<<std::setw(6)<<e;
#ifdef HEPCAT_SM_PAIR
                const auto r=integrate_photonic_pair(k,in.scale);
                const auto born=r.born;
#else
                const auto born=loop.born_rate(k.s);
#endif
                table<<std::setw(14)<<born*pb<<std::setw(14)<<closed*pb;
#ifdef HEPCAT_SM_PAIR
                table<<std::setw(14)<<(r.inclusive-born)*pb
                     <<std::setw(18)<<(r.inclusive+closed)*pb;
#endif
                table<<'\n';
            }
            std::cout<<table.str();
            return 0;
        }
        if (argc==3 && std::string(argv[2])=="pairs") {
            using namespace hepcat::sm_loop;
            const hepcat::model sm(argv[1],1,"SM",4);
            const auto in=model_ew_inputs(sm);
            std::cout<<"Model 1, e E -> t T (+ photon), zero widths, mu = MZ = "
                     <<in.mz<<" GeV\nElectron mass "<<in.masses[6]<<" GeV, top mass "<<in.masses[0]<<" GeV\n"
#ifdef HEPCAT_SM_PAIR
                     <<"Photonic correction to neutral exchange, with both masses and the Higgs coupling.\n"
                     <<"No vacuum polarization, weak loops or QCD. All columns after energy are in pb.\n"
                     <<"   GeV           Born      V finite      R finite     Net IR pole      Inclusive\n";
            for (int energy:{400,500,750}) {
                const auto k=make_two_mass_photon(sm,"e","t",energy*energy,in);
                const auto r=integrate_photonic_pair(k,in.scale,48);
                std::cout<<std::setw(6)<<energy<<std::setprecision(8);
                for (auto value:{r.born,r.virt.finite,r.real.finite,
                                 r.virt.single_pole+r.real.single_pole,r.inclusive})
                    std::cout<<std::setw(15)<<value*389379338.L;
                std::cout<<'\n';
            }
#else
                     <<"Real radiation alone. Enable HEPCAT_SM_PAIR with COLLIER to include the virtual photon.\n"
                     <<"All columns after energy are in pb.\n"
                     <<"   GeV           Born        IR pole        Initial          Final   Interference    Real finite\n";
            for (int energy:{400,500,750}) {
                const auto k=make_two_mass_photon(sm,"e","t",energy*energy,in);
                const auto r=integrate_pair_radiation(k,in.scale,48);
                std::cout<<std::setw(6)<<energy<<std::setprecision(8);
                for (auto value:{r.born,r.real.single_pole,r.initial.finite,r.final.finite,
                                 r.interference.finite,r.real.finite})
                    std::cout<<std::setw(15)<<value*389379338.L;
                std::cout<<'\n';
            }
#endif
            return 0;
        }
        if (argc==4 && std::string(argv[2])=="pairs" && std::string(argv[3])=="--benchmark") {
#ifdef HEPCAT_SM_PAIR
            massive_pairs(hepcat::model(argv[1],1,"SM",4));
            return 0;
#else
            throw std::invalid_argument("Configure with -DHEPCAT_SM_PAIR=ON and -DCOLLIER_ROOT=/path/to/collier");
#endif
        }
        if (argc==3 && std::string(argv[2])=="four") {
            four_fermions(hepcat::model(argv[1],1,"SM",4));
            return 0;
        }
        if (argc==3 && std::string(argv[2])=="massive") {
            massive_currents(hepcat::model(argv[1],1,"SM",4));
            return 0;
        }
        if (argc==3 && std::string(argv[2])=="currents") {
            weak_currents(hepcat::model(argv[1],1,"SM",4));
            return 0;
        }
        const bool amplitude = argc>2 && std::string(argv[argc-1])=="--amplitude";
        if (amplitude) --argc;
        if (argc != 2 && argc != 3 && argc != 18)
            throw std::invalid_argument("Usage: hepcat-sm-loop models [cycles [--list] [--proper] [--external] [--one-point] particles... | ew | currents | massive | four | pairs [--benchmark | --closed | --ew-rate | --weak | --weak-boxes | --weak-products | --weak-vertices | --boson-vertices | --spinas DIR | --spinas-massless DIR] | qcd | aa|gg|za [mh mw mz vev alpha alpha_s mt mb mc ms mu md me mmu mtau] [--amplitude]]");
        const hepcat::model sm(argv[1], 1, "SM");
        if (argc==3 && std::string(argv[2])=="qcd" && !amplitude) {
            qcd_examples(sm);
            return 0;
        }
        if (argc==3 && std::string(argv[2])=="ew" && !amplitude) {
            two_points(sm);
            return 0;
        }
        if (argc>=3) {
            auto p=hepcat::sm_loop::model_higgs_inputs(sm);
            if (argc==18) {
                int i=3;
                for (auto field : {&p.mh,&p.mw,&p.mz,&p.vev,&p.alpha,&p.alpha_s,
                                   &p.mt,&p.mb,&p.mc,&p.ms,&p.mu,&p.md,&p.me,&p.mmu,&p.mtau}) {
                    std::size_t end;
                    const std::string token=argv[i++];
                    *field=std::stold(token,&end);
                    if (end!=token.size() || !std::isfinite(*field) || *field<0)
                        throw std::invalid_argument("Bad numeric argument: "+token);
                }
            }
            const auto decay=hepcat::sm_loop::higgs_decay(sm,p,argv[2]);
            std::cout << std::setprecision(18) << decay.squared << ' ' << decay.width;
            if (amplitude) std::cout << ' ' << decay.equal_helicity.real() << ' ' << decay.equal_helicity.imag();
            std::cout << '\n';
            return 0;
        }
        const auto point=hepcat::sm_loop::model_higgs_inputs(sm);
        const auto mh=point.mh,mt=point.mt,mw=point.mw;
        const unsigned order = 64;
        const auto top = hepcat::sm_loop::higgs_top(sm, mh, mt, order);
        const auto w = hepcat::sm_loop::higgs_vector(sm, mh, mw, order);
        const auto total = top.weighted + w.weighted;
        std::cout << std::setprecision(13)
                  << "h -> gamma gamma, top and W loops only\n"
                  << "Masses in GeV   h " << mh << "   top " << mt << "   W " << mw
                  << "\n\nForm factors (real, imaginary), common alpha/(2 pi v) stripped\n"
                  << "  Top, unit charge and color   " << top.form_factor
                  << "\n  Top, including color and charge " << top.weighted
                  << "\n  W                              " << w.weighted
                  << "\n  Coherent sum                   " << total
                  << "\n  Squared magnitude             " << std::norm(total)
                  << "\n\nW numerator after spin sums and cancellation of UV poles\n"
                  << "  Coefficient of J0             " << w.scalar_coefficient
                  << "\n  Coefficient of Jxy            " << w.moment_coefficient
                  << "\n  Large-invariant limit         " << w.large_s_limit << '\n';
    } catch (const std::exception& e) {
        std::cerr << "Higgs example failed. " << e.what() << '\n';
        return 1;
    }
}
