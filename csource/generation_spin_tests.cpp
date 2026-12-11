#include "generation_spin.hpp"
#include "generation_sew.hpp"
#include "model_orbit.hpp"
#include <algorithm>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
using namespace hepcat;
using namespace hepcat::generation;

// A model may store an explicit polarization reference in a lower amplitude.
void stored_reference_test() {
    namespace fs = std::filesystem;
    const auto dir = fs::temp_directory_path() /
                     ("hepcat-stored-reference-" +
                      std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    if (!fs::create_directory(dir)) throw std::runtime_error("could not create model fixture");
    struct cleanup {
        fs::path path;
        ~cleanup() {
            std::error_code e;
            fs::remove_all(path, e);
        }
    } guard{dir};
    std::ofstream(dir / "vars1.mdl") << "m | 2 | mass\n======\n";
    std::ofstream(dir / "func1.mdl") << "======\n";
    std::ofstream(dir / "prtcls1.mdl") << "Fermion | q | Q | 1 | 1 | m | 0 | 1 | | q | Q\n"
                                          "Photon | A.+ | A.- | 22 | 2 | 0 | 0 | 1 | | A | A\n======\n";
    std::ofstream(dir / "amps1.mdl")
        << "q|Q|A.+|A.-|1|SpinorChain[Spinor[\"Xi\",\"Angle\",1],Mom[2],Spinor[\"Helicity\",\"Square\",3]]/"
           "SpinorChain[Spinor[\"Helicity\",\"Angle\",3],Spinor[\"Xi\",\"Angle\",1]]\n"
           "q|Q|A.+||1|SpinorChain[Spinor[\"Xi\",\"Angle\",1],Mom[2],Spinor[\"Helicity\",\"Square\",3]]/"
           "SpinorChain[Spinor[\"Helicity\",\"Angle\",3],Spinor[\"Xi\",\"Angle\",1]]\n======\n";
    model m(dir, 1);
    const std::vector<std::string> p{"q", "Q", "A.+", "A.-"};
    plan row{{term{{vertex{0, {1, 2, 3, 4}}}, {}, 1}}};
    Algebra a(&m.algebra());
    const std::vector<std::string> cubic{"q", "Q", "A.+"};
    plan bare{{term{{vertex{1, {1, 2, 3}}}, {}, 1}}};
    auto explicit_ref = sew(a, m, cubic, bare, false, false);
    if (explicit_ref != sew(a, m, cubic, bare, false, true) ||
        explicit_ref != sew(a, m, cubic, bare, false, true, true))
        throw std::runtime_error("singular external replacement for a stored three-point reference");
    auto old = sew(a, m, p, row, false, false);
    if (a.format(old).find("\"Xi\"") == std::string::npos)
        throw std::runtime_error("lost explicit reference in keep mode");
    auto cycle = sew(a, m, p, row, false, true);
    const auto form = a.format(cycle);
    if (form.find("\"Xi\"") != std::string::npos ||
        form.find("Spinor[\"Helicity\",\"Angle\",4]") == std::string::npos)
        throw std::runtime_error("stored reference was not mapped to the next photon");
    auto physical = sew(a, m, p, row, false, true, true);
    auto expected = a.parse("Times[-1,SpinorChain[Spinor[\"Helicity\",\"Square\",3],Mom[1],Mom[2],Spinor["
                            "\"Helicity\",\"Square\",3]],Power[SpinorChain[Spinor[\"Helicity\",\"Angle\",3]"
                            ",Mom[1],Spinor[\"Helicity\",\"Square\",3]],-1]]");
    if (physical != expected)
        throw std::runtime_error("wrong momentum or sign for a right-end physical reference: " +
                                 a.format(physical));
}
void four_null_block_test() {
    Algebra a;
    auto spin = [&](int leg, const char* kind) {
        return a.call("Spinor", {a.atom("\"Helicity\""), a.atom(kind), a.integer(leg)});
    };
    auto ang = [&](int i) { return spin(i, "\"Angle\""); };
    auto sq = [&](int i) { return spin(i, "\"Square\""); };
    auto chain = [&](std::vector<Id> args) { return a.call("SpinorChain", std::move(args)); };
    const Id square = chain({sq(1),sq(2)}), angle = chain({ang(3),ang(4)});
    const Id fraction = a.mul({a.pow(square,3), a.pow(chain({ang(1),ang(4)}),2),
                               a.pow(chain({sq(2),sq(3)}),-1),
                               a.pow(chain({sq(3),a.call("Mom",{a.integer(4)}),ang(1)}),-1)});
    // The sign is set by the orientation of [23]. Preserve a symbolic
    // coefficient and choose the pole that excludes the internal slot.
    const Id coefficient = a.atom("g");
    const Id term = a.mul({coefficient,fraction});
    const Id numerator = a.mul({coefficient, a.pow(square,2), a.pow(angle,2)});
    auto expected = [&](const char* pole) { return a.mul({numerator, a.pow(a.parse(pole),-1)}); };
    if (four_null_pole_form(a,term,2) != expected("PropDen[Mom[Multiparticle[3,4]],0]") ||
        four_null_pole_form(a,term,4) != expected("PropDen[Mom[Multiparticle[1,2]],0]") ||
        four_null_pole_form(a,numerator,2) != numerator)
        throw std::runtime_error("four-null signed bracket normalization or pole choice");
}

int main() {
    try {
        stored_reference_test();
        four_null_block_test();
        Algebra a;
        Id q = a.parse("Multiparticle[1,2]"), mass = a.atom("m");
        Id l = a.parse("Spinor[\"Spin\",\"Angle\",1]"), r = a.parse("Spinor[\"Spin\",\"Angle\",3]");
        Id rs = a.parse("Spinor[\"Spin\",\"Square\",3]");
        const auto left_angle = a.call("SpinorChain",{l,r});
        const auto left_square_chain = a.call("SpinorChain",{l,rs});
        const auto couplings = a.add({a.atom("g"),a.atom("k")});
        const auto block = a.mul({couplings,a.pow(a.add({left_angle,left_square_chain}),2)});
        if (open_spin_terms(a,block,1) != 4 || open_spin_terms(a,block,2) != 1 ||
            open_spin_terms(a,a.pow(left_angle,-1),1) <= open_spin_terms(a,block,1))
            throw std::runtime_error("spin cost must expand only factors involving the selected cut spin");
        Id upper = a.parse("Spinor[\"Spin\",\"Upper\",\"Angle\",Multiparticle[1,2],1]");
        Id lower = a.parse("Spinor[\"Spin\",\"Lower\",\"Angle\",Multiparticle[1,2],1]");
        Id ls = a.parse("Spinor[\"Spin\",\"Lower\",\"Square\",Multiparticle[1,2],1]");
        auto chain = [&](std::initializer_list<Id> word) { return a.call("SpinorChain", word); };
        auto check = [&](Id actual, Id expected, const char* why) {
            if (actual != expected) throw std::runtime_error(std::string(why) + ": " + a.format(actual));
        };
        Id lq = chain({l, upper}), qr = chain({lower, r}), mr = chain({l, r});
        check(sew_spin(a, a.mul({lq, qr}), q, mass, 1), a.mul({mass, mr}), "mass contraction");
        check(sew_spin(a, a.mul({lq, chain({r, lower})}), q, mass, 1), a.mul({a.integer(-1), mass, mr}),
              "antisymmetry reversing a chain");
        check(sew_spin(a, a.pow(a.mul({lq, qr}), 2), q, mass, 2), a.mul({a.pow(mass, 2), a.pow(mr, 2)}),
              "normalization with two identical vector spin contractions");
        Id momentum = a.call("Mom", {q});
        check(sew_spin(a, a.mul({lq, chain({ls, rs})}), q, mass, 1), chain({l, momentum, rs}),
              "momentum sewing");
        // An angle and a square spinor on each side form two vector currents.
        // On the pole the two prescriptions coincide. At P=0 the longitudinal
        // part vanishes and the two currents contract with the metric alone.
        const Id upper_square = a.parse("Spinor[\"Spin\",\"Upper\",\"Square\",Multiparticle[1,2],1]");
        const Id left_square = a.parse("Spinor[\"Spin\",\"Square\",1]");
        const Id currents = a.mul({lq, chain({left_square,upper_square}), qr, chain({ls,rs})});
        check(sew_vector_current(a,currents,q,mass,a.integer(0)), sew_spin(a,currents,q,mass,2),
              "vector exchange preserves its signed on-shell spin sum");
        auto zero_momentum = [&](auto& self, Id id) -> Id {
            const auto& n = a.node(id);
            if (n.head == "SpinorChain" &&
                std::find(n.args.begin(),n.args.end(),momentum) != n.args.end()) return a.integer(0);
            if (!n.compound || n.head == "SpinorChain") return id;
            auto args = n.args;
            for (auto& child : args) child = self(self,child);
            return a.call(n.head,std::move(args));
        };
        const Id minus_m2 = a.mul({a.integer(-1),a.pow(mass,2)});
        const Id projector = sew_vector_current(a,currents,q,mass,minus_m2);
        check(zero_momentum(zero_momentum,projector),a.mul({minus_m2,mr,chain({left_square,rs})}),
              "zero-momentum massive-vector exchange retains the full metric contraction");
        // A scalar coefficient multiplies both branches of an open spinor
        // polynomial. Contract both helicities with the same signed map.
        Id x = a.atom("x"), y = a.atom("y"), z = a.atom("z");
        Id mixed = chain({ls, rs}), joined = chain({l, momentum, rs});
        Id open = a.add({qr, a.mul({x, a.add({a.mul({y,qr}),mixed})})});
        Id closed = a.add({a.mul({mass,mr}), a.mul({x,a.add({a.mul({y,mass,mr}),joined})})});
        check(sew_spin(a,a.mul({z,lq,open}),q,mass,1),a.mul({z,closed}),
              "preserve coefficients outside a linear spin contraction");

        // Compare embedding a stored orbit directly with embedding its full
        // expansion. This crosses the internal momentum in a projected chain
        // and in a propagator, and retains the alternating permutation sign.
        Id common = a.atom("c"), cscope = a.atom("\"test\"");
        Id orbit = model_detail::read_leg_orbit(a,
            "LegOrbit[-1.2;A3=3@1;c;Shared[SpinorChain[Spinor[\"Polarization\",\"Angle\",3],"
            "Mom[1],Spinor[\"Spin\",\"Square\",2]];PropDen[Mom[Multiparticle[1,3]],m];MomProd[1,Multiparticle[2,3]];*:1,2,3]]",
            cscope,{true,true,false});
        auto embedding = [&](auto& self,Id id) -> Id {
            const auto& n = a.node(id);
            if (n.head == "Mom" || n.head == "MomProd") return a.mul({a.integer(-1), id});
            if (id == a.node(orbit).args[3]) return a.mul({common,id});
            if (n.head == "ModelParameter") return id;
            if (!n.compound) return id;
            auto args=n.args;
            for (Id& child:args) child=self(self,child);
            return a.call(n.head,std::move(args));
        };
        auto embed = [&](Id id){return embedding(embedding,id);};
        check(model_detail::expand_leg_orbit(a,orbit,embed),embed(model_detail::expand_leg_orbit(a,orbit)),
              "embedded permutation sum");
        Id qang = a.parse("Spinor[\"Helicity\",\"Angle\",Multiparticle[1,2]]");
        Id qsqr = a.parse("Spinor[\"Helicity\",\"Square\",Multiparticle[1,2]]");
        Id right_sum = a.add({chain({qsqr,rs}), a.mul({x,chain({qsqr,left_square})})});
        Id linear = sew_weyl_current(a,a.mul({chain({l,qang}),right_sum}),q,{},false);
        check(linear,a.add({chain({l,momentum,rs}), a.mul({x,chain({l,momentum,left_square})})}),
              "a massless fermion joins two currents without projecting its momentum onto a null reference");
        Id pair = a.mul({chain({l, qang}), chain({qsqr, rs})});
        auto pole_result = sew_null_spin(a, a.pow(pair, -2), q, {3, 4}, true);
        Id forward = a.pow(chain({l, momentum, rs}), -2), reverse = a.pow(chain({rs, momentum, l}), -2);
        if (pole_result != forward && pole_result != reverse)
            throw std::runtime_error("null denominator powers");
        bool rejected = false;
        try {
            sew_null_spin(a, chain({l, qang}), q, {3, 4}, true);
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        if (!rejected) throw std::runtime_error("unbalanced internal helicity was accepted");
        std::cout << "Massive spin and null helicity sewing tests passed.\n";
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
