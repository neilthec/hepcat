#include "sm_loop_selectors.hpp"
#include "validation_numeric.hpp"
#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>
#include <tuple>

namespace hepcat {
namespace {
using std::string;
using labels = std::vector<string>;
using particle = model_particle;

// A selector names a native sewing routine and a spin/color projection.
// The labels here specify its convention for the momentum slots. Never
// reorder an already evaluated coefficient to obtain another crossing.
struct projection {
    labels legs;
    labels selectors;
    labels additional{};
    labels all() {
        selectors.insert(selectors.end(), additional.begin(), additional.end());
        return std::move(selectors);
    }
};

string join(const labels& xs, const string& separator = "") {
    string out;
    for (const auto& x : xs) {
        if (!out.empty()) out += separator;
        out += x;
    }
    return out;
}

bool charged(const string& x) { return x == "W+" || x == "W-"; }

struct family {
    const model& sm;
    labels legs, bosons, beams;
    std::vector<const particle*> fermions, antifermions;
    // Identify partners from the elementary charged currents. The symbolic
    // kernels assume the diagonal doublets of model 1.
    std::map<string, const particle*> upper;

    const particle& up(const particle& f) const { return *upper.at(f.name); }
    bool is_up(const particle& f) const { return up(f).name == f.name; }

    family(const model& table, labels incoming, loop_order mode) : sm(table), legs(std::move(incoming)) {
        if (legs.size() < 2 || legs.size() > 4 || sm.is_feynman() || sm.has_sewing_flags())
            throw std::invalid_argument("Use two to four all-incoming species and the elementary SM model");
        // An elementary QED model has many of the same neutral families,
        // but does not have these SM loop coefficients.
        if (sm.particle("W+").pdg != 24 || sm.particle("G.+").pdg != 21 ||
            sm.particle("h").pdg != 25 || sm.particle("e").pdg != 11)
            throw std::invalid_argument("Expected the elementary SM particle content");
        if (mode == loop_order::initial_pair && legs.size() == 4)
            beams.assign(legs.begin(), legs.begin()+2);
        std::sort(legs.begin(), legs.end());
        for (const auto& x : legs) {
            if (x.find('.') != string::npos)
                throw std::invalid_argument("Use bare SM species such as A or G for a family projection");
            const auto& f = sm.particle(x == "A" || x == "G" ? x + ".+" : x);
            if (f.spin2 == 1) {
                (x == f.name ? fermions : antifermions).push_back(&f);
            } else if (x == "A" || x == "G" || x == "h" || x == "Z" || charged(x)) {
                bosons.push_back(x);
            } else {
                throw std::invalid_argument("Unsupported one-loop species " + x);
            }
        }
        if (fermions.size() != antifermions.size())
            throw std::invalid_argument("Expected complete fermion lines");
        if (!fermions.empty()) {
            for (const auto& row : sm.vertices()) {
                const auto& v = row.legs;
                if (v.size() != 3 || v[2] != "W+") continue;
                const auto& d = sm.particle(v[0]);
                const auto& u = sm.particle(v[1]);
                if (d.spin2 != 1 || u.spin2 != 1 || v[0] != d.name || v[1] != u.antiname) continue;
                for (const auto* f : {&u, &d}) {
                    if (!upper.emplace(f->name, &u).second)
                        throw std::invalid_argument("SM one-loop projections require unique charged partners");
                }
            }
        }
        // The common charge of each doublet drops out after flavor balance.
        int charge = 0;
        for (const auto& b : bosons) charge += (b == "W+") - (b == "W-");
        std::map<string, int> flavor;
        auto count = [&](const particle& f, int sign) {
            if (!upper.count(f.name))
                throw std::invalid_argument("Missing charged partner for " + f.name);
            flavor[up(f).name] += sign;
            if (is_up(f)) charge += sign;
        };
        for (const auto* f : fermions) count(*f, 1);
        for (const auto* f : antifermions) count(*f, -1);
        if (charge || std::any_of(flavor.begin(), flavor.end(), [](auto& item) { return item.second; }))
            throw std::invalid_argument("Inconsistent charge or flavor in " + join(legs, ","));
    }

    projection two() const {
        if (!fermions.empty()) {
            const auto& f = *fermions.front();
            const auto base = "two." + f.name;
            return {{f.name, f.antiname}, {base + ".L", base + ".R", base + ".S"}};
        }
        auto pair = bosons;
        if (pair[0] == "G") std::swap(pair[0], pair[1]);
        const auto name = charged(pair[0]) ? "WW" : join(pair);
        if (name == "GG") return {pair, {"two.GG.gauge", "two.GG.quarks", "two.GG.total"}};
        return {pair, {"two." + name + ".uv", "two." + name + ".finite"}};
    }

    projection exclusion() const { return {legs, {"projection." + join(legs, ".")}}; }

    projection three_bosons() const {
        const auto& b = bosons;
        if (b[0] == b[1] && (b[0] == "A" || b[0] == "G") && b[2] == "Z")
            return {{"Z", b[0], b[1]}, {"decay.Z." + b[0] + "." + b[1]}};
        if (b[2] == "h" && ((b[0] == "A" && (b[1] == "A" || b[1] == "Z")) ||
                            (b[0] == "G" && b[1] == "G"))) {
            const string base = b[1] == "Z" ? "radiative.za" : b[0] == "G" ? "radiative.gg" : "radiative.aa";
            return {{"h", b[1], b[0]}, {base, base + ".2.2"}};
        }
        if (b[0] == "G" && b[2] == "G") return {b, {"ggg.ppp.loop", "ggg.mmp.proper"}, {"ggg.mmp.loop"}};
        if (b[0] == "h") return {b, {"hhh.bare", "hhh.ct", "hhh.loop"}};
        if (b[2] == "h" && (charged(b[0]) || b[0] == "Z") && b[1] != "h") {
            const string base = charged(b[0]) ? "hWW" : "hZZ";
            return {{"h", b[0], b[1]}, {base + ".LL.loop", base + ".TT.loop"}};
        }
        if (charged(b[1])) {
            if (b[0] == "A") return {{"A", "W-", "W+"}, {"AWW.tzz.loop", "AWW.dipole", "AWW.quadrupole"}};
            if (b[2] == "Z") return {{"Z", "W-", "W+"}, {"ZWW.xLy.loop", "ZWW.zLL.proper"}, {"ZWW.zLL.loop"}};
        }
        return exclusion();
    }

    projection three_current() const {
        const auto& f = *fermions.front();
        const auto& g = *antifermions.front();
        const auto& v = bosons.front();
        const bool quark = f.color == 3;
        if (v == "A" || v == "G") {
            if ((v == "G" && !quark) || f.mass == "0") return exclusion();
            const auto base = (v == "G" ? "staticgluon." : "static.") + f.name;
            return {{f.name, f.antiname, v}, {base + ".loop", base + ".F2"}};
        }
        if (f.mass == "0" && g.mass == "0") {
            if (v == "h") return {{v, f.antiname, f.name}, {"decay.h." + f.name + "." + f.antiname}};
            return {{f.name, f.antiname, v}, {"decay.Z." + f.name + ".loop", "Z." + f.name + ".L.vertex"}};
        }
        // Select the open decay by model masses. If the pair is too heavy
        // for a neutral boson, use its analytic continuation instead.
        const auto values = validation::model_parameters(sm);
        const auto mass = [&](const particle& p) {
            if (p.mass == "0") return 0.L;
            const auto m = values.at(p.mass);
            if (m.imag() != 0 || !(m.real() > 0) || !std::isfinite(m.real()))
                throw std::invalid_argument("Expected a positive pole mass for " + p.name);
            return m.real();
        };
        const auto m = mass(f), n = mass(g), M = mass(sm.particle(v));
        labels order;
        string base;
        if (M > m + n) {
            order = {v, g.antiname, f.name};
            base = "current." + v + "." + g.name + "." + f.antiname + (v == "h" ? ".-1.-1" : ".-1.1");
        } else if (m > M + n) {
            order = {f.name, g.antiname, v};
            base = "current." + f.name + "." + g.name + "." + sm.antiparticle(v) + ".-1.0";
        } else if (n > M + m) {
            order = {g.antiname, f.name, v};
            base = "current." + g.antiname + "." + f.antiname + "." + sm.antiparticle(v) + ".1.0";
        } else {
            if (charged(v)) throw std::invalid_argument("No open two-body charged-current decay");
            base = "closedpair." + v + "." + f.name;
            labels picks{base + ".-1.-1.ew"};
            labels other;
            if (quark) {
                picks.push_back(base + ".1.1.qcd");
                other = {base + ".-1.-1.qcd", base + ".1.1.ew"};
            }
            return {{v, f.antiname, f.name}, picks, other};
        }
        labels picks{base + ".ew"};
        if (quark) picks.push_back(base + ".qcd");
        return {order, picks};
    }

    projection four_bosons() const {
        const auto gluons = std::count(legs.begin(), legs.end(), "G");
        if (gluons == 1) return {legs, {}}; // one unmatched adjoint
        if (gluons == 4)
            return {legs, {"fourgluon.xxtt.1234.loop"}, {"fourgluon.xxtt.1324.loop", "fourgluon.xxtt.1243.loop"}};
        labels rest;
        for (const auto& b : bosons) if (b != "G") rest.push_back(b);
        if (gluons == 3) {
            const string spin = rest[0] == "h" ? "xxth" : rest[0] == "Z" ? "xxty" : "xxtt";
            const auto base = "gluoncurrent.g" + rest[0] + "." + spin;
            const bool photon = rest[0] == "A";
            return {{"G", "G", "G", rest[0]}, {base + (photon ? ".d" : ".f")},
                    {base + (photon ? ".f" : ".d")}};
        }
        string base;
        labels order;
        const auto pairs = std::count(rest.begin(), rest.end(), "W+");
        if (gluons == 2) {
            base = "gluonfusion." + join(rest);
            order = {"G", "G", rest[0], rest[1]};
        } else if (pairs) {
            if (beams.size()==2) {
                // Keep the requested beams. Order only the two physical
                // daughters, before assigning their spin axes.
                for (const auto& b:beams) rest.erase(std::find(rest.begin(),rest.end(),b));
                for (auto& b:rest) if (charged(b)) b=sm.antiparticle(b);
                std::sort(rest.begin(),rest.end());
                order={beams[0],beams[1],rest[0],rest[1]};
            } else {
                labels initial = pairs == 2 ? labels{"W+", "W-"} : labels{};
                for (const auto& b : rest) if (!charged(b)) initial.push_back(b);
                order = {initial[0], initial[1], "W+", "W-"};
            }
            base = "chargedboson." + join(order);
        } else {
            const auto key = join(rest);
            if (key == "hhhh") return {legs, {"hhhh.loop"}};
            base = (key == "ZZZZ" || key == "ZZhh" ? "neutralelastic." : "neutralboson.") + key;
            order = rest;
        }
        // One representative linear polarization. Odd scalar multiplicity
        // can require a transverse axis outside the scattering plane.
        string spin = "xxtt";
        for (std::size_t i = 0; i < 4; ++i) if (order[i] == "h") spin[i] = 'h';
        if (gluons == 2 && rest[0] == "Z" && rest[1] == "h") spin = "yxLh";
        if (!gluons && !pairs && order[3] == "h" && (order[1] == "h" || order[2] == "Z"))
            spin[0] = 'y';
        // The names above use outgoing W charges. Momentum labels do not.
        for (unsigned i:{2u,3u}) if (charged(order[i])) order[i]=sm.antiparticle(order[i]);
        return {order, {base + "." + spin + ".loop"}};
    }

    projection boson_pair() const {
        const auto& f = *fermions.front();
        const auto& g = *antifermions.front();
        // Select a complete boson-fermion crossing before doing any
        // spin projections. The boson defines the scattering angle.
        if (beams.size()==2 && (f.color==3 || std::find(bosons.begin(),bosons.end(),"G")==bosons.end()) &&
            (f.mass!="0" || g.mass!="0" || charged(bosons[0]))) {
            const auto it=std::find_if(beams.begin(),beams.end(),[&](const auto& s) {
                return std::find(bosons.begin(),bosons.end(),s)!=bosons.end();
            });
            if (it!=beams.end()) {
                const auto& fermion=beams[it==beams.begin()?1:0];
                if (fermion==f.name || fermion==g.antiname) {
                    const auto& next=bosons[bosons[0]==*it?1:0];
                    const auto& end=fermion==f.name?g.antiname:f.name;
                    const auto pair=*it+"_"+(charged(next)?sm.antiparticle(next):next);
                    const labels order{*it,fermion,next,end};
                    const string spin=string(*it=="h"?"h":"x")+(fermion==f.name?"-":"+")+
                                      (next=="h"?"h":"t")+(end==g.antiname?"-":"+");
                    if (*it=="G" || next=="G") {
                        const auto base="gluontransfer."+pair;
                        const auto suffix="."+fermion+"."+spin+".";
                        labels others{base+"1"+suffix+"ew"};
                        if (*it=="G" && next=="G")
                            for (const auto* color : {"2","3"})
                                for (const auto* correction : {"ew","qcd"})
                                    others.push_back(base+color+suffix+correction);
                        return {order,{base+"1"+suffix+"qcd"},others};
                    }
                    const auto base="bosontransfer."+pair+"."+fermion+"."+spin+".";
                    return {order,{base+"ew"},f.color==3?labels{base+"qcd"}:labels{}};
                }
            }
        }
        labels pair = bosons;
        const auto rank = [](const string& b) { return charged(b) ? 0 : b == "G" ? 1 : 2; };
        if (rank(pair[1]) < rank(pair[0])) std::swap(pair[0], pair[1]);
        const bool reversed = pair[0] == "W-";
        const auto& field = reversed ? f.antiname : g.name;
        labels order{pair[0], pair[1], g.antiname, f.name};
        if (reversed) std::swap(order[2], order[3]);
        const auto gluons = std::count(pair.begin(), pair.end(), "G");
        if (gluons && f.color == 1) {
            if (gluons == 1) return {legs, {}};
            return {order, {"gluonlepton." + field + (f.mass == "0" ? ".---+.loop" : ".--++.loop")}};
        }
        string pol;
        for (const auto& b : pair) pol += b == "h" ? 'h' : 'x';
        if (f.mass == "0" && !charged(pair[0]))
            return {order, {"neutrinoboson." + join(pair) + "." + field + "." + pol + ".loop"}};
        const auto state = "." + field + "." + pol + (reversed ? ".+-" : ".-+");
        if (gluons) {
            // With two adjoint ends the two ordered products and the
            // singlet all interfere. One adjoint has just one generator.
            const auto base = "gluonquark." + join(pair);
            labels others{base + "1" + state + ".ew"};
            if (gluons == 2) {
                for (const auto* color : {"2", "3"}) {
                    others.push_back(base + color + state + ".qcd");
                    others.push_back(base + color + state + ".ew");
                }
            }
            return {order, {base + "1" + state + ".qcd"}, others};
        }
        const auto base = "bosonpair." + join(pair) + state;
        labels others;
        if (f.color == 3) others.push_back(base + ".qcd");
        return {order, {base + ".ew"}, others};
    }

    projection neutral_pairs() const {
        // First choose a neutrino if present, then any colorless beam.
        // Within one sector order by generation, upper before lower.
        const auto rank = [&](const particle* f) {
            return std::make_tuple(f->color, f->mass != "0", up(*f).pdg, !is_up(*f));
        };
        const auto* a = fermions[0];
        const auto* b = fermions[1];
        if (rank(b) < rank(a)) std::swap(a, b);
        // Allow the complete incident pair to select its direction.
        // Moving just one particle would select a different physical cut.
        if (a->color==1 && b->color==3 &&
            (beams==labels{b->name,b->antiname} || beams==labels{b->antiname,b->name})) {
            const auto base="quarkleptons."+b->name+"."+a->name+".-+-+.";
            return {{b->name,b->antiname,a->antiname,a->name},{base+"ew"},{base+"qcd"}};
        }
        if (a != b && a->color == b->color && b->mass != "0" &&
            (beams == labels{b->name, b->antiname} || beams == labels{b->antiname, b->name}))
            std::swap(a,b);
        if (b->mass!="0" && beams.size()==2 && (a!=b || beams[0]==beams[1])) {
            const bool first=sm.particle(beams.front()).name==a->name;
            const auto& n=beams[first?0:1];
            const auto& f=beams[first?1:0];
            if (sm.particle(n).name==a->name && sm.particle(f).name==b->name) {
                if (a->color==3) {
                    const auto base="quarktransfer."+n+"."+f+".-+-+.";
                    labels others{base+"qcd.1",base+"mixed.1",base+"mixed.8",base+"ew.1"};
                    if (up(*a).name==up(*b).name) others.push_back(base+"ew.8");
                    return {{n,f,sm.antiparticle(n),sm.antiparticle(f)},{base+"qcd.8"},others};
                }
                const auto sign=n==a->name?"-":"+";
                const auto base="neutraltransfer."+n+"."+f+"."+sign+"-"+sign+"-.";
                return {{n,f,sm.antiparticle(n),sm.antiparticle(f)},{base+"ew"},
                        b->color==3?labels{base+"qcd"}:labels{}};
            }
        }
        const labels order{a->name, a->antiname, b->antiname, b->name};
        const auto pair = a->name + "." + b->name + ".-+-+";
        if (a->color == 3) {
            const auto base = "quarkpair." + pair;
            labels others{base + ".qcd.1", base + ".mixed.1", base + ".mixed.8", base + ".ew.1"};
            // Neutral electroweak exchange alone has no octet. Only
            // identical fermions or charged exchange provide a second flow.
            if (up(*a).name == up(*b).name) others.push_back(base + ".ew.8");
            return {order, {base + ".qcd.8"}, others};
        }
        if (b->color == 3) {
            const string ew = a->mass == "0" ? "neutralpair." : "ewpair.";
            return {order, {"gluonpair." + pair + ".loop"}, {ew + pair + ".loop"}};
        }
        if (a->mass == "0") {
            const string kind = up(*a).name == up(*b).name ? "exchangepair." : "neutralpair.";
            return {order, {kind + pair + ".loop"}};
        }
        if (b->mass=="0") return {order, {"exchangepair." + pair + ".loop"}};
        if (a == b) return {order, {"elastic." + a->name + ".-+-+.loop"}};
        return {order, {"ewpair." + pair + ".loop"}};
    }

    projection four_fermions() const {
        auto paired = [&](const particle* f) {
            return std::find(antifermions.begin(), antifermions.end(), f) != antifermions.end();
        };
        if (paired(fermions[0]) && paired(fermions[1])) return neutral_pairs();
        // Two distinct charged currents. The upper member of the first
        // doublet is incident, the upper member of the second is outgoing.
        const auto* u = fermions[0];
        const auto* d = fermions[1];
        const auto* v = antifermions[0];
        const auto* e = antifermions[1];
        if (!is_up(*u)) std::swap(u, d);
        if (!is_up(*v)) std::swap(v, e);
        // When the two incoming fermions belong to different doublets
        // each final leg follows its charged partner. Order complete
        // lines only, first by color dimension and then by generation.
        if (beams.size()==2) {
            labels x{u->name,e->antiname},y{v->antiname,d->name};
            if (std::tie(v->color,v->pdg)<std::tie(u->color,u->pdg)) std::swap(x,y);
            auto incident=[&](labels& line) {
                if (std::find(beams.begin(),beams.end(),line[1])!=beams.end())
                    std::swap(line[0],line[1]);
                return std::find(beams.begin(),beams.end(),line[0])!=beams.end();
            };
            if (incident(x) && incident(y)) {
                const labels order{x[0],y[0],x[1],y[1]};
                string spin;
                for (unsigned i=0;i<4;++i) {
                    const auto& f=sm.particle(order[i]);
                    spin+=((f.name==order[i])==(i<2))?'-':'+';
                }
                const auto base="weaktransfer."+x[0]+"."+y[0]+"."+spin+".";
                labels extra;
                if (u->color==3 || v->color==3) extra.push_back(base+"mixed.1");
                if (u->color==3 && v->color==3) extra.push_back(base+"mixed.8");
                return {order,{base+"ew.1"},extra};
            }
        }
        // In the conjugate quark channel both charged currents reverse.
        // Repeat the sewing with the actual incident members and masses.
        if (u->color==3 && v->color==3 &&
            (beams==labels{d->name,v->antiname} || beams==labels{v->antiname,d->name})) {
            std::swap(u,d);
            std::swap(v,e);
        }
        const labels order{u->name, e->antiname, v->antiname, d->name};
        if (u->color == 3 && v->color == 3) {
            // Both lines change flavor. A gluon can correct this current
            // or connect the two lines, but QCD alone cannot produce it.
            const auto base = "quarkcurrent." + u->name + "." + v->name + ".-+-+";
            return {order, {base + ".ew.1"}, {base + ".mixed.1", base + ".mixed.8"}};
        }
        if (u->color == 1 && v->color == 1) {
            if (beams==labels{v->antiname,d->name} || beams==labels{d->name,v->antiname})
                return {{v->antiname,d->name,u->name,e->antiname},
                        {"leptonic." + d->antiname + "." + e->antiname + ".+-+-.loop"}};
            return {order, {"leptonic." + e->name + "." + d->name + ".-+-+.loop"}};
        }
        if ((u->color==3 && (beams==labels{u->name,e->antiname} || beams==labels{e->antiname,u->name})) ||
            (v->color==3 && (beams==labels{v->antiname,d->name} || beams==labels{d->name,v->antiname}))) {
            const auto base = u->color==3 ? "semileptonic." + u->name + "." + d->name + ".-+-+"
                                          : "semileptonic." + v->antiname + "." + e->antiname + ".+-+-";
            const auto quarks_first=u->color==3 ? order : labels{v->antiname,d->name,u->name,e->antiname};
            return {quarks_first, {base+".qcd"}, {base+".ew",base+".loop"}};
        }
        const auto base = u->color == 1 ? "semileptonic." + e->name + "." + v->name + ".-+-+"
                                        : "semileptonic." + d->antiname + "." + u->antiname + ".+-+-";
        const auto leptons_first = u->color == 1 ? order : labels{v->antiname, d->name, u->name, e->antiname};
        return {leptons_first, {base + ".qcd"}, {base + ".ew", base + ".loop"}};
    }

    projection resolve() const {
        if (legs.size() == 2) return two();
        if (legs.size() == 3) return fermions.empty() ? three_bosons() : three_current();
        if (fermions.empty()) return four_bosons();
        return fermions.size() == 1 ? boson_pair() : four_fermions();
    }
};
} // namespace

std::vector<std::string> sm_loop_selectors(const model& sm, const std::vector<std::string>& incoming,
                                           loop_order mode) {
    return family(sm, incoming, mode).resolve().selectors;
}

std::vector<std::string> sm_loop_all_projections(const model& sm, const std::vector<std::string>& incoming,
                                                loop_order mode) {
    return family(sm, incoming, mode).resolve().all();
}

std::vector<std::string> sm_loop_formula_legs(const model& sm, const std::vector<std::string>& incoming,
                                             const std::string& selector, loop_order mode) {
    auto p = family(sm, incoming, mode).resolve();
    const auto keys = p.all();
    if (std::find(keys.begin(), keys.end(), selector) == keys.end())
        throw std::invalid_argument("Selector does not belong to the requested SM family: " + selector);
    return p.legs;
}
} // namespace hepcat
