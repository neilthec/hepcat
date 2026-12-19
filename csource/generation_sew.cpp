#include "adjoint_frame.hpp"
#include "generation_sew.hpp"
#include "sewing_reuse.hpp"
#include "model_orbit.hpp"
#include "generation_current.hpp"
#include "generation_spin.hpp"
#include <algorithm>
#include <array>
#include <iterator>
#include <limits>
#include <numeric>
#include <set>

namespace hepcat::generation {
namespace {
using ids = std::vector<Id>;
bool is_x(const std::string& h) { return h == "ConstructiveDiagrams`xFactor" || h == "xFactor"; }
bool is_xt(const std::string& h) { return h == "ConstructiveDiagrams`xTildeFactor" || h == "xTildeFactor"; }
std::string short_name(const std::string& h) { return h.substr(h.find_last_of('`') + 1); }
struct labels {
    Id left, right, aligned, propagator, mass;
    bool massive;
    int spin;
};
struct current_junction {
    std::size_t center;
    std::array<std::size_t,3> neighbors{}, edges{};
    std::array<unsigned,3> helicities{};
    vector_cubic cubic;
    Id weight;
};
class sewing {
    const adjoint_frame* frame = nullptr;
    Algebra& a;
    const model& mdl;
    const std::vector<std::string>& process;
    const term& tree;
    bool channel, cyclic, physical, resolve_emission;
    bool stored_reference = false, shared_frame = false, match_current = false;
    std::optional<std::size_t> chiral_vertex;
    unsigned chiral_kind = 0;
    std::vector<int> chiral_legs;
    Id zero, one, angle, square, spin, helicity, xi, upper, lower;
    std::vector<Id> mass;
    std::vector<int> light;
    std::vector<labels> edges;
    size_t next_reference = 10;
    Id group(const std::vector<int>& legs) {
        ids out;
        for (int leg : legs)
            out.push_back(a.integer(leg));
        return a.call("Multiparticle", std::move(out));
    }
    Id mom(Id label) { return a.call("Mom", {label}); }
    Id external_spinor(Id leg, Id kind, bool ang) {
        return a.call("Spinor", {kind, ang ? angle : square, leg});
    }
    Id den(const labels& e) { return a.call("PropDen", {mom(e.propagator), e.mass}); }
    Id raw_label(size_t v, int slot) {
        if (slot > 0) return a.integer(slot);
        auto i = size_t(-slot - 1);
        return v == tree.edges[i].a ? edges[i].right : edges[i].left;
    }
    Id slot_label(size_t v, Id label) {
        if (int i = a.leg(label)) return raw_label(v, tree.vertices[v].slots.at(i - 1));
        auto& n = a.node(label);
        if (n.head != "Multiparticle")
            throw std::invalid_argument("invalid particle label in model row: " + n.head);
        ids parts;
        for (Id x : n.args) {
            Id y = slot_label(v, x);
            const auto& p = a.node(y);
            if (p.head == "Multiparticle")
                parts.insert(parts.end(), p.args.begin(), p.args.end());
            else
                parts.push_back(y);
        }
        std::sort(parts.begin(), parts.end(), [&](Id x, Id y) { return a.leg(x) < a.leg(y); });
        return a.call("Multiparticle", std::move(parts));
    }
    Id mass_of(Id label) {
        if (int i = a.leg(label)) return mass.at(i - 1);
        for (const auto& e : edges)
            if (label == e.left || label == e.right) return e.mass;
        throw std::invalid_argument("no mass assigned to composite model label " + a.format(label));
    }
    std::pair<Id, int> endpoint(size_t v, const Node& node) {
        auto args = node.args;
        if (args.size() != 3 && args.size() != 5 && args.size() != 4)
            throw std::invalid_argument("unsupported spinor endpoint metadata");
        size_t j = args.size() == 5 ? 3 : 2;
        if (args[0] == xi) {
            stored_reference = true;
            return {a.call("Spinor", std::move(args)), 1};
        }
        int leg = tree.vertices[v].slots.at(a.leg(args[j]) - 1);
        bool vector_slot = false;
        if (args.size() == 4) {
            const auto& tag = a.node(args[3]);
            vector_slot = short_name(tag.head) == "VectorSpinIndex" && tag.args.size() == 2 &&
                          tag.args[0] == args[j] && (a.leg(tag.args[1]) == 1 || a.leg(tag.args[1]) == 2);
            if (vector_slot && leg > 0) args[3] = a.call(tag.head, {a.integer(leg), tag.args[1]});
        }
        if (leg > 0) {
            args[j] = a.integer(leg);
            return {a.call("Spinor", std::move(args)), 1};
        }
        size_t i = size_t(-leg - 1);
        bool crossing = raw_label(v, leg) != edges[i].aligned, ang = args[j - 1] == angle;
        if (edges[i].massive) {
            if (args.size() != 3 && !(vector_slot && edges[i].spin == 2))
                throw std::invalid_argument(
                    "unsupported fixed little-group index on an internal massive spin");
            return {a.call("Spinor", {spin, v == tree.edges[i].upper ? upper : lower, args[1],
                                      edges[i].aligned, a.integer(i + 1)}),
                    crossing && ang ? -1 : 1};
        }
        args[j] = edges[i].aligned;
        return {a.call("Spinor", std::move(args)), crossing && ang ? -1 : 1};
    }
    Id kinematic(size_t v, Id id, std::unordered_map<Id, Id>& cache) {
        if (auto it = cache.find(id); it != cache.end()) return it->second;
        const auto& n = a.node(id);
        Id out = id;
        if (n.head == "SpinorChain") {
            ids word;
            int sign = 1;
            for (size_t j = 0; j < n.args.size(); ++j) {
                auto part = n.args[j];
                const auto& p = a.node(part);
                if (j == 0 || j + 1 == n.args.size()) {
                    if (p.head != "Spinor")
                        throw std::invalid_argument("unsupported endpoint in spinor chain: " + p.head);
                    auto value = endpoint(v, p);
                    word.push_back(value.first);
                    sign *= value.second;
                } else {
                    auto m = kinematic(v, part, cache);
                    const auto& c = a.node(m);
                    if (c.head == "Times" && c.args.size() == 2 && c.args.front() == a.integer(-1)) {
                        sign = -sign;
                        m = c.args.back();
                    }
                    word.push_back(m);
                }
            }
            out = a.mul({a.integer(sign), a.call(n.head, std::move(word))});
        } else if ((is_x(n.head) || is_xt(n.head)) && n.args.size() == 2 &&
                   tree.vertices[v].slots.size() == 3) {
            // An x factor carries the helicity of the third leg implicitly.
            // Expose that spinor before sewing a cut against an explicit
            // higher-point helicity amplitude. Crossing Q -> -Q flips x.
            const auto& slots = tree.vertices[v].slots;
            int i = a.leg(n.args[0]), j = a.leg(n.args[1]), qslot = 6 - i - j;
            if (i < 1 || i > 3 || j < 1 || j > 3 || i == j)
                throw std::invalid_argument("unsupported particle labels in cubic x factor");
            int port = slots.at(qslot - 1);
            Id source = raw_label(v, slots.at(j - 1));
            if (port < 0) {
                const auto& edge = edges.at(size_t(-port - 1));
                if (edge.massive)
                    throw std::invalid_argument("a cubic x factor requires a massless third leg");
                bool ang = is_x(n.head);
                int sign = raw_label(v, port) == edge.aligned ? 1 : -1;
                ids prefix;
                if (!chiral_vertex && cyclic && !light.empty()) {
                    int probe = light.front();
                    prefix = {external_spinor(a.integer(probe), helicity, ang)};
                } else
                    prefix = {external_spinor(a.atom("\"CutPhoton\""), xi, ang)};
                ids num = prefix, denom = prefix;
                num.push_back(mom(source));
                num.push_back(external_spinor(edge.aligned, helicity, !ang));
                denom.push_back(external_spinor(edge.aligned, helicity, ang));
                out =
                    a.mul({a.integer(sign), a.call("SpinorChain", std::move(num)),
                           a.pow(mass_of(source), -1), a.pow(a.call("SpinorChain", std::move(denom)), -1)});
            } else
                out = a.call(n.head, {raw_label(v, slots.at(i - 1)), source});
        } else if (n.head == "Mass") {
            out = mass_of(slot_label(v, n.args.at(0)));
        } else if (n.head == "Mom" || n.head == "MomProd" || n.head == "Mandelstahm" || is_x(n.head) ||
                   is_xt(n.head)) {
            ids args;
            int sign = 1;
            for (Id slot : n.args) {
                Id label = slot_label(v, slot);
                if (channel && v == tree.edges[0].a && label == edges[0].right && !is_x(n.head) &&
                    !is_xt(n.head)) {
                    label = edges[0].aligned;
                    if (n.head == "Mom" || n.head == "MomProd") sign = -sign;
                }
                args.push_back(label);
            }
            out = a.mul({a.integer(sign), a.call(n.head, std::move(args))});
        } else if (short_name(n.head).rfind("Color", 0) == 0) {
            out = relabel_color(a, mdl, tree, v, id, process);
        } else if (n.compound && n.head != "ModelParameter") {
            ids args;
            for (Id child : n.args)
                args.push_back(kinematic(v, child, cache));
            out = a.call(n.head, std::move(args));
        }
        cache.emplace(id, out);
        return out;
    }
    // Resolve x_ij <ij> using Schouten, p_i+p_j+k=0, and the equal-mass
    // Dirac equations at the cubic vertex. The square identity follows by
    // exchanging chiralities. For higher spin each remaining bracket is a
    // spectator. The model factor, crossing and spin symmetrization persist.
    std::optional<Id> resolved_emission(std::size_t v, Id expression, std::unordered_map<Id,Id>& cache) {
        if (!resolve_emission || (channel && !physical)) return {};
        const auto& vert = tree.vertices[v];
        if (vert.slots.size() != 3) return {};
        const auto& row = mdl.vertices()[vert.row];
        const auto& product = a.node(expression);
        if (product.head != "Times" || product.args.size() != 2) return {};
        for (std::size_t term = 0; term < 2; ++term) {
            const auto& x = a.node(product.args[term]);
            const bool ang = is_x(x.head);
            if ((!ang && !is_xt(x.head)) || x.args.size() != 2) continue;
            const int i = a.leg(x.args[0]), j = a.leg(x.args[1]);
            if (i < 1 || i > 3 || j < 1 || j > 3 || i == j) continue;
            const auto& p = mdl.particle(row.legs[i-1]);
            const auto& other = mdl.particle(row.legs[j-1]);
            const int degree = p.spin2;
            if (degree <= 0 || p.mass == "0" || other.mass != p.mass || other.spin2 != degree) continue;
            const int k = 6-i-j, external = vert.slots[k-1];
            if (external <= 0 || mass[external-1] != zero || mdl.particle(row.legs[k-1]).spin2 != 2) continue;
            auto bracket = product.args[1-term];
            if (degree != 1) {
                const auto& power = a.node(bracket);
                if (power.head != "Power" || power.args.size()!=2 || power.args[1]!=a.integer(degree)) continue;
                bracket=power.args[0];
            }
            const auto& chain = a.node(bracket);
            if (chain.head != "SpinorChain" || chain.args != ids{external_spinor(a.integer(i),spin,ang),
                                                                  external_spinor(a.integer(j),spin,ang)}) continue;
            const Id q = a.integer(external), photon = external_spinor(q,helicity,!ang);
            // Maximal cuts must share the same auxiliary spinor for this
            // external leg across every tree. A single channel can have
            // other, independently numbered references in its lower amplitude.
            const bool stripped = frame && frame->sign.at(external);
            const Id reference = stripped ? frame->ref(a,ang) :
                external_spinor(channel ? a.integer(next_reference++) : q,xi,ang);
            auto part = [&](int first, int second) {
                int sign=1;
                Id left=leg_spinor(v,first-1,ang,sign), right=leg_spinor(v,second-1,!ang,sign);
                return a.mul({a.integer(sign),a.call("SpinorChain",{left,reference}),
                               a.call("SpinorChain",{right,photon})});
            };
            auto numerator = a.add({part(i,j),part(j,i)});
            if (stripped) return numerator;
            auto denominator = a.call("SpinorChain",{reference,external_spinor(q,helicity,ang)});
            stored_reference=true;
            return a.mul({numerator,a.pow(denominator,-1),a.pow(kinematic(v,bracket,cache),degree-1)});
        }
        return {};
    }
    std::optional<Id> transverse_cubic(std::size_t v) {
        const auto& vertex = tree.vertices[v];
        const auto& row = mdl.vertices()[vertex.row];
        auto coefficient = massive_vector_cubic_factor(a,mdl,row);
        if (!coefficient) return {};
        // The on-shell SU(2) completeness relations and p1+p2+p3=0
        // turn this cyclic sum into the certified six bracket triangles.
        // Every vector now supplies one open angle/square dyad, so its
        // internal spin sum can retain the full longitudinal contribution.
        auto bracket = [&](int i, int j, bool angle) {
            int sign = 1;
            Id l = leg_spinor(v,i,angle,sign), r = leg_spinor(v,j,angle,sign);
            return a.mul({a.integer(sign),a.call("SpinorChain",{l,r})});
        };
        auto insert = [&](int k, int i) {
            int sign = 1;
            Id l = leg_spinor(v,k,true,sign), r = leg_spinor(v,k,false,sign);
            return a.mul({a.integer(sign),a.call("SpinorChain",{l,mom(raw_label(v,vertex.slots[i])),r})});
        };
        ids terms;
        for (int i=0; i<3; ++i) {
            const int j=(i+1)%3, k=(i+2)%3;
            terms.push_back(a.mul({bracket(i,j,true),bracket(i,j,false),
                a.add({insert(k,i),a.mul({a.integer(-1),insert(k,j)})})}));
        }
        return a.mul({*coefficient,a.add(std::move(terms))});
    }
    Id vertex_value(size_t v) {
        const auto& row = mdl.vertices().at(tree.vertices[v].row);
        std::unordered_map<Id, Id> cache;
        stored_reference = false;
        Id kinematics;
        if (row.legs.size() > 3 && a.node(row.expression).head == "ModelLegOrbit") {
            kinematics = model_detail::expand_leg_orbit(a, row.expression,
                [&](Id local) { return kinematic(v, local, cache); });
        } else {
            Id local = model_detail::expand_leg_orbit(a, row.expression);
            // Expose a common helicity pair before joining two complete
            // four-point blocks. Keep independently generated residues intact.
            if (shared_frame && !channel && process.size() == 6 && row.legs.size() == 4 &&
                edges.size() == 1 && !edges.front().massive && edges.front().spin == 2) {
                const auto& slots = tree.vertices[v].slots;
                const auto port = std::find(slots.begin(), slots.end(), -1);
                auto null_vector = [&](const auto& leg) {
                    const auto& particle = mdl.particle(leg);
                    return particle.mass == "0" && particle.spin2 == 2;
                };
                if (port != slots.end() && std::all_of(row.legs.begin(), row.legs.end(), null_vector))
                    local = four_null_pole_form(a, local, 1 + int(port-slots.begin()));
                else
                    local = a.factorSum(local);
            }
            // A four-point exchange has only one cut. Keeping its on-shell
            // spinor triangles lets the local completion cancel insertions
            // before they grow. The cyclic continuation is useful once several
            // channels can occur in the same tree.
            auto current = shared_frame && (process.size() > 4 || match_current) ? transverse_cubic(v) : std::nullopt;
            if (!current) current = resolved_emission(v, local, cache);
            kinematics = current ? *current : kinematic(v, local, cache);
        }
        if (chiral_vertex && *chiral_vertex == v)
            kinematics = a.call("NullChannelBranch", {group(chiral_legs), chiral_kind == 1 ? angle : square, kinematics});
        Id expr = a.mul({kinematic(v, row.factor, cache), kinematics, vertex_color(a, mdl, tree, v, process)});
        return cyclic && stored_reference ? replace_stored_references(expr) : expr;
    }
    Id leg_spinor(size_t v, size_t slot, bool ang, int& coefficient) {
        const auto& vert = tree.vertices[v];
        Id sp = external_spinor(
            a.integer(slot + 1),
            mdl.particle(mdl.vertices()[vert.row].legs[slot]).mass == "0" ? helicity : spin, ang);
        auto [x, s] = endpoint(v, a.node(sp));
        coefficient *= s;
        return x;
    }
    // A complete pair x<ab>, xt[ab] on a transverse spin-one exchange
    // gives a local four-spinor current. Its other ports may be internal.
    bool standard_current(size_t v, size_t edge_no) {
        const auto& vert = tree.vertices[v];
        const auto& row = mdl.vertices()[vert.row];
        if (vert.slots.size() != 3 || vert.slots[2] != -int(edge_no + 1)) return false;
        for (int i : {0, 1})
            if (mdl.particle(row.legs[i]).spin2 != 1 ||
                mdl.particle(row.legs[i]).mass != mdl.particle(row.legs[0]).mass)
                return false;
        const auto& n = a.node(row.expression);
        if (n.head != "Times" || n.args.size() != 2) return false;
        bool x = false, bracket = false, as = false, bs = false;
        for (Id child : n.args) {
            const auto& y = a.node(child);
            if ((is_x(y.head) || is_xt(y.head)) && y.args == ids{a.integer(1), a.integer(2)}) {
                x = true;
                as = is_x(y.head);
            } else if (y.head == "SpinorChain" && y.args.size() == 2) {
                const auto& l = a.node(y.args.front());
                const auto& r = a.node(y.args.back());
                if (l.head == "Spinor" && r.head == "Spinor" && l.args.size() == 3 && r.args.size() == 3 &&
                    l.args[2] == a.integer(1) && r.args[2] == a.integer(2) && l.args[1] == r.args[1]) {
                    bracket = true;
                    bs = l.args[1] == angle;
                }
            }
        }
        return x && bracket && as == bs;
    }
    // Recognize precisely x_ij <ij>^2 or its square-spinor partner on
    // two equal-mass spin-one legs. The x factor fixes both massive slots.
    std::optional<std::array<int,2>> vector_ports(std::size_t v, std::optional<std::size_t> cut = {}) {
        const auto& vertex = tree.vertices[v];
        const auto& row = mdl.vertices()[vertex.row];
        if (vertex.slots.size() != 3) return {};
        const auto& prod = a.node(row.expression);
        if (prod.head != "Times" || prod.args.size() != 2) return {};
        for (int k : {0,1}) {
            const auto& x = a.node(prod.args[k]);
            if ((!is_x(x.head) && !is_xt(x.head)) || x.args.size() != 2) continue;
            const int i = a.leg(x.args[0]), j = a.leg(x.args[1]);
            if (i < 1 || i > 3 || j < 1 || j > 3 || i == j) continue;
            const int gauge_slot = 6-i-j;
            if (cut && vertex.slots[gauge_slot-1] != -static_cast<int>(*cut+1)) continue;
            const auto& l = mdl.particle(row.legs[i-1]);
            const auto& r = mdl.particle(row.legs[j-1]);
            const auto& gauge = row.legs[gauge_slot-1];
            if (mdl.particle(gauge).mass != "0" || mdl.particle(gauge).spin2 != 2) continue;
            if (l.mass == "0" || l.mass != r.mass || l.spin2 != 2 || r.spin2 != 2 ||
                gauge.size() < 2 || gauge.substr(gauge.size()-2) != (is_x(x.head) ? ".+" : ".-")) continue;
            const auto& power = a.node(prod.args[1-k]);
            if (power.head != "Power" || power.args.size() != 2 || power.args[1] != a.integer(2)) continue;
            const bool ang = is_x(x.head);
            const auto& bracket = a.node(power.args[0]);
            if (bracket.head == "SpinorChain" && (bracket.args == ids{external_spinor(x.args[0],spin,ang),
                external_spinor(x.args[1],spin,ang)} || bracket.args == ids{external_spinor(x.args[1],spin,ang),
                external_spinor(x.args[0],spin,ang)})) return std::array<int,2>{i-1,j-1};
        }
        return {};
    }
    // The on-shell helicity sum of the two minimal vector corners fixes
    // three spinor tensors. Write each momentum difference on the two sides
    // explicitly so the current has no internal reference spinor off the pole.
    using vector_slots = std::optional<std::array<int,2>>;
    Id massive_vector_current(std::size_t e, vector_slots left, vector_slots right) {
        const auto& edge = tree.edges[e];
        struct leg { Id angle, square, momentum; int phase; bool internal; };
        auto port = [&](std::size_t vertex, int slot) {
            int phase = 1;
            const auto ang = leg_spinor(vertex,slot,true,phase);
            const auto sq = leg_spinor(vertex,slot,false,phase);
            const int label = tree.vertices[vertex].slots[slot];
            return leg{ang, sq, raw_label(vertex,label), phase, label < 0};
        };
        auto diff = [&](Id x, Id y) { return a.add({x,a.mul({a.integer(-1),y})}); };
        auto pair = [&](const leg& x,const leg& y) {
            return a.mul({a.integer(x.phase*y.phase),a.call("SpinorChain",{x.angle,y.angle}),
                          a.call("SpinorChain",{x.square,y.square})});
        };
        auto insert = [&](const leg& x,const leg& p) {
            return a.mul({a.integer(x.phase),a.call("SpinorChain",{x.angle,mom(p.momentum),x.square})});
        };
        const Id half = a.exact(mpq_class(1,2));
        // At a minimal three-vector vertex each spin dyad multiplies
        // (2 p_partner + p_self)/2. Its self insertion vanishes for an
        // external polarization. Off shell it gives a regular contribution
        // if the attached massive-vector current has a nonzero divergence.
        auto spin_momentum = [&](const leg& x, const leg& partner) {
            const Id other = insert(x,partner);
            return x.internal ? a.add({other,a.mul({half,insert(x,x)})}) : other;
        };
        auto dot = [&](const leg& x,const leg& y) { return a.call("MomProd",{x.momentum,y.momentum}); };
        auto cross = [&](const leg& i,const leg& j,const leg& k,const leg& l) {
            return a.mul({pair(i,j),diff(a.mul({spin_momentum(k,l),diff(insert(l,i),insert(l,j))}),
                                        a.mul({spin_momentum(l,k),diff(insert(k,i),insert(k,j))}))});
        };
        auto last = [&](const leg& i,const leg& j,const leg& k,const leg& l) {
            return a.mul({spin_momentum(i,j),spin_momentum(k,l),pair(j,l)});
        };
        ids factors;
        if (left && right) {
            const leg i=port(edge.a,(*left)[0]), j=port(edge.a,(*left)[1]);
            const leg k=port(edge.b,(*right)[0]), l=port(edge.b,(*right)[1]);
            const Id orbital = a.mul({pair(i,j),pair(k,l),diff(diff(dot(i,k),dot(i,l)),diff(dot(j,k),dot(j,l)))});
            const Id mixed = a.add({cross(i,j,k,l),cross(k,l,i,j)});
            const Id spin_part = diff(diff(last(i,j,k,l),last(i,j,l,k)),diff(last(j,i,k,l),last(j,i,l,k)));
            factors = {a.add({a.mul({half,diff(mixed,orbital)}),spin_part}),
                       a.pow(mass_of(i.momentum),-1),a.pow(mass_of(k.momentum),-1)};
        } else {
            // For a minimal fermion pair the spin sum is the symmetric pair
            // of dyads |1>[2| + |2>[1|. Contract it into the momentum
            // difference and the two spin dyads of the massive vector pair.
            const auto f = left ? edge.b : edge.a, v = left ? edge.a : edge.b;
            const auto& slots = left ? *left : *right;
            const leg k=port(v,slots[0]), l=port(v,slots[1]);
            ids contributions;
            for (int slot : {0,1}) {
                int sign=1;
                const Id angle=leg_spinor(f,slot,true,sign), square=leg_spinor(f,1-slot,false,sign);
                auto fermion_momentum = [&](const leg& v) { return a.call("SpinorChain",{angle,mom(v.momentum),square}); };
                auto fermion_dyad = [&](const leg& v) {
                    return a.mul({a.integer(v.phase),a.call("SpinorChain",{angle,v.angle}),
                                  a.call("SpinorChain",{square,v.square})});
                };
                const Id orbital=a.mul({half,pair(k,l),diff(fermion_momentum(k),fermion_momentum(l))});
                const Id spin_part=diff(a.mul({spin_momentum(k,l),fermion_dyad(l)}),
                                        a.mul({spin_momentum(l,k),fermion_dyad(k)}));
                contributions.push_back(a.mul({a.integer(-sign),a.add({orbital,spin_part})}));
            }
            factors = {a.add(std::move(contributions)),a.pow(mass_of(k.momentum),-1)};
        }
        for (auto vertex : {edge.a,edge.b}) {
            std::unordered_map<Id,Id> cache;
            factors.push_back(kinematic(vertex,mdl.vertices()[tree.vertices[vertex].row].factor,cache));
            factors.push_back(vertex_color(a,mdl,tree,vertex,process));
        }
        return a.mul(std::move(factors));
    }
    Id fermion_current(size_t e) {
        const auto& edge = tree.edges[e];
        ids pieces;
        for (int i : {0, 1})
            for (int j : {0, 1}) {
                int sign = 1;
                auto l = leg_spinor(edge.a, i, true, sign), r = leg_spinor(edge.b, j, true, sign);
                auto ls = leg_spinor(edge.a, 1 - i, false, sign),
                     rs = leg_spinor(edge.b, 1 - j, false, sign);
                pieces.push_back(a.mul(
                    {a.integer(sign), a.call("SpinorChain", {l, r}), a.call("SpinorChain", {ls, rs})}));
            }
        ids values{a.add(std::move(pieces))};
        for (size_t v : {edge.a, edge.b}) {
            const auto& row = mdl.vertices()[tree.vertices[v].row];
            values.push_back(row.factor);
            values.push_back(vertex_color(a, mdl, tree, v, process));
        }
        return a.mul(std::move(values));
    }
    // In the mutual reference frame the equal-helicity cubic spin-one
    // current is proportional to (p_i-p_j)[ij]/<ij>, or the conjugate.
    // The two terms where an external wavefunction contracts with the other
    // momentum vanish. Contract the remaining dyad at a minimal fermion
    // vertex before eliminating any further internal spin indices.
    std::optional<Id> equal_vector_pair(std::size_t e, std::size_t g, std::size_t f) {
        if (!standard_current(f,e)) return {};
        const auto& fermion_row = mdl.vertices()[tree.vertices[f].row];
        if (mdl.particle(fermion_row.legs.front()).mass == "0") return {};
        const auto& v = tree.vertices[g];
        auto cubic = minimal_vector_corner(mdl,v,light);
        if (!cubic) return {};
        int i = v.slots[cubic->first_slot], j = v.slots[cubic->second_slot];
        if (i <= 0 || j <= 0) return {};
        Id k = a.integer(i), l = a.integer(j);
        auto bracket = [&](bool ang) {
            return a.call("SpinorChain",{external_spinor(k,helicity,ang),external_spinor(l,helicity,ang)});
        };
        auto insertion = [&](Id p) {
            ids words;
            for (int slot : {0,1}) {
                int phase = 1;
                auto left = leg_spinor(f,slot,true,phase), right = leg_spinor(f,1-slot,false,phase);
                words.push_back(a.mul({a.integer(phase),a.call("SpinorChain",{left,mom(p),right})}));
            }
            return a.add(std::move(words));
        };
        ids factors{a.exact(-cubic->normalization/2), bracket(cubic->angle), a.pow(bracket(!cubic->angle),-1),
                    a.add({insertion(k),a.mul({a.integer(-1),insertion(l)})})};
        for (auto vertex : {g,f}) {
            std::unordered_map<Id,Id> cache;
            factors.push_back(kinematic(vertex,mdl.vertices()[tree.vertices[vertex].row].factor,cache));
            factors.push_back(vertex_color(a,mdl,tree,vertex,process));
        }
        return a.mul(std::move(factors));
    }
    ids indices(Id label) const {
        const auto& n = a.node(label);
        return n.head == "Multiparticle" ? n.args : ids{label};
    }
    int missing_photon(const ids& labels) {
        std::vector<bool> used(mass.size());
        for (Id id : labels)
            for (Id n : indices(id))
                used.at(a.leg(n) - 1) = true;
        int missing = 0;
        for (size_t i = 0; i < used.size(); ++i)
            if (!used[i]) {
                if (missing) return 0;
                missing = int(i + 1);
            }
        return missing;
    }
    // On three-particle kinematics 2 q.p_i = m_j^2 - m_i^2 for a null q.
    // Equal spectator masses make both possible momentum reference insertions
    // identically singular, even away from any internal factorization pole.
    bool degenerate_three_point_reference(int photon) const {
        if (mass.size() != 3 || mass.at(photon - 1) != zero) return false;
        return mass[photon % 3] == mass[(photon + 1) % 3];
    }
    // A common frame must depend on the external process, never on the
    // particular tree. A diagonal cubic for v, i and anti-i makes the
    // reference normalization 2 p_v.p_i a candidate physical channel.
    bool can_emit(const std::string& vector, const std::string& leg) const {
        const auto conjugate = mdl.antiparticle(leg);
        for (const auto& v : mdl.vertices()) {
            if (v.pending_constructive_derivation || v.legs.size() != 3) continue;
            for (size_t j = 0; j < 3; ++j) {
                if (v.legs[j] != vector) continue;
                const auto& l = v.legs[(j + 1) % 3];
                const auto& r = v.legs[(j + 2) % 3];
                if ((l == leg && r == conjugate) || (r == leg && l == conjugate))
                    return true;
            }
        }
        return false;
    }
    int physical_spectator(int photon) {
        // Leave the four-point matching frame and individual pole charts
        // alone. If no massive emitter exists, keep the generic frame.
        if (shared_frame && physical && !channel && process.size() > 4)
            for (size_t i = 0; i < mass.size(); ++i)
                if (mass[i] != zero && can_emit(process.at(photon - 1), process[i]))
                    return int(i + 1);
        // Try massive momenta first. A massless momentum is also a valid
        // reference insertion when its two-leg invariant is generic here.
        for (bool massive : {true, false})
            for (size_t i = 0; i < mass.size(); ++i) {
                if ((mass[i] != zero) != massive || int(i + 1) == photon) continue;
                // Off its internal poles each emission must see the same
                // external photon wavefunction in every labeled tree.
                if (shared_frame) return int(i + 1);
                std::vector<int> pair{int(i + 1), photon};
                std::sort(pair.begin(), pair.end());
                auto label = group(pair);
                if (std::none_of(edges.begin(), edges.end(),
                                 [&](const auto& e) { return label == e.left || label == e.right; }))
                    return int(i + 1);
            }
        throw std::invalid_argument("no nondegenerate physical reference insertion for leg " +
                                    std::to_string(photon));
    }
    Id replace_stored_references(Id expr) {
        // A stored lower-point amplitude may have an explicit Xi in several
        // chains. Infer its external photon from the normalization bracket,
        // then use the same spin frame at every occurrence in this vertex.
        std::map<Id, std::set<int>> owners;
        std::set<std::pair<Id, bool>> visited;
        auto endpoint_ref = [&](Id id) {
            const auto& n = a.node(id);
            return n.head == "Spinor" && n.args.size() == 3 && n.args[0] == xi;
        };
        auto inspect = [&](auto& self, Id id, bool denom) -> void {
            if (!visited.emplace(id, denom).second) return;
            const auto& n = a.node(id);
            if (endpoint_ref(id)) {
                owners[n.args[2]];
                return;
            }
            if (denom && n.head == "SpinorChain" && n.args.size() == 2) {
                for (size_t j = 0; j < 2; ++j)
                    if (endpoint_ref(n.args[j])) {
                        const auto& other = a.node(n.args[1 - j]);
                        if (other.head == "Spinor" && other.args.size() == 3 && other.args[0] == helicity) {
                            int leg = a.leg(other.args[2]);
                            if (leg) owners[a.node(n.args[j]).args[2]].insert(leg);
                        }
                    }
            }
            if (n.head == "Power") {
                mpq_class p;
                self(self, n.args[0], a.number(n.args[1], p) && p < 0 ? !denom : denom);
            } else
                for (Id child : n.args)
                    self(self, child, denom);
        };
        inspect(inspect, expr, false);
        if (owners.empty()) return expr;
        // A stored Xi may be the only nonsingular description of a bare vertex.
        if (!light.empty() && degenerate_three_point_reference(light.front())) return expr;
        struct replacement {
            int spinor, insert;
        };
        std::map<Id, replacement> choices;
        for (const auto& [tag, associated] : owners) {
            if (light.empty())
                throw std::invalid_argument("no external helicity spinor for a stored reference");
            int owner = associated.empty() ? light.front() : *associated.begin();
            auto first = std::find(light.begin(), light.end(), owner);
            if (first == light.end())
                throw std::invalid_argument("reference normalization refers to a massive leg");
            int ref = 0;
            if (!physical && light.size() > 1) {
                size_t start = size_t(first - light.begin());
                for (size_t i = 1; i < light.size(); ++i)
                    if (!associated.count(light[(start + i) % light.size()])) {
                        ref = light[(start + i) % light.size()];
                        break;
                    }
            }
            choices[tag] = ref ? replacement{ref, 0} : replacement{owner, physical_spectator(owner)};
        }
        std::unordered_map<Id, Id> cache;
        auto rewrite = [&](auto& self, Id id) -> Id {
            if (auto it = cache.find(id); it != cache.end()) return it->second;
            const auto& n = a.node(id);
            Id out = id;
            if (n.head == "SpinorChain") {
                ids w;
                int sign = 1;
                for (size_t i = 0; i < n.args.size(); ++i) {
                    Id child = n.args[i];
                    if (!endpoint_ref(child)) {
                        w.push_back(child);
                        continue;
                    }
                    const auto& sp = a.node(child);
                    const auto r = choices.at(sp.args[2]);
                    bool ang = sp.args[1] == angle;
                    bool right = i + 1 == n.args.size();
                    if (r.insert && right) {
                        w.push_back(mom(a.integer(r.insert)));
                        sign = -sign;
                    }
                    w.push_back(external_spinor(a.integer(r.spinor), helicity, r.insert ? !ang : ang));
                    if (r.insert && !right) w.push_back(mom(a.integer(r.insert)));
                }
                out = a.mul({a.integer(sign), a.call(n.head, std::move(w))});
            } else if (endpoint_ref(id))
                throw std::invalid_argument("a reference spinor must be an endpoint of a chain");
            else if (n.compound) {
                ids args;
                for (Id child : n.args)
                    args.push_back(self(self, child));
                out = a.call(n.head, std::move(args));
            }
            cache.emplace(id, out);
            return out;
        };
        return rewrite(rewrite, expr);
    }
    Id external_x(Id id, std::unordered_map<Id, Id>& cache) {
        if (auto it = cache.find(id); it != cache.end()) return it->second;
        const auto& n = a.node(id);
        Id out = id;
        if ((is_x(n.head) || is_xt(n.head)) && n.args.size() == 2) {
            int photon = missing_photon(n.args);
            if (photon) {
                if (mass[photon - 1] != zero)
                    throw std::invalid_argument("the missing leg of an x factor must be massless");
                if (cyclic && mass_of(n.args[1]) != zero && degenerate_three_point_reference(photon))
                    return cache.emplace(id, id).first->second;
                bool ang = is_x(n.head);
                auto q = a.integer(photon);
                Id reference = external_spinor(a.integer(next_reference++), xi, ang);
                ids prefix{reference};
                if (cyclic) {
                    auto it = std::find(light.begin(), light.end(), photon);
                    if (light.size() > 1 && !physical)
                        prefix = {external_spinor(a.integer(light[(it - light.begin() + 1) % light.size()]),
                                                  helicity, ang)};
                    else
                        prefix = {external_spinor(q, helicity, !ang),
                                  mom(a.integer(physical_spectator(photon)))};
                }
                auto numerator = prefix, denominator = prefix;
                numerator.push_back(mom(n.args[1]));
                numerator.push_back(external_spinor(q, helicity, !ang));
                denominator.push_back(external_spinor(q, helicity, ang));
                out = a.mul({a.call("SpinorChain", std::move(numerator)), a.pow(mass_of(n.args[1]), -1),
                             a.pow(a.call("SpinorChain", std::move(denominator)), -1)});
            }
        } else if (n.compound && n.head != "ModelParameter") {
            ids args;
            for (Id x : n.args)
                args.push_back(external_x(x, cache));
            out = a.call(n.head, std::move(args));
        }
        cache.emplace(id, out);
        return out;
    }

  public:
    void use_frame(const adjoint_frame* f) { frame = f; }
    bool standard_port(std::size_t v, std::size_t i) { return standard_current(v,i); }
    void match_four_point_frame() { match_current = true; }
    sewing(Algebra& arena, const model& m, const std::vector<std::string>& p, const term& t, bool ch,
           bool refs, bool phys, bool emission)
        : a(arena), mdl(m), process(p), tree(t), channel(ch), cyclic(refs || phys), physical(phys), resolve_emission(emission),
          zero(a.integer(0)), one(a.integer(1)), angle(a.atom("\"Angle\"")), square(a.atom("\"Square\"")),
          spin(a.atom("\"Spin\"")), helicity(a.atom("\"Helicity\"")), xi(a.atom("\"Xi\"")),
          upper(a.atom("\"Upper\"")), lower(a.atom("\"Lower\"")) {
        for (size_t i = 0; i < p.size(); ++i) {
            mass.push_back(a.parse(m.particle(p[i]).mass));
            if (mass.back() == zero) light.push_back(i + 1);
        }
        for (const auto& edge : t.edges) {
            std::vector<int> other;
            for (size_t i = 0; i < mass.size(); ++i)
                if (!std::binary_search(edge.legs.begin(), edge.legs.end(), int(i + 1)))
                    other.push_back(i + 1);
            Id left = group(edge.legs), right = group(other);
            auto& particle = m.particle(edge.particle_a);
            bool left_first = edge.legs.front() == 1;
            Id aligned =
                ch || edge.legs.size() < other.size() || (edge.legs.size() == other.size() && left_first)
                    ? left
                    : right;
            edges.push_back({left, right, aligned, (ch || left_first) ? left : right,
                             a.parse(particle.mass), particle.mass != "0", particle.spin2});
        }
    }
    std::vector<size_t> currents(bool continue_vectors) {
        std::vector<size_t> out;
        for (size_t i = 0; i < edges.size(); ++i) {
            if (edges[i].massive || edges[i].spin != 2) continue;
            const auto& edge = tree.edges[i];
            auto has_current = [&](std::size_t v) {
                return standard_current(v,i) || (continue_vectors && vector_ports(v,i).has_value());
            };
            if (has_current(edge.a) && has_current(edge.b)) out.push_back(i);
        }
        return out;
    }
    // Sum the helicities only for actual partners with equal couplings
    // and the same assignment at every other vertex.
    bool matched_currents(const plan& row, const std::vector<std::size_t>& paired, bool vectors) {
        if (paired.empty() || paired.size() >= std::numeric_limits<std::size_t>::digits ||
            row.terms.size() != (std::size_t(1) << paired.size())) return false;
        std::set<std::vector<std::string>> assignments;
        for (const auto& other : row.terms) {
            if (other.sign != tree.sign || other.vertices.size() != tree.vertices.size() ||
                other.edges.size() != tree.edges.size()) return false;
            std::vector<std::string> helicities;
            for (auto e : paired) {
                const auto& alt = other.edges[e];
                const auto& cut = tree.edges[e];
                if (alt.legs != cut.legs || alt.a != cut.a || alt.b != cut.b ||
                    mdl.particle(alt.particle_a).name != mdl.particle(cut.particle_a).name) return false;
                helicities.push_back(alt.particle_a);
            }
            if (!assignments.insert(std::move(helicities)).second) return false;
            for (std::size_t v = 0; v < tree.vertices.size(); ++v) {
                const auto& lhs = tree.vertices[v];
                const auto& rhs = other.vertices[v];
                if (lhs.slots != rhs.slots ||
                    mdl.vertices()[lhs.row].factor != mdl.vertices()[rhs.row].factor) return false;
                if (lhs.row != rhs.row && std::none_of(paired.begin(), paired.end(), [&](auto e) {
                        return v == tree.edges[e].a || v == tree.edges[e].b;
                    })) return false;
            }
            if (sewing(a, mdl, process, other, channel, cyclic, physical, resolve_emission).currents(vectors) != paired)
                return false;
        }
        return true;
    }

    // A local term of a four-vector subamplitude is regular on the bridge
    // between two derivative cubics. It still has poles on the attached
    // currents. Remove *only* the bridge and span the three pairings of
    // the four dyads. The parent residues determine their coefficients.
    struct dyad { Id angle, square; int sign; std::optional<Id> momentum{}, weight{}; };
    // The adjoint sum has consumed these vertices and null helicities.
    // Its matter spin slots are still open, and no denominators are included.
    struct adjoint_product {
        Id numerator;
        std::set<std::size_t> vertices, joined_null;
    };
    struct contact_tensor {
        std::set<std::size_t> vertices, joined_null;
        ids pairings;
        bool external_null;
        std::vector<dyad> open;
        std::set<std::size_t> bridges;
    };
    std::optional<contact_tensor> uncontracted_contact(std::size_t bridge_index,
            const contact_weights& selected = {}, std::optional<std::size_t> incoming = {}) {
        const auto& line = edges[bridge_index];
        if (line.spin != 2) return {};
        const auto& bridge = tree.edges[bridge_index];
        shared_frame = true;
        std::vector<std::vector<dyad>> ports;
        std::optional<std::size_t> open_slot;
        std::set<std::size_t> bridges{bridge_index};
        bool external_null = false;
        std::set<std::size_t> used{bridge.a, bridge.b};
        std::set<std::size_t> joined_null;
        ids weight;
        // Each massive leg of a normalized cubic supplies one inverse mass.
        // A removed massive bridge has no remaining wavefunctions.
        if (line.massive) weight.push_back(a.pow(line.mass, 2));
        for (auto v : {bridge.a, bridge.b}) {
            const auto& vertex = tree.vertices[v];
            const auto& row = mdl.vertices()[vertex.row];
            if (row.legs.size() != 3) return {};
            for (const auto& name : row.legs) {
                const auto& p = mdl.particle(name);
                if (p.spin2 != 2 || p.color != 1) return {};
            }
            weight.push_back(row.factor);
            if (auto coefficient = massive_vector_cubic_factor(a, mdl, row)) {
                weight.push_back(*coefficient);
            } else {
                // A minimal null corner has x <ij>^2 or its conjugate.
                // Its two massive legs have equal masses. The second inverse
                // mass converts the second bracket into a mixed dyad.
                const auto pair = vector_ports(v);
                if (!pair) return {};
                weight.push_back(a.pow(a.parse(mdl.particle(row.legs[pair->front()]).mass), -1));
            }
            for (int i = 0; i < 3; ++i) {
                const int slot = vertex.slots[i];
                if (slot == -static_cast<int>(bridge_index + 1)) continue;
                auto& port = ports.emplace_back();
                if (mdl.particle(row.legs[i]).mass != "0") {
                    int s = 1;
                    const Id left = leg_spinor(v, i, true, s);
                    const Id right = leg_spinor(v, i, false, s);
                    port.push_back({left, right, s});
                } else {
                    if (slot > 0) {
                        // Open the same external polarization as in resolved_emission.
                        // For positive helicity use |xi>[q|/<xi q>, with the
                        // chiralities exchanged for negative helicity.
                        const bool positive = row.legs[i].back() == '+';
                        const Id q = a.integer(slot);
                        const Id ref = external_spinor(q, xi, positive);
                        const Id pol = external_spinor(q, helicity, !positive);
                        port.push_back({positive ? ref : pol, positive ? pol : ref, 1});
                        weight.push_back(a.pow(a.call("SpinorChain",
                            {ref, external_spinor(q, helicity, positive)}), -1));
                        external_null = true;
                        continue;
                    }
                    // A paired internal null line ends on the two chiral
                    // dyads of a minimal fermion current. Use both once.
                    const auto index = std::size_t(-slot - 1);
                    const auto& edge = tree.edges[index];
                    const auto f = edge.a == v ? edge.b : edge.a;
                    joined_null.insert(index);
                    // At a shared massless line, both ends can themselves
                    // be four-point contacts. Leave the child dyad open
                    // and contract it with its parent before any spin sum.
                    if (index == incoming) {
                        open_slot = ports.size()-1;
                        continue;
                    }
                    bool connected = false;
                    for (const auto& entry : selected) {
                        const auto& other = tree.edges[entry.first];
                        if (other.a != f && other.b != f) continue;
                        auto child = uncontracted_contact(entry.first, selected, index);
                        if (!child) return {};
                        connected = true;
                        port = std::move(child->open);
                        used.insert(child->vertices.begin(), child->vertices.end());
                        joined_null.insert(child->joined_null.begin(), child->joined_null.end());
                        bridges.insert(child->bridges.begin(), child->bridges.end());
                        external_null = external_null || child->external_null;
                        break;
                    }
                    if (connected) continue;
                    if (auto slots=vector_ports(f,index)) {
                        // Contract the remaining dyad of the current into the four-vector vertex.
                        used.insert(f);
                        weight.push_back(mdl.vertices()[tree.vertices[f].row].factor);
                        weight.push_back(vertex_color(a,mdl,tree,f,process));
                        auto dyad_at = [&](int j) {
                            int sign = 1;
                            auto l=leg_spinor(f,j,true,sign),r=leg_spinor(f,j,false,sign);
                            return dyad{l,r,sign};
                        };
                        const int j=(*slots)[0], k=(*slots)[1];
                        const int x=tree.vertices[f].slots[j], y=tree.vertices[f].slots[k];
                        const Id i=raw_label(f,x), h=raw_label(f,y);
                        auto u=dyad_at(j), w=dyad_at(k);
                        const Id half=a.exact(mpq_class(1,2));
                        auto spin = [&](const dyad& d,Id p,Id other,bool internal) {
                            auto into = [&](Id z) {return a.call("SpinorChain",{d.angle,mom(z),d.square});};
                            const Id co=internal ? a.add({into(other),a.mul({half,into(p)})}) : into(other);
                            return a.mul({a.integer(d.sign),co});
                        };
                        weight.push_back(a.pow(mass_of(i),-1));
                        const Id orbit=a.mul({half,a.integer(u.sign*w.sign),
                               a.call("SpinorChain",{u.angle,w.angle}),a.call("SpinorChain",{u.square,w.square})});
                        port.push_back({zero,zero,-1,i,orbit});
                        port.push_back({zero,zero,1,h,orbit});
                        w.weight=spin(u,i,h,x<0); u.weight=spin(w,h,i,y<0);
                        w.sign*=-1;
                        port.push_back(w); port.push_back(u);
                        continue;
                    }
                    if (!standard_current(f, index)) return {};
                    used.insert(f);
                    weight.push_back(mdl.vertices()[tree.vertices[f].row].factor);
                    weight.push_back(vertex_color(a, mdl, tree, f, process));
                    for (int j : {0, 1}) {
                        int s = 1;
                        const Id left = leg_spinor(f, j, true, s);
                        const Id right = leg_spinor(f, 1 - j, false, s);
                        port.push_back({left, right, s});
                    }
                }
            }
        }
        auto pair = [&](int i, int j) {
            ids terms;
            for (const auto& p : ports[i]) for (const auto& q : ports[j]) {
                const Id product = p.momentum && q.momentum ?
                    a.mul({a.integer(-2),a.call("MomProd",{*p.momentum,*q.momentum})}) :
                    p.momentum ? a.call("SpinorChain",{q.angle,mom(*p.momentum),q.square}) :
                    q.momentum ? a.call("SpinorChain",{p.angle,mom(*q.momentum),p.square}) :
                    a.mul({a.call("SpinorChain", {p.angle, q.angle}),a.call("SpinorChain", {p.square, q.square})});
                terms.push_back(a.mul({a.integer(p.sign*q.sign),p.weight.value_or(one),q.weight.value_or(one),product}));
            }
            return a.add(std::move(terms));
        };
        const Id common = a.mul(std::move(weight));
        ids results;
        std::vector<dyad> open;
        constexpr std::array<int,4> pairings[] = {{0,1,2,3}, {0,2,3,1}, {0,3,1,2}};
        for (int i = 0; i < 3; ++i) {
            const auto& order = pairings[i];
            if (!open_slot) {
                results.push_back(a.mul({common, pair(0,order[1]), pair(order[2],order[3])}));
                continue;
            }
            const auto coefficient = selected.at(bridge_index)[i];
            if (coefficient == 0) continue;
            const auto slot = std::find(order.begin(),order.end(),*open_slot)-order.begin();
            const auto closed = slot < 2 ? 2 : 0;
            const Id scale = a.mul({common, a.exact(coefficient), pair(order[closed],order[closed+1])});
            // The dyad paired with the parent line remains open. The
            // other two ports have already been contracted into scale.
            const auto partner = slot % 2 == 0 ? slot+1 : slot-1;
            for (auto term : ports[order[partner]]) {
                term.weight = a.mul({scale, term.weight.value_or(one)});
                open.push_back(term);
            }
        }
        return contact_tensor{std::move(used), std::move(joined_null),
                              std::move(results), external_null, std::move(open), std::move(bridges)};
    }

    // Keep each local tensor's spin slots open until every disjoint local
    // insertion in this tree has been chosen. Contract the common internal
    // line only once. This includes trees with two quartics at six points.
    std::optional<Id> contract_contacts(const std::vector<contact_tensor>& contacts,
                                        ids factors, const std::vector<std::size_t>& paired,
                                        const adjoint_product* adjoint = nullptr) {
        std::set<std::size_t> used, removed, joined;
        if (adjoint) {
            used = adjoint->vertices;
            joined = adjoint->joined_null;
            factors.push_back(adjoint->numerator);
        }
        bool references = false;
        factors.push_back(a.integer(tree.sign));
        for (const auto& tensor : contacts) {
            for (auto v : tensor.vertices) if (!used.insert(v).second) return {};
            removed.insert(tensor.bridges.begin(),tensor.bridges.end());
            joined.insert(tensor.joined_null.begin(),tensor.joined_null.end());
            references = references || tensor.external_null;
        }
        for (auto e : paired) {
            if (removed.count(e) || joined.count(e)) continue;
            const auto& edge = tree.edges[e];
            if (used.count(edge.a) || used.count(edge.b)) return {};
            used.insert(edge.a);
            used.insert(edge.b);
            joined.insert(e);
            const auto left = vector_ports(edge.a, e), right = vector_ports(edge.b, e);
            factors.push_back(left || right ? massive_vector_current(e, left, right) : fermion_current(e));
        }
        for (std::size_t i = 0; i < edges.size(); ++i) {
            if (removed.count(i)) continue;
            if (!edges[i].massive && edges[i].spin == 2 && !joined.count(i)) return {};
            factors.push_back(a.pow(den(edges[i]),-1));
        }
        for (std::size_t v = 0; v < tree.vertices.size(); ++v)
            if (!used.count(v)) factors.push_back(vertex_value(v));
        Id out = a.mul(std::move(factors));
        for (std::size_t i = 0; i < edges.size(); ++i) {
            if (removed.count(i)) continue;
            const auto& e = edges[i];
            if (e.massive && e.spin == 2) out = sew_vector_current(a, out, e.aligned, e.mass, den(e));
            else if (e.massive && e.spin > 0) out = sew_spin(a, out, e.aligned, e.mass, e.spin);
            else if (!e.massive && e.spin == 1) out = sew_weyl_current(a, out, e.aligned, light, cyclic);
        }
        return references && cyclic ? replace_stored_references(out) : out;
    }
    ids vector_contacts(std::size_t i, const std::vector<std::size_t>& paired) {
        auto tensor = uncontracted_contact(i);
        if (!tensor) return {};
        std::vector<contact_tensor> contacts;
        contacts.push_back(std::move(*tensor));
        ids results;
        for (auto p : contacts.front().pairings) {
            auto value = contract_contacts(contacts, {p}, paired);
            if (!value) return {};
            results.push_back(*value);
        }
        return results;
    }
    Id weighted_contacts(const contact_weights& selected, const std::vector<std::size_t>& paired,
                         const adjoint_product* adjoint = nullptr) {
        contact_weights chosen;
        std::set<std::size_t> endpoints;
        ids terms;
        auto emit = [&]() {
            std::vector<contact_tensor> components;
            std::set<std::size_t> contracted;
            ids factors;
            for (const auto& [index, weights] : chosen) {
                if (contracted.count(index)) continue;
                auto t = uncontracted_contact(index, chosen);
                if (!t) throw std::invalid_argument("Unresolved open vector attachment");
                contracted.insert(t->bridges.begin(), t->bridges.end());
                ids pairings;
                for (int i = 0; i < 3; ++i)
                    if (weights[i] != 0) pairings.push_back(a.mul({a.exact(weights[i]), t->pairings[i]}));
                factors.push_back(a.add(std::move(pairings)));
                components.push_back(std::move(*t));
            }
            auto term = contract_contacts(components, std::move(factors), paired, adjoint);
            if (!term) throw std::invalid_argument("Unresolved current attached to matched contact");
            const int sign = (edges.size()-chosen.size())%2 ? -1 : 1;
            terms.push_back(a.mul({a.integer(sign), *term}));
        };
        // Ordinary sewing already emitted the unmodified tree. Here the
        // mixed tree is built entirely from the open adjoint product.
        if (adjoint) {
            endpoints = adjoint->vertices;
            emit();
        }
        // Enumerate nonempty matchings, counting each pair of compatible
        // local corrections once. Overlapping bridges share a cubic vertex.
        auto match = [&](auto& self, auto first) -> void {
            for (auto i = first; i != selected.end(); ++i) {
                const auto& edge = tree.edges[i->first];
                if (endpoints.count(edge.a) || endpoints.count(edge.b)) continue;
                chosen.insert(*i);
                endpoints.insert(edge.a);
                endpoints.insert(edge.b);
                emit();
                self(self, std::next(i));
                chosen.erase(i->first);
                endpoints.erase(edge.a);
                endpoints.erase(edge.b);
            }
        };
        match(match, selected.begin());
        return a.add(std::move(terms));
    }
    int chirality(std::size_t v) {
        const auto& row = mdl.vertices()[tree.vertices[v].row];
        if (row.legs.size() != 3) return 0;
        for (const auto& leg : row.legs) if (mdl.particle(leg).mass != "0") return 0;
        int kinds = 0;
        std::set<Id> seen;
        auto visit = [&](auto& self, Id id) -> void {
            if (kinds == 3 || !seen.insert(id).second) return;
            const auto& n = a.node(id);
            if (n.head == "Spinor") {
                if (n.args.size() != 3 || n.args[0] != helicity) kinds = 3;
                else kinds |= n.args[1] == angle ? 1 : 2;
            } else if (n.head == "Mom" || n.head == "MomProd" || is_x(n.head) || is_xt(n.head))
                kinds = 3;
            else for (Id child : n.args) self(self,child);
        };
        visit(visit,row.expression);
        return kinds == 3 ? 0 : kinds;
    }
    std::pair<int, int> branch() {
        // A chiral three-point amplitude has support on only one of the two
        // complex branches of its null pole. Tag its own two external legs,
        // independently of how many null spectators the other amplitude has.
        if (process.size() != 4 && !channel) return {};
        if (tree.vertices.size() != 2 || edges.size() != 1 || edges.front().massive)
            return {};
        auto left = chirality(0), right = chirality(1);
        if (light.size() == 4 && process.size() == 4) return {left, right};
        // At six points and above, even an entirely massless cut can
        // pair a chiral cubic with a rational lower amplitude. Evaluating
        // that product on its unsupported branch can introduce a 0/0.
        // Preserve the existing four- and five-point continuations.
        const bool separate = process.size() >= 6 ||
            (light.size() < process.size() && (process.size() > 4 || light.size() == 2));
        if (channel && separate && (left || right)) {
            chiral_vertex = left ? 0 : 1;
            chiral_kind = left ? left : right;
            for (int leg : tree.vertices[*chiral_vertex].slots)
                if (leg > 0) chiral_legs.push_back(leg);
            std::sort(chiral_legs.begin(), chiral_legs.end());
        }
        return {};
    }
    // A basis element is either |a>[b| or the intermediate momentum
    // whose contraction with |a>[b| is <a|P|b]. No spinor is assigned
    // to a momentum away from its mass shell.
    struct source { Id angle, square, momentum, weight; };
    using current = std::vector<source>;
    // Cyclic order is taken from the three-point bracket monomial. Reversing
    // it also reverses the adjoint color tensor.
    struct port_set {
        std::array<int,3> port;
        mpq_class normalization;
    };
    std::optional<Id> gauge_tree(const std::string& species, const mpq_class& contact,
                                 const std::vector<std::size_t>& paired, const contact_weights& selected) {
        std::map<std::size_t,port_set> nodes;
        std::vector<bool> used(tree.vertices.size());
        shared_frame = true;
        ids factors;
        for(std::size_t v=0; v<tree.vertices.size(); ++v) {
            const auto& vert=tree.vertices[v];
            const auto& row=mdl.vertices()[vert.row];
            if (vert.slots.size()!=3 || !std::all_of(row.legs.begin(),row.legs.end(),
                [&](const auto& l){return mdl.particle(l).name == species;})) continue;
            const auto c=minimal_vector_cubic(mdl,vert);
            if(!c) return {};
            int i=c->first_slot,j=c->second_slot,k=3-i-j;
            nodes[v]={{vert.slots[i],vert.slots[j],vert.slots[k]},c->normalization};
        }
        if(nodes.empty())return {};
        // With only minimal gauge cubics, a shared angle (or square)
        // reference makes all external dyads mutually orthogonal. If a
        // single helicity differs, choose that leg as the common reference
        // for the other legs. Each current remains in the span of the
        // external dyads, so the final contraction vanishes identically.
        if (process.size() > 4 && nodes.size() == tree.vertices.size()) {
            const std::size_t plus = std::count(process.begin(), process.end(), species);
            if (std::min(plus, process.size()-plus) < 2) return zero;
        }
        // Root each compressed component at its matter attachment.
        // The ordinary path retains the original last terminal port.
        std::map<std::size_t,int,std::greater<std::size_t>> anchors;
        auto adjacent=[&](std::size_t v,int s){
            const auto& e=tree.edges.at(-s-1);
            return e.a==v?e.b:e.a;
        };
        for(const auto& [v,node]:nodes) {
            used[v]=true;
            factors.push_back(a.exact(-node.normalization/2));
            for(int s:node.port){
                if(s<0) {
                    auto other=adjacent(v,s);
                    if(nodes.count(other))continue;
                    if(!standard_current(other,-s-1))return {};
                    used[other]=true;
                }
                if (!frame || (!frame->pure() && s<0)) anchors[v]=s;
            }
        }
        // A second null exchange may join two of the matter vertices
        // outside the gauge subtree. Its complete helicity sum supplies
        // both vertex factors and both colors, exactly once.
        std::vector<bool> contracted(tree.vertices.size());
        for (auto i : paired) {
            const auto& edge = tree.edges[i];
            if (used[edge.a] || used[edge.b] || contracted[edge.a] || contracted[edge.b]) return {};
            contracted[edge.a] = contracted[edge.b] = true;
            // A local insertion may absorb this exchange. Defer it until
            // the matching is known, including the empty matching.
            if (!selected.empty()) continue;
            const auto left = vector_ports(edge.a,i), right = vector_ports(edge.b,i);
            factors.push_back(left || right ? massive_vector_current(i,left,right) : fermion_current(i));
        }
        for (std::size_t i = 0; i < edges.size(); ++i) {
            const auto& edge = tree.edges[i];
            if (!edges[i].massive && edges[i].spin == 2 && !nodes.count(edge.a) &&
                !nodes.count(edge.b) && !std::binary_search(paired.begin(),paired.end(),i)) return {};
        }
        auto momentum=[&](std::size_t v,int slot){
            return source{zero,zero,raw_label(v,slot),one};
        };
        std::map<std::array<Id,3>,Id> insertions;
        auto insertion = [&](const source& u, Id p) {
            if (!frame || !frame->pure()) return a.call("SpinorChain",{u.angle,mom(p),u.square});
            const std::array<Id,3> key{u.angle,p,u.square};
            auto [it,fresh] = insertions.emplace(key,zero);
            if (fresh) it->second = frame->insertion(a,u.angle,u.square,indices(p));
            return it->second;
        };
        auto contract=[&](const source& u,const source& w){
            const auto p=u.momentum, q=w.momentum;
            Id pair;
            // With <ij>[ij] = -2 p_i.p_j for null momenta, the pairing
            // of two insertion sources is -2 P.Q.
            if (p!=zero && q!=zero) pair=a.mul({a.integer(-2),a.call("MomProd",{p,q})});
            else if (p!=zero) pair=insertion(w,p);
            else if (q!=zero) pair=insertion(u,q);
            else if (frame && (u.angle==w.angle || u.square==w.square)) return zero;
            else pair=a.mul({a.call("SpinorChain",{u.angle,w.angle}),a.call("SpinorChain",{u.square,w.square})});
            return a.mul({u.weight,w.weight,pair});
        };
        auto dot=[&](const current& left,const current& right) {
            ids values;
            for (const auto& l:left)for(const auto& r:right)values.push_back(contract(l,r));
            return a.add(std::move(values));
        };
        auto port_current=[&](std::size_t v,int slot) {
            current result;
            if(slot>0) {
                const Id q=a.integer(slot);
                const bool plus=mdl.particle(process[slot-1]).name==process[slot-1];
                const Id ref=frame ? frame->ref(a,plus) : external_spinor(q,xi,plus);
                const Id ph=external_spinor(q,helicity,!plus);
                result.push_back({plus?ref:ph,plus?ph:ref,zero,
                    frame ? one : a.pow(a.call("SpinorChain",{ref,external_spinor(q,helicity,plus)}),-1)});
            }else{
                auto f=adjacent(v,slot);
                for(int i : {0,1}) {
                    int sign=1;
                    Id left=leg_spinor(f,i,true,sign),right=leg_spinor(f,1-i,false,sign);
                    result.push_back({left,right,zero,a.integer(sign)});
                }
            }
            return result;
        };
        auto ordered=[&](std::size_t v,int slot){
            const auto& p=nodes.at(v).port;
            for(unsigned i=0;i<3;++i)if(p[i]==slot)return std::array<int,2>{p[(i+1)%3],p[(i+2)%3]};
            throw std::logic_error("missing adjoint port");
        };
        auto add=[&](current& c,const current& x,Id coeff) {
            if (frame && coeff==zero) return;
            for(auto u:x) {
                u.weight=a.mul({u.weight,coeff});
                c.push_back(u);
            }
        };
        auto diff=[&](Id x, Id y){return a.add({x,a.mul({a.integer(-1),y})});};
        std::map<std::pair<std::size_t,int>,current> partial;
        std::set<std::size_t> covered;
        // All-like currents in a fixed-end color ladder (Berends and Giele,
        // Nucl. Phys. B306, 759). Sorting the first leaf fixes a Jacobi
        // basis. A reversed cubic flips the sign. Non-ladders contribute
        // through the ordered coefficient of the retained ladders.
        struct word {
            int hand, orientation;
            std::vector<int> legs;
        };
        auto homogeneous = [&](auto& self, std::size_t v, int parent) -> std::optional<word> {
            covered.insert(v);
            auto side = [&](int s) -> std::optional<word> {
                if (s > 0) return word{frame->sign[s],1,{s}};
                const auto next = adjacent(v,s);
                if (!nodes.count(next)) return {};
                return self(self,next,s);
            };
            const auto [x,y] = ordered(v,parent);
            auto l = side(x), r = side(y);
            if (!l || !r || l->hand != r->hand) return {};
            int parity = l->orientation*r->orientation;
            if (r->legs.size()>1 || (l->legs.size()==1 && l->legs.front()>r->legs.front())) {
                std::swap(l,r);
                parity = -parity;
            }
            if (r->legs.size()>1 || l->legs.front()>r->legs.front()) parity = 0;
            l->orientation = parity;
            l->legs.insert(l->legs.end(),r->legs.begin(),r->legs.end());
            return l;
        };
        auto ladder = [&](const word& w) {
            current result;
            if (!w.orientation) return result;
            const bool angle = w.hand>0;
            const auto& legs = w.legs;
            // With a_i=<Q i> the ordered splits telescope by Schouten:
            // sum_{r=i}^{j-1} <r,r+1>/(a_r a_{r+1})=<i j>/(a_i a_j).
            // Thus -sum_{i<j}<ij>[ij]=P^2 cancels before evaluation.
            ids factors{a.integer(w.orientation), a.pow(a.integer(2),legs.size()-1)};
            for (std::size_t i=1; i<legs.size(); ++i) {
                const Id bracket = a.call("SpinorChain",{frame->spinor(a,legs[i-1],angle),
                                                         frame->spinor(a,legs[i],angle)});
                factors.push_back(a.pow(bracket,-1));
                if (i+1 < legs.size()) factors.push_back(frame->alpha(a,legs[i],angle));
            }
            const Id scale = a.mul(std::move(factors)), ref = frame->ref(a,angle);
            for (int i : legs) {
                const Id sp = frame->spinor(a,i,!angle);
                result.push_back({angle?ref:sp, angle?sp:ref, zero,
                                  a.mul({scale,frame->alpha(a,i,angle)})});
            }
            return result;
        };
        int bridge = 0;
        auto grow=[&](auto& self,std::size_t v,int parent)->const current& {
            const auto key=std::make_pair(v,parent);
            if(partial.count(key))return partial.at(key);
            covered.insert(v);
            if (frame && parent < 0)
                if (const auto w = homogeneous(homogeneous, v, parent))
                    return partial.emplace(key,ladder(*w)).first->second;
            const auto [x,y]=ordered(v,parent);
            auto branch=[&](std::size_t at,int s)->current{
                return s<0 && nodes.count(adjacent(at,s)) ? self(self,adjacent(at,s),s) : port_current(at,s);
            };
            const auto left=branch(v,x),right=branch(v,y);
            const current px{momentum(v,x)},py{momentum(v,y)},pp{momentum(v,parent)};
            auto& out=partial[key];
            Id lr=dot(left,right);
            add(out,px,lr);
            add(out,py,a.mul({a.integer(-1),lr}));
            add(out,right,diff(dot(py,left),dot(pp,left)));
            add(out,left,diff(dot(pp,right),dot(px,right)));
            // Contract the local four-point pairing across a single bridge.
            // Its inverse propagator cancels that bridge alone. At the next
            // step this port is already consumed, so only disjoint contacts
            // can occur together.
            if(contact!=0) for(int s:{x,y}) {
                if(s>=0||!nodes.count(adjacent(v,s)))continue;
                const auto child=adjacent(v,s);
                const auto [u,w]=ordered(child,s);
                const auto l=branch(child,u),r=branch(child,w);
                const auto& spectator=s==x?right:left;
                const Id local=a.mul({a.exact(s==x?-contact:contact),frame ? one : den(edges[-s-1])});
                add(out,l,a.mul({local,dot(r,spectator)}));
                add(out,r,a.mul({a.integer(-1),local,dot(l,spectator)}));
            }
            // The branch owns its parent denominator. A local contact
            // connects the grandchildren directly, bypassing that edge
            // even when the cubic branch has collapsed to a ladder.
            if (frame && parent<0 && parent!=bridge)
                for (auto& u : out) u.weight=a.mul({u.weight,a.pow(den(edges[-parent-1]),-1)});
            return out;
        };
        // Root a pure gauge tree between the two chiralities. If the
        // cut separates two homogeneous sets, both half-currents supply
        // a factor of P^2. One survives in the numerator. Otherwise use
        // a mixed cut so no maximal homogeneous branch is split.
        if (frame && frame->pure()) {
            const int total = std::count(frame->sign.begin(),frame->sign.end(),1);
            for (std::size_t i=0; i<edges.size(); ++i) {
                const auto& e = tree.edges[i];
                const int np = std::count_if(e.legs.begin(),e.legs.end(),[&](int j){return frame->sign[j]>0;});
                const int nm = int(e.legs.size()) - np;
                const int other = int(process.size()) - total;
                const bool mixed = np && nm;
                if (mixed != (np<total && nm<other)) continue;
                bridge = -int(i+1);
                const auto& l = grow(grow,e.a,bridge);
                const auto& r = grow(grow,e.b,bridge);
                if (!mixed) {
                    // On this bridge the two contact pairings are equal.
                    // Each contraction is an outer product in the two
                    // common spinors, so its two-by-two determinant is zero.
                    factors.push_back(a.mul({frame->helicity_invariant(a),dot(l,r)}));
                    break;
                }
                const Id scale = a.pow(den(edges[i]),-1);
                const auto ends = [&](std::size_t v) {
                    auto side = [&](int s) { return s<0 ? grow(grow,adjacent(v,s),s) : port_current(v,s); };
                    const auto [x,y] = ordered(v,bridge);
                    return std::make_pair(side(x),side(y));
                };
                const auto [x,y] = ends(e.a);
                const auto [u,w] = ends(e.b);
                const Id local = diff(a.mul({dot(x,u),dot(y,w)}),a.mul({dot(x,w),dot(y,u)}));
                factors.push_back(a.add({a.mul({scale,dot(l,r)}),a.mul({a.exact(contact),local})}));
                break;
            }
        }
        // A matter line may connect several disconnected gauge subtrees.
        // Complete each one's internal helicity sum before sewing that line.
        for (const auto& [root,anchor] : anchors) {
            if (covered.count(root)) continue;
            const auto& result=grow(grow,root,anchor);
            factors.push_back(replace_stored_references(dot(result,port_current(root,anchor))));
        }
        if(covered.size()!=nodes.size())return {};
        for(std::size_t v=0;v<tree.vertices.size();++v) {
            if (contracted[v]) continue;
            if (!used[v]) {
                if (selected.empty()) factors.push_back(vertex_value(v));
                continue;
            }
            std::unordered_map<Id,Id> cache;
            factors.push_back(kinematic(v,mdl.vertices()[tree.vertices[v].row].factor,cache));
            factors.push_back(vertex_color(a,mdl,tree,v,process));
        }
        if (!selected.empty()) {
            adjoint_product product{a.mul(std::move(factors)), {}, {}};
            for (std::size_t v = 0; v < used.size(); ++v)
                if (used[v]) product.vertices.insert(v);
            for (const auto& [vertex, node] : nodes)
                for (int slot : node.port)
                    if (slot < 0) product.joined_null.insert(-slot-1);
            return weighted_contacts(selected, paired, &product);
        }
        for (std::size_t i=0; i<edges.size(); ++i) {
            const auto& edge = tree.edges[i];
            if (frame) {
                // A collapsed ladder owns even the internal gauge edges
                // that grow did not visit. At a matter port only the root
                // propagator is included by grow. Every other matter port
                // still needs its propagator, once for the whole current.
                const int slot = -int(i+1);
                if ((nodes.count(edge.a) && nodes.count(edge.b)) ||
                    partial.count({edge.a,slot}) || partial.count({edge.b,slot})) continue;
            }
            factors.push_back(a.pow(den(edges[i]),-1));
        }
        factors.push_back(a.integer(tree.edges.size()%2?-tree.sign:tree.sign));
        Id value=a.mul(std::move(factors));
        for(const auto& e:edges) {
            if (e.massive && e.spin == 2)
                value = sew_vector_current(a,value,e.aligned,e.mass,den(e));
            else if (e.massive && e.spin > 0)
                value = sew_spin(a,value,e.aligned,e.mass,e.spin);
            else if (!e.massive && e.spin == 1)
                value = sew_weyl_current(a,value,e.aligned,light,cyclic);
        }
        return value;
    }

    std::optional<current_junction> junction() {
        for (std::size_t v=0; v<tree.vertices.size(); ++v) {
            const auto& vertex=tree.vertices[v];
            auto cubic=minimal_vector_corner(mdl,vertex,{});
            if (!cubic) continue;
            const auto& row=mdl.vertices()[vertex.row];
            // This currently contracts the antisymmetric adjoint color tensor.
            if (!std::all_of(row.legs.begin(),row.legs.end(),[&](const auto& s){ return mdl.particle(s).color == 8; }))
                continue;
            current_junction j{v,{},{},{},*cubic,zero};
            const int i=cubic->first_slot, k=cubic->second_slot, l=3-i-k;
            const std::array<int,3> slots{i,k,l};
            ids weights{a.exact(cubic->normalization), row.factor};
            if ((k>l) != (l>i)) weights.push_back(a.integer(-1));
            bool okay=true;
            for (unsigned f=0; f<3; ++f) {
                const auto e=std::size_t(-vertex.slots[slots[f]]-1);
                const auto& edge=tree.edges[e];
                const auto other=edge.a==v ? edge.b : edge.a;
                if (!standard_current(other,e)) {okay=false;break;}
                const auto& endpoint=mdl.vertices()[tree.vertices[other].row];
                if (mdl.particle(endpoint.legs.front()).mass=="0") {okay=false;break;}
                j.neighbors[f]=other;
                j.edges[f]=e;
                j.helicities[f]=mdl.particle(row.legs[slots[f]]).name==row.legs[slots[f]];
                weights.push_back(endpoint.factor);
            }
            if (!okay) continue;
            j.weight=a.mul(std::move(weights));
            return j;
        }
        return {};
    }

    // A fermion current has two Weyl dyads, one for each assignment of
    // angle/square endpoints. Keep the contractions factored in
    // sum_cyclic (J_i.J_j) (P_i-P_j).J_k, with the elementary vertex's
    // normalization, external Fermi sign and complete color tensor.
    Id joined_word(const current_junction& j) {
        ids cyclic_terms;
        auto current_dot=[&](unsigned i,unsigned k) {
            ids terms;
            for (unsigned f : {0,1}) for(unsigned g : {0,1}) {
                int sign=1;
                auto l=leg_spinor(j.neighbors[i],f,true,sign),r=leg_spinor(j.neighbors[k],g,true,sign);
                auto ls=leg_spinor(j.neighbors[i],1-f,false,sign),rs=leg_spinor(j.neighbors[k],1-g,false,sign);
                terms.push_back(a.mul({a.integer(sign),a.call("SpinorChain",{l,r}),a.call("SpinorChain",{ls,rs})}));
            }
            return a.add(std::move(terms));
        };
        auto insertion=[&](unsigned i,unsigned k) {
            ids terms;
            Id p=mom(raw_label(j.center,-int(j.edges[i]+1)));
            for(unsigned f : {0,1}) {
                int sign=1;
                auto l=leg_spinor(j.neighbors[k],f,true,sign),r=leg_spinor(j.neighbors[k],1-f,false,sign);
                terms.push_back(a.mul({a.integer(sign),a.call("SpinorChain",{l,p,r})}));
            }
            return a.add(std::move(terms));
        };
        for(unsigned i=0;i<3;++i){
            const auto k=(i+1)%3,l=(i+2)%3;
            cyclic_terms.push_back(a.mul({current_dot(i,k),a.add({insertion(i,l),a.mul({a.integer(-1),insertion(k,l)})})}));
        }
        ids factors{a.exact(-j.cubic.normalization/2), a.add(std::move(cyclic_terms))};
        for(auto v : {j.center,j.neighbors[0],j.neighbors[1],j.neighbors[2]}) {
            std::unordered_map<Id,Id> cache;
            factors.push_back(kinematic(v,mdl.vertices()[tree.vertices[v].row].factor,cache));
            factors.push_back(vertex_color(a,mdl,tree,v,process));
        }
        return a.mul(std::move(factors));
    }
    Id run(const std::vector<size_t>& paired, bool continue_vector_currents, bool mutual_vectors,
           const current_junction* center=nullptr, sewing_batch* batch=nullptr) {
        shared_frame = continue_vector_currents;
        ids factors;
        std::vector<bool> skip(tree.vertices.size());
        int sign = tree.sign;
        if (!channel && tree.edges.size() % 2)
            sign = -sign; // i per vertex and propagator; strip the overall i
        if (center) {
            skip[center->center]=true;
            for(auto n : center->neighbors) skip[n]=true;
            factors.push_back(joined_word(*center));
        }
        if (mutual_vectors) {
            for (std::size_t i = 0; i < edges.size(); ++i) {
                if (edges[i].massive || edges[i].spin != 2) continue;
                const auto& edge = tree.edges[i];
                for (const auto& ends : {std::make_pair(edge.a,edge.b),std::make_pair(edge.b,edge.a)}) {
                    if (auto current = equal_vector_pair(i,ends.first,ends.second)) {
                        skip[edge.a] = skip[edge.b] = true;
                        factors.push_back(*current);
                        break;
                    }
                }
            }
        }
        for (size_t i : paired) {
            auto& e = tree.edges[i];
            skip[e.a] = skip[e.b] = true;
            const auto left = continue_vector_currents ? vector_ports(e.a,i) : std::nullopt;
            const auto right = continue_vector_currents ? vector_ports(e.b,i) : std::nullopt;
            if (left || right) factors.push_back(massive_vector_current(i,left,right));
            else factors.push_back(fermion_current(i));
        }
        for (size_t v = 0; v < tree.vertices.size(); ++v)
            if (!skip[v]) factors.push_back(vertex_value(v));
        for (auto& e : edges)
            factors.push_back(a.pow(den(e), -1));
        if (channel) factors.push_back(a.pow(a.atom("ConstructiveDiagrams`z"), -1));
        factors.push_back(a.integer(sign));
        Id out = a.mul(std::move(factors));
        if (batch && !chiral_vertex) {
            std::vector<spin_cut> cuts;
            for (const auto& e : edges) {
                if (e.massive && e.spin > 0)
                    cuts.push_back({a.node(e.aligned).args.size(), e.aligned, e.mass, den(e), e.spin});
            }
            if (batch->collect(out, std::move(cuts))) return zero;
        }
        for (const auto& e : edges) {
            if (continue_vector_currents && e.massive && e.spin == 2)
                out = sew_vector_current(a, out, e.aligned, e.mass, den(e));
            else if (e.massive && e.spin > 0)
                out = sew_spin(a, out, e.aligned, e.mass, e.spin);
            else if (continue_vector_currents && !e.massive && e.spin == 1 && !chiral_vertex)
                out = sew_weyl_current(a, out, e.aligned, light, cyclic);
            else if (!e.massive && e.spin > 0 && !chiral_vertex)
                out = sew_null_spin(a, out, e.aligned, light, cyclic);
        }
        std::unordered_map<Id, Id> cache;
        return external_x(out, cache);
    }
};
} // namespace

std::vector<Id> vector_contact_basis(Algebra& a, const model& m, const std::vector<std::string>& legs,
                                     const plan& row, bool replace_references, bool physical_references,
                                     std::vector<std::size_t>* bridges) {
    if (bridges) bridges->clear();
    if (row.terms.empty()) return {};
    const auto& tree = row.terms.front();
    sewing work(a, m, legs, tree, false, replace_references, physical_references, true);
    const auto paired = work.currents(true);
    if (paired.empty() ? row.terms.size() != 1 : !work.matched_currents(row, paired, true)) return {};
    ids out;
    for (std::size_t i = 0; i < tree.edges.size(); ++i) {
        if (m.particle(tree.edges[i].particle_a).mass == "0" &&
            std::find(paired.begin(), paired.end(), i) == paired.end()) return {};
    }
    for (std::size_t i = 0; i < tree.edges.size(); ++i) {
        auto terms = work.vector_contacts(i, paired);
        if (bridges && !terms.empty()) bridges->push_back(i);
        out.insert(out.end(), terms.begin(), terms.end());
    }
    return out;
}

Id matched_vector_contacts(Algebra& a, const model& m, const std::vector<std::string>& p, const plan& row,
                           const contact_weights& selected) {
    sewing work(a, m, p, row.terms.front(), false, true, true, true);
    const auto paired = work.currents(true);
    if (paired.empty() ? row.terms.size() != 1 : !work.matched_currents(row, paired, true))
        throw std::invalid_argument("Unresolved helicity assignments on a matched contact tree");
    return work.weighted_contacts(selected, paired);
}

std::optional<Id> sew_adjoint_tree(Algebra& a, const model& m, const std::vector<std::string>& p,
                                  const plan& row, const std::string& species, const mpq_class& contact,
                                  const adjoint_frame* frame, const contact_weights& selected) {
    // The common frame owns some denominators. Mixed vector contacts
    // require the ordinary frame throughout the amplitude.
    if (row.terms.empty() || (frame && !selected.empty())) return {};
    const auto& base = row.terms.front();
    const auto is_node = [&](const vertex& v) {
        const auto& legs = m.vertices()[v.row].legs;
        return legs.size() == 3 && std::all_of(legs.begin(),legs.end(),
            [&](const auto& leg){ return m.particle(leg).name == species; });
    };
    if (std::none_of(base.vertices.begin(),base.vertices.end(),is_node)) return {};
    // Use the cyclic reference only for the pure four-adjoint contact
    // calibration. When matter emits an adjoint pair, its exchange trees
    // and the cubic gauge junction must use the same physical reference.
    const bool physical = p.size() != 4 || !std::all_of(base.vertices.begin(),base.vertices.end(),is_node);
    sewing work(a,m,p,base,false,true,physical,true);
    work.use_frame(frame);
    const auto paired = work.currents(true);
    // Check every spectator helicity sum independently at fixed helicities
    // on the gauge subtree. Only then can the subtree use one representative
    // of each group without counting the spectator couplings twice.
    std::map<std::vector<std::string>,plan> groups;
    if (!paired.empty()) {
        for (const auto& t : row.terms) {
            if (t.edges.size() != base.edges.size()) return {};
            std::vector<std::string> key;
            for (std::size_t i = 0; i < t.edges.size(); ++i)
                if (!std::binary_search(paired.begin(),paired.end(),i)) key.push_back(t.edges[i].particle_a);
            groups[key].terms.push_back(t);
        }
        for (const auto& [key,group] : groups) {
            sewing peer(a,m,p,group.terms.front(),false,true,physical,true);
            if (!peer.matched_currents(group,paired,true)) return {};
        }
    }
    // The helicity assignments must describe one topology with the same
    // couplings and the same spectator vertices. A current sums its internal
    // states once, before color orientations are separated.
    for (const auto& term : row.terms) {
        if (term.vertices.size()!=base.vertices.size() || term.edges.size()!=base.edges.size() ||
            term.sign!=base.sign) return {};
        for (std::size_t k=0; k<term.edges.size(); ++k) {
            const auto& left=base.edges[k];
            const auto& right=term.edges[k];
            if (left.legs!=right.legs || left.a!=right.a || left.b!=right.b ||
                m.particle(left.particle_a).name!=m.particle(right.particle_a).name) return {};
        }
        for (std::size_t i=0; i<term.vertices.size(); ++i) {
            const auto& ref=base.vertices[i];
            const auto& vertex=term.vertices[i];
            const auto& actual=m.vertices()[vertex.row];
            if (actual.pending_constructive_derivation) return {};
            if (ref.row==vertex.row && ref.slots==vertex.slots) continue;
            if (std::any_of(paired.begin(),paired.end(),[&](auto k) {
                    return i==base.edges[k].a || i==base.edges[k].b;
                })) {
                if (ref.slots!=vertex.slots || m.vertices()[ref.row].factor!=actual.factor) return {};
                continue;
            }
            const auto& source=m.vertices()[ref.row];
            if (source.factor!=actual.factor || source.legs.size()!=3 || actual.legs.size()!=3 ||
                !std::is_permutation(ref.slots.begin(),ref.slots.end(),vertex.slots.begin(),vertex.slots.end()))
                return {};
            for (unsigned j=0; j<3; ++j)
                if (actual.legs[j]!=source.legs[j] && (m.particle(actual.legs[j]).name!=species ||
                    m.particle(source.legs[j]).name!=species)) return {};
            if (m.particle(source.legs.front()).name==species) {
                const auto left=minimal_vector_cubic(m, ref), right=minimal_vector_cubic(m,vertex);
                if (!left || !right || left->normalization!=right->normalization) return {};
            } else {
                if (ref.slots!=vertex.slots || vertex.slots[2]>=0 ||
                    !sewing(a,m,p,term,false,true,true,true).standard_port(i,-vertex.slots[2]-1)) return {};
            }
        }
    }
    return work.gauge_tree(species, contact, paired, selected);
}

std::optional<Id> sew_vector_junction(Algebra& a,const model& m,const std::vector<std::string>& process,const plan& row) {
    if (row.terms.size()!=6) return {};
    const auto& base=row.terms.front();
    sewing initial(a,m,process,base,false,true,true,true);
    const auto first=initial.junction();
    if (!first) return {};
    std::set<std::vector<std::size_t>> helicities;
    for (const auto& term : row.terms) {
        if (term.sign!=base.sign || term.vertices.size()!=base.vertices.size() || term.edges.size()!=base.edges.size()) return {};
        sewing work(a,m,process,term,false,true,true,true);
        auto candidate=work.junction();
        if (!candidate || candidate->center!=first->center || candidate->weight!=first->weight) return {};
        std::vector<std::size_t> positive;
        for (unsigned i=0;i<3;++i){
            auto edge=candidate->edges[i];
            auto f=std::find(first->edges.begin(),first->edges.end(),edge);
            if (f==first->edges.end() || first->neighbors[std::distance(first->edges.begin(),f)]!=candidate->neighbors[i] ||
                term.edges[edge].legs!=base.edges[edge].legs) return {};
            if (candidate->helicities[i]) positive.push_back(edge);
        }
        if (positive.size()!=1 && positive.size()!=2) return {};
        std::sort(positive.begin(),positive.end());
        if (!helicities.insert(positive).second) return {};
        for (std::size_t v=0;v<term.vertices.size();++v) {
            if (m.vertices()[term.vertices[v].row].pending_constructive_derivation) return {};
            if (v==first->center) continue;
            if (term.vertices[v].slots!=base.vertices[v].slots) return {};
            if (std::find(first->neighbors.begin(),first->neighbors.end(),v)==first->neighbors.end() &&
                term.vertices[v].row!=base.vertices[v].row) return {};
        }
    }
    return initial.run({},true,false,&*first);
}
Id sew(Algebra& a, const model& m, const std::vector<std::string>& p, const plan& row, bool channel,
       bool cyclic, bool phys, bool emission) {
    return sew(a, m, p, row, channel, cyclic, phys, emission, false);
}
Id sew(Algebra& a, const model& m, const std::vector<std::string>& p, const plan& row, bool channel,
       bool cyclic, bool phys, bool emission, bool continue_vector_currents) {
    return sew(a,m,p,row,channel,cyclic,phys,emission,continue_vector_currents,false);
}
static Id sew_impl(Algebra& a, const model& m, const std::vector<std::string>& p, const plan& row, bool channel,
                   bool cyclic, bool phys, bool emission, bool continue_vector_currents, bool mutual_vectors,
                   bool match_current, sewing_batch* batch=nullptr, const adjoint_frame* frame=nullptr) {
    for (const auto& tree : row.terms)
        for (const auto& vertex : tree.vertices)
            if (m.vertices().at(vertex.row).pending_constructive_derivation)
                throw std::domain_error("Sewing requires a lower amplitude pending a constructive derivation");
    ids expressions;
    std::vector<std::pair<int, int>> branches;
    for (size_t i = 0; i < row.terms.size(); ++i) {
        const auto& term = row.terms[i];
        sewing work(a, m, p, term, channel, cyclic, phys, emission);
        work.use_frame(frame);
        if (match_current) work.match_four_point_frame();
        auto [left, right] = work.branch();
        if (left && left == right) continue;
        auto paired = work.currents(continue_vector_currents);
        if (work.matched_currents(row, paired, continue_vector_currents))
            return work.run(paired, continue_vector_currents, mutual_vectors, nullptr, batch);
        expressions.push_back(work.run({}, continue_vector_currents, mutual_vectors, nullptr, batch));
        branches.emplace_back(left, right);
    }
    if (channel && branches.size() == 2 && branches[0].first && branches[0].second &&
        branches[0].first == branches[1].second && branches[0].second == branches[1].first)
        if (auto common = common_four_null_continuation(a, expressions[0], expressions[1])) return *common;
    return a.add(std::move(expressions));
}
Id sew(Algebra& a, const model& m, const std::vector<std::string>& p, const plan& row, bool channel,
       bool cyclic, bool phys, bool emission, bool continue_vector_currents, bool mutual_vectors,
       const adjoint_frame* frame) {
    return sew_impl(a, m, p, row, channel, cyclic, phys, emission, continue_vector_currents, mutual_vectors, false, nullptr, frame);
}

bool shareable_tree(Algebra& a, const model& m, const std::vector<std::string>& p, const plan& row) {
    // An unresolved null-spin ratio needs its own reference continuation
    // and its own interning order. Certified pairs have already eliminated it.
    const auto& t = row.terms.front();
    std::vector<std::size_t> null;
    bool massive = false;
    for (std::size_t i = 0; i < t.edges.size(); ++i) {
        const auto& particle = m.particle(t.edges[i].particle_a);
        if (!particle.spin2) continue;
        if (particle.mass == "0") null.push_back(i);
        else massive = true;
    }
    if (!massive || null.empty()) return massive && row.terms.size() == 1;
    sewing work(a, m, p, t, false, true, true, true);
    return work.currents(true) == null && work.matched_currents(row, null, true);
}

Id sew_into_batch(Algebra& a, const model& m, const std::vector<std::string>& p, const plan& row,
                  sewing_batch& batch, const adjoint_frame* frame) {
    return sew_impl(a, m, p, row, false, true, true, true, true, false, false, &batch, frame);
}

Id sew_four_point_current(Algebra& a, const model& m, const std::vector<std::string>& p, const plan& row) {
    if (p.size() != 4) throw std::invalid_argument("Expected a four-point calibration tree");
    return sew_impl(a, m, p, row, false, true, true, true, true, false, true);
}
} // namespace hepcat::generation
