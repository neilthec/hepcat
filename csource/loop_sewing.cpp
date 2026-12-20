#include "loop_sewing.hpp"

#include <algorithm>
#include <array>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>

namespace hepcat::loop_sewing {
namespace {

mask first(mask x) { return x & -x; }
bool single(mask x) { return x && x == first(x); }
unsigned label(mask x) { return static_cast<unsigned>(__builtin_ctzll(x)); }

sewing_model prepare(const model& m) {
    if (m.is_feynman()) throw std::invalid_argument("One-loop sewing requires a constructive model");
    return make_sewing_model(m);
}

// Select the first branch by the lowest label it contains. No factorial
// for identical children: their labelled sets distinguish them already.
template<class Visitor>
void partitions(mask left, unsigned count, std::array<mask,3>& parts, const Visitor& visit,
                unsigned offset = 0) {
    if (count == 1) {
        parts[offset] = left;
        visit(parts);
        return;
    }
    const mask anchor = first(left), other = left ^ anchor;
    for (mask rest = other; rest; rest = (rest-1) & other) {
        parts[offset] = left ^ rest;
        partitions(rest, count-1, parts, visit, offset+1);
    }
}

using children = std::vector<const current*>;
struct match {
    const interaction* block;
    std::string incoming, next;
};
using lookup = std::map<species, std::vector<match>>;
using currents = std::map<std::string, current>;
using candidates = std::map<std::string, std::vector<corner>>;

} // namespace

struct planner::index {
    generation::matched_vertices blocks;
    std::vector<interaction> families;
    std::map<std::string, std::string> canonical, anti;
    std::map<std::string, int> flow; // +1 particle, -1 antiparticle, 0 boson
    lookup roots, pairs;

    explicit index(const sewing_model& prepared) : blocks(prepared.blocks) {
        const model& m = blocks.vertices;
        if (m.is_feynman() || prepared.elementary.is_feynman())
            throw std::invalid_argument("Only constructive sewing blocks can close a loop");
        std::set<std::string> names;
        for (const auto& p : m.particles()) {
            names.insert(p.name);
            names.insert(p.antiname);
        }
        for (const auto& p : m.particles()) {
            const auto& a = p.name;
            const auto& b = p.antiname;
            const bool polarization = p.spin2 == 2 && p.mass == "0" && a.size() > 2 &&
                a[a.size()-2] == '.' && (a.back() == '+' || a.back() == '-') &&
                b == a.substr(0,a.size()-1) + (a.back() == '+' ? "-" : "+") &&
                !names.count(a.substr(0,a.size()-2));
            canonical[a] = a;
            canonical[b] = polarization ? a : b;
            anti[a] = polarization ? a : b;
            anti[b] = a;
            flow[a] = p.spin2 % 2;
            flow[b] = -flow[a];
        }

        std::map<species, interaction> grouped;
        auto family = [&](species ports) -> interaction& {
            if (ports.size() != 3 && ports.size() != 4)
                throw std::invalid_argument("Expected local cubic or quartic sewing inputs");
            int positive = 0, negative = 0;
            for (auto& field : ports) {
                field = canonical.at(field);
                if (flow.at(field) && anti.at(field) == field)
                    throw std::invalid_argument("Self-conjugate fermion flow is not implemented");
                positive += flow.at(field) > 0;
                negative += flow.at(field) < 0;
            }
            if (positive != negative || positive > 1)
                throw std::invalid_argument("Sewing requires oriented fermion bilinears");
            std::sort(ports.begin(), ports.end());
            auto& group = grouped[ports];
            group.ports = std::move(ports);
            return group;
        };
        for (std::size_t i = 0; i < m.vertices().size(); ++i) {
            const auto& v = m.vertices()[i];
            if (v.pending_constructive_derivation)
                throw std::invalid_argument("Unresolved constructive sewing input");
            family(v.legs).rows.push_back(i);
        }
        for (const auto& item : blocks.open_contacts)
            family(item.first).open_contacts.push_back(item.first);
        for (const auto& item : blocks.adjoint_contacts)
            family(species(4,item.first)).adjoint_contact = item.first;
        for (auto& item : grouped) families.push_back(std::move(item.second));

        // An open tree has one free port, a loop corner has two. Permute
        // distinct species only. The children are read in external-label order.
        for (const auto& block : families) {
            auto p = block.ports;
            do {
                roots[{p.begin()+1,p.end()}].push_back({&block, {}, anti.at(p[0])});
                pairs[{p.begin()+2,p.end()}].push_back({&block, p[0], anti.at(p[1])});
            } while (std::next_permutation(p.begin(),p.end()));
        }
    }
    struct walk;
};

// All state is local to a traversal. A subset can have many different free
// ends, and each of those is a sum of smaller, already memoized currents.
struct planner::index::walk {
    const index& db;
    const species& legs;
    options opt;
    mask all;
    std::map<mask, currents> memo;
    std::map<mask, candidates> cache;
    cycle path;
    std::vector<int> flows;

    walk(const index& data, const species& process, options opts)
        : db(data), legs(process), opt(opts) {
        if (legs.empty() || legs.size() > 64)
            throw std::invalid_argument("One-loop sewing needs 1 to 64 external labels");
        all = ~mask{} >> (64-legs.size());
        for (const auto& leg : legs) {
            if (!db.canonical.count(leg)) throw std::invalid_argument("Unknown sewing particle " + leg);
            flows.push_back(db.flow.at(leg));
        }
        path.corners.reserve(legs.size());
    }

    template<class Visitor>
    void combine(const std::array<mask,3>& sets, unsigned count, const lookup& table,
                 const Visitor& visit) {
        std::array<const currents*,3> choices{};
        for (unsigned i=0; i<count; ++i) {
            if (opt.proper_only && !single(sets[i])) return;
            if (opt.amputate_external && legs.size() >= 3 && single(all ^ sets[i])) return;
            choices[i] = &trees(sets[i]);
            if (choices[i]->empty()) return;
        }
        species fields(count);
        children selected(count);
        auto choose = [&](auto& self, unsigned i) -> void {
            if (i == count) {
                auto it = table.find(fields);
                if (it != table.end())
                    for (const auto& m : it->second) visit(m, selected);
                return;
            }
            for (const auto& [name, subtree] : *choices[i]) {
                fields[i] = name;
                selected[i] = &subtree;
                self(self, i+1);
            }
        };
        choose(choose,0);
    }

    const currents& trees(mask leaves) {
        auto [it, fresh] = memo.try_emplace(leaves);
        currents& out = it->second;
        if (!fresh) return out;
        if (single(leaves)) {
            const auto& name = db.canonical.at(legs[label(leaves)]);
            out.emplace(name, current{leaves,legs[label(leaves)],{}});
            return out;
        }
        std::array<mask,3> parts{};
        for (unsigned n : {2u,3u})
            partitions(leaves, n, parts, [&](const auto& sets) {
                combine(sets,n,db.roots,[&](const match& m, const children& arms) {
                    auto& sum = out.try_emplace(m.next,current{leaves,m.next,{}}).first->second;
                    sum.terms.push_back({m.block, arms});
                });
            });
        return out;
    }

    const candidates& corners(mask leaves) {
        auto [it, fresh] = cache.try_emplace(leaves);
        candidates& out = it->second;
        if (!fresh) return out;
        std::array<mask,3> parts{};
        for (unsigned n : {1u,2u}) {
            if (leaves == all && n == 1 && legs.size()>1 && !opt.include_one_point_insertions)
                continue;
            partitions(leaves,n,parts,[&](const auto& sets) {
                combine(sets,n,db.pairs,[&](const match& m, const children& arms) {
                    out[m.incoming].push_back({leaves,m.next,{m.block,arms}});
                });
            });
        }
        return out;
    }

    // Fix rotation by label zero. For three or more corners, fix reflection
    // by the first external labels at its two neighbours. Reversing a cycle
    // also conjugates all links. Distinct charge flows must survive.
    bool representative() {
        const auto& c = path.corners;
        path.symmetry_divisor = 1;
        if (c.size() > 2) return first(c[1].leaves) < first(c.back().leaves);
        const auto& reflected = db.anti.at(c.back().next);
        if (c.front().next == reflected) path.symmetry_divisor = 2;
        return c.front().next <= reflected;
    }

    using visitor = std::function<bool(const cycle&)>;
    bool extend(mask left, const std::string& start, const std::string& incoming,
                bool closed, const visitor& emit) {
        if (!left) {
            if (incoming != start || !representative()) return true;
            path.closed_fermion = closed;
            return emit(path);
        }
        const mask fixed = path.corners.empty() ? first(left) : 0;
        const mask available = left ^ fixed;
        auto try_set = [&](mask set) {
            const auto& choices = corners(set);
            auto append = [&](const auto& item) {
                for (const auto& c : item.second) {
                    const auto& initial = fixed ? item.first : start;
                    if (set == left && c.next != initial) continue;
                    path.corners.push_back(c);
                    path.corners.back().shift = set == left ? 0 : all ^ left ^ set;
                    if (!extend(left ^ set, initial, c.next, closed && db.flow.at(c.next), emit))
                        return false;
                    path.corners.pop_back();
                }
                return true;
            };
            if (!fixed) {
                const auto it = choices.find(incoming);
                return it == choices.end() || append(*it);
            }
            for (const auto& item : choices) if (!append(item)) return false;
            return true;
        };
        if (opt.proper_only) {
            // At most two single external legs can attach at a local join.
            for (mask i = fixed ? fixed : left; i; i ^= first(i)) {
                const auto a = first(i);
                if (!try_set(a)) return false;
                for (mask j = fixed ? available : i ^ a; j; j ^= first(j))
                    if (!try_set(a | first(j))) return false;
            }
        } else {
            // Ascending subsets give early results before building large currents.
            mask rest = fixed ? 0 : first(available);
            for (;;) {
                if (!try_set(rest | fixed)) return false;
                if (rest == available) break;
                rest = (rest-available) & available;
            }
        }
        return true;
    }

    bool run(const visitor& emit) {
        if (std::accumulate(flows.begin(),flows.end(),0) != 0) return true;
        return extend(all,{}, {},true,emit);
    }

    void orient(configuration& result) const;
    bool expand(configuration& result, children& pending,
                const std::function<bool(const configuration&)>& emit) const;
};

// Follow open spinor ends, including through flavour-changing interactions.
// A composite current has at most one free fermion end. Its lowest label
// indexes a scratch slot which we can overwrite after joining its children.
void planner::index::walk::orient(configuration& result) const {
    result.endpoints.clear();
    result.exchange_sign = 1;
    std::array<int,64> ends;
    for (unsigned i=0; i<flows.size(); ++i) ends[i] = flows[i] ? static_cast<int>(i) : -1;
    auto pair = [&](int a, int b) {
        if (a < 0 || b < 0 || flows[a]*flows[b] != -1)
            throw std::logic_error("Mismatched open fermion ends");
        if (flows[a]<0) std::swap(a,b);
        result.endpoints.emplace_back(a,b);
    };
    auto reduce = [&](const join& j) {
        int open = -1;
        for (const auto* child : j.children) {
            const int end = ends[label(child->leaves)];
            if (end < 0) continue;
            if (open < 0) open = end;
            else { pair(open,end); open = -1; }
        }
        return open;
    };
    for (auto it = result.branches.rbegin(); it != result.branches.rend(); ++it)
        ends[label(it->first->leaves)] = reduce(*it->second);

    // Start just after a boson so an open fermion chain never wraps.
    const auto& cs = result.loop.corners;
    std::size_t start = 0;
    if (!result.loop.closed_fermion)
        while (db.flow.at(cs[start].next)) ++start;
    int open = -1;
    for (std::size_t i=1; i<=cs.size(); ++i) {
        const auto& c = cs[(start+i)%cs.size()];
        const int end = reduce(c.attachment);
        if (end >= 0) {
            if (open < 0) open = end;
            else { pair(open,end); open = -1; }
        }
    }
    if (open >= 0) throw std::logic_error("Unclosed fermion line");
    std::sort(result.endpoints.begin(), result.endpoints.end());
    mask seen = 0;
    for (const auto& line : result.endpoints) {
        const mask bit = mask{1} << line.second;
        if (__builtin_parityll(seen & ~(bit-1))) result.exchange_sign *= -1;
        seen |= bit;
    }
}

bool planner::index::walk::expand(configuration& result, children& pending,
                         const std::function<bool(const configuration&)>& emit) const {
    if (pending.empty()) {
        orient(result);
        return emit(result);
    }
    const current* root = pending.back();
    pending.pop_back();
    const auto size = pending.size();
    for (const auto& term : root->terms) {
        result.branches.emplace_back(root,&term);
        for (const auto* child : term.children)
            if (!child->terms.empty()) pending.push_back(child);
        if (!expand(result,pending,emit)) return false;
        pending.resize(size);
        result.branches.pop_back();
    }
    pending.push_back(root);
    return true;
}

planner::planner(const model& m) : planner(prepare(m)) {}
planner::planner(const sewing_model& prepared) : data_(std::make_shared<index>(prepared)) {}
const generation::matched_vertices& planner::blocks() const { return data_->blocks; }
const std::vector<interaction>& planner::interactions() const { return data_->families; }

const std::string& planner::internal_field(const std::string& name) const {
    return data_->canonical.at(name);
}
const std::string& planner::conjugate(const std::string& name) const {
    return data_->anti.at(name);
}

bool planner::for_each_cycle(const species& legs, const std::function<bool(const cycle&)>& emit,
                             options opt) const {
    if (!emit) throw std::invalid_argument("Missing sewing visitor");
    index::walk search(*data_,legs,opt);
    return search.run(emit);
}

bool planner::for_each_configuration(const species& legs,
                             const std::function<bool(const configuration&)>& emit, options opt) const {
    if (!emit) throw std::invalid_argument("Missing sewing visitor");
    index::walk search(*data_,legs,opt);
    configuration result{search.path,{},{}};
    children pending;
    return search.run([&](const cycle& c) {
        pending.clear();
        for (const auto& v : c.corners)
            for (const auto* arm : v.attachment.children)
                if (!arm->terms.empty()) pending.push_back(arm);
        return search.expand(result,pending,emit);
    });
}

} // namespace hepcat::loop_sewing
