#include "color_basis.hpp"
#include "chart_scalar.hpp"
#include "validation_color.hpp"

#include <algorithm>
#include <map>
#include <tuple>

namespace hepcat::validation_detail {

// Resolve internal adjoint sums with SU(3) completeness. The external
// fundamental legs come first, then the row and column of each external
// generator. A matching of these open ends represents a product of deltas.
std::optional<color_flows> color_network::flows(const std::vector<int>& reps) const {
    std::vector<unsigned> pin(reps.size());
    unsigned ends = 0;
    for (int dim : {3,8})
        for (size_t i=0; i<reps.size(); ++i)
            if (std::abs(reps[i])==dim) {
                pin[i] = ends;
                ends += dim==3 ? 1 : 2;
            }
    if (ends > 24 || ends%2) return {};
    unsigned size = ends;
    std::vector<bool> used(reps.size()), commutator(indices.size());
    std::vector<unsigned> next(indices.size());
    for (size_t i=0; i<indices.size(); ++i) {
        const auto& idx = indices[i];
        if (idx.leg<0) {
            next[i] = size;
            size += idx.dimension==3 ? 1 : 4;
        } else {
            if (idx.incidence!=1 || used[idx.leg]) return {};
            used[idx.leg]=true;
            next[i]=pin[idx.leg];
        }
    }
    for (size_t i=0; i<reps.size(); ++i)
        if (std::abs(reps[i])>1 && !used[i]) return {};

    using edges = std::vector<std::pair<unsigned,unsigned>>;
    struct choice { edges first, second; mpq_class ratio; };
    std::vector<choice> choices;
    edges fixed;
    color_number scale(1);
    for (const auto& t : tensors) {
        std::vector<unsigned> p;
        for (int s : t.slots) {
            p.push_back(next[s]);
            if (indices[s].dimension==8) next[s]+=2;
            if (t.type==kind::structure) commutator[s]=true;
        }
        if (t.type==kind::generator) {
            fixed.emplace_back(p[0],p[2]);
            fixed.emplace_back(p[1],p[2]+1);
        } else if (t.type==kind::structure) {
            // f(a,b,c) = -2i Tr([B_a,B_b] B_c).
            scale *= color_number(0,-2);
            const unsigned a=p[0], b=p[1], c=p[2];
            choices.push_back({{{a+1,b},{b+1,c},{c+1,a}},{{a+1,c},{c+1,b},{b+1,a}},-1});
        } else if (t.type==kind::delta && indices[t.slots[0]].dimension==3) {
            fixed.emplace_back(p[0],p[1]);
        } else {
            if (t.type==kind::delta) scale *= mpq_class(2); // 2 Tr(B_a B_b)
            if (p.empty()) scale *= mpq_class(3);
            for (size_t i=0; i<p.size(); ++i) fixed.emplace_back(p[i]+1,p[(i+1)%p.size()]);
        }
    }
    for (int s : sums) {
        if (indices[s].dimension!=8) continue;
        const unsigned a=next[s]-4, b=a+2;
        scale /= mpq_class(2);
        // Sum T_ij T_kl = (delta_il delta_jk - delta_ij delta_kl/3)/2.
        // The singlet cancels if either generator is in a commutator.
        if (commutator[s]) {
            fixed.emplace_back(a,b+1);
            fixed.emplace_back(a+1,b);
        } else choices.push_back({{{a,b+1},{a+1,b}},{{a,a+1},{b,b+1}},mpq_class(-1,3)});
    }

    // Limit branching for pathological graphs and retain the explicit
    // projector as a fallback for tensors outside this representation.
    std::vector<unsigned> project;
    for (size_t s=0; s<indices.size(); ++s)
        if (indices[s].leg>=0 && indices[s].dimension==8 && !commutator[s])
            project.push_back(pin[indices[s].leg]);
    if (choices.size()+project.size()>16) return {};

    struct lines {
        std::vector<unsigned> parent;
        color_number weight;
        unsigned root(unsigned i) const {
            while (parent[i]!=i) i=parent[i];
            return i;
        }
        void link(const edges& links) {
            for (auto [i,j] : links) {
                i=root(i); j=root(j);
                if (i==j) weight *= mpq_class(3); // a closed fundamental loop
                else parent[i]=j;
            }
        }
    };
    lines initial{{},scale};
    for (unsigned i=0; i<size; ++i) initial.parent.push_back(i);
    initial.link(fixed);
    color_flows out;
    auto visit = [&](auto&& self, size_t depth, lines state) -> void {
        if (depth<choices.size()) {
            const auto& fork=choices[depth];
            auto other=state;
            other.weight *= fork.ratio;
            other.link(fork.second);
            state.link(fork.first);
            self(self,depth+1,std::move(state));
            self(self,depth+1,std::move(other));
            return;
        }
        color_pairing pair(ends);
        std::vector<unsigned> start(size,ends);
        for (unsigned i=0; i<ends; ++i) {
            auto& j=start[state.root(i)];
            if (j==ends) j=i;
            else { pair[i]=j; pair[j]=i; }
        }
        out[pair]+=state.weight;
    };
    visit(visit,0,std::move(initial));
    // Apply the traceless projector once per open generator. This leaves
    // fixed colors unchanged and makes the external Gram contraction a
    // simple overlay of two matchings, with one factor 1/2 per adjoint.
    for (unsigned i : project) {
        color_flows next;
        for (const auto& [flow,w] : out) {
            const auto x=flow[i], y=flow[i+1];
            if (x==i+1 || w==color_number{}) continue;
            next[flow]+=w;
            auto singlet=flow;
            singlet[i]=i+1; singlet[i+1]=i;
            singlet[x]=y; singlet[y]=x;
            next[singlet]-=w/mpq_class(3);
        }
        out=std::move(next);
    }
    for (auto it=out.begin(); it!=out.end();)
        if (it->second==color_number{}) it=out.erase(it);
        else ++it;
    return out;
}

namespace {
unsigned loop_factor(const color_pairing& a, const color_pairing& b) {
    unsigned visited=0, multiplicity=1;
    for (unsigned i=0; i<a.size(); ++i) {
        if (visited & (1u<<i)) continue;
        unsigned j=i;
        do {
            visited |= (1u<<j) | (1u<<a[j]);
            j=b[a[j]];
        } while (j!=i);
        multiplicity*=3;
    }
    return multiplicity;
}

// Products of commutators often have just two opposite weights. In that
// case accumulate the signed loop count exactly before touching rationals.
bool unit_signs(const color_flows& terms, std::vector<int>& signs) {
    const auto& first=terms.begin()->second;
    const auto opposite=-first;
    for (const auto& term : terms) {
        if (term.second==first) signs.push_back(1);
        else if (term.second==opposite) signs.push_back(-1);
        else return false;
    }
    return true;
}
} // namespace

color_number color_overlap(const color_flows& left, const color_flows& right, unsigned adjoints) {
    if (left.empty() || right.empty()) return {};
    const mpq_class denominator(1u<<adjoints);
    if (sizeof(long)>=8 && left.size()*right.size()>=16) {
        std::vector<int> x,y;
        if (unit_signs(left,x) && unit_signs(right,y)) {
            // At most 2^16 matchings on either side, at most 3^12 per pair.
            long count=0;
            size_t i=0;
            for (const auto& l : left) {
                size_t j=0;
                for (const auto& r : right)
                    count+=long(x[i]*y[j++])*loop_factor(l.first,r.first);
                ++i;
            }
            return std::conj(left.begin()->second)*right.begin()->second*mpq_class(mpq_class(count)/denominator);
        }
    }
    color_number result{};
    for (const auto& [a,x] : left)
        for (const auto& [b,y] : right)
            result+=(std::conj(x)*y)*mpq_class(loop_factor(a,b));
    return result/denominator;
}

// With W the assignment-by-tensor matrix and M the positive external
// color metric, ker(W* M W)=ker(W). The pivot rows of this Gram matrix
// therefore test all signed linear identities, including interferences.
// Only build the row of a tensor when its residual norm is nonzero.
std::optional<std::vector<std::vector<color_number>>> independent_color_rows(
    const std::vector<color_network>& networks, const std::vector<int>& reps) {
    // Internal dummy names and the order of equivalent tensors can differ
    // across helicities. Contract their common matching only once.
    using key = std::vector<std::tuple<color_pairing,mpq_class,mpq_class>>;
    std::map<key,size_t> index;
    std::vector<color_flows> flows;
    std::vector<std::pair<size_t,color_number>> columns;
    for (const auto& network : networks) {
        auto f=network.flows(reps);
        if (!f) return {};
        key signature;
        const auto scale=f->empty() ? color_number(1) : f->begin()->second;
        for (auto& [pair,weight] : *f) {
            weight/=scale;
            signature.emplace_back(pair,weight.real(),weight.imag());
        }
        const auto [it,added]=index.emplace(std::move(signature),flows.size());
        if (added) flows.push_back(std::move(*f));
        columns.emplace_back(it->second,scale);
    }
    const unsigned adjoints=std::count_if(reps.begin(),reps.end(),[](int d){return std::abs(d)==8;});
    std::vector<std::vector<color_number>> rows;
    std::vector<mpq_class> norms;
    std::vector<size_t> pivots;
    const size_t count=flows.size();
    for (size_t i=0; i<count; ++i) {
        auto norm=color_overlap(flows[i],flows[i],adjoints);
        for (size_t k=0; k<rows.size(); ++k)
            norm-=std::conj(rows[k][i])*rows[k][i]*norms[k];
        if (norm==color_number{}) continue;
        if (norm.imag()!=0 || norm.real()<=0)
            throw std::logic_error("invalid SU(3) Gram pivot");
        std::vector<color_number> row(count);
        row[i]=color_number(1);
        for (size_t j=i+1; j<count; ++j) {
            auto z=color_overlap(flows[i],flows[j],adjoints);
            for (size_t k=0; k<rows.size(); ++k)
                z-=std::conj(rows[k][i])*rows[k][j]*norms[k];
            row[j]=z/norm.real();
        }
        norms.push_back(norm.real());
        pivots.push_back(i);
        rows.push_back(std::move(row));
    }
    // Use sparse coefficient rows instead of unnecessarily dense overlaps
    // in the subsequent kinematic checks.
    for (size_t k=rows.size(); k>0; --k) {
        const auto pivot=pivots[k-1];
        for (size_t i=0; i<k-1; ++i) {
            const auto factor=rows[i][pivot];
            if (factor==color_number{}) continue;
            for (size_t j=pivot; j<count; ++j)
                rows[i][j]-=factor*rows[k-1][j];
        }
    }
    for (auto& row : rows) {
        std::vector<color_number> expanded;
        expanded.reserve(columns.size());
        for (const auto& [id,scale] : columns)
            expanded.push_back(row[id]*scale);
        row=std::move(expanded);
    }
    return rows;
}
} // namespace hepcat::validation_detail

namespace hepcat {
namespace {
using chart_detail::Scalar;

Id scalar_expression(Algebra& a, const Scalar& x) {
    if (x.c[1] || x.c[3])
        throw std::logic_error("unexpected radical in SU(3) decomposition");
    return a.add({a.exact(x.c[0]), a.mul({a.atom("System`I"), a.exact(x.c[2])})});
}

// Contract internal delta lines before choosing the basis. A closed trace still
// belongs to the projector, which knows the dimension of the representation.
std::vector<Id> contract_deltas(Algebra& a, std::vector<Id> tensors) {
    for (std::size_t i = 0; i < tensors.size();) {
        auto delta = a.node(tensors[i]);
        if (validation_detail::short_head(delta) != "ColorDelta" || delta.args.size() != 2 ||
            delta.args[0] == delta.args[1]) {
            ++i;
            continue;
        }
        Id from = delta.args[0], to = delta.args[1];
        if (validation_detail::short_head(a.node(from)) == "ColorIndex")
            std::swap(from, to);
        if (validation_detail::short_head(a.node(from)) == "ColorIndex") {
            ++i;
            continue;
        }
        std::size_t occurrences = 0;
        for (std::size_t j = 0; j < tensors.size(); ++j)
            if (i != j) {
                const auto& args = a.node(tensors[j]).args;
                occurrences += std::count(args.begin(), args.end(), from);
            }
        if (occurrences != 1) {
            ++i;
            continue;
        }
        for (std::size_t j = 0; j < tensors.size(); ++j)
            if (i != j) {
                auto n = a.node(tensors[j]);
                std::replace(n.args.begin(), n.args.end(), from, to);
                tensors[j] = a.call(n.head, n.args);
            }
        tensors.erase(tensors.begin() + i);
        i = 0;
    }
    return tensors;
}
// If a tree is a chain of structure constants, a basis with legs 1 and n
// on opposite ends gives a direct correspondence with cyclic spinor orderings.
bool has_ordered_ends(const Algebra& a, Id tensor, int last) {
    const auto& node = a.node(tensor);
    if (node.head != "Times" || node.args.size() != static_cast<std::size_t>(last - 2)) return false;
    bool first_end = false, last_end = false;
    unsigned ends = 0;
    for (auto factor : node.args) {
        const auto& t = a.node(factor);
        if (validation_detail::short_head(t) != "ColorStructure" || t.args.size() != 3) return false;
        unsigned external = 0;
        bool has_first = false, has_last = false;
        for (auto ix : t.args) {
            const auto& label = a.node(ix);
            if (validation_detail::short_head(label) != "ColorIndex" || label.args.size() != 1) continue;
            ++external;
            const int leg = a.leg(label.args.front());
            has_first |= leg == 1;
            has_last |= leg == last;
        }
        if (external != 1 && external != 2) return false;
        if (external == 2) {
            ++ends;
            if (has_first && has_last) return false;
            first_end |= has_first;
            last_end |= has_last;
        }
    }
    return ends == 2 && first_end && last_end;
}
} // namespace

color_decomposition decompose_color(Algebra& a, const std::vector<int>& reps, const std::vector<Id>& roots, bool order_vector_ends) {
    validation_detail::color_polynomial split(a);
    std::vector<std::map<Id, Id>> terms;
    std::set<Id> inventory;
    const Id zero = a.integer(0);
    for (Id root : roots) {
        auto& grouped = terms.emplace_back();
        for (auto term : split.split(root)) {
            Id coefficient = a.mul(std::move(term.coefficients));
            if (coefficient == zero)
                continue;
            Id tensor = a.mul(term.tensors);
            inventory.insert(a.mul(contract_deltas(a, std::move(term.tensors))));
            inventory.insert(tensor);
            auto [it, inserted] = grouped.emplace(tensor, coefficient);
            if (!inserted)
                it->second = a.add({it->second, coefficient});
        }
    }
    std::vector<Id> tensors(inventory.begin(), inventory.end());
    std::stable_sort(tensors.begin(), tensors.end(), [&](Id x, Id y) { return a.cost(x) < a.cost(y); });
    if (order_vector_ends && reps.size() > 4 && std::all_of(reps.begin(), reps.end(), [](int d) { return d == 8; }))
        std::stable_partition(tensors.begin(), tensors.end(), [&](Id x) {
            return has_ordered_ends(a, x, static_cast<int>(reps.size()));
        });
    auto components = validation_detail::fundamental_color_projections(a, reps).independent_components(tensors);
    // Row-reduce exact tensor values. In reduced echelon form every pivot column
    // is a physical basis tensor, and its row gives its coefficient in every input tensor.
    chart_detail::Parameters numbers(a, 0);
    std::vector<std::vector<Scalar>> matrix;
    for (const auto& component : components) {
        auto& row = matrix.emplace_back();
        for (Id entry : component)
            row.push_back(numbers.value(entry));
    }
    color_decomposition result;
    for (std::size_t col = 0; col < tensors.size(); ++col) {
        const auto rank = result.tensors.size();
        std::size_t pivot = rank;
        while (pivot < matrix.size() && matrix[pivot][col].zero())
            ++pivot;
        if (pivot == matrix.size())
            continue;
        std::swap(matrix[pivot], matrix[rank]);
        auto scale = inverse(matrix[rank][col]);
        for (auto& value : matrix[rank])
            value = value * scale;
        for (std::size_t i = 0; i < matrix.size(); ++i) {
            if (i == rank || matrix[i][col].zero())
                continue;
            auto multiplier = Scalar(-1) * matrix[i][col];
            for (std::size_t j = col; j < tensors.size(); ++j)
                matrix[i][j] = matrix[i][j] + multiplier * matrix[rank][j];
        }
        result.tensors.push_back(tensors[col]);
    }
    for (std::size_t i = 0; i < result.tensors.size(); ++i) {
        std::map<Id, Id> weights;
        for (std::size_t j = 0; j < tensors.size(); ++j)
            weights.emplace(tensors[j], scalar_expression(a, matrix[i][j]));
        auto& values = result.coefficients.emplace_back();
        for (const auto& grouped : terms) {
            std::vector<Id> sum;
            for (const auto& [tensor, coefficient] : grouped)
                sum.push_back(a.mul({weights.at(tensor), coefficient}));
            values.push_back(a.add(std::move(sum)));
        }
    }
    return result;
}
} // namespace hepcat
