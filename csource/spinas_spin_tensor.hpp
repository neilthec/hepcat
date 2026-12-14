// Compile a polynomial in the two massive spinor columns of each leg.
// The coefficient index is the number of plus columns on that leg. Coefficients
// include the coherent sum over slot permutations, before normalization.
// No assumption about parity, reality of couplings, or particle names.
#pragma once
#include <algorithm>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace hepcat::spinas_detail {
class spin_tensor_plan {
    using shape = std::vector<int>;
    using values = std::vector<std::string>;
    struct node {
        shape degree;
        unsigned size = 1;
        std::vector<unsigned> args;
        bool sum = false;
        values input;
        unsigned offset = 0, uses = 0;
    };
    std::vector<node> nodes;
    std::map<std::pair<unsigned, unsigned>, unsigned> products;
    std::vector<unsigned> operations, maps;
    std::map<std::pair<shape, shape>, unsigned> tables;
    std::map<unsigned, std::vector<unsigned>> unused;
    unsigned workspace = 0;
    // Bound scratch space and generated tables for a single helicity.
    bool too_large() const {
        // Both constant tables store unsigned words. Unused scatter space
        // can hold more instructions without increasing the memory budget.
        constexpr unsigned table_words = 524288 + 262144;
        return workspace > 262144 || operations.size() + maps.size() > table_words;
    }
    static unsigned size(const shape& degree) {
        unsigned n = 1;
        for (int d : degree)
            n *= d + 1;
        return n;
    }
    // The product uses mixed-radix addition. A degree-one times degree-one
    // on the same leg gives {a0*b0, a0*b1+a1*b0, a1*b1}.
    unsigned scatter(const shape& from, const shape& to) {
        auto [it, fresh] = tables.try_emplace({from, to}, maps.size());
        if (fresh) {
            for (unsigned j = 0; j < size(from); ++j) {
                unsigned k = j, stride = 1, dest = 0;
                for (size_t i = 0; i < from.size(); ++i) {
                    dest += stride * (k % (from[i] + 1));
                    k /= from[i] + 1;
                    stride *= to[i] + 1;
                }
                maps.push_back(dest);
            }
        }
        return it->second;
    }
    unsigned append(node result) {
        for (auto id : result.args)
            ++nodes[id].uses;
        result.size = size(result.degree);
        nodes.push_back(std::move(result));
        return nodes.size() - 1;
    }
    void allocate(node& x) {
        auto& pool = unused[x.size];
        if (pool.empty()) {
            x.offset = workspace;
            workspace += x.size;
        } else {
            x.offset = pool.back();
            pool.pop_back();
        }
    }
    void release(unsigned id) {
        auto& src = nodes[id];
        if (!--src.uses)
            unused[src.size].push_back(src.offset);
    }
    // Bit 2 adds to the existing result. The low bits select sum, scale or tensor product.
    void multiply(const node& x, unsigned offset, bool add) {
        const auto& u = nodes[x.args[0]];
        const auto& v = nodes[x.args[1]];
        if (u.size == 1 || v.size == 1) {
            operations.insert(operations.end(), {add ? 5u : 1u, offset, x.size,
                              u.size == 1 ? u.offset : v.offset, u.size == 1 ? v.offset : u.offset});
        } else {
            operations.insert(operations.end(), {add ? 6u : 2u, offset, x.size, u.offset, v.offset,
                              u.size, v.size, scatter(u.degree, x.degree), scatter(v.degree, x.degree)});
        }
        release(x.args[0]);
        release(x.args[1]);
    }
    static void table(std::ostream& out, const char* name, const std::vector<unsigned>& data) {
        out << "    static constexpr unsigned " << name << "[] = {";
        if (data.empty())
            out << "0";
        for (unsigned i = 0; i < data.size(); ++i) {
            if (i % 24 == 0)
                out << "\n        ";
            out << data[i] << ",";
        }
        out << "\n    };\n";
    }

  public:
    static std::string weights(const shape& degree) {
        std::ostringstream out;
        // Each longitudinal projection has two normalized slot assignments.
        // A mixed slot occurs once per term, with a 1/sqrt(2) in the amplitude.
        out << "    static constexpr ldouble weight[] = {";
        for (unsigned j = 0; j < size(degree); ++j) {
            unsigned k = j, divisor = 1;
            for (int d : degree) {
                if (d == 2 && k % 3 == 1)
                    divisor *= 2;
                k /= d + 1;
            }
            if (j % 12 == 0)
                out << "\n        ";
            out << "ldouble(1)/" << divisor << ",";
        }
        out << "\n    };\n";
        return out.str();
    }
    unsigned leaf(shape degree, values coefficients) {
        if (coefficients.size() != size(degree))
            throw std::logic_error("Bad spin tensor input size");
        return append({std::move(degree), 1, {}, false, std::move(coefficients)});
    }
    unsigned combine(std::vector<unsigned> args, bool sum) {
        if (args.empty())
            throw std::logic_error("Missing spin tensor operands");
        if (args.size() == 1)
            return args.front();
        if (sum) {
            auto degree = nodes[args.front()].degree;
            for (auto id : args)
                if (nodes[id].degree != degree)
                    throw std::logic_error("Spin tensor degree mismatch");
            return append({std::move(degree), 1, std::move(args), true, {}});
        }
        // Accumulate coefficients and small factors before widening the tensor.
        std::stable_sort(args.begin(), args.end(),
                         [&](unsigned a, unsigned b) { return nodes[a].size < nodes[b].size; });
        unsigned acc = args.front();
        for (size_t i = 1; i < args.size(); ++i) {
            const auto other = args[i];
            auto [it, fresh] = products.try_emplace(std::minmax(acc, other), nodes.size());
            if (fresh) {
                auto degree = nodes[acc].degree;
                for (size_t j = 0; j < degree.size(); ++j)
                    degree[j] += nodes[other].degree[j];
                append({std::move(degree), 1, {acc, other}, false, {}});
            }
            acc = it->second;
        }
        return acc;
    }

    // Pull common spin-dependent factors outside a sum. Every extracted
    // bracket removes its spin slots from the work done inside the sum.
    // Only group complete products, so overlapping groups never double count.
    using product = std::vector<unsigned>;
    unsigned sum_products(std::vector<product> terms) {
        if (terms.size() == 1)
            return combine(std::move(terms[0]), false);
        std::map<unsigned, product> users;
        for (unsigned i = 0; i < terms.size(); ++i) {
            if (terms[i].size() == 1)
                continue;
            for (unsigned id : terms[i]) {
                if (nodes[id].size == 1)
                    continue;
                auto& indices = users[id];
                if (indices.empty() || indices.back() != i)
                    indices.push_back(i);
            }
        }
        product order;
        for (const auto& [id, indices] : users)
            if (indices.size() > 1)
                order.push_back(id);
        std::stable_sort(order.begin(), order.end(),
                         [&](unsigned a, unsigned b) { return users.at(a).size() > users.at(b).size(); });
        product result;
        for (unsigned id : order) {
            const auto& indices = users.at(id);
            auto available = [&](unsigned i) { return !terms[i].empty(); };
            if (std::count_if(indices.begin(), indices.end(), available) < 2)
                continue;
            std::vector<product> residual;
            for (auto i : indices) {
                if (!available(i))
                    continue;
                auto& row = terms[i];
                row.erase(std::find(row.begin(), row.end(), id));
                residual.emplace_back();
                residual.back().swap(row);
            }
            result.push_back(combine({id, sum_products(std::move(residual))}, false));
        }
        for (auto& row : terms)
            if (!row.empty())
                result.push_back(combine(std::move(row), false));
        return combine(std::move(result), true);
    }

    // Number input slots first. Intermediate arrays are recycled only after
    // the last consuming instruction, including repeated operands and roots.
    std::string emit(const std::vector<unsigned>& roots, const shape& degree, const std::string& metric,
                     const std::string& checked_helicities = {}, bool batch = false) {
        const bool track = !checked_helicities.empty();
        if (track && roots.size() != 1)
            throw std::logic_error("Conditioned tensor evaluation requires a single colorless amplitude");
        for (auto id : roots)
            ++nodes[id].uses;
        // A single-use product can write straight into its sum when each
        // destination has one contribution. Overlapping spin axes require
        // a local convolution first to preserve the order of additions.
        std::vector<bool> fused(nodes.size());
        for (const auto& sum : nodes)
            if (sum.sum)
                for (auto id : sum.args) {
                    const auto& term = nodes[id];
                    fused[id] = term.uses == 1 && !term.sum && term.args.size() == 2 &&
                                nodes[term.args[0]].size * nodes[term.args[1]].size == term.size;
                }
        std::ostringstream init;
        for (auto& x : nodes)
            if (x.args.empty()) {
                allocate(x);
                for (unsigned i = 0; i < x.size; ++i)
                    init << "    a[" << x.offset + i << "] = " << x.input[i] << ";\n";
            }
        for (unsigned index = 0; index < nodes.size(); ++index) {
            auto& x = nodes[index];
            if (x.args.empty() || fused[index])
                continue;
            if (too_large())
                return {};
            allocate(x);
            if (!x.sum) {
                multiply(x, x.offset, false);
                continue;
            }
            for (unsigned i = 0; i < x.args.size();) {
                if (fused[x.args[i]]) {
                    // The product inputs remain live until this instruction.
                    multiply(nodes[x.args[i]], x.offset, i != 0);
                    ++i;
                    continue;
                }
                unsigned first = i;
                while (i < x.args.size() && !fused[x.args[i]])
                    ++i;
                operations.insert(operations.end(), {first ? 4u : 0u, x.offset, x.size, i - first});
                for (unsigned j = first; j < i; ++j) {
                    operations.push_back(nodes[x.args[j]].offset);
                    release(x.args[j]);
                }
            }
        }
        if (too_large())
            return {};
        std::ostringstream out;
        if (!track) out << "    using Scalar = cdouble;\n";
        out << "    auto* a = spin_workspace<Scalar,true>(" << workspace << ");\n" << init.str();
        table(out, "ops", operations);
        table(out, "scatter", maps);
        if (!operations.empty()) {
            if (track)
                out << "    const auto product=[](Scalar x, Scalar y) { return x*y; };\n";
            else
                out << R"cpp(    const auto product=[](const cdouble& x, const cdouble& y) {
        return cdouble{x.real()*y.real()-x.imag()*y.imag(),x.real()*y.imag()+x.imag()*y.real()};
    };
)cpp";
            out << R"cpp(    const unsigned* pc=ops;
    while (pc != ops + sizeof(ops)/sizeof(*ops)) {
        const unsigned op=*pc++;
        const bool add=(op&4)!=0;
        const unsigned kind=op&3;
        auto* dst=a+*pc++;
        const unsigned n=*pc++;
        if (kind==0) {
            const auto count=*pc++;
            if (!add) std::copy_n(a+*pc++,n,dst);
            for (unsigned k=add?0:1;k<count;++k) {
                const auto* v=a+*pc++;
                for(unsigned i=0;i<n;++i) dst[i]+=v[i];
            }
        } else {
            const auto* x=a+*pc++;
            const auto* y=a+*pc++;
            if (kind==1) {
                const auto scalar=*x;
                if (add) {
                    for(unsigned i=0;i<n;++i) dst[i]+=product(scalar,y[i]);
                } else {
                    for(unsigned i=0;i<n;++i) dst[i]=product(scalar,y[i]);
                }
            } else {
                const auto nx=*pc++;
                const auto ny=*pc++;
                const auto* ix=scatter+*pc++;
                const auto* iy=scatter+*pc++;
                if (!add && nx*ny==n) {
                    for(unsigned i=0;i<nx;++i)
                        for(unsigned j=0;j<ny;++j) dst[ix[i]+iy[j]]=product(x[i],y[j]);
                } else {
                    if (!add) std::fill_n(dst,n,Scalar{});
                    for(unsigned i=0;i<nx;++i)
                        for(unsigned j=0;j<ny;++j) dst[ix[i]+iy[j]]+=product(x[i],y[j]);
                }
            }
        }
    }
)cpp";
        }
        if (batch) {
            const auto& root = nodes[roots.front()];
            if (!track || root.degree != degree)
                throw std::logic_error("Incomplete conditioned projections");
            out << "    return a+" << root.offset << ";\n";
            return out.str();
        }
        out << weights(degree);
        out << "    ldouble total=0;\n    for(unsigned s=0;s<" << size(degree) << ";++s){\n";
        for (unsigned i = 0; i < roots.size(); ++i) {
            const auto& root = nodes[roots[i]];
            if (root.degree != degree && root.size != 1)
                throw std::logic_error("Incomplete spin tensor");
            out << "        const auto basis" << i << "=a[" << root.offset << (root.size == 1 ? "" : "+s")
                << "];\n";
        }
        if (track) {
            // Decode only an ill-conditioned projection. amp_squared performs
            // the existing Bose retry and includes its longitudinal normalization.
            out << "        if (hepcat_spinas::relative_condition(basis0) > "
                   "1/std::sqrt(std::numeric_limits<ldouble>::epsilon())) {\n"
                << "            Spins spins" << checked_helicities << ";\n";
            unsigned stride = 1;
            for (unsigned j = 0; j < degree.size(); ++j) {
                const int rank = degree[j];
                if (rank == 0) continue;
                out << "            spins[" << j << "] = 2*int((s/" << stride << ")%"
                    << rank + 1 << ")-" << rank << ";\n";
                stride *= rank + 1;
            }
            out << "            total += amp_squared(spins);\n"
                   "        } else total += weight[s]*std::norm(basis0.value);\n";
        } else
            out << "        total+=weight[s]*(" << metric << ");\n";
        out << "    }\n    return total;\n";
        return out.str();
    }
};
} // namespace hepcat::spinas_detail
