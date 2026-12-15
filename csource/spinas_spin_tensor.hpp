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
// Counts from the actual fused program. A tiled program repeats its inner
// instructions, but stores the completed physical projections only once.
struct tensor_work {
    unsigned tiles = 1, coefficients = 0;
    std::size_t words = 0, inputs = 0, instructions = 0;
    double products = 0, additions = 0, copies = 0;
};

class spin_tensor_plan {
    tensor_work work;
    // Intern only in a joint program. A fixed-helicity program already has
    // an expression memo and should not pay for another table.
    bool joint;
    bool bound_norms;
    std::map<std::pair<std::vector<int>, std::vector<std::string>>, unsigned> inputs;
    std::map<std::vector<unsigned>, unsigned> sums;
    // Each row has its own coherent color basis. Squaring precedes the
    // external helicity sum, including when two rows have the same root.
    std::vector<std::pair<unsigned, unsigned>> rows; // basis size, multiplicity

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
    static constexpr unsigned table_words = 524288 + 262144;
    unsigned workspace = 0, workspace_limit;
    // A selected axis is stored at one physical projection only when its
    // degree is complete. A partial vector still has both spinor columns.
    shape axes;
    std::vector<unsigned> shifts;
    unsigned tile_size(const shape& degree) const {
        if (axes.empty()) return size(degree);
        unsigned n = 1;
        for (std::size_t i = 0; i < degree.size(); ++i)
            if (degree[i] != axes[i]) n *= degree[i] + 1;
        return n;
    }
    // Bound scratch space and generated tables for a single helicity.
    bool too_large() const {
        // Both constant tables store unsigned words. Unused scatter space
        // can hold more instructions without increasing the memory budget.
        return workspace > workspace_limit || operations.size() + maps.size() > table_words;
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
            const auto n = tile_size(to), count = tile_size(from);
            for (unsigned j = 0; j < count; ++j) {
                unsigned k = j, stride = 1, dest = 0, tag = 0;
                for (size_t i = 0; i < from.size(); ++i) {
                    if (!axes.empty() && axes[i] && from[i] == axes[i]) continue;
                    const auto digit = k % (from[i] + 1);
                    k /= from[i] + 1;
                    if (!axes.empty() && axes[i] && to[i] == axes[i]) {
                        // This product completes a split vector. Keep its
                        // plus-column count in the high part of the index.
                        tag |= digit << shifts[i];
                    } else {
                        dest += stride * digit;
                        stride *= to[i] + 1;
                    }
                }
                maps.push_back(dest + n * tag);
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
    // Bit 2 adds to the existing result. Low bits select sum, scale,
    // ordinary tensor product or tensor product at a fixed projection.
    void multiply(const node& x, unsigned offset, bool add) {
        const auto& u = nodes[x.args[0]];
        const auto& v = nodes[x.args[1]];
        ++work.instructions;
        const double pairs = double(u.size) * v.size;
        work.products += pairs;
        if (add || pairs != x.size) work.additions += pairs;
        if (u.size == 1 || v.size == 1) {
            operations.insert(operations.end(), {add ? 5u : 1u, offset, x.size,
                              u.size == 1 ? u.offset : v.offset, u.size == 1 ? v.offset : u.offset});
        } else {
            unsigned mask = 0;
            for (std::size_t i = 0; i < axes.size(); ++i)
                if (axes[i] && u.degree[i] && v.degree[i]) mask |= 3u << shifts[i];
            operations.insert(operations.end(), {(add ? 4u : 0u) + (mask ? 3u : 2u), offset,
                              x.size, u.offset, v.offset, u.size, v.size,
                              scatter(u.degree, x.degree), scatter(v.degree, x.degree)});
            if (mask) operations.push_back(mask);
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
    const tensor_work& counts() const { return work; }
    explicit spin_tensor_plan(unsigned max_coefficients = 262144, bool share = false,
                              bool bound = false)
        : joint(share), bound_norms(bound), workspace_limit(max_coefficients) {}
    void row(unsigned colors, unsigned weight) { rows.emplace_back(colors, weight); }
    std::size_t node_count() const { return nodes.size(); }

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
        if (joint) {
            auto [it, added] = inputs.try_emplace({degree, coefficients}, nodes.size());
            if (!added) return it->second;
        }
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
            if (joint) {
                auto [it, added] = sums.try_emplace(args, nodes.size());
                if (!added) return it->second;
            }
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
        auto body = emit_plan(roots, degree, metric, checked_helicities, batch);
        // The fast full-width schedule always wins if it fits. For a wide
        // schedule, choose a projection with many completed intermediate
        // coefficients. Prefer axes with fewer partial states to replay.
        if (!body.empty() || operations.size() > table_words) return body;
        // Two bits per selected leg encode --, longitudinal and ++.
        // Keep at least four coefficients in a tile, with at most 81
        // passes over the instructions. If these limits cannot be met,
        // the ordinary polarized evaluator remains available.
        if (std::any_of(degree.begin(), degree.end(), [](int rank) { return rank > 2; }))
            return {};
        axes.assign(degree.size(), 0);
        shifts.resize(degree.size());
        for (unsigned cut = 0; cut < 4; ++cut) {
            std::vector<double> savings(degree.size());
            for (const auto& x : nodes)
                for (std::size_t i = 0; i < degree.size(); ++i)
                    if (!axes[i] && degree[i] && degree[i] == x.degree[i])
                        savings[i] += x.size * double(degree[i]) / (degree[i] + 1);
            auto best = std::max_element(savings.begin(), savings.end());
            if (best == savings.end() || *best == 0) break;
            const auto axis = best - savings.begin();
            axes[axis] = degree[axis];
            shifts[axis] = cut * 2;
            if (size(degree) / size(axes) < 4) break;
            operations.clear();
            maps.clear();
            tables.clear();
            unused.clear();
            workspace = 0;
            for (auto& x : nodes) {
                x.size = tile_size(x.degree);
                x.uses = 0;
            }
            for (const auto& x : nodes)
                for (auto id : x.args) ++nodes[id].uses;
            body = emit_plan(roots, degree, metric, checked_helicities, batch);
            if (!body.empty()) break;
        }
        return body;
    }

  private:
    // Select a full-spin coefficient from the tiny table of a chain.
    // Unsliced columns and partial vector columns stay on the inner axes.
    std::string input(const node& x, unsigned j) const {
        if (x.size == x.input.size()) return x.input[j];
        std::ostringstream out;
        out << "std::array<Scalar," << x.input.size() << ">{";
        for (const auto& v : x.input) out << v << ",";
        out << "}[";
        unsigned stride = 1, base = 0;
        for (std::size_t i = 0; i < axes.size(); ++i) {
            if (axes[i] && axes[i] == x.degree[i])
                out << "((tile >> " << shifts[i] << ") & 3u)*" << stride << "+";
            else {
                base += (j % (x.degree[i] + 1)) * stride;
                j /= x.degree[i] + 1;
            }
            stride *= x.degree[i] + 1;
        }
        out << base << "]";
        return out.str();
    }

    std::string emit_plan(const std::vector<unsigned>& roots, const shape& degree,
                          const std::string& metric, const std::string& checked_helicities, bool batch) {
        work = {};
        work.tiles = size(axes);
        const bool track = !checked_helicities.empty();
        if (track && !joint && roots.size() != 1)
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
                work.inputs += x.size;
                for (unsigned i = 0; i < x.size; ++i)
                    init << "    a[" << x.offset + i << "] = " << input(x, i) << ";\n";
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
                ++work.instructions;
                if (!first) work.copies += x.size;
                work.additions += double(x.size) * (i - first - !first);
                operations.insert(operations.end(), {first ? 4u : 0u, x.offset, x.size, i - first});
                for (unsigned j = first; j < i; ++j) {
                    operations.push_back(nodes[x.args[j]].offset);
                    release(x.args[j]);
                }
            }
        }
        if (too_large())
            return {};
        std::ostringstream out, begin_tile, end_tile;
        if (!axes.empty()) {
            // Scatter only completed coefficients, in the original physical
            // order. This also preserves the conditioned Bose retry interface.
            const auto count = tile_size(degree);
            shape inner = degree;
            for (std::size_t i = 0; i < degree.size(); ++i)
                if (axes[i]) inner[i] = 0;
            const auto inner_map = maps.size();
            for (unsigned j = 0; j < count; ++j) {
                unsigned k = j, stride = 1, dest = 0;
                for (std::size_t i = 0; i < degree.size(); ++i) {
                    dest += stride * (k % (inner[i] + 1));
                    k /= inner[i] + 1;
                    stride *= degree[i] + 1;
                }
                maps.push_back(dest);
            }
            begin_tile << "    for (unsigned block=0; block<" << size(axes) << "; ++block) {\n"
                          "        const unsigned tile = 0";
            unsigned stride = 1;
            for (std::size_t i = 0; i < axes.size(); ++i)
                if (axes[i]) {
                    begin_tile << " | (((block/" << stride << ")%" << axes[i] + 1 << ") << " << shifts[i] << ")";
                    stride *= axes[i] + 1;
                }
            begin_tile << ";\n";
            end_tile << "        const unsigned base = 0";
            stride = 1;
            for (std::size_t i = 0; i < axes.size(); ++i) {
                if (axes[i]) end_tile << " + ((tile >> " << shifts[i] << ") & 3u)*" << stride;
                stride *= degree[i] + 1;
            }
            end_tile << ";\n";
            for (auto id : roots) {
                auto& x = nodes[id];
                if (x.degree != degree || x.size != count) continue;
                if (workspace + size(degree) > workspace_limit) return {};
                end_tile << "        for (unsigned j=0; j<" << count << "; ++j) a[" << workspace
                         << "+base+scatter[" << inner_map << "+j]]=a[" << x.offset << "+j];\n";
                x.offset = workspace;
                workspace += size(degree);
                work.copies += count;
                x.size = size(degree);
            }
            end_tile << "    }\n";
            if (too_large()) return {};
        }
        work.coefficients = workspace;
        work.words = operations.size() + maps.size();
        if (!track) out << "    using Scalar = cdouble;\n";
        out << "    auto* a = spin_workspace<Scalar,true>(" << workspace << ");\n";
        if (axes.empty()) out << init.str();
        table(out, "ops", operations);
        table(out, "scatter", maps);
        if (!axes.empty()) out << begin_tile.str() << init.str();
        if (!operations.empty()) {
            if (bound_norms && track)
                out << "    const auto product=hepcat_spinas::projection_product;\n"
                       "    const auto add_to=hepcat_spinas::projection_add;\n";
            else if (track)
                out << "    const auto product=[](Scalar x, Scalar y) { return x*y; };\n";
            else
                out << R"cpp(    const auto product=[](const cdouble& x, const cdouble& y) {
        return cdouble{x.real()*y.real()-x.imag()*y.imag(),x.real()*y.imag()+x.imag()*y.real()};
    };
)cpp";
            // Keep the original accumulation instructions outside the
            // bounded tensor path, including small and untracked sums.
            auto accumulate = [&](std::string dst, std::string value) {
                return bound_norms && track ? "add_to(" + dst + "," + value + ");"
                                            : dst + "+=" + value + ";";
            };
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
                for(unsigned i=0;i<n;++i) )cpp" << accumulate("dst[i]", "v[i]") << R"cpp(
            }
        } else {
            const auto* x=a+*pc++;
            const auto* y=a+*pc++;
            if (kind==1) {
                const auto scalar=*x;
                if (add) {
                    for(unsigned i=0;i<n;++i) )cpp" << accumulate("dst[i]", "product(scalar,y[i])") << R"cpp(
                } else {
                    for(unsigned i=0;i<n;++i) dst[i]=product(scalar,y[i]);
                }
            } else {
                const auto nx=*pc++;
                const auto ny=*pc++;
                const auto* ix=scatter+*pc++;
                const auto* iy=scatter+*pc++;
)cpp";
            if (!axes.empty()) out << R"cpp(                if (kind==3) {
                    // Digits 0,1,2 select --, (-+ and +-), ++ coherently.
                    const unsigned base=n*(tile & *pc++);
                    if (!add) std::fill_n(dst,n,Scalar{});
                    for(unsigned i=0;i<nx;++i)
                        for(unsigned j=0;j<ny;++j) {
                            const unsigned k=ix[i]+iy[j]-base;
                            if (k<n) )cpp" << accumulate("dst[k]", "product(x[i],y[j])") << R"cpp(
                        }
                } else
)cpp";
            out << R"cpp(                if (!add && nx*ny==n) {
                    for(unsigned i=0;i<nx;++i)
                        for(unsigned j=0;j<ny;++j) dst[ix[i]+iy[j]]=product(x[i],y[j]);
                } else {
                    if (!add) std::fill_n(dst,n,Scalar{});
                    for(unsigned i=0;i<nx;++i)
                        for(unsigned j=0;j<ny;++j) )cpp" << accumulate("dst[ix[i]+iy[j]]", "product(x[i],y[j])") << R"cpp(
                }
            }
        }
    }
)cpp";
        }
        out << end_tile.str();
        if (joint) {
            out << weights(degree);
            if (track) out << "    hepcat_spinas::projection_sum sum;\n";
            else out << "    ldouble total = 0;\n";
            size_t pos = 0;
            for (auto [colors, multiplicity] : rows) {
                if (track && colors != 1) return {};
                out << "    for(unsigned s=0;s<" << size(degree) << ";++s){\n";
                for (unsigned i = 0; i < colors; ++i) {
                    const auto& root = nodes[roots.at(pos++)];
                    if (root.degree != degree && root.size != 1) return {};
                    out << "        const auto basis" << i << "=a[" << root.offset
                        << (root.size == 1 ? "" : "+s") << "];\n";
                }
                if (track) out << "        sum.add(basis0, weight[s]*" << multiplicity << ");\n";
                else out << "        total+=weight[s]*" << multiplicity << "*(" << metric << ");\n";
                out << "    }\n";
            }
            if (pos != roots.size()) throw std::logic_error("Incomplete joint spin program");
            // No retry can overwrite workspace before the entire sum is read.
            if (track) out << "    return sum.reliable() ? sum.value : ldouble(-1);\n";
            else out << "    return total;\n";
            return out.str();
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
