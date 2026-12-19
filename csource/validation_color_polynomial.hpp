#pragma once
#include "reduce.hpp"
#include <algorithm>
#include <stdexcept>

namespace hepcat::validation_detail {
inline std::string short_head(const Node& node) { return node.head.substr(node.head.find_last_of('`') + 1); }
inline bool color_head(const std::string& h) {
    return h == "ColorDelta" || h == "ColorTrace" || h == "ColorGenerator" || h == "ColorStructure";
}
class color_polynomial {
    const Algebra& a;
    std::map<Id, bool> color_memo;

  public:
    explicit color_polynomial(const Algebra& arena) : a(arena) {}
    bool contains_color(Id id) {
        if (auto it = color_memo.find(id); it != color_memo.end())
            return it->second;
        const auto& n = a.node(id);
        return color_memo[id] =
                   color_head(short_head(n)) ||
                   std::any_of(n.args.begin(), n.args.end(), [&](Id x) { return contains_color(x); });
    }
    struct term {
        std::vector<Id> tensors;
        std::vector<Id> coefficients;
    };
  private:
    // Projectors have a writable arena for the exact scalar coefficients.
    // Combine only identical tensor multisets. Repeated factors and the
    // ordering of indices inside each tensor must remain intact.
    static std::vector<term> collect(Algebra& arena, const std::vector<term>& input) {
        std::map<std::vector<Id>, std::vector<Id>> groups;
        for (const auto& t : input) {
            auto tensors = t.tensors;
            std::sort(tensors.begin(), tensors.end());
            groups[std::move(tensors)].push_back(arena.mul(t.coefficients));
        }
        std::vector<term> out;
        out.reserve(groups.size());
        for (auto& [tensors, sums] : groups)
            out.push_back({tensors, {arena.add(std::move(sums))}});
        return out;
    }
  public:
    static std::vector<term> multiply(const std::vector<term>& a, const std::vector<term>& b,
                                      Algebra* arena = nullptr) {
        constexpr size_t limit = 100000;
        if (!b.empty() && a.size() > limit / b.size()) {
            // Count color products rather than all pairs of spinor terms.
            // Retry once, with the same bound on the collected factors.
            if (arena) {
                auto left = collect(*arena, a);
                auto right = collect(*arena, b);
                return multiply(left, right);
            }
            throw std::invalid_argument("validation color expansion exceeds budget");
        }
        std::vector<term> out;
        for (const auto& u : a)
            for (const auto& v : b) {
                term t = u;
                t.tensors.insert(t.tensors.end(), v.tensors.begin(), v.tensors.end());
                t.coefficients.insert(t.coefficients.end(), v.coefficients.begin(), v.coefficients.end());
                out.push_back(std::move(t));
            }
        return out;
    }
    std::vector<term> split(Id id, Algebra* arena = nullptr) {
        if (arena && arena != &a)
            throw std::invalid_argument("Color coefficients require the original expression arena");
        const auto& n = a.node(id);
        if (!contains_color(id))
            return {{{}, {id}}};
        if (color_head(short_head(n)))
            return {{{id}, {}}};
        if (n.head == "Plus") {
            std::vector<term> out;
            for (Id child : n.args) {
                auto v = split(child, arena);
                out.insert(out.end(), v.begin(), v.end());
            }
            return out;
        }
        if (n.head == "Times") {
            std::vector<term> out(1);
            for (Id child : n.args)
                out = multiply(out, split(child, arena), arena);
            return out;
        }
        if (n.head == "Power" && n.args.size() == 2) {
            int nterms = a.leg(n.args[1]);
            if (nterms > 0 && nterms <= 16) {
                auto base = split(n.args[0], arena);
                std::vector<term> out(1);
                for (int i = 0; i < nterms; ++i)
                    out = multiply(out, base, arena);
                return out;
            }
        }
        throw std::invalid_argument("unsupported color expression " + a.format(id));
    }
};
} // namespace hepcat::validation_detail
