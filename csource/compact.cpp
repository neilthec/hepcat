#include "compact.hpp"
#include "mathematica.hpp"
#include <string_view>
#include <unordered_set>

namespace hepcat::compact_detail {
namespace {

// A spinor, particle label or scoped model parameter is one printed unit.
// Never pull the interior of a binding or unevaluated expression out of scope.
bool opaque(const std::string& name) {
    static const std::unordered_set<std::string_view> keep{
        "ModelParameter", "ModelFunction", "Spinor", "SpinorHat", "VectorSpinIndex",
        "Mom", "MomHat", "Mass", "Multiparticle", "ColorIndex", "Rational", "Complex",
        "Hold", "HoldForm", "HoldComplete", "Unevaluated", "Defer", "Inactive",
        "Function", "With", "Module", "Block", "Sum", "Table", "Product", "Integrate",
        "RuleDelayed", "SetDelayed", "Condition", "If", "Switch", "Which", "Piecewise"
    };
    const auto context = name.rfind('`');
    return keep.count(std::string_view(name).substr(context == name.npos ? 0 : context + 1));
}

struct entry {
    std::size_t uses{};
    Id value{};
};

// Count edges in the shared expression, not paths after expansion. A child of
// a repeated product can have a single use once that product is named.
struct program {
    const Algebra& source;
    Algebra scratch;
    std::unordered_map<Id,entry> used;
    std::vector<Id> order, names, rows;

    void collect(Id id) {
        if (++used[id].uses != 1) return;
        const auto& n = source.node(id);
        if (n.compound && !opaque(n.head))
            for (auto child : n.args) collect(child);
        order.push_back(id);
    }

    // Reserve names even inside literal full forms and quoted model names.
    std::string prefix(bool wolfram) const {
        std::string name = wolfram ? "HEPCATNative`Local`v" : "u";
        for (Id i = 0; i < source.size(); ++i) {
            const auto& token = source.node(i).head;
            if (wolfram) {
                while (token.find(name) != token.npos) name += 'v';
            } else {
                std::string_view s(token);
                if (s.size() >= 2 && s.front() == '"') s = s.substr(1, s.size()-2);
                while (s.size() > name.size() && s.substr(0, name.size()) == name &&
                       s[name.size()] >= '0' && s[name.size()] <= '9') name += 'u';
            }
        }
        return name;
    }

    explicit program(const Algebra& a) : source(a), scratch(&a) {}

    // Split the presentation of very long sums and products. Each block
    // uses neighboring operands in their original order and is defined
    // before its first use. A single wide sum can need several levels.
    // Never split the argument list of a spinor, integral or other head.
    Id tex_rows(Id value, const std::string& local) {
        constexpr std::size_t limit = 128;
        if (scratch.cost(value) <= limit) return value;
        const auto head = scratch.node(value).head;
        if (head != "Plus" && head != "Times") return value;
        auto name = [&](Id id) {
            rows.push_back(id);
            names.push_back(scratch.atom(local + std::to_string(rows.size())));
            return names.back();
        };
        while (scratch.cost(value) > limit) {
            const auto args = scratch.node(value).args;
            std::vector<Id> chunks, block;
            std::size_t weight = 1;
            auto flush = [&] {
                if (block.size() == 1) chunks.push_back(block.front());
                else if (!block.empty()) chunks.push_back(name(scratch.raw(head, block)));
                block.clear();
                weight = 1;
            };
            for (auto child : args) {
                // Ensure that a pass can group at least two operands.
                // A large individual term is named as an intact unit.
                if (scratch.cost(child) > (limit - 1) / 2) child = name(child);
                if (scratch.cost(child) > limit - weight) flush();
                weight += scratch.cost(child);
                block.push_back(child);
            }
            flush();
            if (chunks.empty()) break;
            value = chunks.size() == 1 ? chunks.front() : scratch.raw(head, std::move(chunks));
        }
        return value;
    }

    void build(Id root, output target) {
        const bool wolfram = target == output::wolfram;
        collect(root);
        const auto local = prefix(wolfram);
        for (Id id : order) {
            auto& e = used.at(id);
            const auto& n = source.node(id);
            e.value = id;
            if (!n.compound || opaque(n.head)) continue;
            auto args = n.args;
            for (auto& child : args) child = used.at(child).value;
            if (args != n.args) e.value = scratch.raw(n.head, std::move(args), true);

            if (target == output::tex) e.value = tex_rows(e.value, local);

            // Keep small powers and two-term sums in place if sharing would
            // cost a complete line for very little benefit.
            const auto cost = scratch.cost(e.value);
            if (e.uses < 2 || cost < 3 || (e.uses < 4 && cost < 6)) continue;
            rows.push_back(e.value);
            if (wolfram)
                e.value = scratch.raw(local, {scratch.atom(std::to_string(rows.size()))});
            else
                e.value = scratch.atom(local + std::to_string(rows.size()));
            names.push_back(e.value);
        }
        rows.push_back(used.at(root).value);
    }

    std::string mathematica() const {
        const auto value = [&](Id id) { return format_mathematica(scratch, id, {}, {}, false); };
        if (names.empty()) return value(rows.back());
        // Set definitions sequentially. A single local table avoids deeply
        // nested With expressions and leaves no values on any user symbol.
        const auto& table = scratch.node(names.front()).head;
        std::string result = "System`Module[{" + table + "},\n";
        for (std::size_t i = 0; i < names.size(); ++i)
            result += " " + value(names[i]) + " = " + value(rows[i]) + ";\n";
        return result + " " + value(rows.back()) + "\n]";
    }

    std::string display(bool tex) const {
        const auto values = render(scratch, rows, tex);
        if (names.empty()) return values.back();
        std::string result;
        for (std::size_t i = 0; i < names.size(); ++i) {
            const auto& name = scratch.node(names[i]).head;
            result += tex ? "\\mathrm{" + name + "} &= " : name + " = ";
            result += values[i];
            result += tex ? " \\\\\n" : "\n";
        }
        return result + (tex ? "\\mathcal{M} &= " : "Result = ") + values.back();
    }
};
} // namespace

std::string format(const Algebra& a, Id root, output target) {
    program p(a);
    const bool wolfram = target == output::wolfram;
    p.build(root, target);
    return wolfram ? p.mathematica() : p.display(target == output::tex);
}
} // namespace hepcat::compact_detail
