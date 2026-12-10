// Exact disk format for completed spinor expressions. Each reachable subexpression
// occurs once. Masses and external particle labels retain their all-incoming order.
#pragma once
#include "reduce.hpp"
#include <iomanip>
#include <istream>
#include <limits>
#include <ostream>
#include <stdexcept>

namespace hepcat::sm_catalog {
struct saved_expression {
    std::vector<std::string> particles, masses;
    Id root;
};

inline void write_expression(std::ostream &out, const Algebra &a, const saved_expression &expression) {
    if (expression.particles.size() != expression.masses.size())
        throw std::invalid_argument("Expected one mass for every external leg");
    std::vector<bool> used(a.size());
    std::vector<Id> todo{expression.root};
    size_t count = 0;
    while (!todo.empty()) {
        const Id current = todo.back();
        todo.pop_back();
        if (used.at(current))
            continue;
        used[current] = true;
        ++count;
        const auto &children = a.node(current).args;
        todo.insert(todo.end(), children.begin(), children.end());
    }
    out << "HEPCAT-EXPRESSION-GRAPH 1\n" << expression.particles.size() << ' ' << count << '\n';
    for (size_t i = 0; i < expression.particles.size(); ++i)
        out << std::quoted(expression.particles[i]) << ' ' << std::quoted(expression.masses[i]) << '\n';
    std::vector<Id> indices(used.size());
    Id next = 0;
    // Algebra interns children before their parents.
    for (size_t i = 0; i < used.size(); ++i) {
        if (!used[i])
            continue;
        const auto &node = a.node(static_cast<Id>(i));
        indices[i] = next++;
        out << int(node.compound) << ' ' << std::quoted(node.head) << ' ' << node.args.size();
        for (Id child : node.args)
            out << ' ' << indices[child];
        out << '\n';
    }
    if (!out)
        throw std::runtime_error("Failed to write expression graph");
}

inline saved_expression read_expression(std::istream &in, Algebra &a) {
    std::string magic;
    unsigned version;
    size_t legs, count;
    if (!(in >> magic >> version >> legs >> count) || magic != "HEPCAT-EXPRESSION-GRAPH" || version != 1 ||
        !legs || !count || count > std::numeric_limits<Id>::max())
        throw std::runtime_error("Invalid expression graph header");
    saved_expression result;
    std::string name, mass;
    for (size_t i = 0; i < legs; ++i) {
        if (!(in >> std::quoted(name) >> std::quoted(mass)))
            throw std::runtime_error("Missing external leg");
        result.particles.push_back(name);
        result.masses.push_back(mass);
    }
    std::vector<Id> indices;
    for (size_t i = 0; i < count; ++i) {
        unsigned compound;
        size_t n;
        if (!(in >> compound >> std::quoted(name) >> n) || compound > 1 || (!compound && n))
            throw std::runtime_error("Invalid expression node");
        std::vector<Id> children;
        for (size_t j = 0; j < n; ++j) {
            Id child;
            if (!(in >> child) || child >= i)
                throw std::runtime_error("Invalid expression child index");
            children.push_back(indices[child]);
        }
        indices.push_back(a.raw(name, std::move(children), compound != 0));
    }
    if (in >> name)
        throw std::runtime_error("Unexpected data following expression");
    result.root = indices.back();
    return result;
}
} // namespace hepcat::sm_catalog
