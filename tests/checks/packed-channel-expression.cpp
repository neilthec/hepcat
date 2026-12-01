// Large factorization products retain the same exact expression in packed
// storage. Exercise independent imports and restoration of the original IDs.
#include "packed_expression.hpp"
#include <iostream>

int main() try {
    using namespace hepcat;
    Algebra source;
    const Id mass = source.parse("ModelParameter[\"scope\",\"m\"]");
    const Id chain = source.parse("SpinorChain[Spinor[\"Spin\",\"Angle\",1],Spinor[\"Spin\",\"Angle\",2]]");
    const Id pole = source.parse("PropDen[Mom[Multiparticle[1,3]],ModelParameter[\"scope\",\"m\"]]");
    const Id empty_list = source.raw("List",{},true);
    const Id factor = source.add({chain,mass});
    const Id root = source.raw("List",{source.mul({factor,source.pow(pole,-1)}),factor,empty_list},true);
    storage_detail::packed_nodes packed(source);
    Algebra destination;
    destination.integer(12345);
    if (destination.format(packed.import(packed.writer(destination),root)) != source.format(root))
        throw std::logic_error("Packed channel changed when imported into another arena");
    Algebra restored;
    for (std::size_t i=0; i<source.size(); ++i) {
        const auto id = packed.insert(packed.writer(restored),static_cast<Id>(i),[](Id child){ return child; });
        if (id != i || !(source.node(id) == restored.node(id)))
            throw std::logic_error("Lost a node or its stable ID during restoration");
    }
    auto negative_mass = [&](const std::string& head, std::vector<Id> args, bool compound) {
        Id original = restored.raw(head,std::move(args),compound);
        return original == mass ? restored.mul({restored.integer(-1),mass}) : original;
    };
    const Id changed = packed.import(negative_mass,factor);
    auto expected = source.node(factor).args;
    for (Id& child : expected)
        if (child == mass) child = restored.mul({restored.integer(-1),mass});
    if (changed != restored.raw("Plus",std::move(expected)))
        throw std::logic_error("Packed channel omitted its per-node transformation");
    std::cout << "Packed channel imports, transformed children and stable node IDs agree.\n";
    return 0;
} catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
