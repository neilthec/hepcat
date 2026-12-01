#pragma once
#include "reduce.hpp"
#include <stdexcept>
#include <utility>

namespace hepcat::storage_detail {
// A finished large channel needs its exact tree, but no insertion index.
// Store a dictionary of heads and contiguous child IDs in topological order.
// Loading into a common completion arena visits each reachable node once.
struct packed_nodes {
    std::vector<std::string> heads;
    std::vector<std::size_t> offsets;
    std::vector<Id> words;

    explicit packed_nodes(const Algebra& tree) {
        std::unordered_map<std::string,Id> names;
        offsets.reserve(tree.size()+1);
        for (std::size_t i=0; i<tree.size(); ++i) {
            const auto& n = tree.node(static_cast<Id>(i));
            auto [head, fresh] = names.try_emplace(n.head, static_cast<Id>(heads.size()));
            if (fresh) heads.push_back(n.head);
            if (head->second > UINT32_MAX/2) throw std::length_error("Too many distinct expression heads");
            offsets.push_back(words.size());
            words.push_back(2*head->second + n.compound);
            words.insert(words.end(),n.args.begin(),n.args.end());
        }
        offsets.push_back(words.size());
    }

    template<class Build, class Remap> Id insert(const Build& build, Id id, const Remap& remap) const {
        const auto start = offsets.at(id), end = offsets.at(std::size_t(id)+1);
        const Id head = words[start];
        std::vector<Id> children;
        children.reserve(end-start-1);
        for (auto j=start+1; j<end; ++j) children.push_back(remap(words[j]));
        return build(heads[head/2],std::move(children),head%2);
    }

    template<class Build> Id import(const Build& build, Id root) const {
        // Small roots such as model-local masses need no full-size ID map.
        std::vector<Id> indices(std::size_t(root)+1,UINT32_MAX);
        auto visit = [&](auto& self, Id id) -> Id {
            if (indices[id] == UINT32_MAX)
                indices[id] = insert(build,id,[&](Id k) { return self(self,k); });
            return indices[id];
        };
        return visit(visit,root);
    }

    static auto writer(Algebra& out) {
        return [&out](const std::string& h,std::vector<Id> args,bool compound) {
            return out.raw(h,std::move(args),compound);
        };
    }
};
} // namespace
