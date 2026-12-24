#pragma once
#include "spinas_export.hpp"
#include "numerical_runtime.hpp"

namespace hepcat {
graph_detail::graph_data prepare_numerical_graph(const model&, const std::vector<spinas_component>&,
                                                 const spinas_export_options&, spinas_project&);

// Share the immutable instructions across copies. Each instance owns its
// momenta, model parameters and temporary storage. Use one per worker.
class numerical_process : public graph_detail::evaluator {
    struct prepared {
        spinas_project project;
        std::shared_ptr<const graph_detail::graph_data> graph;
    };
    spinas_project project_;
    static prepared prepare(const model& vertices, const std::vector<spinas_component>& family,
                            spinas_export_options options) {
        options.numerical_method = NumericalMethod::Graph;
        prepared x;
        x.graph = std::make_shared<const graph_detail::graph_data>(
            prepare_numerical_graph(vertices, family, options, x.project));
        return x;
    }
    explicit numerical_process(prepared x) : evaluator(std::move(x.graph)), project_(std::move(x.project)) {}

  public:
    numerical_process(const model& vertices, const std::vector<spinas_component>& family,
                      const spinas_export_options& options = {})
        : numerical_process(prepare(vertices, family, options)) {}
    const spinas_project& project() const { return project_; }
};
} // namespace hepcat
