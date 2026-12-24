// Included in spinas_export.cpp after the native emitter. Keep graph details
// behind a C++11-compatible process header for external integration clients.
void graph_adapter(const plan& p, std::map<std::string, std::string>& files) {
    const auto& name = p.project.name;
    const auto& binary = files.at("process.hcg");
    // Detect a different process.hcg (for example in the working directory)
    // before decoding even if the two processes have the same particle count.
    // unpack() independently recomputes this archive checksum on load.
    constexpr auto offset = sizeof(graph_detail::archive_detail::magic);
    graph_detail::archive_detail::byte_count fingerprint;
    if (binary.size() < offset + sizeof(fingerprint))
        throw std::logic_error("Truncated numerical graph archive");
    std::memcpy(&fingerprint, binary.data() + offset, sizeof(fingerprint));

    std::ostringstream h;
    h << "#pragma once\n#include \"spinas-runtime.hpp\"\n#include <memory>\n\n"
      << "namespace hepcat_generated {\nclass " << name << " {\npublic:\n"
      << "    static constexpr std::size_t leg_count = " << p.legs.size()
      << ", parameter_count = " << p.defaults.size() << ";\n"
      << "    using Parameters = std::array<cdouble, parameter_count>;\n"
      << "    using Spins = std::array<int, leg_count>;\n"
      << "    using Momenta = hepcat_spinas::Momenta<leg_count>;\n"
      << "    " << name << "();\n    explicit " << name << "(const Parameters& values);\n"
      << "    " << name << "(const " << name << "&);\n"
      << "    " << name << "& operator=(const " << name << "&);\n"
      << "    ~" << name << "();\n"
      << "    static Parameters default_parameters();\n"
      << "    static Spins default_spins();\n"
      << "    static constexpr std::array<std::size_t, 2> incoming_legs() { return {{"
      << p.project.incoming[0] << ", " << p.project.incoming[1] << "}}; }\n"
      << "    const Parameters& get_parameters() const;\n"
      << "    const std::array<ldouble, leg_count>& masses() const;\n"
      << "    void set_parameters(const Parameters& values);\n"
      << "    void set_widths_enabled(bool enabled);\n"
      << "    void set_momenta(const Momenta& physical);\n";
    if (p.colored)
        h << "    using Colors = std::array<unsigned, leg_count>;\n"
          << "    cdouble amp(const Spins& spins, const Colors& colors) const;\n";
    else
        h << "    cdouble amp(const Spins& spins) const;\n";
    h << "    ldouble amp_squared(const Spins& spins) const;\n"
      << "    ldouble spin_sum() const;\n"
      << "    ldouble fixed_helicity_spin_sum(Spins fixed) const;\n"
      << "    ldouble amp2() const;\n"
      << "    ldouble integration_spin_sum() const { return spin_sum(); }\n"
      << "    ldouble integration_amp2() const { return amp2(); }\n"
      << "private:\n    struct implementation;\n    std::unique_ptr<implementation> state;\n"
      << "};\n} // namespace hepcat_generated\n";
    files["process.hpp"] = h.str();

    std::ostringstream out;
    out << R"cpp(#include "process.hpp"
#include "numerical_runtime.hpp"
#include "numerical_archive.hpp"
#include <cstring>
#include <cstdlib>
#include <fstream>

namespace hepcat_generated {
namespace {
using hepcat::graph_detail::graph_data;

// Each process object has its own evaluation workspace. The immutable
// instructions are read once and shared by all objects of this process.
std::shared_ptr<const graph_data> load_graph() {
    static const auto shared = [] {
        const char* override_path = std::getenv("HEPCAT_GRAPH_FILE");
        const std::string source(__FILE__);
        const auto slash = source.find_last_of("/\\");
        const bool specified = override_path && *override_path;
        std::string path = specified ? override_path : source.substr(0, slash + 1) + "process.hcg";
        std::ifstream in(path, std::ios::binary);
        if (!in && !specified && slash != std::string::npos) {
            path = "process.hcg";
            in.open(path, std::ios::binary);
        }
        if (!in)
            throw std::runtime_error("Cannot open " + path + ". Set HEPCAT_GRAPH_FILE to the exported process.hcg.");
)cpp"
        << "        std::string bytes(" << binary.size() << ", '\\0');\n"
        << R"cpp(        if (!in.read(bytes.data(), bytes.size()) || in.peek() != std::char_traits<char>::eof() || in.bad())
            throw std::runtime_error("Unexpected graph file length in " + path);
        constexpr auto offset = sizeof(hepcat::graph_detail::archive_detail::magic);
        hepcat::graph_detail::archive_detail::byte_count fingerprint;
        std::memcpy(&fingerprint, bytes.data() + offset, sizeof(fingerprint));
)cpp"
        << "        if (fingerprint != " << fingerprint << "ULL)\n"
        << R"cpp(            throw std::runtime_error("The graph file does not match this process: " + path);
        return std::make_shared<const graph_data>(hepcat::graph_detail::unpack<graph_data>(bytes));
    }();
    return shared;
}
} // namespace

)cpp";
    out << "struct " << name << "::implementation {\n"
        << "    hepcat::graph_detail::evaluator graph{load_graph()};\n"
        << "    Parameters parameters{};\n"
        << "    std::array<ldouble, leg_count> masses{};\n"
        << "    std::vector<hepcat_spinas::FourMomentum> point;\n"
        << "    std::vector<int> spins;\n";
    if (p.colored)
        out << "    std::vector<unsigned> colors;\n";
    out << "};\n\n"
        << name << "::" << name << "() : " << name << "(default_parameters()) {}\n"
        << name << "::" << name << "(const Parameters& values) : state(new implementation) {\n"
        << "    set_parameters(values);\n}\n"
        << name << "::~" << name << "() = default;\n"
        << name << "::" << name << "(const " << name
        << "& other) : state(new implementation(*other.state)) {}\n"
        << name << "& " << name << "::operator=(const " << name << "& other) {\n"
        << "    if (this != &other) state.reset(new implementation(*other.state));\n    return *this;\n}\n\n"
        << name << "::Parameters " << name << "::default_parameters() {\n    return {\n";
    for (size_t i = 0; i < p.defaults.size(); ++i)
        out << "        cdouble(" << literal(p.defaults[i].real()) << ", " << literal(p.defaults[i].imag())
            << "), // " << p.project.parameter_names.at(i) << "\n";
    ints defaults = p.project.helicities.at(0);
    for (size_t i = 0; i < p.legs.size(); ++i)
        if (p.legs[i].massive)
            defaults[i] = -p.project.spin2[i];
    out << "    };\n}\n"
        << name << "::Spins " << name << "::default_spins() { return " << integer_list(defaults) << "; }\n"
        << "const " << name << "::Parameters& " << name
        << "::get_parameters() const { return state->parameters; }\n"
        << "const std::array<ldouble, " << name << "::leg_count>& " << name
        << "::masses() const { return state->masses; }\n"
        << "void " << name << "::set_parameters(const Parameters& values) {\n"
        << "    for (auto v : values) if (!hepcat_spinas::finite_complex(v))\n"
        << "        throw std::invalid_argument(\"Nonfinite parameter.\");\n"
        << "    state->graph.set_parameters(std::vector<cdouble>(values.begin(), values.end()));\n"
        << "    const auto& masses = state->graph.masses();\n"
        << "    if (masses.size() != leg_count) throw std::logic_error(\"Unexpected graph mass count.\");\n"
        << "    std::copy(masses.begin(), masses.end(), state->masses.begin());\n"
        << "    state->parameters = values;\n}\n"
        << "void " << name
        << "::set_widths_enabled(bool enabled) { state->graph.set_widths_enabled(enabled); }\n"
        << "void " << name << "::set_momenta(const Momenta& physical) {\n"
        << "    state->point.assign(physical.begin(), physical.end());\n"
        << "    state->graph.set_momenta(state->point);\n}\n"
        << "cdouble " << name << "::amp(const Spins& spins" << (p.colored ? ", const Colors& colors" : "")
        << ") const {\n    state->spins.assign(spins.begin(), spins.end());\n";
    if (p.colored)
        out << "    state->colors.assign(colors.begin(), colors.end());\n"
            << "    return state->graph.amp(state->spins, state->colors);\n}\n";
    else
        out << "    return state->graph.amp(state->spins);\n}\n";
    out << "ldouble " << name << "::amp_squared(const Spins& spins) const {\n"
        << "    state->spins.assign(spins.begin(), spins.end());\n"
        << "    return state->graph.amp_squared(state->spins);\n}\n"
        << "ldouble " << name << "::spin_sum() const { return state->graph.spin_sum(); }\n"
        << "ldouble " << name << "::fixed_helicity_spin_sum(Spins fixed) const {\n"
        << "    state->spins.assign(fixed.begin(), fixed.end());\n"
        << "    return state->graph.fixed_helicity_spin_sum(state->spins);\n}\n"
        << "ldouble " << name << "::amp2() const { return state->graph.amp2(); }\n"
        << "} // namespace hepcat_generated\n";
    files["process.cpp"] = out.str();
}
