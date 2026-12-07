// Run these commands from this file's directory.
//   cmake -S ../csource -B results/build -DCMAKE_BUILD_TYPE=Release
//   cmake --build results/build --target hepcat-qed-example
//   results/build/hepcat-qed-example
//
// Edit the settings in main() for your installation. See examples/README.md
// for what the generated project contains and how to run it later.

#include "hepcat.hpp"

#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace fs = std::filesystem;
using namespace hepcat;

void show_checks(const validation_report& report) {
    const auto status = [](check_outcome outcome) {
        if (outcome == check_outcome::pass) return "PASS";
        if (outcome == check_outcome::fail) return "FAIL";
        return "UNRESOLVED";
    };
    for (const auto& check : report.checks)
        std::cout << "  " << status(check.status) << "  " << check.kind << " " << check.label << '\n';
    for (const auto& check : report.numerical)
        std::cout << "  " << status(check.status) << "  " << check.kind << " (" << check.compared
                  << " points)\n";
    if (!report.passed()) throw std::runtime_error("Amplitude validation failed");
}

bool prepare_numerical_program(const external_options& options, const fs::path& build,
                               const std::string& target, const fs::path& launcher) {
    const auto log = build / (target + "-build.log");
    std::cout << "  Preparing " << target << std::endl;
    const auto status = run_external_command(
        {options.cmake_executable, "--build", build.string(), "--target", target}, log);
    if (status != 0 || !fs::is_regular_file(launcher)) {
        std::cerr << "  Could not prepare " << launcher << ". See " << log << '\n';
        return false;
    }
    std::cout << "  Ready to run " << launcher << '\n';
    return true;
}

int main() try {
    // Run from this file's directory. Running from the HEPCAT root also works.
    const fs::path working_directory = fs::current_path();
    const fs::path example_directory =
        fs::is_directory(working_directory / "models") ? working_directory / "examples" : working_directory;
    const fs::path root = example_directory.parent_path();

    // The default paths assume sibling installations. Replace them as needed.
    // Use {} for calc_hep or madgraph to skip that backend.
    const fs::path installation_dir = root.parent_path();
    const fs::path spinas = installation_dir / "spinas";
    const fs::path calc_hep = installation_dir / "CalcHEP/calchep_3.9.2";
    const fs::path madgraph = installation_dir / "MadGraph";
    const std::string madgraph_python = "python3"; // Use MadGraph's Python if different.
    const fs::path reference_models = root / "tests/reference-models";
    const fs::path output = example_directory / "results/qed-example/cpp";

    // Set true to read the three-photon amplitudes from the catalog and check
    // them afresh. Set false to construct them from vertices and lower amplitudes.
    const bool retrieve = false;
    const bool physical_poles = true; // false selects the spurious-pole model.
    const bool validate_seven_point = true; // Set false to skip the final validation.
    const std::size_t validation_points = 100000;

    // Use readable for a direct formula per helicity. Use optimized to share
    // more work across spin sums. This affects the generated SPINAS C++ code.
    const auto code_style = spinas_code_style::readable;

    const model vertices(root / "models", 3);
    const model catalog(root / "models", physical_poles ? 4 : 5);
    const model feynman(reference_models / "calchep", 2);
    const auto poles = physical_poles ? generation_references::physical : generation_references::cyclic;

    construct_options construction;
    construction.pole_preference = poles;
    construction.validation.points = validation_points;
    construction.progress = [](const std::string& stage) { std::cout << "  " << stage << std::endl; };

    // HEPCAT uses all momenta incoming. Here legs 1 and 2 are the beams.
    std::cout << "\nElectron-positron scattering\n";
    amplitude scattering({"e", "E", "E", "e"}, vertices, vertices, feynman);
    std::cout << scattering.construct(construction).plain_text() << '\n';
    show_checks(scattering.last_construction().validation);

    // One representative per photon-helicity count. SPINAS fills the other
    // placements by relabeling identical photons, giving all eight helicities.
    const std::vector<std::vector<std::string>> three_photon = {
        {"e", "E", "A.+", "A.+", "A.+"},
        {"e", "E", "A.+", "A.+", "A.-"},
        {"e", "E", "A.+", "A.-", "A.-"},
        {"e", "E", "A.-", "A.-", "A.-"}
    };
    std::vector<spinas_component> components;
    for (const auto& particles : three_photon) {
        std::cout << "\nThree photons ";
        for (std::size_t leg = 2; leg < particles.size(); ++leg)
            std::cout << particles[leg].back();
        std::cout << (retrieve ? " (catalog)\n" : " (construct)\n");

        amplitude process(particles, vertices, catalog, feynman);
        const auto result = retrieve ? catalog.retrieve_amplitude(particles) : process.construct(construction);
        const auto report = retrieve ? process.validate(result, construction.validation)
                                     : process.last_construction().validation;
        show_checks(report);
        components.push_back({particles, result});
    }

    // Print the mixed-helicity expression or save it for a paper or notebook.
    const auto& mixed = components[1].expression;
    std::cout << "\nTwo positive photons, one negative photon\n" << mixed.plain_text() << '\n';
    fs::create_directories(output);
    std::ofstream(output / "eeAAA-ppm.tex") << mixed.latex() << '\n';
    std::ofstream(output / "eeAAA-ppm.wl") << mixed.mathematica() << '\n';

    spinas_export_options export_options;
    export_options.name = "eeAAA";
    export_options.spinas_directory = spinas;
    export_options.code_style = code_style;
    export_options.overwrite = true; // Replace this example's previous generated project.
    const auto project = write_spinas_process(output / "eeAAA", vertices, components, export_options);
    std::cout << "\nSPINAS project written to " << project.directory << '\n';

    // CalcHEP sums all polarizations. MadGraph also checks each photon helicity.
    // Enable each backend only when its installation directory is present.
    external_options backends;
    backends.run_calchep = !calc_hep.empty() && fs::is_directory(calc_hep);
    backends.run_madgraph = !madgraph.empty() && fs::is_directory(madgraph);
    backends.points = validation_points;
    // CalcHEP and MadEvent use the same beam energy and cuts by default.
    // For example, uncomment to use 250 GeV per beam in both programs.
    // backends.integration_cuts["BeamEnergy"] = 250;
    backends.allowed_pdgs = {11, 22}; // Keep electrons, positrons, and photons.
    backends.progress = construction.progress;
    if (backends.run_calchep) {
        backends.calchep_directory = calc_hep;
        backends.calchep_model_directory = reference_models / "calchep";
        backends.calchep_model_number = 2;
    }
    if (backends.run_madgraph) {
        backends.madgraph_directory = madgraph;
        backends.madgraph_model = "sm-full";
        backends.python_executable = madgraph_python;
    }
    if (backends.run_calchep || backends.run_madgraph) {
        write_external_project(project, vertices, backends);
        const auto report = validate_external_project(project, backends);
        if (!report.passed()) throw std::runtime_error("External validation failed. See the project build logs.");

        // Prepare the numerical programs after the independent checks pass.
        const auto build = project.directory / "build";
        bool calchep_ready = true;
        bool madevent_ready = true;
        if (backends.run_calchep)
            calchep_ready = prepare_numerical_program(backends, build, "n_calchep",
                                                     build / "results/n_calchep");
        if (backends.run_madgraph)
            madevent_ready = prepare_numerical_program(backends, build, project.name + "_madevent_process",
                                                       build / ("PROC_" + project.name) / "bin/madevent");
        if (!calchep_ready || !madevent_ready)
            throw std::runtime_error("Could not prepare all enabled numerical programs");
    } else {
        std::cout << "CalcHEP and MadGraph skipped. See the project CMakeLists.txt to build SPINAS.\n";
    }

    // Retrieve the seven-point amplitude for an electron, a positron, and five
    // positive-helicity photons. A missing catalog entry returns zero.
    const std::vector<std::string> seven_point = {
        "e", "E", "A.+", "A.+", "A.+", "A.+", "A.+"
    };
    const auto stored = catalog.retrieve_amplitude(seven_point);
    std::cout << "\nFive positive-helicity photons (seven-point catalog lookup)\n";
    // Use stored.plain_text() to display the formula, or save it as LaTeX:
    // std::ofstream(output / "eeAAAAA.tex") << stored.latex() << '\n';
    if (validate_seven_point) {
        amplitude process(seven_point, vertices, catalog, feynman);
        std::cout << "  Validating the catalog amplitude at " << validation_points
                  << " phase-space points" << std::endl;
        show_checks(process.validate(stored, construction.validation));
    }
    return 0;
} catch (const std::exception& error) {
    std::cerr << "QED example: " << error.what() << '\n';
    return 1;
}
