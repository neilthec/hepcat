#pragma once

#include "../construction-progress.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>

namespace sm_six {
inline void write_text(const std::filesystem::path& path, const std::string& text) {
    std::ofstream out(path);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out << text;
    out.close();
}

inline void save_checks(const std::filesystem::path& dir, const hepcat::validation_report& report) {
    std::ostringstream out;
    out << "Seed " << report.seed << ", requested points " << report.requested << '\n';
    notebook_output::print_validation(report, out);
    out << "\nKind\tLabel\tStatus\tSamples\tDetail\n";
    for (const auto& r : report.checks)
        out << r.kind << '\t' << r.label << '\t' << notebook_output::status(r.status) << '\t'
            << r.samples << '\t' << r.detail << '\n';
    out << "\nKind\tStatus\tCompared\tNonzero\tFailures\tMaximumAbsolute\tMaximumRelative"
           "\tReplays\tReplayMaximumAbsolute\tReplayMaximumRelative\tFirstOutlierSeed\tFirstFailureSeed\tDetail\n"
        << std::setprecision(std::numeric_limits<long double>::max_digits10);
    for (const auto& r : report.numerical)
        out << r.kind << '\t' << notebook_output::status(r.status) << '\t' << r.compared << '\t'
            << r.nonzero << '\t' << r.failures << '\t' << r.max_absolute_error << '\t' << r.max_relative_error
            << '\t' << r.replays << '\t' << r.max_replay_absolute_error << '\t' << r.max_replay_relative_error
            << '\t' << (r.first_raw_outlier_seed ? std::to_string(*r.first_raw_outlier_seed) : "")
            << '\t' << (r.first_failure_seed ? std::to_string(*r.first_failure_seed) : "") << '\t' << r.detail << '\n';
    write_text(dir / "validation.txt", out.str());
}
} // namespace sm_six
