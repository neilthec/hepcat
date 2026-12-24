#pragma once
#include <filesystem>
#include <string>

namespace hepcat {
class model;
namespace sm_loop { enum class quark_channel; }
namespace sm_loop::clients {
// Write just the compiled client sources. A family request emits its own
// symbolic projections instead of every channel known to a shared client.
void neutral_boson(const model&, const std::filesystem::path&);
void neutral_elastic(const model&, const std::filesystem::path&);
void charged_boson(const model&, const std::filesystem::path&);
void gluon_fusion(const model&, const std::filesystem::path&);
void gluon_current(const model&, const std::filesystem::path&);
void elastic_pair(const model&, const std::filesystem::path&);
void semileptonic_current(const model&, const std::filesystem::path&);
void leptonic_current(const model&, const std::filesystem::path&);
void four_gluon(const model&, const std::filesystem::path&);
void gluon_lepton(const model&, const std::filesystem::path&);
void pair_gluon(const model&, const std::filesystem::path&);
void neutral_pair(const model&, const std::filesystem::path&);
void quark_leptons(const model&,const std::filesystem::path&);
void neutral_transfer(const model&,const std::filesystem::path&);
void exchange_pair(const model&, const std::filesystem::path&);
void quark_pair(const std::filesystem::path& output,
                const std::string& beam,const std::string& field,quark_channel channel);
void neutrino_boson(const std::filesystem::path& output,
                const std::string& pair,const std::string& field);
void boson_pair(const std::filesystem::path&, const std::string&, const std::string&, bool octet);
} // namespace sm_loop::clients
} // namespace hepcat
