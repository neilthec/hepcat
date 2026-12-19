hepcat_calchep::Configuration numerical_configuration() {
  using namespace decay_point;
  hepcat_calchep::Configuration c;
  c.calchep_directory = HEPCAT_CALCHEP_ROOT;
  c.independent_count = 2;
  c.parameters = {{"Mh", static_cast<REAL>(mh)}, {"MZ", static_cast<REAL>(mz)}};
  c.process_parameter_indices = {0, 1};
  const char* name = gluons ? "G" : "A";
  const int pdg = gluons ? 21 : 22;
  const int colors = gluons ? 8 : 1;
  c.particles = {{"h", "h", 25, 0, 1, 0, "Mh", "0", true},
                 {name, name, pdg, 2, colors, 0, "0", "0", true}};
  if (has_z)
    c.particles.push_back({"Z", "Z", 23, 2, 1, 0, "MZ", "0", true});
  c.color_summed_integration = gluons;
  c.external_order = {0, 1, 2};
  const hepcat_calchep::LegDefinition massless{name, pdg, 2, colors, true, 2};
  const hepcat_calchep::LegDefinition z{"Z", 23, 2, 1, true, 3};
  c.legs = {{"h", 25, 0, 1, true, 1}, has_z ? z : massless, massless};
  return c;
}
