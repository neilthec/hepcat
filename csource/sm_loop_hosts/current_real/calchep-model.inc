hepcat_calchep::Configuration numerical_configuration() {
  hepcat_calchep::Configuration c;
  c.calchep_directory = HEPCAT_CALCHEP_ROOT;
  c.independent_count = 1;
  c.parameters = {{"MV", static_cast<REAL>(current::mass)}};
  c.process_parameter_indices = {0};
  c.color_summed_integration = true;
  c.external_order = {0, 1, 2, 3};
  const bool w = current::q != current::qbar;
  const char* name = w ? "W+" : "Z";
  const int pdg = w ? 24 : 23;
  c.particles = {{name, w ? "W-" : "Z", pdg, 2, 1, w ? 3 : 0, "MV", "0", !w}};
  const char* names[] = {"", "d", "u", "s", "c"};
  const char* anti[] = {"", "D", "U", "S", "C"};
  for (int id : {current::q, current::qbar}) {
    c.particles.push_back({names[id], anti[id], id, 1, 3, id%2 ? -1 : 2, "0", "0", false});
    if (!w) break;
  }
  c.legs = {{name, pdg, 2, 1, !w, 3}, {names[current::q], current::q, 1, 3, false, 2},
            {anti[current::qbar], -current::qbar, 1, -3, false, 2}};
  c.particles.push_back({"G", "G", 21, 2, 8, 0, "0", "0", true});
  c.legs.push_back({"G", 21, 2, 8, true, 2});
  return c;
}
