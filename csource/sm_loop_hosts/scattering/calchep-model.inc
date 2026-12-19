hepcat_calchep::Configuration numerical_configuration() {
  hepcat_calchep::Configuration c;
  c.calchep_directory = HEPCAT_CALCHEP_ROOT;
  c.particles = {{"G", "G", 21, 2, 8, 0, "0", "0", true},
                 {"A", "A", 22, 2, 1, 0, "0", "0", true},
                 {"Z", "Z", 23, 2, 1, 0, "MZ", "0", true},
                 {"W+", "W-", 24, 2, 1, 3, "MW", "0", false},
                 {"h", "h", 25, 0, 1, 0, "Mh", "0", true}};
  c.independent_count = 3;
  c.parameters = {{"MZ", static_cast<REAL>(hc_mz)},
                  {"MW", static_cast<REAL>(hc_mw)},
                  {"Mh", static_cast<REAL>(hc_mh)}};
  c.process_parameter_indices = {0, 1, 2};
  c.color_summed_integration = true;
  c.external_order = {0, 1, 2, 3};
  const hepcat_calchep::LegDefinition g{"G", 21, 2, 8, true, 2};
  const hepcat_calchep::LegDefinition a{"A", 22, 2, 1, true, 2};
  const hepcat_calchep::LegDefinition z{"Z", 23, 2, 1, true, 3};
  const hepcat_calchep::LegDefinition h{"h", 25, 0, 1, true, 1};
#if defined(HC_GGAA)
  c.legs = {g,g,a,a};
#elif defined(HC_GGZA)
  c.legs = {g,g,z,a};
#elif defined(HC_GGZZ)
  c.legs = {g,g,z,z};
#elif defined(HC_GGWW)
  c.legs = {g,g,{"W+",24,2,1,false,3},{"W-",-24,2,1,false,3}};
#elif defined(HC_GGHH)
  c.legs = {g,g,h,h};
#endif
  return c;
}
