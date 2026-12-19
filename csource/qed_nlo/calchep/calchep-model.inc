hepcat_calchep::Configuration numerical_configuration() {
  const auto& channel = native_export::channel();
  hepcat_calchep::Configuration c;
  c.calchep_directory = HEPCAT_CALCHEP_ROOT;
  c.independent_count = 1;
  c.parameters = {{"Me", static_cast<REAL>(channel.mass)}};
  c.process_parameter_indices = {0};
  c.particles = {{"A", "A", 22, 2, 1, 0, "0", "0", true},
                 {"e", "E", 11, 1, 1, -3, "Me", "0", false}};
  c.signed_weights = channel.mode > 0 && channel.legs != "aaaa";
  for (std::size_t i = 0; i < Process::leg_count; ++i) {
    c.external_order.push_back(i);
    switch (channel.type(i)) {
      case 'a': c.legs.push_back({"A", 22, 2, 1, true, 2}); break;
      case 'e': c.legs.push_back({"e", 11, 1, 1, false, 2}); break;
      case 'E': c.legs.push_back({"E", -11, 1, 1, false, 2}); break;
    }
  }
  return c;
}
