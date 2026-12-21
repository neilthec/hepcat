// Distinguishable phase-space labels. The provider carries the
// physical spin, color and identical-particle normalization.
hepcat_calchep::Configuration numerical_configuration() {
  hepcat_calchep::Configuration c;
  c.calchep_directory = HEPCAT_CALCHEP_ROOT;
  c.independent_count = sizeof(hc_m)/sizeof(*hc_m);
  const char* names[]={"k1","k2","k3","k4"};
  const char* parameters[]={"MK1","MK2","MK3","MK4"};
  for (int i=0;i<c.independent_count;++i) {
    c.parameters.push_back({parameters[i],static_cast<REAL>(hc_m[i])});
    c.process_parameter_indices.push_back(i);
    c.particles.push_back({names[i], names[i], 990001+i, 0, 1, 0,
                           hc_m[i]>0 ? parameters[i] : "0","0",true});
    c.legs.push_back({names[i],990001+i,0,1,true,1});
  }
  c.color_summed_integration=true;
#ifdef HC_DECAY
  c.external_order={0,1,2};
#else
  c.external_order={0,1,2,3};
#endif
  return c;
}
