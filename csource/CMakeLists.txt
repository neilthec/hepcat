cmake_minimum_required(VERSION 3.18)
project(hepcat_reduce LANGUAGES C CXX)
set(CMAKE_CXX_EXTENSIONS OFF)

find_package(Threads REQUIRED)
find_path(GMP_INCLUDE_DIR gmpxx.h REQUIRED)
find_library(GMPXX_LIBRARY gmpxx REQUIRED)
find_library(GMP_LIBRARY gmp REQUIRED)

add_library(hepcat_reduce
    local_completion.cpp cubic_sewing.cpp sewing_blocks.cpp sewing_reuse.cpp sewing_model.cpp
    model.cpp model_expression.cpp model_orbit.cpp model_parameters.cpp generation_plan.cpp generation_sew.cpp generation_spin.cpp generation_null.cpp
    color_basis.cpp color_completion.cpp generation_current.cpp generation_feynman.cpp generation.cpp amplitude.cpp construct.cpp model_sewing.cpp sewn_numerator.cpp equal_helicity_line.cpp mixed_dirac_line.cpp spinas_export.cpp external_export.cpp completion.cpp ordered_residues.cpp ordered_retained.cpp ordered_cubic.cpp ordered_polarizations.cpp ordered_shift.cpp massive_pole_numerators.cpp continuations.cpp null_shift.cpp residue.cpp
    high_energy.cpp high_energy_chart.cpp high_energy_contacts.cpp
    validation.cpp validation_checks.cpp validation_numeric.cpp validation_feynman.cpp
    validation_precision_chart.cpp validation_precision_parameters.cpp
    collect.cpp conserved_currents.cpp permutation_sum.cpp presentation.cpp algebra.cpp amp_expression.cpp plain_text.cpp mathematica.cpp compact.cpp
    identities.cpp identity_check.cpp kinematics.cpp spinor.cpp vector_basis.cpp vector_compact.cpp)
target_sources(hepcat_reduce PRIVATE transverse_expression.cpp)
target_compile_features(hepcat_reduce PUBLIC cxx_std_17)
target_include_directories(hepcat_reduce PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_include_directories(hepcat_reduce SYSTEM PUBLIC ${GMP_INCLUDE_DIR})
target_link_libraries(hepcat_reduce PRIVATE ${GMPXX_LIBRARY} ${GMP_LIBRARY} Threads::Threads)
add_executable(hepcat-write-sewing-model write_sewing_model.cpp)
target_link_libraries(hepcat-write-sewing-model PRIVATE hepcat_reduce)

add_executable(hepcat-reduce benchmark.cpp)
target_include_directories(hepcat-reduce SYSTEM PRIVATE ${GMP_INCLUDE_DIR})
target_link_libraries(hepcat-reduce PRIVATE hepcat_reduce)

add_executable(hepcat-reduce-amplitude batch_reduce.cpp)
target_include_directories(hepcat-reduce-amplitude SYSTEM PRIVATE ${GMP_INCLUDE_DIR})
target_link_libraries(hepcat-reduce-amplitude PRIVATE hepcat_reduce)

# Optional QED reference machinery. The general constructor and SM executables
# depend only on hepcat_reduce.
add_library(hepcat_qed_sewing qed_sewing.cpp qed_sewing_numeric.cpp)
target_link_libraries(hepcat_qed_sewing PUBLIC hepcat_reduce)
target_include_directories(hepcat_qed_sewing SYSTEM PUBLIC ${GMP_INCLUDE_DIR})
add_library(hepcat_qed_loop qed_loop.cpp qed_loop_plan.cpp qed_loop_amplitude.cpp
    qed_loop_symbolic.cpp qed_loop_formula.cpp)
target_link_libraries(hepcat_qed_loop PUBLIC hepcat_reduce)
add_executable(hepcat-qed-loop ../tests/QED-1-loop.cpp)
target_link_libraries(hepcat-qed-loop PRIVATE hepcat_qed_loop)

# Connected one-loop configurations use only matched constructive blocks.
add_library(hepcat_loop_sewing loop_sewing.cpp loop_integral.cpp loop_symbolic_integral.cpp)
target_link_libraries(hepcat_loop_sewing PUBLIC hepcat_reduce)

# The Higgs and two-point calculations use direct parameter integration.
add_library(hepcat_sm_loop sm_loop_formula.cpp higgs_triangle.cpp higgs_top.cpp higgs_vector.cpp
    higgs_decay.cpp sm_radiative_higgs.cpp sm_radiative_higgs_spinas.cpp
    higgs_zgamma_fermion.cpp sm_vacuum.cpp sm_current.cpp sm_ew.cpp
    sm_fermion_loop.cpp sm_fermion_symbolic.cpp sm_counterterms.cpp sm_loop_products.cpp
    sm_ew_current.cpp sm_massive_current.cpp sm_triangle.cpp sm_massive_photon.cpp sm_charged_photon.cpp
    sm_four_fermion.cpp sm_four_integral.cpp sm_pair_formula.cpp sm_pair_radiation.cpp sm_pair_vertex.cpp
    sm_pair_closed.cpp sm_ww_formula.cpp sm_ww_current_formula.cpp sm_ww_neutral_formula.cpp sm_ww_outgoing_formula.cpp sm_ww_virtual_formula.cpp
    sm_ww_real.cpp sm_ww_spinas.cpp sm_pair_nlo_formula.cpp sm_pair_weak_symbolic.cpp sm_pair_weak_formula.cpp sm_pair_weak_vertex_formula.cpp
    sm_pair_boson_vertex_formula.cpp sm_two_mass_photon.cpp sm_pair_photon.cpp sm_pair_spinas.cpp
    sm_three_jet.cpp sm_initial.cpp
    sm_open_line.cpp sm_real_pair.cpp sm_real_transition.cpp
    sm_gluon_loop.cpp sm_gluon_box.cpp sm_dipoles.cpp
    sm_four_higgs_spinas.cpp sm_scalar_vectors_spinas.cpp sm_vector_triplet_spinas.cpp
    sm_static_vector_spinas.cpp
    sm_higgs_formula.cpp sm_cubic_scalar_spinas.cpp sm_boson_formula.cpp
    sm_mixed_two.cpp sm_gluon_cut.cpp sm_two_point_spinas.cpp
    sm_closed_pair.cpp sm_closed_pair_spinas.cpp
    sm_static_moment.cpp sm_static_spinas.cpp sm_static_gluon.cpp sm_static_gluon_spinas.cpp
    sm_gluon_triplet.cpp sm_gluon_triplet_spinas.cpp
    sm_gluon_lepton.cpp sm_gluon_lepton_spinas.cpp sm_neutral_boson_spinas.cpp sm_neutral_elastic_spinas.cpp sm_charged_boson_spinas.cpp sm_four_gluon_spinas.cpp sm_gluon_fusion_spinas.cpp sm_gluon_current_spinas.cpp
    sm_leptonic_current_formula.cpp sm_leptonic_current_spinas.cpp
    sm_semileptonic_current_formula.cpp sm_semileptonic_current_spinas.cpp
    sm_gluon_quark_formula.cpp sm_boson_pair_formula.cpp sm_boson_pair_spinas.cpp
    sm_neutrino_boson_formula.cpp sm_neutrino_boson_spinas.cpp
    sm_quark_pair_formula.cpp sm_quark_pair_spinas.cpp
    sm_elastic_pair_formula.cpp sm_elastic_pair_spinas.cpp
    sm_pair_gluon.cpp sm_pair_exchange_formula.cpp sm_pair_charged_exchange.cpp
    sm_neutral_pair_formula.cpp sm_neutral_pair_spinas.cpp
    sm_three_zero.cpp sm_three_zero_spinas.cpp
    sm_decay_selection.cpp sm_neutral_decay_spinas.cpp sm_decay_current.cpp sm_decay_current_spinas.cpp)
target_link_libraries(hepcat_sm_loop PUBLIC hepcat_loop_sewing)
add_library(hepcat_one_loop one_loop.cpp sm_loop_selectors.cpp sm_loop_project.cpp sm_loop_monte_carlo.cpp sm_real_emission.cpp)
target_link_libraries(hepcat_one_loop PUBLIC hepcat_sm_loop)
target_compile_definitions(hepcat_one_loop PRIVATE HEPCAT_SM_HOST_ROOT="${CMAKE_CURRENT_SOURCE_DIR}/sm_loop_hosts")
add_executable(hepcat-loop one_loop_cli.cpp)
target_link_libraries(hepcat-loop PRIVATE hepcat_one_loop)
add_executable(hepcat-loop-formulas ../tests/One-loop-formulas.cpp)
target_link_libraries(hepcat-loop-formulas PRIVATE hepcat_qed_loop hepcat_sm_loop)
add_executable(hepcat-sm-loop ../tests/SM-1-loop.cpp)
target_link_libraries(hepcat-sm-loop PRIVATE hepcat_sm_loop)
# Standalone three-body callback, independent of any integral library.
add_library(hepcat_sm_current SHARED sm_current.cpp)
target_compile_features(hepcat_sm_current PUBLIC cxx_std_17)
add_executable(hepcat-sm-current ../tests/SM-current.cpp)
target_link_libraries(hepcat-sm-current PRIVATE hepcat_sm_loop)

# Optional one-flavor QED NLO integrands for MadEvent and CalcHEP.
# The ordinary HEPCAT library remains independent of Fortran and COLLIER.
option(HEPCAT_QED_NLO "Build the COLLIER-backed QED NLO provider" OFF)
option(HEPCAT_SM_PAIR "Electroweak production of massive fermion and W pairs with COLLIER" OFF)
if(HEPCAT_QED_NLO OR HEPCAT_SM_PAIR)
    enable_language(Fortran)
    set(COLLIER_ROOT "" CACHE PATH "COLLIER installation or build directory")
    find_path(COLLIER_MODULE_DIR NAMES collier.mod COLLIER.mod HINTS "${COLLIER_ROOT}" PATH_SUFFIXES modules include REQUIRED)
    find_library(COLLIER_LIBRARY NAMES collier HINTS "${COLLIER_ROOT}" PATH_SUFFIXES lib lib64 REQUIRED)
    option(HEPCAT_COLLIER_QUAD "Use a COLLIER library compiled with binary128 tensor arithmetic" OFF)
endif()
if(HEPCAT_SM_PAIR)
    add_library(hepcat_sm_pair sm_massive_pair.cpp sm_charged_pair.cpp sm_pair_virtual.cpp sm_pair_weak_box.cpp sm_pair_weak_vertex.cpp
        sm_pair_boson_vertex.cpp sm_pair_weak.cpp sm_pair_nlo.cpp sm_ww_closed.cpp sm_ww_current.cpp sm_ww_neutral.cpp sm_ww_outgoing.cpp sm_ww_virtual.cpp
        sm_neutral_boson_point.cpp sm_neutral_elastic_point.cpp sm_charged_boson_point.cpp sm_four_gluon_point.cpp sm_gluon_fusion_point.cpp sm_gluon_current_point.cpp sm_gluon_quark.cpp sm_boson_pair.cpp sm_neutrino_boson.cpp sm_quark_pair.cpp sm_elastic_pair.cpp sm_semileptonic_current.cpp sm_leptonic_current.cpp sm_pair_exchange.cpp sm_neutral_pair.cpp sm_pair_cut.cpp sm_pair_integrals.cpp sm_pair_integrals.f90)
    set_target_properties(hepcat_sm_pair hepcat_reduce hepcat_loop_sewing hepcat_sm_loop
        PROPERTIES POSITION_INDEPENDENT_CODE ON)
    add_dependencies(hepcat-loop hepcat_sm_pair)
    target_compile_definitions(hepcat-sm-loop PRIVATE HEPCAT_SM_PAIR)
    target_link_libraries(hepcat-sm-loop PRIVATE hepcat_sm_pair)
    set_source_files_properties(sm_pair_integrals.f90 PROPERTIES Fortran_PREPROCESS ON)
    if(HEPCAT_COLLIER_QUAD)
        target_compile_definitions(hepcat_sm_pair PRIVATE HEPCAT_COLLIER_QUAD)
    endif()
    target_include_directories(hepcat_sm_pair PRIVATE ${COLLIER_MODULE_DIR})
    target_link_libraries(hepcat_sm_pair PUBLIC hepcat_sm_loop PRIVATE ${COLLIER_LIBRARY})
endif()
if(HEPCAT_QED_NLO)
    set_target_properties(hepcat_reduce hepcat_qed_loop PROPERTIES POSITION_INDEPENDENT_CODE ON)
    add_library(hepcat_qed_nlo SHARED qed_nlo.cpp qed_nlo_matrix.cpp qed_nlo_matrix.f90)
    set_source_files_properties(qed_nlo_matrix.f90 PROPERTIES Fortran_PREPROCESS ON)
    if(HEPCAT_COLLIER_QUAD)
        target_compile_definitions(hepcat_qed_nlo PRIVATE HEPCAT_COLLIER_QUAD)
    endif()
    target_include_directories(hepcat_qed_nlo PRIVATE ${COLLIER_MODULE_DIR})
    target_link_libraries(hepcat_qed_nlo PUBLIC hepcat_qed_loop PRIVATE ${COLLIER_LIBRARY})
    set_target_properties(hepcat_sm_loop hepcat_loop_sewing PROPERTIES POSITION_INDEPENDENT_CODE ON)
    add_dependencies(hepcat-loop hepcat_qed_nlo)
    add_library(hepcat_sm_scattering SHARED sm_scattering.cpp)
    target_link_libraries(hepcat_sm_scattering PUBLIC hepcat_sm_loop hepcat_qed_nlo)
endif()

add_executable(hepcat-qed-example ../examples/QED-construction.cpp)
target_link_libraries(hepcat-qed-example PRIVATE hepcat_reduce)

add_executable(hepcat-qed ../tests/QED-catalog-runner.cpp)
target_include_directories(hepcat-qed SYSTEM PRIVATE ${GMP_INCLUDE_DIR})
target_link_libraries(hepcat-qed PRIVATE hepcat_reduce)

# Standalone research study for the all-positive conjecture and archived precision replays.
add_executable(hepcat-qed-formulas EXCLUDE_FROM_ALL ../tests/benchmarks/all-positive/formula-study.cpp)
target_include_directories(hepcat-qed-formulas SYSTEM PRIVATE ${GMP_INCLUDE_DIR})
target_link_libraries(hepcat-qed-formulas PRIVATE hepcat_reduce)

add_executable(hepcat-qed-helicity-partners EXCLUDE_FROM_ALL ../tests/benchmarks/qed-helicity-partners.cpp)
target_include_directories(hepcat-qed-helicity-partners SYSTEM PRIVATE ${GMP_INCLUDE_DIR})
target_link_libraries(hepcat-qed-helicity-partners PRIVATE hepcat_reduce)

add_executable(hepcat-sm-four-point ../tests/SM-4-point-construction.cpp)
target_link_libraries(hepcat-sm-four-point PRIVATE hepcat_reduce)

find_package(Python3 3.8 QUIET COMPONENTS Interpreter)
add_executable(hepcat-sm-five-point ../tests/SM-5-point-construction.cpp)
target_link_libraries(hepcat-sm-five-point PRIVATE hepcat_reduce)
target_include_directories(hepcat-sm-five-point SYSTEM PRIVATE ${GMP_INCLUDE_DIR})

add_executable(hepcat-derive-example ../tests/Spinor-identity-derivation.cpp)
target_include_directories(hepcat-derive-example SYSTEM PRIVATE ${GMP_INCLUDE_DIR})
target_link_libraries(hepcat-derive-example PRIVATE hepcat_reduce)

include(CTest)
if(BUILD_TESTING)
    foreach(suite IN ITEMS spinor generation_spin kinematics collect vector_basis api latex mathematica identity identity_check amplitude completion residue continuations high_energy high_energy_chart validation_checks validation_numeric validation_precision_chart)
        add_executable(test_${suite} ${suite}_tests.cpp)
        target_include_directories(test_${suite} SYSTEM PRIVATE ${GMP_INCLUDE_DIR})
        target_link_libraries(test_${suite} PRIVATE hepcat_reduce)
        add_test(NAME ${suite} COMMAND test_${suite})
    endforeach()
    add_executable(test_generation_plan generation_plan_tests.cpp)
    target_include_directories(test_generation_plan SYSTEM PRIVATE ${GMP_INCLUDE_DIR})
    target_link_libraries(test_generation_plan PRIVATE hepcat_reduce)
    set(HEPCAT_TEST_MODELS "${CMAKE_CURRENT_SOURCE_DIR}/../models" CACHE PATH "HEPCAT model files for native tests")
    get_filename_component(HEPCAT_MODEL_ROOT "${HEPCAT_TEST_MODELS}" DIRECTORY)
    add_executable(test_loop_list ../tests/checks/loop-list.cpp)
    target_link_libraries(test_loop_list PRIVATE hepcat_one_loop)
    add_test(NAME sm_loop_list COMMAND test_loop_list "${HEPCAT_TEST_MODELS}"
        "${CMAKE_CURRENT_SOURCE_DIR}/../tests/SM-1-loop-inventory")
    add_test(NAME sm_loop_list_cli COMMAND "${CMAKE_COMMAND}"
        "-DCLI=$<TARGET_FILE:hepcat-loop>" "-DLOW_LEVEL=$<TARGET_FILE:hepcat-loop-formulas>"
        "-DBINARY=${CMAKE_CURRENT_BINARY_DIR}" "-DMODELS=${HEPCAT_TEST_MODELS}"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/loop-list-cli.cmake")
    if(HEPCAT_SM_PAIR)
        add_executable(test_sm_massive_subtraction ../tests/checks/sm-massive-subtraction.cpp)
        target_link_libraries(test_sm_massive_subtraction PRIVATE hepcat_one_loop)
        add_test(NAME sm_massive_subtraction COMMAND test_sm_massive_subtraction)
        add_executable(test_sm_tagged_jets ../tests/checks/sm-tagged-jets.cpp)
        target_link_libraries(test_sm_tagged_jets PRIVATE hepcat_one_loop)
        add_test(NAME sm_tagged_jets COMMAND test_sm_tagged_jets)
        add_executable(test_sm_gluon_measurements ../tests/checks/gluon-elastic-madloop/measurements.cpp)
        target_compile_features(test_sm_gluon_measurements PRIVATE cxx_std_17)
        target_include_directories(test_sm_gluon_measurements PRIVATE sm_loop_hosts/particle)
        add_test(NAME sm_gluon_measurements COMMAND test_sm_gluon_measurements)
        add_executable(test_sm_loop_list_hosts ../tests/checks/sm-loop-list-hosts.cpp)
        target_link_libraries(test_sm_loop_list_hosts PRIVATE hepcat_one_loop)
        add_test(NAME sm_loop_list_hosts COMMAND test_sm_loop_list_hosts "${HEPCAT_TEST_MODELS}"
            "${CMAKE_CURRENT_BINARY_DIR}/sm-loop-hosts-test")
    endif()
    add_executable(test_loop_sewing ../tests/checks/loop-sewing.cpp)
    target_link_libraries(test_loop_sewing PRIVATE hepcat_loop_sewing)
    add_test(NAME loop_sewing COMMAND test_loop_sewing "${HEPCAT_TEST_MODELS}"
             "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/loop-inventory/counts.csv")
    add_test(NAME loop_sewing_example COMMAND hepcat-sm-loop "${HEPCAT_TEST_MODELS}" cycles --list h A.+ A.-)
    set_tests_properties(loop_sewing_example PROPERTIES PASS_REGULAR_EXPRESSION "A[.][-][(]3[)]")
    add_executable(test_loop_qed_projection ../tests/checks/loop-qed-projection.cpp)
    target_link_libraries(test_loop_qed_projection PRIVATE hepcat_loop_sewing hepcat_qed_loop)
    add_test(NAME loop_qed_projection COMMAND test_loop_qed_projection "${HEPCAT_TEST_MODELS}")
    add_executable(test_higgs_two_photons ../tests/checks/higgs-two-photons.cpp)
    target_link_libraries(test_higgs_two_photons PRIVATE hepcat_sm_loop)
    add_test(NAME higgs_two_photons COMMAND test_higgs_two_photons "${HEPCAT_TEST_MODELS}")
    add_executable(test_higgs_zgamma_fermion ../tests/checks/higgs-zgamma-fermion.cpp)
    target_link_libraries(test_higgs_zgamma_fermion PRIVATE hepcat_sm_loop)
    add_test(NAME higgs_zgamma_fermion COMMAND test_higgs_zgamma_fermion "${HEPCAT_TEST_MODELS}")
    add_executable(test_higgs_feynman ../tests/checks/higgs-feynman.cpp)
    target_link_libraries(test_higgs_feynman PRIVATE hepcat_sm_loop)
    add_test(NAME higgs_feynman COMMAND test_higgs_feynman "${HEPCAT_TEST_MODELS}")
    add_executable(test_sm_gluon_scattering ../tests/checks/sm-gluon-scattering.cpp)
    target_link_libraries(test_sm_gluon_scattering PRIVATE hepcat_sm_loop)
    add_test(NAME sm_gluon_scattering COMMAND test_sm_gluon_scattering "${HEPCAT_TEST_MODELS}" "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/gluon-madloop/gluon.csv")
    add_executable(test_sm_gluon_box ../tests/checks/sm-gluon-box.cpp)
    target_link_libraries(test_sm_gluon_box PRIVATE hepcat_sm_loop)
    add_test(NAME sm_gluon_box COMMAND test_sm_gluon_box)
    add_executable(test_sm_real_transition ../tests/checks/sm-real-transition.cpp)
    target_link_libraries(test_sm_real_transition PRIVATE hepcat_sm_loop)
    add_test(NAME sm_real_transition COMMAND test_sm_real_transition "${HEPCAT_TEST_MODELS}" "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/weak-madloop/real.csv")
    add_test(NAME sm_qcd_example COMMAND hepcat-sm-loop "${HEPCAT_TEST_MODELS}" qcd)
    add_executable(test_sm_transition ../tests/checks/sm-transition.cpp)
    target_link_libraries(test_sm_transition PRIVATE hepcat_sm_loop)
    add_test(NAME sm_transition COMMAND test_sm_transition "${HEPCAT_TEST_MODELS}" "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/weak-madloop/virtual.csv")
    set(EW_MASSIVE_CHECKS "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/massive-ew-madloop")
    foreach(four_test IN ITEMS four-fermion neutral-exchange four-integral)
        string(REPLACE "-" "_" stem "${four_test}")
        add_executable(test_sm_${stem} ../tests/checks/sm-${four_test}.cpp)
        target_link_libraries(test_sm_${stem} PRIVATE hepcat_sm_loop)
    endforeach()
    add_test(NAME sm_pair_formula COMMAND hepcat-loop-formulas
        "${HEPCAT_TEST_MODELS}" sm pair.ne.t.-+-+.tree latex)
    set_tests_properties(sm_pair_formula PROPERTIES PASS_REGULAR_EXPRESSION "cos")
    add_executable(test_sm_massive_exchange ../tests/checks/sm-massive-exchange.cpp)
    target_link_libraries(test_sm_massive_exchange PRIVATE hepcat_sm_loop)
    add_test(NAME sm_massive_exchange COMMAND test_sm_massive_exchange "${HEPCAT_TEST_MODELS}")
    add_test(NAME sm_photonic_formula COMMAND hepcat-loop-formulas
        "${HEPCAT_TEST_MODELS}" sm photonic.e.t.-+-+.loop mathematica)
    set_tests_properties(sm_photonic_formula PROPERTIES PASS_REGULAR_EXPRESSION "LoopPairD")
    add_executable(test_sm_pair_closed ../tests/checks/sm-pair-closed.cpp)
    target_link_libraries(test_sm_pair_closed PRIVATE hepcat_sm_loop)
    add_test(NAME sm_pair_closed COMMAND test_sm_pair_closed "${HEPCAT_TEST_MODELS}"
        "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/ew-closed-pair-reference"
        "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/ew-fermion-pair-madloop")
    add_test(NAME sm_weak_box_formula COMMAND hepcat-loop-formulas
        "${HEPCAT_TEST_MODELS}" sm weakbox.e.b.-+-+.charged mathematica)
    set_tests_properties(sm_weak_box_formula PROPERTIES PASS_REGULAR_EXPRESSION "LoopPairD")
    add_test(NAME sm_weak_product_formula COMMAND hepcat-loop-formulas
        "${HEPCAT_TEST_MODELS}" sm weak.e.b.-+-+.both mathematica)
    set_tests_properties(sm_weak_product_formula PROPERTIES PASS_REGULAR_EXPRESSION "LoopPairB")
    add_test(NAME sm_ww_current_formula COMMAND hepcat-loop-formulas
        "${HEPCAT_TEST_MODELS}" sm wwcurrent.e.-+00.photon mathematica)
    set_tests_properties(sm_ww_current_formula PROPERTIES PASS_REGULAR_EXPRESSION "LoopPairC")
    add_test(NAME sm_ww_neutral_formula COMMAND hepcat-loop-formulas
        "${HEPCAT_TEST_MODELS}" sm wwneutral.e.-+00.photon mathematica)
    set_tests_properties(sm_ww_neutral_formula PROPERTIES PASS_REGULAR_EXPRESSION "LoopPairC")
    add_test(NAME sm_ww_outgoing_formula COMMAND hepcat-loop-formulas
        "${HEPCAT_TEST_MODELS}" sm wwoutgoing.e.-+00.photon mathematica)
    set_tests_properties(sm_ww_outgoing_formula PROPERTIES PASS_REGULAR_EXPRESSION "LoopPairC")
    add_test(NAME sm_ww_formula COMMAND hepcat-loop-formulas
        "${HEPCAT_TEST_MODELS}" sm ww.e.-+00.born mathematica)
    set_tests_properties(sm_ww_formula PROPERTIES PASS_REGULAR_EXPRESSION "LoopCosTheta")
    add_test(NAME sm_ew_pair_formula COMMAND hepcat-loop-formulas
        "${HEPCAT_TEST_MODELS}" sm ewpair.e.t.-+-+.photonic mathematica)
    set_tests_properties(sm_ew_pair_formula PROPERTIES PASS_REGULAR_EXPRESSION "LoopEpsilon")
    add_test(NAME sm_ew_pair_tex_rows COMMAND hepcat-loop-formulas
        "${HEPCAT_TEST_MODELS}" sm ewpair.e.l.-+-+.loop latex)
    set_tests_properties(sm_ew_pair_tex_rows PROPERTIES PASS_REGULAR_EXPRESSION " &= ")
    add_test(NAME sm_leptonic_current_formula COMMAND hepcat-loop-formulas
        "${HEPCAT_TEST_MODELS}" sm leptonic.e.m.-+-+.loop mathematica)
    set_tests_properties(sm_leptonic_current_formula PROPERTIES PASS_REGULAR_EXPRESSION "LoopPairD")
    add_test(NAME sm_semileptonic_current_formula COMMAND hepcat-loop-formulas
        "${HEPCAT_TEST_MODELS}" sm semileptonic.e.t.-+-+.ew mathematica)
    set_tests_properties(sm_semileptonic_current_formula PROPERTIES PASS_REGULAR_EXPRESSION "LoopPairD")
    add_test(NAME sm_neutral_boson_formula COMMAND hepcat-loop-formulas
        "${HEPCAT_TEST_MODELS}" sm neutralboson.AAZh.xyLh.loop mathematica)
    set_tests_properties(sm_neutral_boson_formula PROPERTIES PASS_REGULAR_EXPRESSION "LoopSpinIntegral")
    add_test(NAME sm_neutral_elastic_formula COMMAND hepcat-loop-formulas
        "${HEPCAT_TEST_MODELS}" sm neutralelastic.ZZhh.LLhh.loop mathematica)
    set_tests_properties(sm_neutral_elastic_formula PROPERTIES PASS_REGULAR_EXPRESSION "LoopSpinIntegral")
    add_test(NAME sm_charged_boson_formula COMMAND hepcat-loop-formulas
        "${HEPCAT_TEST_MODELS}" sm chargedboson.AZW+W-.xLtt.loop mathematica)
    set_tests_properties(sm_charged_boson_formula PROPERTIES PASS_REGULAR_EXPRESSION "LoopSpinIntegral")
    add_test(NAME sm_four_gluon_formula COMMAND hepcat-loop-formulas
        "${HEPCAT_TEST_MODELS}" sm fourgluon.xxtt.1234.loop mathematica)
    set_tests_properties(sm_four_gluon_formula PROPERTIES PASS_REGULAR_EXPRESSION "LoopPairD")
    add_test(NAME sm_gluon_fusion_formula COMMAND hepcat-loop-formulas
        "${HEPCAT_TEST_MODELS}" sm gluonfusion.Zh.xyLh.loop mathematica)
    set_tests_properties(sm_gluon_fusion_formula PROPERTIES PASS_REGULAR_EXPRESSION "LoopPairD")
    add_test(NAME sm_gluon_transfer_formula COMMAND hepcat-loop-formulas
        "${HEPCAT_TEST_MODELS}" sm gluonfusion.GZGh.xLyh.loop mathematica)
    set_tests_properties(sm_gluon_transfer_formula PROPERTIES PASS_REGULAR_EXPRESSION "LoopPairD")
    add_test(NAME sm_gluon_current_formula COMMAND hepcat-loop-formulas
        "${HEPCAT_TEST_MODELS}" sm gluoncurrent.gZ.xxty.f mathematica)
    set_tests_properties(sm_gluon_current_formula PROPERTIES PASS_REGULAR_EXPRESSION "LoopPairD")
    add_test(NAME sm_gluon_quark_formula COMMAND hepcat-loop-formulas
        "${HEPCAT_TEST_MODELS}" sm gluonquark.GG2.t.xy.+-.qcd mathematica)
    set_tests_properties(sm_gluon_quark_formula PROPERTIES PASS_REGULAR_EXPRESSION "LoopPairMoment")
    add_test(NAME sm_boson_pair_formula COMMAND hepcat-loop-formulas
        "${HEPCAT_TEST_MODELS}" sm bosonpair.Ah.b.xh.-+.qcd mathematica)
    set_tests_properties(sm_boson_pair_formula PROPERTIES PASS_REGULAR_EXPRESSION "LoopPairMoment")
    add_test(NAME sm_neutrino_boson_formula COMMAND hepcat-loop-formulas
        "${HEPCAT_TEST_MODELS}" sm neutrinoboson.Ah.ne.xh.loop mathematica)
    set_tests_properties(sm_neutrino_boson_formula PROPERTIES PASS_REGULAR_EXPRESSION "LoopPairMoment")
    add_test(NAME sm_neutrino_transfer_formula COMMAND hepcat-loop-formulas
        "${HEPCAT_TEST_MODELS}" sm neutrinotransfer.hA.Ne.hx.loop mathematica)
    set_tests_properties(sm_neutrino_transfer_formula PROPERTIES PASS_REGULAR_EXPRESSION "LoopPairMoment")
    add_test(NAME sm_quark_pair_formula COMMAND hepcat-loop-formulas
        "${HEPCAT_TEST_MODELS}" sm quarkpair.u.c.-+-+.qcd.8 mathematica)
    set_tests_properties(sm_quark_pair_formula PROPERTIES PASS_REGULAR_EXPRESSION "LoopPairD")
    add_test(NAME sm_quark_current_formula COMMAND hepcat-loop-formulas
        "${HEPCAT_TEST_MODELS}" sm quarkcurrent.u.t.-+-+.mixed.8 mathematica)
    set_tests_properties(sm_quark_current_formula PROPERTIES PASS_REGULAR_EXPRESSION "LoopPairD")
    add_test(NAME sm_elastic_pair_formula COMMAND hepcat-loop-formulas
        "${HEPCAT_TEST_MODELS}" sm elastic.e.-+-+.loop mathematica)
    set_tests_properties(sm_elastic_pair_formula PROPERTIES PASS_REGULAR_EXPRESSION "LoopPairD")
    add_test(NAME sm_pair_exchange_formula COMMAND hepcat-loop-formulas
        "${HEPCAT_TEST_MODELS}" sm exchangepair.ne.ne.-+-+.loop mathematica)
    set_tests_properties(sm_pair_exchange_formula PROPERTIES PASS_REGULAR_EXPRESSION "LoopPairD")
    add_test(NAME sm_neutral_pair_formula COMMAND hepcat-loop-formulas
        "${HEPCAT_TEST_MODELS}" sm neutralpair.ne.t.-+-+.loop mathematica)
    set_tests_properties(sm_neutral_pair_formula PROPERTIES PASS_REGULAR_EXPRESSION "LoopEpsilon")
    add_test(NAME sm_pair_weak_formula COMMAND hepcat-loop-formulas
        "${HEPCAT_TEST_MODELS}" sm weakpair.e.t.-+-+.bosonic mathematica)
    set_tests_properties(sm_pair_weak_formula PROPERTIES PASS_REGULAR_EXPRESSION "LoopRealPart")
    add_test(NAME sm_boson_vertex_formula COMMAND hepcat-loop-formulas
        "${HEPCAT_TEST_MODELS}" sm bosonvertex.e.t.-+-+.continued mathematica)
    set_tests_properties(sm_boson_vertex_formula PROPERTIES PASS_REGULAR_EXPRESSION "LoopTadpole")
    add_test(NAME sm_weak_vertex_formula COMMAND hepcat-loop-formulas
        "${HEPCAT_TEST_MODELS}" sm vertex.e.b.-+-+.both mathematica)
    set_tests_properties(sm_weak_vertex_formula PROPERTIES PASS_REGULAR_EXPRESSION "LoopTadpole")
    add_test(NAME sm_closed_formula COMMAND hepcat-loop-formulas
        "${HEPCAT_TEST_MODELS}" sm closed.e.t.-+-+.loop mathematica)
    set_tests_properties(sm_closed_formula PROPERTIES PASS_REGULAR_EXPRESSION "LoopRealPart")
    add_test(NAME sm_closed_rate COMMAND hepcat-sm-loop "${HEPCAT_TEST_MODELS}" pairs --closed)
    set_tests_properties(sm_closed_rate PROPERTIES PASS_REGULAR_EXPRESSION "0.0966367")
    add_executable(test_sm_pair_vertex ../tests/checks/sm-pair-vertex.cpp)
    target_link_libraries(test_sm_pair_vertex PRIVATE hepcat_sm_loop)
    add_test(NAME sm_pair_vertex COMMAND test_sm_pair_vertex "${HEPCAT_TEST_MODELS}")
    add_executable(test_sm_pair_spin ../tests/checks/sm-pair-spin.cpp)
    target_link_libraries(test_sm_pair_spin PRIVATE hepcat_sm_loop)
    add_test(NAME sm_pair_spin COMMAND test_sm_pair_spin)
    set(charged_pair_data "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/ew-charged-pair-madloop")
    add_executable(test_sm_pair_radiation ../tests/checks/sm-pair-radiation.cpp)
    target_link_libraries(test_sm_pair_radiation PRIVATE hepcat_sm_loop)
    add_test(NAME sm_pair_radiation COMMAND test_sm_pair_radiation "${HEPCAT_TEST_MODELS}" "${charged_pair_data}")
    add_executable(test_sm_two_mass_photon ../tests/checks/sm-two-mass-photon.cpp)
    target_link_libraries(test_sm_two_mass_photon PRIVATE hepcat_sm_loop)
    add_test(NAME sm_two_mass_photon COMMAND test_sm_two_mass_photon "${HEPCAT_TEST_MODELS}" "${charged_pair_data}")
    add_test(NAME sm_model_pairs COMMAND hepcat-sm-loop "${HEPCAT_TEST_MODELS}" pairs)
    set_tests_properties(sm_model_pairs PROPERTIES PASS_REGULAR_EXPRESSION "0.584286")
    if(HEPCAT_SM_PAIR)
        add_executable(test_sm_scalar_vectors ../tests/checks/sm-scalar-vectors.cpp)
        target_link_libraries(test_sm_scalar_vectors PRIVATE hepcat_sm_pair)
        add_test(NAME sm_scalar_vectors COMMAND test_sm_scalar_vectors "${HEPCAT_TEST_MODELS}"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/closed-hvv-reference/reference.csv")
        if(SPINAS_ROOT)
            add_test(NAME sm_scalar_vectors_spinas COMMAND ${CMAKE_COMMAND}
                "-DHEPCAT_BUILD=${CMAKE_BINARY_DIR}" "-DEXPORTER=$<TARGET_FILE:hepcat-sm-loop>"
                "-DSPINAS_ROOT=${SPINAS_ROOT}" -P "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/sm-scalar-vectors-spinas.cmake")
        endif()
        add_executable(test_sm_vector_triplet ../tests/checks/sm-vector-triplet.cpp)
        target_link_libraries(test_sm_vector_triplet PRIVATE hepcat_sm_pair)
        add_test(NAME sm_vector_triplet COMMAND test_sm_vector_triplet "${HEPCAT_TEST_MODELS}"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/closed-zww-reference/reference.csv")
        if(SPINAS_ROOT)
            add_test(NAME sm_vector_triplet_spinas COMMAND ${CMAKE_COMMAND}
                "-DHEPCAT_BUILD=${CMAKE_BINARY_DIR}" "-DEXPORTER=$<TARGET_FILE:hepcat-sm-loop>"
                "-DSPINAS_ROOT=${SPINAS_ROOT}" -P "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/sm-vector-triplet-spinas.cmake")
        endif()
        add_executable(test_sm_static_vector ../tests/checks/sm-static-vector.cpp)
        target_link_libraries(test_sm_static_vector PRIVATE hepcat_sm_pair)
        add_test(NAME sm_static_vector COMMAND test_sm_static_vector "${HEPCAT_TEST_MODELS}"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/static-ww-reference")
        if(SPINAS_ROOT)
            add_test(NAME sm_static_vector_spinas COMMAND ${CMAKE_COMMAND}
                "-DHEPCAT_BUILD=${CMAKE_BINARY_DIR}" "-DEXPORTER=$<TARGET_FILE:hepcat-sm-loop>"
                "-DSPINAS_ROOT=${SPINAS_ROOT}" -P "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/sm-static-vector-spinas.cmake")
        endif()
        add_executable(test_sm_leptonic_current ../tests/checks/sm-leptonic-current.cpp)
        target_link_libraries(test_sm_leptonic_current PRIVATE hepcat_sm_pair)
        add_test(NAME sm_leptonic_current COMMAND test_sm_leptonic_current "${HEPCAT_TEST_MODELS}"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks")
        add_executable(test_sm_semileptonic_current ../tests/checks/sm-semileptonic-current.cpp)
        target_link_libraries(test_sm_semileptonic_current PRIVATE hepcat_sm_pair)
        add_test(NAME sm_semileptonic_current COMMAND test_sm_semileptonic_current "${HEPCAT_TEST_MODELS}"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks")
        add_executable(test_sm_neutral_boson ../tests/checks/sm-neutral-boson.cpp)
        target_link_libraries(test_sm_neutral_boson PRIVATE hepcat_sm_pair)
        add_test(NAME sm_neutral_boson COMMAND test_sm_neutral_boson "${HEPCAT_TEST_MODELS}"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks")
        set_tests_properties(sm_neutral_boson PROPERTIES TIMEOUT 1500)
        add_executable(test_sm_static_null ../tests/checks/static-null-madloop/check.cpp)
        target_link_libraries(test_sm_static_null PRIVATE hepcat_sm_pair)
        add_test(NAME sm_static_null COMMAND test_sm_static_null "${HEPCAT_TEST_MODELS}"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/static-null-madloop")
        set_tests_properties(sm_static_null PROPERTIES TIMEOUT 600)
        add_executable(test_sm_closed_higgs ../tests/checks/closed-higgs-madloop/check.cpp)
        target_link_libraries(test_sm_closed_higgs PRIVATE hepcat_sm_pair)
        add_test(NAME sm_closed_higgs COMMAND test_sm_closed_higgs "${HEPCAT_TEST_MODELS}"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/closed-higgs-madloop/projections.csv")
        set_tests_properties(sm_closed_higgs PROPERTIES TIMEOUT 900)
        add_executable(test_sm_neutral_elastic ../tests/checks/sm-neutral-elastic.cpp)
        target_link_libraries(test_sm_neutral_elastic PRIVATE hepcat_sm_pair)
        add_test(NAME sm_neutral_elastic COMMAND test_sm_neutral_elastic "${HEPCAT_TEST_MODELS}"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks")
        set_tests_properties(sm_neutral_elastic PROPERTIES TIMEOUT 3600)
        add_executable(test_sm_charged_boson ../tests/checks/sm-charged-boson.cpp)
        target_link_libraries(test_sm_charged_boson PRIVATE hepcat_sm_pair)
        add_test(NAME sm_charged_boson COMMAND test_sm_charged_boson "${HEPCAT_TEST_MODELS}"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks")
        set_tests_properties(sm_charged_boson PROPERTIES TIMEOUT 5400)
        add_executable(test_sm_four_gluon ../tests/checks/sm-four-gluon.cpp)
        target_link_libraries(test_sm_four_gluon PRIVATE hepcat_sm_pair)
        add_test(NAME sm_four_gluon COMMAND test_sm_four_gluon "${HEPCAT_TEST_MODELS}"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks")
        set_tests_properties(sm_four_gluon PROPERTIES TIMEOUT 5400)
        add_executable(test_sm_gluon_fusion ../tests/checks/sm-gluon-fusion.cpp)
        target_link_libraries(test_sm_gluon_fusion PRIVATE hepcat_sm_pair)
        add_test(NAME sm_gluon_fusion COMMAND test_sm_gluon_fusion "${HEPCAT_TEST_MODELS}"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks")
        set_tests_properties(sm_gluon_fusion PROPERTIES TIMEOUT 1500)
        add_executable(test_sm_gluon_current ../tests/checks/sm-gluon-current.cpp)
        target_link_libraries(test_sm_gluon_current PRIVATE hepcat_sm_pair)
        add_test(NAME sm_gluon_current COMMAND test_sm_gluon_current "${HEPCAT_TEST_MODELS}"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks")
        set_tests_properties(sm_gluon_current PROPERTIES TIMEOUT 1500)
        add_executable(test_sm_tensor_laurent ../tests/checks/sm-tensor-laurent.cpp)
        target_link_libraries(test_sm_tensor_laurent PRIVATE hepcat_sm_pair)
        add_test(NAME sm_tensor_laurent COMMAND test_sm_tensor_laurent "${HEPCAT_TEST_MODELS}")
        add_executable(test_sm_quark_leptons ../tests/checks/sm-quark-leptons.cpp)
        target_link_libraries(test_sm_quark_leptons PRIVATE hepcat_sm_pair)
        add_test(NAME sm_quark_leptons COMMAND test_sm_quark_leptons "${HEPCAT_TEST_MODELS}")
        add_executable(test_sm_gluon_transfer ../tests/checks/sm-gluon-transfer.cpp)
        target_link_libraries(test_sm_gluon_transfer PRIVATE hepcat_sm_pair)
        add_test(NAME sm_gluon_transfer COMMAND test_sm_gluon_transfer "${HEPCAT_TEST_MODELS}")
        add_executable(test_sm_boson_transfer ../tests/checks/sm-boson-transfer.cpp)
        target_link_libraries(test_sm_boson_transfer PRIVATE hepcat_sm_pair)
        add_test(NAME sm_boson_transfer COMMAND test_sm_boson_transfer "${HEPCAT_TEST_MODELS}")
        add_executable(test_sm_boson_pair ../tests/checks/sm-boson-pair.cpp)
        target_link_libraries(test_sm_boson_pair PRIVATE hepcat_sm_pair)
        add_executable(test_sm_yukawa ../tests/checks/sm_yukawa.cpp)
        target_link_libraries(test_sm_yukawa PRIVATE hepcat_sm_pair)
        add_test(NAME sm_yukawa COMMAND test_sm_yukawa "${HEPCAT_TEST_MODELS}"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/SM-1-loop-inventory/yukawa-reference/madloop.csv")
        set_tests_properties(sm_yukawa PROPERTIES TIMEOUT 600)
        if(SPINAS_ROOT)
            set(boson_pair_suite quick)
        else()
            set(boson_pair_suite neutral)
            add_test(NAME sm_boson_pair_weak COMMAND test_sm_boson_pair "${HEPCAT_TEST_MODELS}"
                "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks" weak)
            set_tests_properties(sm_boson_pair_weak PROPERTIES TIMEOUT 3600)
        endif()
        add_test(NAME sm_boson_pair COMMAND test_sm_boson_pair "${HEPCAT_TEST_MODELS}"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks" "${boson_pair_suite}")
        set_tests_properties(sm_boson_pair PROPERTIES TIMEOUT 3600)
        add_executable(test_sm_gluon_quark ../tests/checks/sm-gluon-quark.cpp)
        target_link_libraries(test_sm_gluon_quark PRIVATE hepcat_sm_pair)
        if(SPINAS_ROOT)
            set(gluon_quark_suite quick)
        else()
            set(gluon_quark_suite full)
        endif()
        add_test(NAME sm_gluon_quark COMMAND test_sm_gluon_quark "${HEPCAT_TEST_MODELS}"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks" "${gluon_quark_suite}")
        set_tests_properties(sm_gluon_quark PROPERTIES TIMEOUT 2400)
        add_executable(test_sm_neutrino_boson ../tests/checks/sm-neutrino-boson.cpp)
        target_link_libraries(test_sm_neutrino_boson PRIVATE hepcat_sm_pair)
        if(SPINAS_ROOT)
            set(nu_boson_suite quick)
        else()
            set(nu_boson_suite all)
        endif()
        add_test(NAME sm_neutrino_boson COMMAND test_sm_neutrino_boson "${HEPCAT_TEST_MODELS}"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks" "${nu_boson_suite}")
        set_tests_properties(sm_neutrino_boson PROPERTIES TIMEOUT 2400)
        add_executable(test_sm_quark_pair ../tests/checks/sm-quark-pair.cpp)
        target_link_libraries(test_sm_quark_pair PRIVATE hepcat_sm_pair)
        if(SPINAS_ROOT)
            set(quark_suite quick)
        else()
            set(quark_suite all)
        endif()
        add_test(NAME sm_quark_pair COMMAND test_sm_quark_pair "${HEPCAT_TEST_MODELS}"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks" "${quark_suite}")
        set_tests_properties(sm_quark_pair PROPERTIES TIMEOUT 5400)
        add_executable(test_sm_elastic_pair ../tests/checks/sm-elastic-pair.cpp)
        target_link_libraries(test_sm_elastic_pair PRIVATE hepcat_sm_pair)
        add_test(NAME sm_elastic_pair COMMAND test_sm_elastic_pair "${HEPCAT_TEST_MODELS}"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks")
        add_executable(test_sm_pair_exchange ../tests/checks/sm-pair-exchange.cpp)
        target_link_libraries(test_sm_pair_exchange PRIVATE hepcat_sm_pair)
        add_test(NAME sm_pair_exchange COMMAND test_sm_pair_exchange "${HEPCAT_TEST_MODELS}"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks")
        add_executable(test_sm_charged_pair_full ../tests/checks/sm-charged-pair-full.cpp)
        target_link_libraries(test_sm_charged_pair_full PRIVATE hepcat_sm_pair)
        set(charged_full_checks "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks")
        add_test(NAME sm_charged_pair_full COMMAND test_sm_charged_pair_full "${HEPCAT_TEST_MODELS}"
            --compare "${charged_full_checks}/charged-pair-full-reference" "${charged_full_checks}/charged-pair-full-madloop")
        add_test(NAME sm_charged_pair_full_symbolic COMMAND test_sm_charged_pair_full "${HEPCAT_TEST_MODELS}"
            --symbolic "${charged_full_checks}/charged-pair-full-reference")
        set_tests_properties(sm_charged_pair_full_symbolic PROPERTIES LABELS integration TIMEOUT 3600)
        if(SPINAS_ROOT)
            add_test(NAME sm_charged_pair_full_spinas COMMAND ${CMAKE_COMMAND}
                "-DEXPORTER=$<TARGET_FILE:test_sm_charged_pair_full>" "-DHEPCAT_BUILD=${CMAKE_BINARY_DIR}"
                "-DSPINAS_ROOT=${SPINAS_ROOT}" -P "${charged_full_checks}/sm-charged-pair-full-spinas.cmake")
        endif()
        add_executable(test_sm_neutral_inclusive ../tests/checks/sm-neutral-inclusive.cpp)
        target_link_libraries(test_sm_neutral_inclusive PRIVATE hepcat_sm_pair)
        add_test(NAME sm_neutral_inclusive COMMAND test_sm_neutral_inclusive "${HEPCAT_TEST_MODELS}")
        add_executable(test_sm_neutral_transfer ../tests/checks/sm-neutral-transfer.cpp)
        target_link_libraries(test_sm_neutral_transfer PRIVATE hepcat_sm_pair)
        add_test(NAME sm_neutral_transfer COMMAND test_sm_neutral_transfer "${HEPCAT_TEST_MODELS}")
        add_executable(test_sm_neutral_pair ../tests/checks/sm-neutral-pair.cpp)
        target_link_libraries(test_sm_neutral_pair PRIVATE hepcat_sm_pair)
        add_test(NAME sm_neutral_pair COMMAND test_sm_neutral_pair "${HEPCAT_TEST_MODELS}")
        add_test(NAME sm_neutral_pair_reference COMMAND test_sm_neutral_pair "${HEPCAT_TEST_MODELS}"
            --reference "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/neutral-pair-reference/reference.csv")
        add_test(NAME sm_neutral_pair_madloop COMMAND test_sm_neutral_pair "${HEPCAT_TEST_MODELS}"
            --madloop "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/neutral-pair-madloop")
        if(SPINAS_ROOT)
            add_test(NAME sm_leptonic_current_spinas COMMAND ${CMAKE_COMMAND}
                "-DHEPCAT_BUILD=${CMAKE_BINARY_DIR}" "-DEXPORTER=$<TARGET_FILE:hepcat-sm-loop>"
                "-DSPINAS_ROOT=${SPINAS_ROOT}" -P "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/sm-leptonic-current-spinas.cmake")
            add_test(NAME sm_semileptonic_current_spinas COMMAND ${CMAKE_COMMAND}
                "-DHEPCAT_BUILD=${CMAKE_BINARY_DIR}" "-DEXPORTER=$<TARGET_FILE:hepcat-sm-loop>"
                "-DSPINAS_ROOT=${SPINAS_ROOT}" -P "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/sm-semileptonic-current-spinas.cmake")
            add_test(NAME sm_neutral_boson_spinas COMMAND ${CMAKE_COMMAND}
                "-DHEPCAT_BUILD=${CMAKE_BINARY_DIR}" "-DEXPORTER=$<TARGET_FILE:hepcat-sm-loop>"
                "-DSPINAS_ROOT=${SPINAS_ROOT}" -P "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/sm-neutral-boson-spinas.cmake")
            set_tests_properties(sm_neutral_boson_spinas PROPERTIES TIMEOUT 1500)
            add_test(NAME sm_neutral_elastic_spinas COMMAND ${CMAKE_COMMAND}
                "-DHEPCAT_BUILD=${CMAKE_BINARY_DIR}" "-DEXPORTER=$<TARGET_FILE:hepcat-sm-loop>"
                "-DSPINAS_ROOT=${SPINAS_ROOT}" -P "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/sm-neutral-elastic-spinas.cmake")
            set_tests_properties(sm_neutral_elastic_spinas PROPERTIES TIMEOUT 3600)
            add_test(NAME sm_charged_boson_spinas COMMAND ${CMAKE_COMMAND}
                "-DHEPCAT_BUILD=${CMAKE_BINARY_DIR}" "-DEXPORTER=$<TARGET_FILE:hepcat-sm-loop>"
                "-DSPINAS_ROOT=${SPINAS_ROOT}" -P "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/sm-charged-boson-spinas.cmake")
            set_tests_properties(sm_charged_boson_spinas PROPERTIES TIMEOUT 5400)
            add_test(NAME sm_four_gluon_spinas COMMAND ${CMAKE_COMMAND}
                "-DHEPCAT_BUILD=${CMAKE_BINARY_DIR}" "-DEXPORTER=$<TARGET_FILE:hepcat-sm-loop>"
                "-DSPINAS_ROOT=${SPINAS_ROOT}" -P "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/sm-four-gluon-spinas.cmake")
            set_tests_properties(sm_four_gluon_spinas PROPERTIES TIMEOUT 5400)
            add_test(NAME sm_gluon_fusion_spinas COMMAND ${CMAKE_COMMAND}
                "-DHEPCAT_BUILD=${CMAKE_BINARY_DIR}" "-DEXPORTER=$<TARGET_FILE:hepcat-sm-loop>"
                "-DSPINAS_ROOT=${SPINAS_ROOT}" -P "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/sm-gluon-fusion-spinas.cmake")
            set_tests_properties(sm_gluon_fusion_spinas PROPERTIES TIMEOUT 1500)
            add_test(NAME sm_gluon_current_spinas COMMAND ${CMAKE_COMMAND}
                "-DHEPCAT_BUILD=${CMAKE_BINARY_DIR}" "-DEXPORTER=$<TARGET_FILE:hepcat-sm-loop>"
                "-DSPINAS_ROOT=${SPINAS_ROOT}" -P "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/sm-gluon-current-spinas.cmake")
            set_tests_properties(sm_gluon_current_spinas PROPERTIES TIMEOUT 1500)
            foreach(boson_suite IN ITEMS neutral weak)
                add_test(NAME sm_boson_pair_spinas_${boson_suite} COMMAND ${CMAKE_COMMAND}
                    "-DHEPCAT_BUILD=${CMAKE_BINARY_DIR}" "-DEXPORTER=$<TARGET_FILE:hepcat-sm-loop>"
                    "-DSPINAS_ROOT=${SPINAS_ROOT}" "-DSUITE=${boson_suite}"
                    -P "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/sm-boson-pair-spinas.cmake")
                set_tests_properties(sm_boson_pair_spinas_${boson_suite} PROPERTIES TIMEOUT 3600)
            endforeach()
            add_test(NAME sm_gluon_quark_spinas COMMAND ${CMAKE_COMMAND}
                "-DHEPCAT_BUILD=${CMAKE_BINARY_DIR}" "-DEXPORTER=$<TARGET_FILE:hepcat-sm-loop>"
                "-DSPINAS_ROOT=${SPINAS_ROOT}" "-DSUITE=gluon"
                -P "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/sm-boson-pair-spinas.cmake")
            set_tests_properties(sm_gluon_quark_spinas PROPERTIES TIMEOUT 2400)
            add_test(NAME sm_neutrino_boson_spinas COMMAND ${CMAKE_COMMAND}
                "-DHEPCAT_BUILD=${CMAKE_BINARY_DIR}" "-DEXPORTER=$<TARGET_FILE:hepcat-sm-loop>"
                "-DSPINAS_ROOT=${SPINAS_ROOT}" -P "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/sm-neutrino-boson-spinas.cmake")
            set_tests_properties(sm_neutrino_boson_spinas PROPERTIES TIMEOUT 2400)
            add_test(NAME sm_quark_pair_spinas COMMAND ${CMAKE_COMMAND}
                "-DHEPCAT_BUILD=${CMAKE_BINARY_DIR}" "-DEXPORTER=$<TARGET_FILE:hepcat-sm-loop>"
                "-DSPINAS_ROOT=${SPINAS_ROOT}" -P "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/sm-quark-pair-spinas.cmake")
            set_tests_properties(sm_quark_pair_spinas PROPERTIES TIMEOUT 5400)
            add_test(NAME sm_elastic_pair_spinas COMMAND ${CMAKE_COMMAND}
                "-DHEPCAT_BUILD=${CMAKE_BINARY_DIR}" "-DEXPORTER=$<TARGET_FILE:hepcat-sm-loop>"
                "-DSPINAS_ROOT=${SPINAS_ROOT}" -P "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/sm-elastic-pair-spinas.cmake")
            add_test(NAME sm_pair_exchange_spinas COMMAND ${CMAKE_COMMAND}
                "-DHEPCAT_BUILD=${CMAKE_BINARY_DIR}" "-DEXPORTER=$<TARGET_FILE:hepcat-sm-loop>"
                "-DSPINAS_ROOT=${SPINAS_ROOT}" -P "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/sm-pair-exchange-spinas.cmake")
            add_test(NAME sm_neutral_pair_spinas COMMAND ${CMAKE_COMMAND}
                "-DHEPCAT_BUILD=${CMAKE_BINARY_DIR}" "-DEXPORTER=$<TARGET_FILE:hepcat-sm-loop>"
                "-DSPINAS_ROOT=${SPINAS_ROOT}" -P "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/sm-neutral-pair-spinas.cmake")
        endif()
        add_executable(test_sm_pair_weak_box ../tests/checks/sm-pair-weak-box.cpp)
        target_link_libraries(test_sm_pair_weak_box PRIVATE hepcat_sm_pair)
        add_test(NAME sm_pair_weak_box COMMAND test_sm_pair_weak_box "${HEPCAT_TEST_MODELS}"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/ew-weak-box-reference"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/ew-weak-box-madloop")
        add_test(NAME sm_weak_box_cli COMMAND hepcat-sm-loop "${HEPCAT_TEST_MODELS}" pairs --weak-boxes)
        set_tests_properties(sm_weak_box_cli PROPERTIES PASS_REGULAR_EXPRESSION "-3.371776")
        add_executable(test_sm_pair_weak_products ../tests/checks/sm-pair-weak-products.cpp)
        target_link_libraries(test_sm_pair_weak_products PRIVATE hepcat_sm_pair)
        add_test(NAME sm_pair_weak_products COMMAND test_sm_pair_weak_products "${HEPCAT_TEST_MODELS}"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/ew-weak-lower-reference"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/ew-weak-lower-madloop")
        add_test(NAME sm_weak_product_cli COMMAND hepcat-sm-loop "${HEPCAT_TEST_MODELS}" pairs --weak-products)
        set_tests_properties(sm_weak_product_cli PROPERTIES PASS_REGULAR_EXPRESSION "1.081601")
        add_executable(test_sm_ww_current ../tests/checks/sm-ww-current.cpp)
        target_link_libraries(test_sm_ww_current PRIVATE hepcat_sm_pair)
        add_test(NAME sm_ww_current COMMAND test_sm_ww_current "${HEPCAT_TEST_MODELS}"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks")
        add_test(NAME sm_ww_current_cli COMMAND hepcat-sm-loop "${HEPCAT_TEST_MODELS}" ww --current)
        set_tests_properties(sm_ww_current_cli PROPERTIES PASS_REGULAR_EXPRESSION "0.187791")
        add_executable(test_sm_ww_neutral ../tests/checks/sm-ww-neutral.cpp)
        target_link_libraries(test_sm_ww_neutral PRIVATE hepcat_sm_pair)
        add_test(NAME sm_ww_neutral COMMAND test_sm_ww_neutral "${HEPCAT_TEST_MODELS}"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks")
        add_test(NAME sm_ww_neutral_cli COMMAND hepcat-sm-loop "${HEPCAT_TEST_MODELS}" ww --neutral)
        set_tests_properties(sm_ww_neutral_cli PROPERTIES PASS_REGULAR_EXPRESSION "-0.141488")
        add_executable(test_sm_ww_outgoing ../tests/checks/sm-ww-outgoing.cpp)
        target_link_libraries(test_sm_ww_outgoing PRIVATE hepcat_sm_pair)
        add_test(NAME sm_ww_outgoing COMMAND test_sm_ww_outgoing "${HEPCAT_TEST_MODELS}"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks")
        add_test(NAME sm_ww_outgoing_cli COMMAND hepcat-sm-loop "${HEPCAT_TEST_MODELS}" ww --outgoing)
        set_tests_properties(sm_ww_outgoing_cli PROPERTIES PASS_REGULAR_EXPRESSION "-0.17281483")
        add_executable(test_sm_ww_virtual ../tests/checks/sm-ww-virtual.cpp)
        target_link_libraries(test_sm_ww_virtual PRIVATE hepcat_sm_pair)
        add_test(NAME sm_ww_virtual COMMAND test_sm_ww_virtual "${HEPCAT_TEST_MODELS}"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks")
        add_test(NAME sm_ww_virtual_cli COMMAND hepcat-sm-loop "${HEPCAT_TEST_MODELS}" ww --full)
        set_tests_properties(sm_ww_virtual_cli PROPERTIES PASS_REGULAR_EXPRESSION "0.066183086")
        add_executable(test_sm_ww_closed ../tests/checks/sm-ww-closed.cpp)
        target_link_libraries(test_sm_ww_closed PRIVATE hepcat_sm_pair)
        add_test(NAME sm_ww_closed COMMAND test_sm_ww_closed "${HEPCAT_TEST_MODELS}"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks")
        add_test(NAME sm_ww_example COMMAND hepcat-sm-loop "${HEPCAT_TEST_MODELS}" ww)
        set_tests_properties(sm_ww_example PROPERTIES PASS_REGULAR_EXPRESSION "0.707772")
        add_executable(test_sm_ew_rates ../tests/checks/sm-ew-rates.cpp)
        target_link_libraries(test_sm_ew_rates PRIVATE hepcat_sm_pair)
        add_test(NAME sm_ew_rates COMMAND test_sm_ew_rates "${HEPCAT_TEST_MODELS}"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/ew-pair-nlo-madloop"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/ew-pair-nlo-photon")
        add_executable(test_sm_ew_virtual ../tests/checks/sm-ew-virtual.cpp)
        target_link_libraries(test_sm_ew_virtual PRIVATE hepcat_sm_pair)
        add_test(NAME sm_ew_virtual_replay COMMAND test_sm_ew_virtual "${HEPCAT_TEST_MODELS}" --symbolic)
        add_test(NAME sm_ew_virtual_signed COMMAND test_sm_ew_virtual "${HEPCAT_TEST_MODELS}"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/ew-pair-nlo-reference")
        add_test(NAME sm_ew_pair_cli COMMAND hepcat-sm-loop "${HEPCAT_TEST_MODELS}" pairs --ew-rate)
        set_tests_properties(sm_ew_pair_cli PROPERTIES PASS_REGULAR_EXPRESSION "0.61680849")
        add_executable(test_sm_pair_weak ../tests/checks/sm-pair-weak.cpp)
        target_link_libraries(test_sm_pair_weak PRIVATE hepcat_sm_pair)
        add_test(NAME sm_pair_weak COMMAND test_sm_pair_weak "${HEPCAT_TEST_MODELS}"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/ew-pair-weak-reference"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/ew-pair-weak-madloop")
        add_executable(test_sm_weak_replay ../tests/checks/sm-weak-replay.cpp)
        target_link_libraries(test_sm_weak_replay PRIVATE hepcat_sm_pair)
        add_test(NAME sm_weak_replay COMMAND test_sm_weak_replay "${HEPCAT_TEST_MODELS}")
        add_test(NAME sm_pair_weak_cli COMMAND hepcat-sm-loop "${HEPCAT_TEST_MODELS}" pairs --weak)
        set_tests_properties(sm_pair_weak_cli PROPERTIES PASS_REGULAR_EXPRESSION "2.309625")
        add_executable(test_sm_pair_boson_vertex ../tests/checks/sm-pair-boson-vertex.cpp)
        target_link_libraries(test_sm_pair_boson_vertex PRIVATE hepcat_sm_pair)
        add_test(NAME sm_pair_boson_vertex COMMAND test_sm_pair_boson_vertex "${HEPCAT_TEST_MODELS}"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/ew-boson-vertex-reference"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/ew-boson-vertex-madloop")
        add_test(NAME sm_boson_vertex_cli COMMAND hepcat-sm-loop "${HEPCAT_TEST_MODELS}" pairs --boson-vertices)
        set_tests_properties(sm_boson_vertex_cli PROPERTIES PASS_REGULAR_EXPRESSION "1.182461")
        add_executable(test_sm_pair_weak_vertex ../tests/checks/sm-pair-weak-vertex.cpp)
        target_link_libraries(test_sm_pair_weak_vertex PRIVATE hepcat_sm_pair)
        add_test(NAME sm_pair_weak_vertex COMMAND test_sm_pair_weak_vertex "${HEPCAT_TEST_MODELS}"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/ew-weak-vertex-reference"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/ew-weak-vertex-madloop")
        add_test(NAME sm_weak_vertex_cli COMMAND hepcat-sm-loop "${HEPCAT_TEST_MODELS}" pairs --weak-vertices)
        set_tests_properties(sm_weak_vertex_cli PROPERTIES PASS_REGULAR_EXPRESSION "5.643733")
        add_executable(test_sm_pair_virtual ../tests/checks/sm-pair-virtual.cpp)
        target_link_libraries(test_sm_pair_virtual PRIVATE hepcat_sm_pair)
        add_test(NAME sm_pair_virtual COMMAND test_sm_pair_virtual "${HEPCAT_TEST_MODELS}"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/ew-photonic-madloop")
        add_executable(test_sm_charged_pair ../tests/checks/sm-charged-pair.cpp)
        target_link_libraries(test_sm_charged_pair PRIVATE hepcat_sm_pair)
        add_test(NAME sm_charged_pair COMMAND test_sm_charged_pair "${HEPCAT_TEST_MODELS}" "${charged_pair_data}")
        add_executable(test_sm_pair_photon ../tests/checks/sm-pair-photon.cpp)
        target_link_libraries(test_sm_pair_photon PRIVATE hepcat_sm_pair)
        add_test(NAME sm_pair_photon COMMAND test_sm_pair_photon "${HEPCAT_TEST_MODELS}"
            "${charged_pair_data}/real.csv")
        if(SPINAS_ROOT)
            add_test(NAME sm_ww_spinas COMMAND ${CMAKE_COMMAND}
                "-DHEPCAT_BUILD=${CMAKE_BINARY_DIR}" "-DEXPORTER=$<TARGET_FILE:hepcat-sm-loop>"
                "-DSPINAS_ROOT=${SPINAS_ROOT}" -P "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/sm-ww-spinas.cmake")
            add_test(NAME sm_pair_spinas COMMAND ${CMAKE_COMMAND}
                "-DHEPCAT_BUILD=${CMAKE_BINARY_DIR}" "-DEXPORTER=$<TARGET_FILE:hepcat-sm-loop>"
                "-DSPINAS_ROOT=${SPINAS_ROOT}" -P "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/sm-pair-spinas.cmake")
        endif()
        add_executable(test_sm_pair_integrals ../tests/checks/sm-pair-integrals.cpp)
        target_link_libraries(test_sm_pair_integrals PRIVATE hepcat_sm_pair)
        add_test(NAME sm_pair_integrals COMMAND test_sm_pair_integrals)
        add_test(NAME sm_pair_example COMMAND hepcat-sm-loop "${HEPCAT_TEST_MODELS}" pairs --benchmark)
        set_tests_properties(sm_pair_example PROPERTIES PASS_REGULAR_EXPRESSION "0.647568")
        add_executable(test_sm_massive_pair ../tests/checks/sm-massive-pair.cpp)
        target_link_libraries(test_sm_massive_pair PRIVATE hepcat_sm_pair)
        add_test(NAME sm_massive_pair COMMAND test_sm_massive_pair "${HEPCAT_TEST_MODELS}"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/ew-pair-madloop")
    endif()
    add_test(NAME sm_neutral_exchange COMMAND test_sm_neutral_exchange "${HEPCAT_TEST_MODELS}")
    add_test(NAME sm_four_integral COMMAND test_sm_four_integral)
    add_test(NAME sm_four_fermion COMMAND test_sm_four_fermion "${HEPCAT_TEST_MODELS}"
        "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/ew-four-madloop")
    add_test(NAME sm_four_example COMMAND hepcat-sm-loop "${HEPCAT_TEST_MODELS}" four)
    add_test(NAME sm_four_export COMMAND hepcat-loop-formulas
        "${HEPCAT_TEST_MODELS}" sm four.ne.e.u.d.LL.tree latex)
    set_tests_properties(sm_four_export PROPERTIES PASS_REGULAR_EXPRESSION "langle")
    add_executable(test_sm_closed_hhh ../tests/checks/sm-closed-hhh.cpp)
    target_link_libraries(test_sm_closed_hhh PRIVATE hepcat_sm_loop)
    add_test(NAME sm_closed_hhh COMMAND test_sm_closed_hhh "${HEPCAT_TEST_MODELS}"
        "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/closed-hhh-reference")
    add_executable(test_sm_triangle ../tests/checks/sm-triangle.cpp)
    target_link_libraries(test_sm_triangle PRIVATE hepcat_sm_loop)
    add_test(NAME sm_triangle COMMAND test_sm_triangle)
    foreach(channel IN ITEMS massive charged)
        add_executable(test_sm_${channel}_photon ../tests/checks/sm-${channel}-photon.cpp)
        target_link_libraries(test_sm_${channel}_photon PRIVATE hepcat_sm_loop)
        add_test(NAME sm_${channel}_photon COMMAND test_sm_${channel}_photon
            "${HEPCAT_TEST_MODELS}" "${EW_MASSIVE_CHECKS}/real.csv")
    endforeach()
    add_executable(test_sm_massive_current ../tests/checks/sm-massive-current.cpp)
    target_link_libraries(test_sm_massive_current PRIVATE hepcat_sm_loop)
    add_test(NAME sm_massive_current COMMAND test_sm_massive_current "${HEPCAT_TEST_MODELS}" "${EW_MASSIVE_CHECKS}")
    add_test(NAME sm_massive_current_example COMMAND hepcat-sm-loop "${HEPCAT_TEST_MODELS}" massive)
    add_test(NAME sm_massive_current_export COMMAND hepcat-loop-formulas
        "${HEPCAT_TEST_MODELS}" sm massive.W+.b.t.L.tree latex)
    set_tests_properties(sm_massive_current_export PROPERTIES PASS_REGULAR_EXPRESSION "EE.*SW")
    add_test(NAME sm_ew_current_example COMMAND hepcat-sm-loop "${HEPCAT_TEST_MODELS}" currents)
    add_executable(test_sm_ew_current ../tests/checks/sm-ew-current.cpp)
    target_link_libraries(test_sm_ew_current PRIVATE hepcat_sm_loop)
    add_test(NAME sm_ew_current COMMAND test_sm_ew_current "${HEPCAT_TEST_MODELS}" "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks")
    add_executable(test_sm_three_jet ../tests/checks/sm-three-jet.cpp)
    target_link_libraries(test_sm_three_jet PRIVATE hepcat_sm_loop)
    add_test(NAME sm_three_jet COMMAND test_sm_three_jet "${HEPCAT_TEST_MODELS}" "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/open-madloop/gluon.csv")
    add_executable(test_sm_initial ../tests/checks/sm-initial.cpp)
    target_link_libraries(test_sm_initial PRIVATE hepcat_sm_loop)
    add_test(NAME sm_initial COMMAND test_sm_initial "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/initial-madgraph/real.csv")
    add_executable(test_sm_open_line ../tests/checks/sm-open-line.cpp)
    target_link_libraries(test_sm_open_line PRIVATE hepcat_sm_loop)
    add_test(NAME sm_open_line COMMAND test_sm_open_line "${HEPCAT_TEST_MODELS}" "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/open-madloop/virtual.csv")
    add_executable(test_sm_gluon_loop ../tests/checks/sm-gluon-loop.cpp)
    target_link_libraries(test_sm_gluon_loop PRIVATE hepcat_sm_loop)
    add_test(NAME sm_gluon_loop COMMAND test_sm_gluon_loop "${HEPCAT_TEST_MODELS}")
    add_executable(test_sm_dipoles ../tests/checks/sm-dipoles.cpp)
    target_link_libraries(test_sm_dipoles PRIVATE hepcat_sm_loop)
    add_test(NAME sm_dipoles COMMAND test_sm_dipoles "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/open-madloop/gluon.csv")
    add_executable(test_sm_real_pair ../tests/checks/sm-real-pair.cpp)
    target_link_libraries(test_sm_real_pair PRIVATE hepcat_sm_loop)
    add_test(NAME sm_real_pair COMMAND test_sm_real_pair "${HEPCAT_TEST_MODELS}" "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/open-madloop/real.csv")
    add_executable(test_sm_current ../tests/checks/sm-current.cpp)
    target_link_libraries(test_sm_current PRIVATE hepcat_sm_loop)
    add_test(NAME sm_current COMMAND test_sm_current "${HEPCAT_TEST_MODELS}")
    add_executable(test_sm_boson_formula ../tests/checks/sm-boson-formula.cpp)
    target_link_libraries(test_sm_boson_formula PRIVATE hepcat_sm_loop)
    add_test(NAME sm_boson_formula COMMAND test_sm_boson_formula "${HEPCAT_TEST_MODELS}")
    add_executable(test_loop_symbolic_integral ../tests/checks/loop-symbolic-integral.cpp)
    target_link_libraries(test_loop_symbolic_integral PRIVATE hepcat_loop_sewing)
    add_test(NAME loop_symbolic_integral COMMAND test_loop_symbolic_integral "${HEPCAT_TEST_MODELS}")
    add_executable(test_sm_loop_products ../tests/checks/sm-loop-products.cpp)
    target_link_libraries(test_sm_loop_products PRIVATE hepcat_sm_loop)
    add_test(NAME sm_loop_products COMMAND test_sm_loop_products "${HEPCAT_TEST_MODELS}")
    add_executable(test_sm_fermion_loop ../tests/checks/sm-fermion-loop.cpp)
    target_link_libraries(test_sm_fermion_loop PRIVATE hepcat_sm_loop)
    add_test(NAME sm_fermion_loop COMMAND test_sm_fermion_loop "${HEPCAT_TEST_MODELS}")
    add_executable(test_sm_fermion_symbolic ../tests/checks/sm-fermion-symbolic.cpp)
    target_link_libraries(test_sm_fermion_symbolic PRIVATE hepcat_sm_loop)
    add_test(NAME sm_fermion_symbolic COMMAND test_sm_fermion_symbolic "${HEPCAT_TEST_MODELS}")
    add_executable(test_sm_counterterms ../tests/checks/sm-counterterms.cpp)
    target_link_libraries(test_sm_counterterms PRIVATE hepcat_sm_loop)
    add_test(NAME sm_counterterms COMMAND test_sm_counterterms "${HEPCAT_TEST_MODELS}")
    add_executable(test_sm_model_defaults ../tests/checks/sm-model-defaults.cpp)
    if(HEPCAT_SM_PAIR)
        target_link_libraries(test_sm_model_defaults PRIVATE hepcat_sm_pair)
        target_compile_definitions(test_sm_model_defaults PRIVATE CHECK_DEFAULT_PAIR)
    else()
        target_link_libraries(test_sm_model_defaults PRIVATE hepcat_sm_loop)
    endif()
    add_test(NAME sm_model_defaults COMMAND ${CMAKE_COMMAND}
        "-DMODELS=${HEPCAT_TEST_MODELS}" "-DCHECK=$<TARGET_FILE:test_sm_model_defaults>"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/sm-model-defaults.cmake")
    add_executable(test_sm_ew ../tests/checks/sm-ew.cpp)
    target_link_libraries(test_sm_ew PRIVATE hepcat_sm_loop)
    add_test(NAME sm_ew_example COMMAND hepcat-sm-loop "${HEPCAT_TEST_MODELS}" ew)
    add_test(NAME sm_ew COMMAND test_sm_ew "${HEPCAT_TEST_MODELS}" "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks")
    foreach(t mixed-two gluon-cut gluon-quark-vacuum decay-selection neutral-decay decay-current radiative-higgs three-zero static-moment static-gluon gluon-triplet gluon-lepton pair-gluon closed-pair)
        string(REPLACE "-" "_" name "sm_${t}")
        add_executable(test_${name} "../tests/checks/sm-${t}.cpp")
        target_link_libraries(test_${name} PRIVATE hepcat_sm_loop)
    endforeach()
    add_test(NAME sm_radiative_higgs COMMAND test_sm_radiative_higgs "${HEPCAT_TEST_MODELS}"
        "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/higgs-neutral-matched")
    add_test(NAME sm_decay_current COMMAND test_sm_decay_current "${HEPCAT_TEST_MODELS}")
    set(decay_checks "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks")
    add_test(NAME sm_closed_pair COMMAND test_sm_closed_pair "${HEPCAT_TEST_MODELS}"
        "${decay_checks}/closed-pair-reference/reference.csv")
    add_test(NAME sm_decay_current_hz COMMAND test_sm_decay_current "${HEPCAT_TEST_MODELS}"
        --reference "${decay_checks}/charged-decay-reference/reference.csv")
    add_test(NAME sm_decay_current_weak COMMAND test_sm_decay_current "${HEPCAT_TEST_MODELS}"
        --weak "${decay_checks}/charged-decay-reference/weak.csv")
    foreach(group h z w t)
        add_test(NAME sm_decay_current_madloop_${group} COMMAND test_sm_decay_current "${HEPCAT_TEST_MODELS}"
            --madloop "${decay_checks}/charged-decay-madloop" "${group}")
    endforeach()
    add_test(NAME sm_decay_selection COMMAND test_sm_decay_selection "${HEPCAT_TEST_MODELS}")
    add_test(NAME sm_pair_gluon COMMAND test_sm_pair_gluon "${HEPCAT_TEST_MODELS}")
    add_test(NAME sm_pair_gluon_legacy COMMAND test_sm_pair_gluon "${HEPCAT_TEST_MODELS}"
        --legacy "${decay_checks}/open-madloop/virtual.csv")
    add_test(NAME sm_pair_gluon_reference COMMAND test_sm_pair_gluon "${HEPCAT_TEST_MODELS}"
        --reference "${decay_checks}/pair-gluon-reference/reference.csv")
    add_test(NAME sm_pair_gluon_madloop COMMAND test_sm_pair_gluon "${HEPCAT_TEST_MODELS}"
        --madloop "${decay_checks}/pair-gluon-madloop")
    add_test(NAME sm_pair_gluon_neutrino_reference COMMAND test_sm_pair_gluon "${HEPCAT_TEST_MODELS}"
        --reference-neutrino "${decay_checks}/pair-gluon-reference/neutrino.csv")
    add_test(NAME sm_pair_gluon_neutrino_madloop COMMAND test_sm_pair_gluon "${HEPCAT_TEST_MODELS}"
        --madloop-neutrino "${decay_checks}/pair-gluon-madloop")
    add_test(NAME sm_gluon_lepton COMMAND test_sm_gluon_lepton "${HEPCAT_TEST_MODELS}"
        "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks")
    add_test(NAME sm_gluon_lepton_formula COMMAND hepcat-loop-formulas
        "${HEPCAT_TEST_MODELS}" sm gluonlepton.e.--++.loop mathematica)
    set_tests_properties(sm_gluon_lepton_formula PROPERTIES PASS_REGULAR_EXPRESSION "LoopSimplex")
    add_test(NAME sm_gluon_triplet COMMAND test_sm_gluon_triplet "${HEPCAT_TEST_MODELS}"
        "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/three-gluon-reference")
    add_test(NAME sm_gluon_triplet_formula COMMAND hepcat-loop-formulas
        "${HEPCAT_TEST_MODELS}" sm ggg.ppp.loop mathematica)
    set_tests_properties(sm_gluon_triplet_formula PROPERTIES PASS_REGULAR_EXPRESSION "SpinorChain")
    add_test(NAME sm_static_gluon_formula COMMAND hepcat-loop-formulas
        "${HEPCAT_TEST_MODELS}" sm staticgluon.t.loop mathematica)
    set_tests_properties(sm_static_gluon_formula PROPERTIES PASS_REGULAR_EXPRESSION "LoopEpsilon")
    add_test(NAME sm_static_gluon COMMAND test_sm_static_gluon "${HEPCAT_TEST_MODELS}"
        "${decay_checks}/static-gluon-reference/reference.csv"
        "${decay_checks}/static-gluon-madloop/moments.csv")
    add_test(NAME sm_static_moment COMMAND test_sm_static_moment "${HEPCAT_TEST_MODELS}"
        "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/static-magnetic-reference/reference.csv"
        "${decay_checks}/static-madloop/moments.csv")
    add_test(NAME sm_three_zero COMMAND test_sm_three_zero "${HEPCAT_TEST_MODELS}"
        "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks")
    add_test(NAME sm_neutral_decay COMMAND test_sm_neutral_decay "${HEPCAT_TEST_MODELS}"
        "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks")
    add_test(NAME sm_mixed_two COMMAND test_sm_mixed_two "${HEPCAT_TEST_MODELS}")
    add_executable(test_sm_threshold_loop ../tests/checks/threshold-madloop/check.cpp)
    target_link_libraries(test_sm_threshold_loop PRIVATE hepcat_sm_loop)
    add_test(NAME sm_threshold_loop COMMAND test_sm_threshold_loop "${HEPCAT_TEST_MODELS}"
        "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/threshold-madloop")
    add_executable(test_sm_model_two ../tests/checks/model-two-reference/check.cpp)
    target_link_libraries(test_sm_model_two PRIVATE hepcat_sm_loop)
    add_test(NAME sm_model_two COMMAND test_sm_model_two "${HEPCAT_TEST_MODELS}"
        "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/model-two-reference/two.csv")
    add_test(NAME sm_gluon_cut COMMAND test_sm_gluon_cut "${HEPCAT_TEST_MODELS}"
        "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/gluon-cut-madloop/gauge.csv")
    add_test(NAME sm_gluon_quark_vacuum COMMAND test_sm_gluon_quark_vacuum "${HEPCAT_TEST_MODELS}"
        "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/gluon-quark-vacuum-madloop/vacuum.csv")
    if(SPINAS_ROOT)
        add_test(NAME sm_radiative_higgs_spinas COMMAND ${CMAKE_COMMAND}
            "-DHEPCAT_BUILD=${CMAKE_BINARY_DIR}" "-DEXPORTER=$<TARGET_FILE:hepcat-sm-loop>"
            "-DSPINAS_ROOT=${SPINAS_ROOT}" -P "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/sm-radiative-higgs-spinas.cmake")
        add_test(NAME sm_closed_hhh_spinas COMMAND ${CMAKE_COMMAND}
            "-DHEPCAT_BUILD=${CMAKE_BINARY_DIR}" "-DEXPORTER=$<TARGET_FILE:hepcat-sm-loop>"
            "-DSPINAS_ROOT=${SPINAS_ROOT}" -P "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/sm-closed-hhh-spinas.cmake")
        add_test(NAME sm_closed_pair_spinas COMMAND ${CMAKE_COMMAND}
            "-DHEPCAT_BUILD=${CMAKE_BINARY_DIR}" "-DEXPORTER=$<TARGET_FILE:hepcat-sm-loop>"
            "-DSPINAS_ROOT=${SPINAS_ROOT}" -P "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/sm-closed-pair-spinas.cmake")
        add_test(NAME sm_decay_current_spinas COMMAND ${CMAKE_COMMAND}
            "-DHEPCAT_BUILD=${CMAKE_BINARY_DIR}" "-DEXPORTER=$<TARGET_FILE:hepcat-sm-loop>"
            "-DSPINAS_ROOT=${SPINAS_ROOT}" -P "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/sm-decay-current-spinas.cmake")
        add_test(NAME sm_pair_gluon_spinas COMMAND ${CMAKE_COMMAND}
            "-DHEPCAT_BUILD=${CMAKE_BINARY_DIR}" "-DEXPORTER=$<TARGET_FILE:hepcat-sm-loop>"
            "-DSPINAS_ROOT=${SPINAS_ROOT}" -P "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/sm-pair-gluon-spinas.cmake")
        add_test(NAME sm_static_gluon_spinas COMMAND ${CMAKE_COMMAND}
            "-DHEPCAT_BUILD=${CMAKE_BINARY_DIR}" "-DEXPORTER=$<TARGET_FILE:hepcat-sm-loop>"
            "-DSPINAS_ROOT=${SPINAS_ROOT}" -P "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/sm-static-gluon-spinas.cmake")
        add_test(NAME sm_gluon_triplet_spinas COMMAND ${CMAKE_COMMAND}
            "-DHEPCAT_BUILD=${CMAKE_BINARY_DIR}" "-DEXPORTER=$<TARGET_FILE:hepcat-sm-loop>"
            "-DSPINAS_ROOT=${SPINAS_ROOT}" -P "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/sm-gluon-triplet-spinas.cmake")
        add_test(NAME sm_gluon_lepton_spinas COMMAND ${CMAKE_COMMAND}
            "-DHEPCAT_BUILD=${CMAKE_BINARY_DIR}" "-DEXPORTER=$<TARGET_FILE:hepcat-sm-loop>"
            "-DSPINAS_ROOT=${SPINAS_ROOT}" -P "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/sm-gluon-lepton-spinas.cmake")
        add_test(NAME sm_static_moment_spinas COMMAND ${CMAKE_COMMAND}
            "-DHEPCAT_BUILD=${CMAKE_BINARY_DIR}" "-DEXPORTER=$<TARGET_FILE:hepcat-sm-loop>"
            "-DSPINAS_ROOT=${SPINAS_ROOT}" -P "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/sm-static-moment-spinas.cmake")
        add_test(NAME sm_three_zero_spinas COMMAND ${CMAKE_COMMAND}
            "-DHEPCAT_BUILD=${CMAKE_BINARY_DIR}" "-DEXPORTER=$<TARGET_FILE:hepcat-sm-loop>"
            "-DSPINAS_ROOT=${SPINAS_ROOT}" -P "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/sm-three-zero-spinas.cmake")
        add_test(NAME sm_neutral_decay_spinas COMMAND ${CMAKE_COMMAND}
            "-DHEPCAT_BUILD=${CMAKE_BINARY_DIR}" "-DEXPORTER=$<TARGET_FILE:hepcat-sm-loop>"
            "-DSPINAS_ROOT=${SPINAS_ROOT}" -P "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/sm-neutral-decay-spinas.cmake")
        add_test(NAME sm_two_point_spinas COMMAND ${CMAKE_COMMAND}
            "-DHEPCAT_BUILD=${CMAKE_BINARY_DIR}" "-DEXPORTER=$<TARGET_FILE:hepcat-sm-loop>"
            "-DSPINAS_ROOT=${SPINAS_ROOT}" -P "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/sm-two-point-spinas.cmake")
    endif()

    add_executable(test_sm_vacuum ../tests/checks/sm-vacuum.cpp)
    target_link_libraries(test_sm_vacuum PRIVATE hepcat_sm_loop hepcat_qed_loop)
    add_test(NAME sm_vacuum COMMAND test_sm_vacuum "${HEPCAT_TEST_MODELS}")
    add_executable(test_higgs_decays ../tests/checks/higgs-decays.cpp)
    target_link_libraries(test_higgs_decays PRIVATE hepcat_sm_loop)
    add_test(NAME higgs_decays COMMAND test_higgs_decays "${HEPCAT_TEST_MODELS}")
    if(HEPCAT_QED_NLO)
        if(HEPCAT_SM_PAIR)
            add_executable(test_sm_pair_interop ../tests/checks/sm-pair-interop.cpp)
            target_link_libraries(test_sm_pair_interop PRIVATE hepcat_sm_pair hepcat_qed_nlo)
            foreach(first IN ITEMS pair qed)
                add_test(NAME sm_pair_interop_${first} COMMAND test_sm_pair_interop ${first})
            endforeach()
        endif()
        add_executable(test_sm_four_higgs ../tests/checks/sm-four-higgs.cpp)
        target_link_libraries(test_sm_four_higgs PRIVATE hepcat_sm_loop hepcat_qed_nlo)
        foreach(source reference madloop)
            add_test(NAME sm_four_higgs_${source} COMMAND test_sm_four_higgs "${HEPCAT_TEST_MODELS}"
                "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/closed-hhhh-${source}/hhhh.csv")
        endforeach()
        add_test(NAME sm_four_higgs_forward COMMAND test_sm_four_higgs "${HEPCAT_TEST_MODELS}"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/closed-hhhh-reference/forward.csv")
        if(SPINAS_ROOT)
            add_test(NAME sm_four_higgs_spinas COMMAND ${CMAKE_COMMAND}
                "-DHEPCAT_BUILD=${CMAKE_BINARY_DIR}" "-DEXPORTER=$<TARGET_FILE:hepcat-sm-loop>"
                "-DSPINAS_ROOT=${SPINAS_ROOT}" -P "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/sm-four-higgs-spinas.cmake")
        endif()
        add_executable(test_sm_higgs_scattering ../tests/checks/sm-higgs-scattering.cpp)
        target_link_libraries(test_sm_higgs_scattering PRIVATE hepcat_sm_loop hepcat_qed_nlo)
        add_test(NAME sm_higgs_scattering COMMAND test_sm_higgs_scattering "${HEPCAT_TEST_MODELS}"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/fermion-madloop/hhhh.csv")
        add_executable(test_sm_loop_scattering ../tests/checks/sm-loop-scattering.cpp)
        target_link_libraries(test_sm_loop_scattering PRIVATE hepcat_sm_scattering)
        add_test(NAME sm_loop_scattering COMMAND test_sm_loop_scattering "${HEPCAT_TEST_MODELS}")
        # Validation only. The production library never needs MG.
        if(UNIX)
            add_library(hepcat_qed_nlo_reference SHARED EXCLUDE_FROM_ALL
                qed_nlo.cpp ../tests/checks/qed-nlo-reference.cpp)
            target_compile_features(hepcat_qed_nlo_reference PRIVATE cxx_std_17)
            target_include_directories(hepcat_qed_nlo_reference PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
            target_compile_definitions(hepcat_qed_nlo_reference PRIVATE HEPCAT_NLO_REFERENCE)
            target_link_libraries(hepcat_qed_nlo_reference PRIVATE ${CMAKE_DL_LIBS})
        endif()
        foreach(part IN ITEMS qed_nlo_matrix qed_nlo)
            add_executable(test_${part} ${part}_tests.cpp)
            target_link_libraries(test_${part} PRIVATE hepcat_qed_nlo)
            add_test(NAME ${part} COMMAND test_${part} "${HEPCAT_TEST_MODELS}")
        endforeach()
    endif()
    add_executable(test_qed_loop_formula ../tests/checks/qed-loop-formula.cpp)
    target_link_libraries(test_qed_loop_formula PRIVATE hepcat_qed_loop)
    add_test(NAME qed_loop_formula COMMAND test_qed_loop_formula "${HEPCAT_TEST_MODELS}")
    add_executable(test_qed_loop_symbolic ../tests/checks/qed-loop-symbolic.cpp)
    target_link_libraries(test_qed_loop_symbolic PRIVATE hepcat_qed_loop)
    add_test(NAME qed_loop_symbolic COMMAND test_qed_loop_symbolic "${HEPCAT_TEST_MODELS}")
    add_executable(test_qed_loop qed_loop_tests.cpp)
    target_link_libraries(test_qed_loop PRIVATE hepcat_qed_loop)
    add_test(NAME qed_loop COMMAND test_qed_loop "${HEPCAT_TEST_MODELS}")

    add_test(NAME qed_loop_example COMMAND hepcat-qed-loop "${HEPCAT_TEST_MODELS}")
    foreach(part IN ITEMS plan charged light higher)
        add_executable(test_qed_loop_${part} qed_loop_${part}_tests.cpp)
        target_link_libraries(test_qed_loop_${part} PRIVATE hepcat_qed_loop)
        add_test(NAME qed_loop_${part} COMMAND test_qed_loop_${part} "${HEPCAT_TEST_MODELS}")
    endforeach()

    add_executable(test_conserved_currents conserved_currents_tests.cpp)
    target_include_directories(test_conserved_currents SYSTEM PRIVATE ${GMP_INCLUDE_DIR})
    target_link_libraries(test_conserved_currents PRIVATE hepcat_reduce)
    add_test(NAME conserved_currents COMMAND test_conserved_currents "${HEPCAT_TEST_MODELS}")
    add_executable(test_permutation_sum permutation_sum_tests.cpp)
    target_include_directories(test_permutation_sum SYSTEM PRIVATE ${GMP_INCLUDE_DIR})
    target_link_libraries(test_permutation_sum PRIVATE hepcat_reduce)
    add_test(NAME permutation_sum COMMAND test_permutation_sum "${HEPCAT_TEST_MODELS}")
    add_test(NAME six_point_derivation COMMAND hepcat-derive-example "${HEPCAT_TEST_MODELS}")
    add_test(NAME generation_plan COMMAND test_generation_plan "${HEPCAT_TEST_MODELS}")
    add_executable(test_sewing_model sewing_model_tests.cpp)
    target_link_libraries(test_sewing_model PRIVATE hepcat_reduce)
    add_test(NAME sewing_model COMMAND test_sewing_model "${HEPCAT_TEST_MODELS}" "${CMAKE_CURRENT_BINARY_DIR}/Testing/sewing-model")
    add_executable(test_one_vertex_sewing ../tests/checks/one-vertex-sewing.cpp)
    target_include_directories(test_one_vertex_sewing SYSTEM PRIVATE ${GMP_INCLUDE_DIR})
    target_link_libraries(test_one_vertex_sewing PRIVATE hepcat_reduce)
    add_test(NAME one_vertex_sewing COMMAND test_one_vertex_sewing "${HEPCAT_MODEL_ROOT}"
             "${CMAKE_CURRENT_BINARY_DIR}/Testing/one-vertex-sewing")
    add_executable(test_sewing_blocks sewing_blocks_tests.cpp)
    target_include_directories(test_sewing_blocks SYSTEM PRIVATE ${GMP_INCLUDE_DIR})
    target_link_libraries(test_sewing_blocks PRIVATE hepcat_reduce)
    add_test(NAME sewing_blocks COMMAND test_sewing_blocks "${HEPCAT_TEST_MODELS}")
    add_executable(test_generation generation_tests.cpp)
    target_include_directories(test_generation SYSTEM PRIVATE ${GMP_INCLUDE_DIR})
    target_link_libraries(test_generation PRIVATE hepcat_reduce)
    add_test(NAME generation COMMAND test_generation "${HEPCAT_TEST_MODELS}")
    add_executable(test_general_diagram_preparation ../tests/checks/general-diagram-preparation.cpp)
    target_include_directories(test_general_diagram_preparation SYSTEM PRIVATE ${GMP_INCLUDE_DIR})
    target_link_libraries(test_general_diagram_preparation PRIVATE hepcat_reduce)
    add_test(NAME general_diagram_preparation COMMAND test_general_diagram_preparation "${HEPCAT_TEST_MODELS}")
    add_executable(test_transverse_expression ../tests/checks/transverse-expression.cpp)
    target_include_directories(test_transverse_expression SYSTEM PRIVATE ${GMP_INCLUDE_DIR})
    target_link_libraries(test_transverse_expression PRIVATE hepcat_reduce)
    add_test(NAME transverse_expression COMMAND test_transverse_expression "${HEPCAT_TEST_MODELS}")
    add_test(NAME transverse_expression_cut_photon COMMAND test_transverse_expression "${HEPCAT_TEST_MODELS}" W+ W- W+ W- h)
    add_test(NAME transverse_colored_fermions COMMAND test_transverse_expression "${HEPCAT_TEST_MODELS}" e E b b B B)
    set_tests_properties(transverse_colored_fermions PROPERTIES LABELS integration)
    add_executable(test_ordered_shift_precision ../tests/checks/ordered-shift-precision.cpp)
    target_include_directories(test_ordered_shift_precision SYSTEM PRIVATE ${GMP_INCLUDE_DIR})
    target_link_libraries(test_ordered_shift_precision PRIVATE hepcat_reduce)
    add_test(NAME ordered_shift_precision COMMAND test_ordered_shift_precision "${HEPCAT_TEST_MODELS}")
    add_executable(test_transverse_residue_chart ../tests/checks/transverse-residue-chart.cpp)
    target_include_directories(test_transverse_residue_chart SYSTEM PRIVATE ${GMP_INCLUDE_DIR})
    target_link_libraries(test_transverse_residue_chart PRIVATE hepcat_reduce)
    add_test(NAME transverse_residue_chart COMMAND test_transverse_residue_chart)
    add_executable(test_packed_channel_expression ../tests/checks/packed-channel-expression.cpp)
    target_include_directories(test_packed_channel_expression SYSTEM PRIVATE ${GMP_INCLUDE_DIR})
    target_link_libraries(test_packed_channel_expression PRIVATE hepcat_reduce)
    add_test(NAME packed_channel_expression COMMAND test_packed_channel_expression)
    add_executable(test_model model_tests.cpp)
    target_include_directories(test_model SYSTEM PRIVATE ${GMP_INCLUDE_DIR})
    target_link_libraries(test_model PRIVATE hepcat_reduce)
    add_test(NAME model COMMAND test_model)
    set_tests_properties(model PROPERTIES ENVIRONMENT "HEPCAT_ROOT=${HEPCAT_MODEL_ROOT}")
    foreach(suite IN ITEMS validation validation_color_process validation_precision_parameters sewn_numerator)
        add_executable(test_${suite} ${suite}_tests.cpp)
        target_include_directories(test_${suite} SYSTEM PRIVATE ${GMP_INCLUDE_DIR})
        target_link_libraries(test_${suite} PRIVATE hepcat_reduce)
        add_test(NAME ${suite} COMMAND test_${suite} "${HEPCAT_TEST_MODELS}" "${HEPCAT_MODEL_ROOT}/tests/reference-models/calchep")
    endforeach()
    add_executable(test_four_point_sewing ../tests/checks/four-point-sewing.cpp)
    target_include_directories(test_four_point_sewing SYSTEM PRIVATE ${GMP_INCLUDE_DIR})
    target_link_libraries(test_four_point_sewing PRIVATE hepcat_reduce)
    add_test(NAME four_point_sewing COMMAND test_four_point_sewing "${HEPCAT_MODEL_ROOT}")
    if(Python3_Interpreter_FOUND)
        add_test(NAME sm_restricted_sewing_inputs
                 COMMAND "${Python3_EXECUTABLE}" "${HEPCAT_MODEL_ROOT}/tests/SM-6-point/sewing_seeds_check.py"
                         --root "${HEPCAT_MODEL_ROOT}" --binary "$<TARGET_FILE:test_four_point_sewing>")
        set_tests_properties(sm_restricted_sewing_inputs PROPERTIES ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1")
    endif()
    add_executable(check_six_point_local_blocks ../tests/checks/six-point-local-blocks.cpp)
    target_include_directories(check_six_point_local_blocks SYSTEM PRIVATE ${GMP_INCLUDE_DIR})
    target_link_libraries(check_six_point_local_blocks PRIVATE hepcat_reduce)
    add_test(NAME physical_vector_exchange_block COMMAND check_six_point_local_blocks "${HEPCAT_TEST_MODELS}" --lower-only)
    add_executable(test_construct construct_tests.cpp)
    target_include_directories(test_construct SYSTEM PRIVATE ${GMP_INCLUDE_DIR})
    target_link_libraries(test_construct PRIVATE hepcat_reduce)
    add_test(NAME construct COMMAND test_construct "${HEPCAT_TEST_MODELS}")
    add_test(NAME qed_five_point_fermion_radiation COMMAND hepcat-qed --root "${HEPCAT_MODEL_ROOT}"
             --family eeeeA --construct-only --skip-formulas --workers 1 --points 10000 --seed 76817
             --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/qed-five-point")
    set_tests_properties(qed_five_point_fermion_radiation PROPERTIES LABELS integration)
    add_test(NAME ordered_radiative_maximal_cuts
             COMMAND hepcat-qed --root "${HEPCAT_MODEL_ROOT}" --legs 6 --family eeeeAA --helicity +-
               --method ordered --preference physical --construct-only --skip-formulas --workers 1
               --points 10000 --seed 861811 --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/ordered-radiation")
    set_tests_properties(ordered_radiative_maximal_cuts PROPERTIES LABELS integration)
    add_test(NAME ordered_shared_spinor_chains COMMAND hepcat-qed --root "${HEPCAT_MODEL_ROOT}"
             --legs 7 --family eeeeAAA --helicity +++ --method ordered --preference physical --construct-only
             --workers 1 --points 10000 --seed 861811 --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/ordered-shared-chains")
    set_tests_properties(ordered_shared_spinor_chains PROPERTIES LABELS integration)
    add_test(NAME ordered_cyclic_radiation COMMAND hepcat-qed --root "${HEPCAT_MODEL_ROOT}"
             --legs 6 --family eeAAAA --helicity +--- --preference spurious --method ordered --construct-only
             --workers 1 --points 10000 --seed 861813 --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/ordered-cyclic")
    set_tests_properties(ordered_cyclic_radiation PROPERTIES LABELS integration)
    add_test(NAME ordered_six_fermion_residues COMMAND hepcat-qed --root "${HEPCAT_MODEL_ROOT}"
             --legs 6 --family eeeeee --preference physical --method ordered --construct-only
             --workers 1 --points 10000 --seed 861811 --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/ordered-six-fermions")
    set_tests_properties(ordered_six_fermion_residues PROPERTIES LABELS integration)
    add_test(NAME qed_inventory COMMAND hepcat-qed --list)
    add_executable(test_qed_sewing_reference ../tests/checks/qed-sewing-reference.cpp)
    target_link_libraries(test_qed_sewing_reference PRIVATE hepcat_qed_sewing)
    add_test(NAME qed_sewing_reference COMMAND test_qed_sewing_reference "${HEPCAT_MODEL_ROOT}")
    if(UNIX)
        add_executable(check_qed_sewing_madgraph EXCLUDE_FROM_ALL
            ../tests/benchmarks/publication-qed/check-sewing-madgraph.cpp)
        target_link_libraries(check_qed_sewing_madgraph PRIVATE hepcat_qed_sewing ${CMAKE_DL_LIBS})
    endif()
    add_executable(hepcat-check-qed-catalog ../tests/checks/qed-factorization-catalog.cpp)
    target_include_directories(hepcat-check-qed-catalog SYSTEM PRIVATE ${GMP_INCLUDE_DIR})
    target_link_libraries(hepcat-check-qed-catalog PRIVATE hepcat_reduce)
    add_test(NAME qed_factorization_catalog COMMAND hepcat-check-qed-catalog "${HEPCAT_MODEL_ROOT}")
    add_test(NAME qed_factorization_catalog_through_six
             COMMAND hepcat-check-qed-catalog "${HEPCAT_MODEL_ROOT}" --through-six)
    add_executable(test_sm_five_point_partners ../tests/checks/native-sm-five-point-partners.cpp)
    target_link_libraries(test_sm_five_point_partners PRIVATE hepcat_reduce)
    target_include_directories(test_sm_five_point_partners SYSTEM PRIVATE ${GMP_INCLUDE_DIR})
    add_test(NAME sm_five_point_partners COMMAND test_sm_five_point_partners
             "${HEPCAT_MODEL_ROOT}/models" "${CMAKE_CURRENT_BINARY_DIR}/Testing/sm-five-point-partners")
    add_executable(test_sm_five_point_parameters ../tests/checks/native-sm-five-point-parameters.cpp)
    target_link_libraries(test_sm_five_point_parameters PRIVATE hepcat_reduce)
    target_include_directories(test_sm_five_point_parameters SYSTEM PRIVATE ${GMP_INCLUDE_DIR})
    add_test(NAME sm_five_point_parameters COMMAND test_sm_five_point_parameters "${HEPCAT_MODEL_ROOT}")
    set_tests_properties(sm_five_point_parameters PROPERTIES LABELS integration)
    add_test(NAME sm_four_point_inventory COMMAND hepcat-sm-four-point --root "${HEPCAT_MODEL_ROOT}" --list)
    if(Python3_Interpreter_FOUND)
        add_test(NAME sm_five_point_inventory COMMAND hepcat-sm-five-point --root "${HEPCAT_MODEL_ROOT}" --list)
        # The ordinary reconstruction of this amplitude contains cancelled reference poles.
        # The preferred physical alternative is compact enough to select at the normal construct() entry point.
        add_test(NAME sm_five_point_physical_fallback COMMAND hepcat-sm-five-point
                 --root "${HEPCAT_MODEL_ROOT}" --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/sm-five-point"
                 --case sm5_43f5c0ace4ab --native-only --workers 1 --points 10000 --seed 85891)
        set_tests_properties(sm_five_point_physical_fallback PROPERTIES LABELS integration)
        add_test(NAME sm_five_point_ordered_mass_dependence COMMAND hepcat-sm-five-point
                 --root "${HEPCAT_MODEL_ROOT}" --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/sm-five-point"
                 --case sm5_50a9d461bcbd --ordered-residues --native-only --workers 1 --points 10000 --seed 85891)
        add_test(NAME sm_five_point_scalar_radiation COMMAND hepcat-sm-five-point
                 --root "${HEPCAT_MODEL_ROOT}" --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/sm-five-point"
                 --family eebarAhh --native-only --seed 511230)
        add_test(NAME sm_five_point_vector_poles COMMAND hepcat-sm-five-point
                 --root "${HEPCAT_MODEL_ROOT}" --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/sm-five-point"
                 --family WpWmWpWmh --native-only --points 10000 --seed 85891)
        add_test(NAME sm_five_point_sewn_vector_poles COMMAND hepcat-sm-five-point
                 --root "${HEPCAT_MODEL_ROOT}" --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/sm-five-point"
                 --family WpWmWpWmh --method sewing --native-only --workers 1 --points 10000 --seed 861820)
        set_tests_properties(sm_five_point_sewn_vector_poles PROPERTIES LABELS integration)
        foreach(family IN ITEMS WpWmWpWmh hhhhh eebarhhh eebarnenebarh uubarGhh WpWmAhh WpWmAZh eebarAZh eebarAAh bbbarGZh eebarZhh udbarGGWm)
            add_test(NAME sm_five_point_ordered_${family} COMMAND hepcat-sm-five-point
                     --root "${HEPCAT_MODEL_ROOT}" --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/sm-five-point"
                     --family ${family} --ordered-residues --native-only --workers 1 --points 10000 --seed 85891)
            set_tests_properties(sm_five_point_ordered_${family} PROPERTIES LABELS integration)
        endforeach()
        add_test(NAME sm_five_point_identical_fermion_radiation COMMAND hepcat-sm-five-point
                 --root "${HEPCAT_MODEL_ROOT}" --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/sm-five-point"
                 --case sm5_cea1b77609a1 --native-only --workers 2 --points 10000 --seed 85891)
        set_tests_properties(sm_five_point_identical_fermion_radiation PROPERTIES LABELS integration)
        # The mixed-helicity gluons require a different order of physical cuts.
        add_test(NAME sm_five_point_ordered_mixed_gluon_Z COMMAND hepcat-sm-five-point
                 --root "${HEPCAT_MODEL_ROOT}" --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/sm-five-point"
                 --case sm5_b3405b917d50 --ordered-residues --native-only --workers 1 --points 10000 --seed 85891)
        set_tests_properties(sm_five_point_ordered_mixed_gluon_Z PROPERTIES LABELS integration)
        add_test(NAME sm_five_point_ordered_charged_current_photon COMMAND hepcat-sm-five-point
                 --root "${HEPCAT_MODEL_ROOT}" --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/sm-five-point"
                 --case sm5_b8fa701cb3e1 --ordered-residues --native-only --workers 1 --points 10000 --seed 85891)
        set_tests_properties(sm_five_point_ordered_charged_current_photon PROPERTIES LABELS integration)
        # Exercise the shared spin factor on opposite gluon helicities and distinct massive flavors.
        foreach(case IN ITEMS sm5_2a365e17dbdd sm5_2f1bf23517ba)
            add_test(NAME sm_five_point_ordered_shared_brackets_${case} COMMAND hepcat-sm-five-point
                     --root "${HEPCAT_MODEL_ROOT}" --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/sm-five-point"
                     --case ${case} --ordered-residues --native-only --workers 1 --points 10000 --seed 85891)
            set_tests_properties(sm_five_point_ordered_shared_brackets_${case} PROPERTIES LABELS integration)
        endforeach()
        foreach(case IN ITEMS sm5_5f433be3f76d sm5_956b05f2868f)
            add_test(NAME sm_five_point_ordered_polynomial_residues_${case} COMMAND hepcat-sm-five-point
                     --root "${HEPCAT_MODEL_ROOT}" --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/sm-five-point"
                     --case ${case} --ordered-residues --native-only --workers 1 --points 10000 --seed 85891)
            set_tests_properties(sm_five_point_ordered_polynomial_residues_${case} PROPERTIES LABELS integration)
        endforeach()
        foreach(case IN ITEMS sm5_21610e3f0e59 sm5_362d1343e003)
            add_test(NAME sm_five_point_ordered_factored_tensors_${case} COMMAND hepcat-sm-five-point
                     --root "${HEPCAT_MODEL_ROOT}" --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/sm-five-point"
                     --case ${case} --ordered-residues --native-only --workers 1 --points 10000 --seed 85891)
            set_tests_properties(sm_five_point_ordered_factored_tensors_${case} PROPERTIES LABELS integration)
        endforeach()
        add_test(NAME sm_five_point_ordered_opposite_references COMMAND hepcat-sm-five-point
                 --root "${HEPCAT_MODEL_ROOT}" --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/sm-five-point"
                 --case sm5_0e835f43525c --ordered-residues --native-only --workers 1 --points 10000 --seed 85891)
        set_tests_properties(sm_five_point_ordered_opposite_references PROPERTIES LABELS integration)
        add_test(NAME sm_five_point_ordered_external_order COMMAND hepcat-sm-five-point
                 --root "${HEPCAT_MODEL_ROOT}" --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/sm-five-point"
                 --case sm5_04cc0d8b75c5 --ordered-residues --native-only --workers 1 --points 10000 --seed 85891)
        set_tests_properties(sm_five_point_ordered_external_order PROPERTIES LABELS integration)
        add_test(NAME sm_five_point_ordered_polarization_words COMMAND hepcat-sm-five-point
            --root "${HEPCAT_MODEL_ROOT}" --case sm5_a16d64e79a9c --native-only --method ordered
            --workers 1 --points 10000 --seed 85891 --output "${CMAKE_CURRENT_BINARY_DIR}/ordered-polarization-words")
        set_tests_properties(sm_five_point_ordered_polarization_words PROPERTIES LABELS integration)
        add_test(NAME sm_five_point_ordered_polarization_masses COMMAND hepcat-sm-five-point
            --root "${HEPCAT_MODEL_ROOT}" --case sm5_1ac685f81d23 --native-only --method ordered
            --workers 1 --points 10000 --seed 85891 --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/sm-five-point")
        set_tests_properties(sm_five_point_ordered_polarization_masses PROPERTIES LABELS integration)
        add_test(NAME sm_five_point_ordered_polarization_pairs COMMAND hepcat-sm-five-point
                 --root "${HEPCAT_MODEL_ROOT}" --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/sm-five-point"
                 --case sm5_69feb538ecb0 --ordered-residues --native-only --workers 1 --points 10000 --seed 85891)
        set_tests_properties(sm_five_point_ordered_polarization_pairs PROPERTIES LABELS integration)
        add_test(NAME sm_five_point_ordered_chiral_gluons COMMAND hepcat-sm-five-point
                 --root "${HEPCAT_MODEL_ROOT}" --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/sm-five-point"
                 --case sm5_7b4f5da14469 --ordered-residues --native-only --workers 1 --points 10000 --seed 85891)
        set_tests_properties(sm_five_point_ordered_chiral_gluons PROPERTIES LABELS integration)
        add_test(NAME sm_five_point_fermion_poles COMMAND hepcat-sm-five-point
                 --root "${HEPCAT_MODEL_ROOT}" --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/sm-five-point"
                 --family eebarnenebarh --native-only --points 10000 --seed 76817)
        add_test(NAME sm_five_point_two_fermion_poles COMMAND hepcat-sm-five-point
                 --root "${HEPCAT_MODEL_ROOT}" --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/sm-five-point"
                 --family udbarWmhh --native-only --workers 1 --points 10000 --seed 64712)
        set_tests_properties(sm_five_point_two_fermion_poles PROPERTIES LABELS integration)
        add_test(NAME sm_five_point_polarization_numerators COMMAND hepcat-sm-five-point
                 --root "${HEPCAT_MODEL_ROOT}" --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/sm-five-point"
                 --case sm5_05c47f93b22d --native-only --workers 1 --points 10000 --seed 64712)
        set_tests_properties(sm_five_point_polarization_numerators PROPERTIES LABELS integration)
        add_test(NAME sm_five_point_massive_shift COMMAND hepcat-sm-five-point
                 --root "${HEPCAT_MODEL_ROOT}" --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/sm-five-point"
                 --case sm5_1dc44024d35d --native-only --points 10000 --workers 1 --seed 76206)
        add_test(NAME sm_five_point_null_cubic COMMAND hepcat-sm-five-point
                 --root "${HEPCAT_MODEL_ROOT}" --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/sm-five-point"
                 --case sm5_f02b5442ea48 --native-only --points 10000 --workers 1 --seed 76174)
        add_test(NAME sm_five_point_opposite_gauge_shift COMMAND hepcat-sm-five-point
                 --root "${HEPCAT_MODEL_ROOT}" --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/sm-five-point"
                 --case sm5_2e93c70883b8 --native-only --points 10000 --workers 1 --seed 76639)
        set_tests_properties(sm_five_point_opposite_gauge_shift PROPERTIES LABELS integration)
        add_test(NAME sm_five_point_charged_gauge_radiation COMMAND hepcat-sm-five-point
                 --root "${HEPCAT_MODEL_ROOT}" --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/sm-five-point"
                 --case sm5_37f14debda02 --native-only --workers 1 --points 10000 --seed 76230)
        set_tests_properties(sm_five_point_charged_gauge_radiation PROPERTIES LABELS integration)
        add_test(NAME sm_five_point_vector_shift_partner COMMAND hepcat-sm-five-point
                 --root "${HEPCAT_MODEL_ROOT}" --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/sm-five-point"
                 --case sm5_0168be6918f3 --native-only --workers 1 --points 10000 --seed 77373)
        set_tests_properties(sm_five_point_vector_shift_partner PROPERTIES LABELS integration)
        add_test(NAME sm_five_point_radiative_vector COMMAND hepcat-sm-five-point
                 --root "${HEPCAT_MODEL_ROOT}" --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/sm-five-point"
                 --case sm5_0e835f43525c --native-only --points 10000 --workers 1 --seed 76964)
        set_tests_properties(sm_five_point_radiative_vector PROPERTIES LABELS integration)
        add_test(NAME sm_five_point_colored_contour COMMAND hepcat-sm-five-point
            --case sm5_7f2c0fb5c004 --native-only --workers 1 --points 10000 --seed 76319
            --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/sm-five-point")
        add_test(NAME sm_five_point_disjoint_exchange COMMAND hepcat-sm-five-point
            --case sm5_4336d01a0e1e --native-only --workers 1 --points 10000 --seed 76641
            --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/sm-five-point")
        set_tests_properties(sm_five_point_disjoint_exchange PROPERTIES LABELS integration)
        add_test(NAME sm_five_point_massive_vector_polarizations COMMAND hepcat-sm-five-point
            --root "${HEPCAT_MODEL_ROOT}" --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/sm-five-point"
            --case sm5_69feb538ecb0 --native-only --points 10000 --workers 1 --seed 77345)
        set_tests_properties(sm_five_point_massive_vector_polarizations PROPERTIES LABELS integration)
        add_test(NAME sm_five_point_chiral_vector_poles COMMAND hepcat-sm-five-point
            --root "${HEPCAT_MODEL_ROOT}" --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/sm-five-point"
            --family nenebarWpWmZ --native-only --points 10000 --workers 1 --seed 77367)
        set_tests_properties(sm_five_point_chiral_vector_poles PROPERTIES LABELS integration
            FAIL_REGULAR_EXPRESSION "Spurious poles +PASS +[1-9][0-9]* checks?")
        add_test(NAME sm_five_point_mixed_yukawa_residues COMMAND hepcat-sm-five-point
            --root "${HEPCAT_MODEL_ROOT}" --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/sm-five-point"
            --family udbarWmZh --native-only --workers 1 --points 10000 --seed 76712)
        set_tests_properties(sm_five_point_mixed_yukawa_residues PROPERTIES LABELS integration)
        set_tests_properties(sm_five_point_colored_contour PROPERTIES LABELS integration)
        set_tests_properties(sm_five_point_massive_shift sm_five_point_null_cubic PROPERTIES LABELS integration)
        add_test(NAME sm_five_point_compatible_poles COMMAND hepcat-sm-five-point
                 --root "${HEPCAT_MODEL_ROOT}" --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/sm-five-point"
                 --family uubarenebarWp --native-only --points 10000 --seed 76817)
        add_test(NAME sm_five_point_tensor_order COMMAND hepcat-sm-five-point
                 --root "${HEPCAT_MODEL_ROOT}" --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/sm-five-point"
                 --family udbarmnmbarZ --native-only --points 10000 --seed 76817)
        add_test(NAME sm_five_point_spectator_mass COMMAND hepcat-sm-five-point
                 --root "${HEPCAT_MODEL_ROOT}" --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/sm-five-point"
                 --family ssbarssbarh --native-only --points 10000 --seed 76817)
        set_tests_properties(sm_five_point_vector_poles sm_five_point_fermion_poles
                             sm_five_point_compatible_poles sm_five_point_spectator_mass sm_five_point_tensor_order
                             PROPERTIES LABELS integration)
        add_test(NAME sm_five_point_fermion_radiation COMMAND hepcat-sm-five-point
                 --root "${HEPCAT_MODEL_ROOT}" --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/sm-five-point"
                 --family ebarneubardG --native-only --seed 511230)
        set_tests_properties(sm_five_point_scalar_radiation sm_five_point_fermion_radiation PROPERTIES LABELS integration)
        add_test(NAME sm_four_point_receipts COMMAND "${Python3_EXECUTABLE}" -B
                 "${HEPCAT_MODEL_ROOT}/tests/benchmarks/native-sm-four-point/test-audit-results.py")
    endif()
    foreach(family IN ITEMS sm11_eEMm sm61_UdZWp sm41_eEWmWp sm43_uUWmWp sm44_dDWmWp)
        add_test(NAME sm_four_point_${family} COMMAND hepcat-sm-four-point --root "${HEPCAT_MODEL_ROOT}"
                 --output "${CMAKE_CURRENT_BINARY_DIR}/Testing/sm-four-point" --family ${family}
                 --construct-only --workers 2 --seed 41711)
        set_tests_properties(sm_four_point_${family} PROPERTIES LABELS integration)
    endforeach()
    add_executable(test_numerical_tape numerical_tape_tests.cpp)
    target_compile_features(test_numerical_tape PRIVATE cxx_std_17)
    add_test(NAME numerical_tape COMMAND test_numerical_tape)
    if(SPINAS_ROOT AND EXISTS "${SPINAS_ROOT}/build/CMakeCache.txt")
        file(STRINGS "${SPINAS_ROOT}/build/CMakeCache.txt" graph_abi
             REGEX "^PRECISION_TYPE:STRING=(LONG_DOUBLE|DOUBLE)$")
        unset(HEPCAT_GRAPH_SPINAS CACHE)
        find_library(HEPCAT_GRAPH_SPINAS NAMES spinas spinas_shared
                     PATHS "${SPINAS_ROOT}/build" NO_DEFAULT_PATH)
        if(graph_abi AND HEPCAT_GRAPH_SPINAS)
            add_executable(test_numerical_kinematics numerical_kinematics_tests.cpp)
            add_executable(test_numerical_process ../tests/benchmarks/numerical_process_tests.cpp)
            add_executable(hepcat-spinas-graph EXCLUDE_FROM_ALL ../tests/benchmarks/spinas-graph.cpp)
            foreach(name IN ITEMS test_numerical_kinematics test_numerical_process hepcat-spinas-graph)
                target_link_libraries(${name} PRIVATE hepcat_reduce "${HEPCAT_GRAPH_SPINAS}")
                target_include_directories(${name} SYSTEM PRIVATE "${SPINAS_ROOT}/include" "${GMP_INCLUDE_DIR}"
                    "${CMAKE_CURRENT_SOURCE_DIR}/../source/internal/export")
                if(graph_abi MATCHES "=LONG_DOUBLE$")
                    target_compile_definitions(${name} PRIVATE WITH_LONG_DOUBLE)
                endif()
            endforeach()
            add_test(NAME numerical_kinematics COMMAND test_numerical_kinematics)
            add_test(NAME numerical_process COMMAND test_numerical_process "${HEPCAT_TEST_MODELS}")
        endif()
    endif()
    add_executable(test_spinas_helicity_pairs spinas_helicity_pairs_tests.cpp)
    target_include_directories(test_spinas_helicity_pairs SYSTEM PRIVATE ${GMP_INCLUDE_DIR})
    target_link_libraries(test_spinas_helicity_pairs PRIVATE hepcat_reduce)
    add_test(NAME spinas_helicity_pairs COMMAND test_spinas_helicity_pairs "${HEPCAT_TEST_MODELS}")
    foreach(suite IN ITEMS spinas_export external_export)
        add_executable(test_${suite} ${suite}_tests.cpp)
        target_include_directories(test_${suite} SYSTEM PRIVATE ${GMP_INCLUDE_DIR})
        target_link_libraries(test_${suite} PRIVATE hepcat_reduce)
        add_test(NAME ${suite} COMMAND test_${suite} "${HEPCAT_TEST_MODELS}" "${HEPCAT_MODEL_ROOT}/source/internal/export")
    endforeach()
    add_executable(test_validation_feynman validation_feynman_tests.cpp)
    target_include_directories(test_validation_feynman SYSTEM PRIVATE ${GMP_INCLUDE_DIR})
    target_link_libraries(test_validation_feynman PRIVATE hepcat_reduce)
    add_test(NAME validation_feynman COMMAND test_validation_feynman "${HEPCAT_MODEL_ROOT}/tests/reference-models/calchep")
    add_executable(test_validation_process validation_process_tests.cpp)
    target_link_libraries(test_validation_process PRIVATE hepcat_reduce)
    function(add_validation_process name vertices channels rules seed)
        add_test(NAME ${name} COMMAND test_validation_process "${HEPCAT_TEST_MODELS}" ${vertices} ${channels}
                 "${HEPCAT_MODEL_ROOT}/tests/reference-models/calchep" ${rules} ${seed} ${ARGN})
        set_tests_properties(${name} PROPERTIES LABELS integration)
    endfunction()
    add_validation_process(validation_scalar_radiation 1 1 1 41711 e E A.+ h)
    add_validation_process(validation_mixed_gluon_quarks 1 1 1 41711 u U G.+ G.-)
    add_validation_process(validation_vector_radiation 1 1 1 41711 A.+ h W+ W-)
    add_validation_process(validation_mixed_photons 3 4 2 41711 e E A.+ A.+ A.-)
    add_validation_process(validation_mixed_photons_precision 3 4 2 3051909980850375 e E A.+ A.+ A.-)
    add_validation_process(validation_wwww 1 2 1 41711 W+ W- W+ W-)
    add_validation_process(validation_zzww 1 2 1 41711 Z Z W+ W-)
    add_executable(test_c_api c_api_test.c)
    target_link_libraries(test_c_api PRIVATE hepcat_reduce)
    add_test(NAME c_api COMMAND test_c_api)
endif()

add_executable(hepcat-reconstruct-qed ../tests/checks/reconstruct-qed-channels.cpp)
target_link_libraries(hepcat-reconstruct-qed PRIVATE hepcat_reduce)

add_executable(hepcat-reconstruct-charged ../tests/checks/reconstruct-charged-blocks.cpp)
target_include_directories(hepcat-reconstruct-charged SYSTEM PRIVATE ${GMP_INCLUDE_DIR})
target_link_libraries(hepcat-reconstruct-charged PRIVATE hepcat_reduce)

foreach(driver three-pair-photon-sewings check-three-pair-photon-sewings check-three-pair-photon-residues
               check-contracted-catalog check-contracted-model check-contracted-ward)
    add_executable(hepcat-${driver} EXCLUDE_FROM_ALL
        ../tests/benchmarks/publication-qed/${driver}.cpp)
    target_include_directories(hepcat-${driver} SYSTEM PRIVATE ${GMP_INCLUDE_DIR})
    target_link_libraries(hepcat-${driver} PRIVATE hepcat_reduce)
endforeach()

if(BUILD_TESTING)
    find_package(Python3 COMPONENTS Interpreter QUIET)
    if(Python3_Interpreter_FOUND)
        add_test(NAME charged_block_sewing COMMAND "${Python3_EXECUTABLE}"
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/check-charged-blocks.py"
            "${CMAKE_CURRENT_SOURCE_DIR}/.." "$<TARGET_FILE:hepcat-reconstruct-charged>")
    endif()
endif()

add_executable(hepcat-ww-real ../tests/checks/ew-ww-real/generate.cpp)
target_link_libraries(hepcat-ww-real PRIVATE hepcat_sm_loop)

add_executable(hepcat-sm-loop-inventory ../tests/SM-1-loop-inventory/inventory.cpp)
target_link_libraries(hepcat-sm-loop-inventory PRIVATE hepcat_loop_sewing)
if(BUILD_TESTING)
    foreach(beam e m l)
        add_test(NAME sm_ww_real_${beam} COMMAND hepcat-ww-real "${HEPCAT_TEST_MODELS}" ${beam} --check)
    endforeach()
    add_executable(test_compact ../tests/checks/compact.cpp)
    target_link_libraries(test_compact PRIVATE hepcat_reduce)
    add_test(NAME compact COMMAND test_compact)
    add_test(NAME sm_loop_inventory COMMAND hepcat-sm-loop-inventory "${HEPCAT_TEST_MODELS}" --check)
    if(Python3_Interpreter_FOUND)
        add_test(NAME sm_yukawa_integrals COMMAND "${Python3_EXECUTABLE}" -B
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/SM-1-loop-inventory/check-yukawa.py")
        add_test(NAME sm_yukawa_madfks COMMAND "${Python3_EXECUTABLE}" -B
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/SM-1-loop-inventory/native-yukawa/compare.py")
        find_program(HEPCAT_GFORTRAN gfortran)
        if(HEPCAT_GFORTRAN)
            add_test(NAME sm_yukawa_emission_pole COMMAND "${Python3_EXECUTABLE}" -B
                "${CMAKE_CURRENT_SOURCE_DIR}/../tests/SM-1-loop-inventory/native-yukawa/check-pole.py")
        endif()
        add_test(NAME sm_yukawa_counterterm COMMAND "${Python3_EXECUTABLE}" -B
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/SM-1-loop-inventory/yukawa-reference/check.py")
        add_test(NAME sm_loop_list_comparison COMMAND "${Python3_EXECUTABLE}" -B
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/checks/sm-loop-host-comparison.py")
        add_test(NAME sm_loop_evidence COMMAND "${Python3_EXECUTABLE}" -B
            "${CMAKE_CURRENT_SOURCE_DIR}/../tests/SM-1-loop-inventory/audit-all.py"
            "$<TARGET_FILE:hepcat-sm-loop-inventory>" "${HEPCAT_TEST_MODELS}")
        set_tests_properties(sm_loop_evidence PROPERTIES TIMEOUT 360)
    endif()
endif()
