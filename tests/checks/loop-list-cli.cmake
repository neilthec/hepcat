# Exercise reader commands without any inventory, generated formula or benchmark input.
set(out "${BINARY}/loop-cli-check")
if(EXISTS "${out}")
    message(FATAL_ERROR "Choose a fresh build directory or inspect ${out}")
endif()
file(MAKE_DIRECTORY "${out}")
function(check_run result)
    execute_process(COMMAND ${ARGN} OUTPUT_VARIABLE text ERROR_VARIABLE err RESULT_VARIABLE status)
    if(NOT status EQUAL 0)
        message(FATAL_ERROR "${err}")
    endif()
    set(${result} "${text}" PARENT_SCOPE)
endfunction()

check_run(info "${CLI}" "${MODELS}" A h A --spinas "${out}/aa" --formulas "${out}/coefficients")
foreach(input IN ITEMS aa/run_spinas.py aa/run_hosts.py aa/integration.json aa/process.tsv aa/CMakeLists.txt
        coefficients/projections.tsv coefficients/radiative.aa.tex coefficients/radiative.aa.wl)
    if(NOT EXISTS "${out}/${input}")
        message(FATAL_ERROR "Missing ${input}")
    endif()
endforeach()
file(READ "${out}/coefficients/radiative.aa.wl" actual)
check_run(reference "${LOW_LEVEL}" "${MODELS}" sm radiative.aa mathematica)
if(NOT actual STREQUAL reference)
    message(FATAL_ERROR "The family export changed the diphoton coefficient")
endif()

check_run(axes "${CLI}" "${MODELS}" h Z G G --list)
string(FIND "${axes}" "[xy][xy][tyL][h]" pos)
if(pos LESS 0)
    message(FATAL_ERROR "Expected the two gluon axes and three Z polarizations")
endif()
check_run(spin "${CLI}" "${MODELS}" h Z G G --spin xyLh --format mathematica)
check_run(reference "${LOW_LEVEL}" "${MODELS}" sm gluonfusion.Zh.xyLh.loop mathematica)
if(NOT spin STREQUAL reference)
    message(FATAL_ERROR "The selected polarization did not reach the symbolic routine")
endif()
execute_process(COMMAND "${CLI}" "${MODELS}" h Z G G --spin LLth --list RESULT_VARIABLE status)
if(status EQUAL 0)
    message(FATAL_ERROR "A longitudinal gluon was accepted")
endif()
# Family defaults stay canonical. Requiring the beams must reselect
# the model-1 pair before writing either the formulas or the host.
check_run(default "${CLI}" "${MODELS}" m M E e --list)
if(NOT default MATCHES "ewpair[.]e[.]m[.]")
    message(FATAL_ERROR "Changed the canonical beam for the family")
endif()
function(check_inverse beam anti out1 out2 selector)
    set(dest "${out}/${beam}-${out1}")
    check_run(inverse "${CLI}" "${MODELS}" "${anti}" "${beam}" "${out1}" "${out2}"
        --list --spinas "${dest}" --require-crossing)
    file(READ "${dest}/integration.json" data)
    file(READ "${dest}/process.tsv" projects)
    if(NOT inverse MATCHES "${selector}" OR NOT projects MATCHES "${selector}" OR
       NOT projects MATCHES "${beam} ${anti} ${out2} ${out1}" OR
       NOT data MATCHES "\"${beam}\", *\"${anti}\", *\"${out1}\", *\"${out2}\"")
        message(FATAL_ERROR "Mismatched inverse projection or host for ${selector}")
    endif()
endfunction()
check_inverse(m M e E "ewpair[.]m[.]e[.]")
check_inverse(c C u U "quarkpair[.]c[.]u[.]")
check_inverse(b B t T "quarkpair[.]b[.]t[.]")
# The reverse W transfer must also work in the symbolic kernel. Listing
# selectors and writing a manifest do not execute that contraction.
check_run(orientation "${CLI}" "${MODELS}" d D U u --require-crossing
    --projection quarkpair.d.u.-+-+.ew.8 --format mathematica --spinas "${out}/reverse-partners")
if(NOT orientation MATCHES "LoopPairD")
    message(FATAL_ERROR "Missing the crossed charged-current box contribution")
endif()

# Both weak currents reverse. The final antiparticle is the upper
# member, so crossing is more than swapping the order of the labels.
check_run(negative "${CLI}" "${MODELS}" d U S c --require-crossing
    --projection quarkcurrent.d.s.-+-+.mixed.8 --format mathematica --spinas "${out}/negative-current")
file(READ "${out}/negative-current/integration.json" current)
if(NOT negative MATCHES "LoopPairD" OR NOT current MATCHES "\"d\", *\"U\", *\"s\", *\"C\"")
    message(FATAL_ERROR "Mismatched negatively charged quark beam")
endif()

check_run(lepton "${CLI}" "${MODELS}" Ne e nm M --require-crossing
    --projection leptonic.E.M.+-+-.loop --format mathematica --spinas "${out}/antineutrino")
file(READ "${out}/antineutrino/integration.json" current)
if(NOT lepton MATCHES "LoopPairD" OR NOT current MATCHES "\"Ne\", *\"e\", *\"Nm\", *\"m\"")
    message(FATAL_ERROR "Mismatched antineutrino and lepton beam")
endif()

# Radiation on the two incoming quarks remains present even when both
# tagged final particles are leptons.
check_run(weakbeam "${CLI}" "${MODELS}" u D Ne e --require-crossing
    --projection semileptonic.u.e.-+-+.ew --format mathematica --spinas "${out}/quark-beam")
file(READ "${out}/quark-beam/integration.json" current)
if(NOT weakbeam MATCHES "LoopPairD" OR NOT current MATCHES "\"u\", *\"D\", *\"ne\", *\"E\""
   OR NOT current MATCHES "\"real_gluon\": *true")
    message(FATAL_ERROR "Mismatched semileptonic quark beam")
endif()

check_run(neutrinos "${CLI}" "${MODELS}" e E Nm nm --require-crossing
    --projection exchangepair.e.nm.-+-+.loop --format mathematica --spinas "${out}/nu-final")
file(READ "${out}/nu-final/integration.json" current)
if(NOT neutrinos MATCHES "LoopPairD" OR NOT current MATCHES "\"e\", *\"E\", *\"nm\", *\"Nm\""
   OR NOT current MATCHES "massive subtraction")
    message(FATAL_ERROR "Missing radiation from an incident lepton")
endif()

# One particle from each pair is a different physical channel.
check_run(scattering "${CLI}" "${MODELS}" Ne U ne u --require-crossing
    --list --spinas "${out}/scattering")
file(READ "${out}/scattering/integration.json" transfer)
if(NOT transfer MATCHES "neutral_transfer" OR NOT transfer MATCHES "Ne.*U.*Ne.*U" OR
   NOT transfer MATCHES "real_gluon[^a-z]*true")
    message(FATAL_ERROR "Missing neutrino scattering or gluon radiation")
endif()

execute_process(COMMAND "${CLI}" "${MODELS}" e m E M --require-crossing --spinas "${out}/wrong"
    RESULT_VARIABLE status)
if(status EQUAL 0 OR EXISTS "${out}/wrong")
    message(FATAL_ERROR "Spacelike reaction routed through pair annihilation")
endif()
file(REMOVE_RECURSE "${out}")
