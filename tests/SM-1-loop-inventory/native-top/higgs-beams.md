# Native massive Higgs beams in MG5_aMC 3.8.1

This is a feasibility check, without a HEPCAT integrand or changes to the
MadFKS calculation. Use a fresh work directory and Python 3.11. From the
HEPCAT root run

```sh
set -e
mg=/path/to/MG5_aMC
mkdir tests/results/higgs-fks
cd tests/results/higgs-fks
cp -R "$mg" MG
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MAKEFLAGS=-j1
cat > output.mg5 <<'EOF'
set automatic_html_opening False
set nb_core 1
set run_mode 0
set notification_center False
set auto_update 0
set output_dependencies external
set ninja None
set collier None
import model loop_sm
generate h h > b b~ [QCD]
output hhb
quit
EOF
# Compile the unused IREGI backend without optimization. MadLoop uses CutTools.
python3 - <<'PY'
from pathlib import Path
p = Path("MG/vendor/IREGI/src/makefile_ML5_lib")
p.write_text(p.read_text().replace("\nFFLAGS=-O -g ", "\nFFLAGS=-O0 "))
PY
MG/bin/mg5_aMC -s output.mg5 > output.log 2>&1
export PYTHONPATH=../../SM-1-loop-inventory/native-top
python3 -B - <<'PY'
from pathlib import Path
from run import settings, check_variant
p = Path("hhb")
settings(p, 93005, 256)
check_variant(p, "stock")
hook = p/"Cards/tagged.f"
text = hook.read_text()
marker = "            ids(n)=abs(ipdg(i))"
assert text.count(marker) == 1
hook.write_text(text.replace(marker, marker + """
            if(ids(n).eq.5)then
               do j=1,2
                  if((p(0,j)-p(0,i))**2-
     $               sum((p(1:3,j)-p(1:3,i))**2).ge.-250d0)return
               enddo
            endif"""))
PY
cd hhb
bin/calculate_xsect NLO -f --nb_core=1 >../integration.log 2>&1
```

The process generated three Born, eight real and nine loop diagrams. The
unpolarized beams each had energy 250 GeV. The card used MH = 125 GeV,
MB = ymb = 4.2 GeV, zero widths and the tagged-jet settings from
[the photon study](README.md). Each bare b or anti-b had to satisfy
(p_beam − p_quark)² < −250 GeV² for both beams. The transfer cut already
holds at accepted Born angles. The intended production run used four
iterations of 256 points after three 1024-point grid iterations.

The independent pole check passed 20/20 points. The console also reported
a pass for test_ME, but its log actually contained 4000 copies of the
invariant discrepancy. Inspect the subprocess logs before interpreting the
console message.

```text
SubProcesses/P0_hh_bbx/test_ME.log
 Inconsistent shat [nocms]
 ecm given=      500.00000000000000
 ecm computed=   467.70717334674265
0.25000000D+03 0.00000000D+00 0.00000000D+00 0.21650635D+03
0.25000000D+03 -.00000000D+00 -.00000000D+00 -.21650635D+03
 No points passed cuts...

SubProcesses/P0_hh_bbx/all_G1/log.txt
 ERROR: ichan cannot be zero or larger than nchans           0           3
```

The massive incoming momenta and the flux in `genps_fks.f` are consistent
with 500 GeV. The routine `phspncheck_nocms` in `fks_singular.f` checks
√(2 p₁·p₂). For equal Higgs masses this gives √(s − 2 mₕ²), which reproduces
the discrepancy exactly. The phase-space check rejects the event before
the jet cut is applied. The grid job failed with status 1. No integrated
rate was obtained in this unmodified run.

The [massive-beam validation](../native-yukawa/README.md) subsequently
corrected the invariant and unequal-mass pole-test kinematics in private
exports. It reports separate native QCD and electroweak integrals for the
four light-quark benchmarks. The stock failure above is retained to make
the change reproducible.
