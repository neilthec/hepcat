# Electroweak Z decays with MadLoop

The standalone MG5_aMC 3.8.1 calculation evaluates
`z > f f~ [virt=QED]` on the Z mass shell, with the
[loop_qcd_qed_sm model](../sm-loop-madloop/README.md). The external
pair is massless. Only the top quark is massive among the fermions.
The charged channels include both weak and virtual photon corrections.
There is no QCD correction or real radiation in this test.

The five channels in `virtual.csv` refer to one neutrino flavor, an
electron, and the u, d and b quarks. MadGraph combines all three
degenerate neutrino flavors into one matrix element. The driver checks
this grouping and records the single-flavor value. The difference between
the d and b channels tests the effect of a massive top partner at fixed
external masses and charges.

All widths vanish and the flavor mixing matrix is the identity. Masses
and scales are in GeV. The central inputs are $M_Z=\mu_R=91.188$,
$M_W=80.419$, $m_t=173$, $M_H=125$, and $\alpha^{-1}(M_Z)=132.507$.
We vary $M_W$, $M_H$, $m_t$ and $\mu_R$ separately. The top Yukawa input
tracks the mass. Both pole switches in the model are set to one at
evaluation.

The last four columns are the Born square and the double pole, single
pole and finite coefficient of $2\operatorname{Re}(B^*V)$ in MadLoop's
normalization. All values include the couplings, sum over final spins
and colors, and average over the three initial spin states. There is no
decay phase space or division by the Born square.

The `chiral.csv` file uses the same columns. The suffix L means a
negative-helicity fermion and a positive-helicity antifermion, and R
gives the opposite assignment. The probe calls MadLoop's
`SLOOPMATRIXHEL_THRES` for all 12 choices of initial spin and final
helicities. It checks that equal outgoing helicities vanish, averages
over the three initial spins, then checks that L and R add back to
the independent spin sum. There is no right-handed neutrino coupling.
The `neR` rows test this zero.

The driver reads the native spin sum at $\cos\theta=0.6$ in the Z rest
frame. It checks the Born normalization and the universal photon poles.
For $a=|B|^2\alpha Q_f^2/(2\pi)$ and $L=\log(\mu_R^2/M_Z^2)$ the two
poles are $-2a$ and $-(3+2L)a$. It also checks the finite scale shift
$L V_{-1}+L^2 V_{-2}/2$ from the central point, a rotation to
$\cos\theta=-0.27$, and a repeat with CutTools mode 1. The saved values
use mode 4 with the double precision integrand. Residuals in vanishing
coefficients are kept.

## Reproduction

Use the [same prerequisites and UFO archive](../sm-loop-madloop/README.md)
as the loop-induced tests. Start in the repository root with absolute paths
to the installed generator and extracted model.

```sh
root="$PWD"
MG5=/path/to/MG5_aMC_v3_8_1
UFO=/path/to/loop_qcd_qed_sm
mkdir -p tests/results/neutral-ml
cd "$(mktemp -d tests/results/neutral-ml/run.XXXXXX)"
python3 "$root/tests/checks/neutral-madloop/neutral.py" "$MG5" "$UFO"
```

The script runs a private copy of MadGraph and writes `virtual.csv`,
`chiral.csv`, the generation and build logs and the raw probe outputs in that directory.
Repeat with `--reuse` there to keep the existing standalone export.
The [W decay checks](../charged-madloop/README.md) reuse the driver with
`--charged`. The driver does not read HEPCAT amplitudes.
