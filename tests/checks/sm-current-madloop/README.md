# Virtual QCD correction to massless quark currents

Compare HEPCAT with the native MadLoop calculation for the decays
$Z\to u\bar u,d\bar d,c\bar c,s\bar s$ and
$W^+\to u\bar d,c\bar s$. Each channel has a tree amplitude. The
quantity compared at one loop is the interference with that tree.

## Reproduce the comparison

Use MG5_aMC 3.8.1 with its bundled `loop_sm` model, GNU Fortran, Make
and Python 3.9 or later. Start at the HEPCAT root. Use paths without
spaces.

```sh
root="$PWD"
MG5=/path/to/MG5_aMC_v3_8_1
build="$root/tests/results/current"
cmake -S csource -B "$build" -DCMAKE_BUILD_TYPE=Release
cmake --build "$build" -j1 --target hepcat-sm-current
driver="$root/tests/checks/sm-current-madloop/compare.py"
work=$(mktemp -d "$root/tests/results/current-madloop.XXXXXX")
cd "$work"
python3 "$driver" --mg5 "$MG5" --engine "$build/hepcat-sm-current"
```

For subsequent checks from the generated directory omit `--mg5 "$MG5"`.
The test recalculates the matrix elements, saving the unnormalized
MadLoop output for each point and a combined `comparison.csv`.
The driver makes two runs, one per quark generation. This keeps
MadGraph from merging final states with identical couplings. It uses a private
copy of the installation. No HEPCAT coefficients enter MadLoop.

## Inputs and normalization

Use the `loop_sm-no_widths` restriction in Feynman gauge with the
identity CKM matrix. The inputs are $\alpha^{-1}=132.507$,
$G_F=1.16639\times10^{-5}$ GeV$^{-2}$ and $M_Z=91.188$ GeV, giving
$M_W=80.41900244575616$ GeV. The parent is at rest. Both daughters
are massless with momenta $\pm(M/2)(0.8,0,0.6)$. Vary $\mu/M$ over
$1/2,1,2$ at fixed $\alpha_s=0.118$ to test the explicit scale
dependence. MadLoop uses CutTools and OneLOop with
$D=4-2\epsilon$ and the model's 't Hooft-Veltman choice
$\lambda_{\mathrm{HV}}=1$.

Let $B$ denote the Born square summed over final colors and helicities
and averaged over the three initial spin states. Compare $B$ directly.
Divide each Laurent coefficient of $2\operatorname{Re}(A_0^* A_1)$
with the same spin and color treatment by $B\alpha_s C_F/(2\pi)$,
with $C_F=4/3$. The common factor
$(4\pi)^\epsilon\Gamma(1+\epsilon)\Gamma^2(1-\epsilon)/
\Gamma(1-2\epsilon)$ is stripped. This agrees with stripping
$(4\pi)^\epsilon/\Gamma(1-\epsilon)$ through the finite term for a
double pole. At $\mu=M$ the normalized coefficients of
$\epsilon^{-2},\epsilon^{-1},1$ are $-2,-3,\pi^2-8$.

The check requires MadLoop status 120, relative error below
$10^{-10}$ for $B$ and absolute errors below $10^{-10}$ for
each normalized virtual coefficient. Integrated dipoles, real
emission and the inclusive width are outside this comparison.

## Real gluon emission

The independent tree check uses MadGraph's `sm-no_widths` model to
generate each of the six decays with an extra gluon. It passes momenta
through the standard `PS.input` file to the original standalone
`check` program. Both the generated matrix elements and their driver
are unchanged.

With the same `root`, `build` and `MG5` settings, use a new working
directory.

```sh
cmake --build "$build" -j1 --target hepcat-sm-current hepcat_sm_current
lib="$build/libhepcat_sm_current.dylib"   # .so on Linux
work=$(mktemp -d "$root/tests/results/current-tree.XXXXXX")
cd "$work"
python3 -B "$root/tests/checks/sm-current-madloop/real.py" \
  --mg5 "$MG5" --engine "$build/hepcat-sm-current" --provider "$lib"
```

Write $x_1=2E_q/M$ and $x_2=2E_{\bar q}/M$ in the parent rest frame.
Use $(x_1,x_2)=(2/3,2/3),(0.75,0.50),(0.50,0.75),(0.80,0.88),
(0.44,0.94),(0.91,0.96)$. The angle between the quarks satisfies
$1-\cos\theta_{12}=2(x_1+x_2-1)/(x_1x_2)$. Momentum conservation then
fixes the gluon momentum. These points keep all pair invariants positive.

The HEPCAT call uses its own Born square, the resolved real contribution
and zero cut. The test compares the full spin-averaged and color-summed
three-body square before subtraction. It writes all 36 results to
`real.csv` and requires relative agreement within $10^{-10}$.
