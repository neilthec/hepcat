# Fixed-helicity four-gluon loop square

For the all-incoming helicities $++++$ the tree amplitude vanishes.
The interference with the tree therefore gives no information about the
one-loop amplitude. This test asks MadLoop for the squared one-loop
amplitude at fixed external helicities, summed coherently over internal
contributions and summed over external colors. It can check the
magnitude and relative color interference. An overall phase drops out.

## Reproduction

Use MG5_aMC 3.8.1 with CutTools and a Fortran compiler. Starting in the
HEPCAT repository root, set `MG5` to the absolute installation path.

~~~sh
root="$PWD"
MG5=/path/to/MG5_aMC_v3_8_1
mkdir -p tests/results/gluon-ml
cd "$(mktemp -d tests/results/gluon-ml/run.XXXXXX)"
python3 "$root/tests/checks/gluon-madloop/reference.py" "$MG5"
~~~

The script uses the installation helper from
`../sm-current-madloop/compare.py` to copy MG5 into the empty scratch
directory. It derives `restrict_6fzero.dat` from the `loop_sm` zero-width
restriction by setting `MB`, `MT`, `ymb` and `ymt` to zero before import.
The generated card is checked for six massless quark flavors. The pure
QCD process is

~~~text
import model loop_sm-6fzero
generate g g > g g QED=0 [sqrvirt=QCD]
output standalone gluons -f
~~~

The generator runs with one build worker. `gluon.csv` is written in the
scratch directory. To repeat the comparison on the existing build,
run the script there again without its MG5 argument.

## Conventions

The incoming gluons have momenta $p_1,p_2$ along $+z,-z$.
The outgoing gluons have momenta $p_3,p_4$ with `cosine` equal to
$\cos\theta(\mathbf p_1,\mathbf p_3)$. Each energy is 250 GeV,
$\sqrt{s}=\mu_R=500$ GeV. The scan combines three angles with three
values of $\alpha_s$. The generated `HelConfigs.dat` identifies helicity
13 as physical $++\to--$ and helicity 4 as $--\to++$. Crossing the
two outgoing legs in each case gives the all-incoming $++++$ and
$----$ configurations, respectively.

`raw_square` is `ANS(1,0)` returned by `SLOOPMATRIXHEL_THRES`.
The generated `loop_matrix.f` divides by `IDEN=512`, which includes
the incoming color average $8^2$, the incoming spin average $2^2$ and
the identical final-state factor $2!$. Selecting a fixed helicity
restores `HELAVGFACTOR=4`. Thus

$$
\texttt{color\_sum} = 128\,\texttt{raw\_square}
  = \sum_{a_1,a_2,a_3,a_4}
    |\mathcal M^{(1)}_{a_1a_2a_3a_4}|^2.
$$

The last two columns retain the native `ANS(2,0)` and `ANS(3,0)`
pole diagnostics of the square. No tree amplitude enters these rows.
They give a check on cancellations at fixed helicity.

The CSV uses CutTools mode 4 with the integrand and reduction in
quadruple precision. Reversing the reduction order in mode 5 gave the
same printed finite squares at all 18 points. The largest absolute pole
entry divided by the corresponding `raw_square` was
$7.29\times10^{-15}$. The script also reports the ordinary double
precision mode 1 difference. Its largest relative difference here was
$4.52\times10^{-7}$. These are forced precision modes, so MadLoop does
not certify a stability estimate. The measured ratio
$\texttt{color\_sum}/\alpha_s^4$ agrees with 240 to a maximum relative
difference of $1.71\times10^{-14}$ for this $n_f=6$, $SU(3)$ test.
