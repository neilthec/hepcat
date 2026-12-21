# Model 1 direct Higgs decays

The three processes are `aa` for two photons, `za` for a Z followed by a
photon, and `gg` for two gluons. Both calculations use all three
generations in [model 1](../../../models/vars1.mdl), with the same masses
in the Yukawa couplings, zero widths and real inputs. Here
$M_Z=M_W/\sqrt{1-s_W^2}$, $v=2s_W M_W/e$ and $g_s$ is `GG`.
The gluon channel has six quark loops counted by flavor. The other two
have all nine charged fermions and the charged vector sector.

## Complex amplitudes

[feynman.csv](feynman.csv) contains dimensionless coefficients by field
and their coherent sums. Write $m=M_Z$ in `za` and zero otherwise. For
either equal-helicity state the reference amplitude in GeV is

$$
\mathcal M_{++}=\mathcal M_{--}
  =\frac{g^2(m_h^2-m^2)}{16\pi^2 v}\sum_i F_i.
$$

Here $g=e$ for the photon modes. For the gluon pair $g=g_s$, the
coefficient includes the quark trace factor $1/2$ and the amplitude
multiplies $\delta^{ab}$. Unequal helicities and the longitudinal Z give
zero. [feynman.py](feynman.py) uses the independent Feynman gauge
projection and references in [higgs-feynman.cpp](../higgs-feynman.cpp).
The coefficient of the crossed product of polarization and momentum
contractions fixes the on-shell tensor by current conservation. Terms
proportional only to the polarization inner product drop out of this
projection. In the W sector the reference sums both orientations, the
mixed and scalar terms and the ghosts.

With $s=m_h^2/m_i^2$, $z=m^2/m_i^2$, $w=y(1-y)$ and $x=(1-y)u$, the
denominator is $1-zw-(s-z)wu-i0$. Integrating $1$ and $u$ against its
inverse gives $U$ and $X$. After folding $y$ with $1-y$, the four moments
of $1,x,y,xy$ have integrands $U,(1-2w)X,2wU,wX$ on $0<y<1/2$.
The logarithmic branch points for both timelike invariants split the
integration interval. The largest relative change from 32 to 45 digits
of working precision was $2.1\times10^{-26}$.

[madloop.csv](madloop.csv) records the direct decay at rest with daughter
momenta $p\,(\sin\theta,0,\cos\theta)$ and its negative, where
$p=(m_h^2-m^2)/(2m_h)$. The first daughter has energy $m_h-p$. The
cosines are 1 and 0.6, the two scales $M_W$ and $2M_W$. Each spin label
is twice the physical helicity. In the outgoing HELAS basis the spatial
transverse states at these angles are
$(-\lambda_1\cos\theta,i,\lambda_1\sin\theta)/\sqrt2$ and
$(-\lambda_2\cos\theta,-i,\lambda_2\sin\theta)/\sqrt2$.
The equal-helicity polarization contraction is $-1$. Thus `re,im`
are the components of $-\mathrm{JAMPL}$ for photons and
$-\mathrm{JAMPL}/2$ for gluons, where MadLoop extracts
$\mathrm{Tr}(T^aT^b)$ from each term. No phase is fitted. The fixed-spin
`square` includes the full color sum and omits the identical-particle
factor. This equals $8|\mathcal M|^2$ for the gluon pair and
$|\mathcal M|^2$ otherwise.

[raw.csv](raw.csv) records both CutTools settings 4 and 5 with the quad
precision integrand. It retains the original color basis, complex poles,
status, native squares with symmetry factors and the independent helicity
sum at index -1. Only fixed helicities have a meaningful complex amplitude.
MadLoop includes the two Z and photon mixing counterterms in `za`. The
numbers of loop, rational and UV terms were (44,10,0), (44,10,2) and
(12,6,0) for `aa`, `za` and `gg`. Across 112 fixed-spin reductions the
largest raw pole was $5.6\times10^{-17}$ GeV. The 56 mode-4 rows agree
with the Feynman projections within $2.6\times10^{-15}$ for complex
amplitudes and $5.1\times10^{-15}$ for squares. Each difference uses
the corresponding nonzero helicity magnitude or square as its scale.

## Reproduce

The comparison of the saved CSVs uses only Python 3. Regeneration
requires mpmath and the [MG5_aMC 3.8.1 setup](../sm-loop-madloop/README.md)
with the official `loop_qcd_qed_sm` UFO. Run from the HEPCAT root with
absolute MG and UFO paths. Generation uses one worker and a private copy
of MG. Neither calculation imports HEPCAT loop results.

~~~sh
testdir="$PWD/tests/checks/higgs-neutral-matched"
python3 -B "$testdir/verify.py"
MG5=/path/to/MG5_aMC_v3_8_1
UFO=/path/to/loop_qcd_qed_sm
work=$(mktemp -d "$PWD/tests/results/higgs-neutral.XXXXXX")
cd "$work"
python3 -B "$testdir/madloop.py" "$MG5" "$UFO"
python3 -B "$testdir/feynman.py" feynman.csv
for table in madloop.csv raw.csv feynman.csv
do
    diff -u "$testdir/$table" "$table"
done
~~~

Use `--replay` on the MadLoop command to read existing raw logs and
spin lists. Regeneration on another platform can change the last digits
and tiny residuals. The independent comparison in `verify.py` uses
a tolerance of $10^{-11}$.
