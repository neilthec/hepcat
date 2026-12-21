# Signed electroweak neutrino annihilation checks

[pairs.py](pairs.py) calculates the virtual amplitude for
\(\nu_i\bar\nu_i\to f\bar f\) at the masses of model 1. There are 18
quark pairs, six charged lepton pairs from another generation and the
three neutrino pairs \(e\to\mu,e\to\tau,\mu\to\tau\). These channels
have no charged exchange at tree level. We take diagonal flavor mixing,
massless neutrinos, zero widths, real on-shell mass and residue shifts,
and the Thomson charge. The independent Feynman calculation uses
two-component spinors, unitary gauge for massive vectors and the photon
metric sum. COLLIER is shared with HEPCAT. The calculation takes no
amplitudes or counterterms from HEPCAT or MadLoop.

## The amplitude

In the rest frame of the incident pair the neutrino current has no time
component. Write \(J,K\) for the incident and outgoing Z currents and
\(A\) for the outgoing electric current, including the couplings. Use
the ordinary three-dimensional dot product on the spatial projections.
The tree and the corresponding mixing term are
\[
 B=-\frac{J\cdot K}{s-M_Z^2},\qquad
 X=-\frac{J\cdot A}{s-M_Z^2}.
\]
Take \(\delta J,\delta K\) from the [two-component vertex integrals](../charged-decay-reference/)
with their external field residues. The induced photon current
\(\delta J_A\) includes the attachment to the charged lepton and the
attachment to the W. The [box calculation](../ew-weak-lower-reference/)
keeps both orders of the ZZ exchange and the one allowed order of
the charged exchange. Its polynomial division cancels the longitudinal
terms against the internal fermion denominators before integration.
With \(s_w,c_w\) denoting the sine and cosine of the weak mixing angle,
the complete sum is
\[
\begin{aligned}
 V={}&-\frac{\delta J\cdot K+J\cdot\delta K}{s-M_Z^2}
       -\frac{\delta J_A\cdot A}{s}+V_{\rm box}\\
 &+ B\left[2\left(\frac{\delta e}e-
      \frac{\delta s_w}{s_w}-\frac{\delta c_w}{c_w}\right)
      -\frac{\Sigma_{ZZ}(s)-\delta M_Z^2}{s-M_Z^2}\right]\\
 &+ X\left[-\frac{2\delta s_w}{c_w}
      -\frac{\Sigma_{AZ}(s)}s\right].
\end{aligned}
\]
Both bosonic and fermionic insertions are included. The external
neutrino residue is evaluated at zero invariant mass before division
by the external mass. The charged final state includes the virtual
photon correction. For quark final states the [gluon correction](../pair-gluon-reference/neutrino.csv)
is a separate contribution at \(\mu=M_Z\).

## Table and controls

[reference.csv](reference.csv) contains 396 complex amplitude checks.
The neutrino travels along \(+z\). The outgoing fermion is in the \(xz\)
plane with positive transverse momentum. At
\((\sqrt s,\cos\theta)=(500,0.4),(800,-0.27)\) the scales are
\(\mu=M_Z,2M_Z\), in GeV. The four spin labels are twice the physical
helicities, in particle then antiparticle order for each pair.
Opposite neutrino chiralities are checked for zero before omission.
There is one matching color and no spin average. The signed tree
coefficient is `born`. The complex soft-pole coefficient
`ir_re,ir_im` multiplies \(1/\epsilon-\gamma_E+\log(4\pi)\).
The columns `re,im` give the finite complex coefficient.

For a charged final pair the independently predicted pole is
\[
 V_{\rm IR}=\frac{2(e Q_f)^2}{16\pi^2}
 \left[\frac{\chi-i\pi}{\tanh\chi}-1\right]B,\qquad
 \cosh\chi=\frac{s}{2m_f^2}-1.
\]
It vanishes for a neutrino final pair. The script checks UV cancellation,
the soft pole and \(V_{\rm fin}(2M_Z)-V_{\rm fin}(M_Z)=\log(4)V_{\rm IR}\)
in each active spin. Compare with an interference by forming
\(2N_c B^* V\) for each spin. Inclusive rates also require real radiation.

## Replay

Use Python 3 with NumPy, SymPy and mpmath, gfortran and CMake. Run from
the repository root. The first command that builds COLLIER expects a
fresh output directory and the distribution bundled with MG5_aMC.

```sh
r=tests/checks/neutral-pair-reference
w=tests/results/neutral-pair-reference
mkdir -p "$w"
bash csource/qed_nlo/build-collier-quad.sh "$PWD/../MadGraph" "$PWD/$w/quad"
col="$PWD/$w/quad/COLLIER-1.2.9"
for name in ew-ww-current-reference ew-weak-lower-reference; do
  gfortran -O2 -fPIC -shared -I"$col/modules" "$r/../$name/moments.f90" \
    -L"$col" -lcollier -Wl,-rpath,"$col" -o "$w/$name.so"
done
python3 -B "$r/pairs.py" "$w" "$w/reference.csv"
cmp "$w/reference.csv" "$r/reference.csv"
```

The last command checks exact replay on the same platform. Floating
point rounding can change the last digits across platforms.
