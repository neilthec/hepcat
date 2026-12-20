# Signed electroweak virtual amplitude for pair production

This independent Feynman calculation checks the complex amplitude for
$e^-e^+\to t\bar t,b\bar b,\mu^-\mu^+$ before squaring. It uses two-component
spinors, the inputs in model 1, diagonal quark mixing, zero widths, the
Thomson charge and $\mu_{\rm UV}=\mu_{\rm IR}=M_Z$. The extra 35 GeV
electron mass tests small mass terms by changing the beam mass and its
Yukawa coupling together. The three pairs of energy (GeV) and scattering
cosine are $(400,-0.64),(500,0.30),(750,0.79)$. Each point has all 16
external helicities.

The [weak reference](../ew-pair-weak-reference/README.md) already includes
the closed fermion loops, weak corrections on the open lines and weak
counterterms. Its external-state prescription, including the choice for
the absorptive top terms, carries through unchanged. We add the open-line
photonic contributions only. Vacuum polarization is counted once, in
the weak table. QCD and real radiation are outside this virtual check.

## Photonic contribution

The [box reference](../ew-weak-box-reference/README.md) supplies the
external spinors and Feynman rules. We sum the direct and crossed boxes
with at least one photon. The other exchange can be a photon, a $Z$,
the neutral Goldstone boson or the Higgs. Both orderings enter for
distinct exchanges. Each two-photon box enters once. Shifting the integration
variable to the other internal fermion gives an independent routing check.
Both vertex corrections use the
[vertex reference](../ew-weak-vertex-reference/README.md) with photon
endpoints and all four central exchanges in Feynman gauge.

Write $B=B_V+B_S$, where $B_S$ includes the Higgs and neutral Goldstone.
For each pair of mass $m$ and charge $Q$, put
$U=e^2Q^2/(16\pi^2)$ and $L=4+3\log(\mu^2/m^2)$. The external wave
correction, Yukawa shift and local rational vertex add

$$
 -U\left[
 (\epsilon_{\rm UV}^{-1}+2\epsilon_{\rm IR}^{-1}+L)B
 +(3\epsilon_{\rm UV}^{-1}+L)B_S+2B_V+4B_S
 \right].
$$

The last two terms use the same 't Hooft-Veltman convention as the
[photonic MadLoop comparison](../ew-photonic-madloop/README.md).
The calculation uses no HEPCAT amplitudes, library or generated code.
The integral library COLLIER is shared with HEPCAT. Varying its two
infrared constants separately isolates the simple pole and checks that
the double pole vanishes with massive external particles.

As an additional check, cross the charges to
$c=(-Q_e,Q_e,Q_f,-Q_f)$ while keeping all four momenta future directed.
For $r_{ij}=p_i\cdot p_j/(m_i m_j)$, define
$K_{ij}=[\operatorname{acosh}(r_{ij})-i\pi\,d_{ij}]/\sqrt{1-r_{ij}^{-2}}$
where $d_{ij}=1$ for two incoming or two outgoing legs and zero otherwise.
The code compares the complex coefficient of $1/\epsilon_{\rm IR}$
for each spin state to

$$
 -\frac{e^2}{16\pi^2}
 \left(\sum_i c_i^2 + 2\sum_{i<j} c_i c_j K_{ij}\right) B .
$$

## Data and reproduction

`reference.csv` stores twice the physical helicities in the order
$e^-,e^+,f,\bar f$, with the azimuth zero. Each row is for one matching
color with the overall $i$ removed. The Born amplitude is real.
`uv` and `ir` are the remaining simple poles of the combined amplitude.
`photo` and `total` are the finite photonic and combined virtual corrections,
respectively. Neither includes the Born term. The suffixes
`re` and `im` denote real and imaginary parts.

Over 288 rows the largest absolute residual ultraviolet coefficient was
$3.89\times10^{-16}$. The soft-pole check differed by at most
$6.08\times10^{-18}$ in absolute value. For the three physical-beam top
points, the spin-averaged, color-summed photonic pole and finite
interferences agreed with the separate MadLoop precision table to
$6.0\times10^{-16}$ relative. This MadLoop check tests the interference,
while the signed amplitudes come from the Feynman calculation.

From the repository root, with NumPy, GNU Fortran and the MadGraph
installation available, run the following. Adjust the MadGraph path as needed.
Use the previously generated weak and MadLoop tables or regenerate them
using the instructions linked above.

```sh
r=tests/checks/ew-pair-nlo-reference
b=tests/results/ew-nlo-ref
mkdir -p "$b"
bash csource/qed_nlo/build-collier-quad.sh "$PWD/../MadGraph" "$PWD/$b/quad"
col="$PWD/$b/quad/COLLIER-1.2.9"
gfortran -O2 -fPIC -shared -I"$col/modules" "$r/tensor.f90" -L"$col" -lcollier -Wl,-rpath,"$col" -o "$b/tensor.so"
python3 "$r/photons.py" "$b/tensor.so" "$b/check.csv"
cmp "$b/check.csv" "$r/reference.csv"
```

Small rounding differences across systems can require numerical comparison.
