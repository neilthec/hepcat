# Two-body cuts of the massive weak products

This check tests the absorptive contribution from canceling one or both
fermion denominators in the two-line correction to
$e^-e^+\to b\bar b,\,\mu^-\mu^+$. It uses the masses and other inputs
of model 1 with zero widths and identity quark mixing. The external
particles are stable against weak two-body decay and the momentum
transfers are spacelike. The only open cuts of these products separate
the two fermion lines through $W^+W^-$, $ZZ$, $Zh$ or $hh$.

## Independent inputs

* `full_imaginary` comes from MadGraph tree amplitudes with physical
  intermediate spins. The script keeps the fermion exchange calls on
  each side, including both orders where allowed. An annihilation
  channel on either side would test a different part of the correction.
  The Born amplitude for the interference includes every exchange.
* `projected_imaginary` is the incident spin average of the independent
  [MadLoop four-denominator results](../ew-weak-box-madloop/imaginary.csv).
* `lower_imaginary` is the first value minus the second. It tests the
  sum over the three possible cancellations. No HEPCAT expression
  enters either input.

For intermediate state $X$, let $L$ and $R$ be the two MadGraph
amplitudes for the electron pair and final fermion pair, both taken
as incident, to produce $X$. In the common external phase convention
the contribution to the spin-averaged $2\,\mathrm{Im}(B^*V)$ is

$$
\frac{N_c}{4S_X}\frac{2|\boldsymbol q|}{8\pi\sqrt{s}}
\int \frac{d\Omega}{4\pi}\,
\mathrm{Re}\sum_{i,j,\lambda}
 B_{ij}^* L_{i\lambda} R_{j\lambda}^* .
$$

Here $i,j$ label external spin pairs, $\lambda$ labels the intermediate
spins and $\boldsymbol q$ is the center-of-mass momentum of the first
boson. $S_X=2$ for identical bosons and 1 otherwise. The coherent
amplitudes use one color contraction and $N_c$ sums the final colors.
The optical theorem already supplies the factor of two. These numbers
are dimensionless and do not include flux factors.

## Cross-checks and limitations

For a separate check of signs, normalization and the angular integral,
the script repeats the cut with the covariant polarization sum and
the scalar partners in the MadGraph UFO. It adds a fourth wave function
$k/M$ with weight $-1$ to each physical vector sum and includes the
corresponding Goldstone channels. Only this diagnostic uses the extra
states. The result agrees with the native MadLoop projection within
$1.06\times10^{-13}$ in units of the Born square in the recorded run.
Increasing the angular grid from 40 to 58 Gauss nodes per hemisphere
and 80 to 116 azimuths changes the physical projection by at most
$1.32\times10^{-13}$ in the same units.

The charged correction is substantial. The neutral difference at
physical lepton masses is very small and can be comparable to rounding
errors. Use absolute differences normalized to the Born square for
this check. MadLoop 3.8.1 requires Feynman gauge for electroweak loops.
Its ordinary triangle and bubble graphs do not isolate the numerators
left by canceling the fermion denominators. This comparison tests the
discontinuity. A real local term or UV pole cannot be fixed by this cut.

## Reproduction

Use GNU Fortran, Make, Python 3.9 or later, NumPy and the
[MG5_aMC 3.8.1 installation and UFO](../sm-loop-madloop/README.md).
The [MadLoop imaginary table](../ew-weak-box-madloop/README.md) can be
regenerated separately. From the repository root with absolute paths
without spaces, run

```sh
root="$PWD"
MG5=/path/to/MG5_aMC_v3_8_1
UFO=/path/to/loop_qcd_qed_sm
mkdir -p tests/results
work=$(mktemp -d "$root/tests/results/weak-cuts.XXXXXX")
cd "$work"
python3 "$root/tests/checks/ew-weak-lower-madloop/cuts.py" --generate "$MG5" "$UFO"
diff -u "$root/tests/checks/ew-weak-lower-madloop/cut.csv" cut.csv
```

Omit `--generate` and both paths to reuse the tree export in that
working directory. The final digits can vary across compilers.
