# Independent quark elastic integration

The two lists use fixed model masses, diagonal mixing and both beam charge
choices. `rates.py` enumerates 48 elastic reactions between different weak
doublets. `paired.py` enumerates 12 weak partners and 12 identical quarks
or antiquarks. Each index refers to one native MadFKS project including
the Born contribution once and all four powers of the two couplings at
one loop. Virtual weights come from native MadLoop. The local parameter
and mass variations come from the independent massive quark calculation
in `tests/checks/quark-pair-madloop`.

In both lists the direct transfer carries singlet and octet color norms
9 and 2. For partners the crossed weak exchange carries the invariant s
for opposite beam charges under conjugation and u otherwise. Identical
fermions also exchange a gluon in the crossed channel. Reproject the
crossed terms into the direct basis including the relative minus sign
before interference. Only identical final states receive an extra 1/2.
The driver verifies MG's own Born, virtual and real denominators, all
radiation poles, and its pairing of the final emitters in those cases.

Set `MG` to a local MG5_aMC 3.8.1 distribution, `UFO` to the matching
massive loop model, and `hosts` to the exported host output directory
containing one subdirectory per channel. For example, from the project root

~~~sh
driver="$PWD/tests/SM-1-loop-inventory/scattering/quark-fks/rates.py"
out="$PWD/tests/results/quark-transfer"
python3 -B "$driver" --list
for i in 0 1 32 33
do
  python3 -B "$driver" --index "$i" --mg "$MG" --ufo "$UFO" \
    --work "$out/native/1/$i" --grid 2048 --points 32768 --exponent 13
done
python3 -B "$driver" --report --work "$out/native" \
  --hosts "$hosts" --output "$out/report"
~~~

Use a separate output root with `paired.py`. The report audits the native
files independently before reading host weights. Add `--require-complete`
after all indices finish. Keep pilots and production in separate roots.
The reference uses 500 GeV, scale MZ, no PDFs, zero widths, a tag-pair
rest-frame cut on the absolute cosine below 0.8, and a 10 GeV photon or
gluon veto in the beam frame. A large negative signed cross section under
the veto must be retained. Counting the absolute survey integral instead
would change the observable.

## Interpreting the tight veto

Run `python3 -B veto_check.py --index 0` in this directory for the first
different-doublet process. Add `--paired` for the first partner process.
With `--work /path/to/native/JOB/INDEX` the command also audits and
displays a completed signed MadFKS estimate. It integrates the independent
Born spin sum twice by composite Simpson quadrature, halving the angular
step in the second evaluation. The external-leg diagnostic is

\[
1-\sum_i \frac{C_F\alpha_s+Q_i^2\alpha}{\pi}
\left(\ln\frac{s}{m_i^2}-1\right)
\left(\ln\frac{1}{0.04}-\frac34\right).
\]

This estimates the size of the unresolved-emission contribution. It
omits angular correlations, finite corrections and multiple emissions.
If the logarithmic correction exceeds the Born term, a fixed-order
veto prediction can be negative. This signals a poor fixed-order
approximation to the observable. The diagnostic is independent of the
integration and is never used to adjust rates or pass a validation.

## Mixed-order soft-limit check

In a four-quark process the real QED soft term multiplies every Born
coupling order by the same signed charge radiator. Computing the sum and
each separate order after multiplying individual eikonals can lose
precision in nearly cancelling events. The private native export checks
the generated `sborn_sf.f` charge formula, then accumulates this common
radiator once in extended precision. MadFKS still computes its total
`ANS_CNT` and coupling projections `AMP_SPLIT_CNT` separately. The
color-linked contribution is unchanged. Virtual precision flags control
MadLoop and do not change this real-radiation diagnostic.

Use `python3 charge_soft.py ORIGINAL_REF NEW_LOG_DIRECTORY` to reproduce a
recorded charge-sum failure on a private copy. This repeats the saved
100-trial seed for all eight sectors before and after the correction,
including the rationalized recoil boost for older exports. It keeps the
original 1e-12 relative split check, the native soft-convergence criteria,
and logs the two independently evaluated values at the mismatch. For
a new process run `rates.py` or `paired.py` from the start. The rate
audit reconstructs the native source modifications and also accepts
older unmodified charge sums only if their original checks passed.
