# Checking the NLO rates for two incident electroweak bosons

These checks cover 102 crossings with two outgoing fermions and seven
with an outgoing $W^+W^-$ pair. The 60 quark channels include separate
EW and QCD corrections. We use the masses of model 1, zero widths,
$\mu=M_Z$, and fixed beam energies without PDFs.

## From a particle list to a comparison

Start in the HEPCAT root with the [binary128 build](../../Documentation/Source/SM-one-loop-catalog.md#build-and-inspect)
in `$b`. Set `CH` to the CalcHEP installation, `MG` to MG5_aMC 3.8.1 and
`UFO` to the extracted [loop_qcd_qed_sm model](sm-loop-madloop/README.md#running-the-test).
Use absolute paths without spaces, Python 3.9 or later with NumPy and
mpmath, and the Fortran compiler and libraries used by MadLoop.
Choose a fresh output directory for each calculation.

For $\gamma\gamma\to\mu^-\mu^+$ at 500 GeV, require
$|\cos\theta|<0.8$ in the projected two-body event and
$2E_{\rm rad}/\sqrt{s}<0.04$. The final script reads the cuts from
the exported run. The small sample sizes below are for a first check.

```sh
d=tests/results/aa-muons
"$b/hepcat-loop" models A A m M --spinas "$d"
python3 -B "$d/run_hosts.py" --build "$b" --spinas ../spinas \
  --calchep "$CH" --madgraph "$MG" --roots 500 --cut .8 \
  --points 20 --iterations 3 --seed 8411 \
  --radiation-fraction .04 --radiation-samples 128
python3 -B tests/checks/sm-boson-madloop-mc.py --channel AA --field m \
  --energy 500 --cut .8 --seed 290187 --points 32 \
  --mg "$MG" --ufo "$UFO" --output "$d/virtual"
python3 -B tests/checks/sm-boson-madloop-compare.py \
  --madloop "$d/virtual" --host "$d/integration" --output "$d/event-check.csv"
python3 -B tests/checks/sm-radiation-reference.py \
  --inputs "$d/integration/inputs.json" --virtual "$d/virtual/virtual.csv" \
  --mg "$MG" --ufo "$UFO" --output "$d/reference" --samples 512 --seed 87631
```

Compare `integration/rates.tsv` for the two SPINAS integrations with
`reference/rates.tsv`. The reference combines MadLoop virtual amplitudes
and MadGraph real trees with a separate integration of the same subtracted
observable. This checks matrix elements and integrated rates. It does
not run the native MadFKS integrator. The MadLoop drivers retain the
rational terms, restore the external masses in scalar integrals and supply
independently calculated massive on-shell counterterms. See the checks for
[neutral initial states](neutral-charged-madloop/README.md),
[charged initial states](charged-current-boson-madloop/README.md) and
[final W pairs](charged-boson-madloop/README.md).

Use `python3 -B tests/checks/sm-boson-madloop-mc.py --list` to find
the physical incident pair, first outgoing field and generated MadLoop
project. For example, use `--channel W-A --field Ne` for
$W^-\gamma\to\bar\nu_e e^-$ and `--channel W+W- --field W+` for
elastic W scattering. The HEPCAT constructor takes all fields incoming.
Consult `integration.json` to see the physical order used in the export.

## Reading the event and rate files

The virtual driver writes one row per angle in `virtual.csv`.
After `process,field,energy,cosine,mu` come the averaged Born
square and the single infrared pole and finite coefficient of
$2\operatorname{Re}(B^*V)$ for each order, in the sequence
`born,ew_single,ew_finite,qcd_single,qcd_finite`. The initial
polarizations are averaged, the final spins and colors summed, and
the couplings included. Absent QCD columns are zero. The double pole
vanishes because all external charges are massive. No outgoing pair
in this set needs a symmetry factor.

The pointwise check compares the Born square, finite interference,
virtual pole and opposite integrated real pole at every sampled angle
in units of the corresponding Born square. Its optional CSV saves
the HEPCAT weights. The component integrals in `virtual/rates.csv`
are diagnostics. The finite NLO rate also needs the real terms.

For $n$ samples, take two independent uniform draws in each of $n/2$
equal intervals of $-c<\cos\theta<c$. For each column multiply each
value by
$2c\,(389379338)\,|\mathbf p_{\rm out}|/(32\pi s|\mathbf p_{\rm in}|)$
to obtain the weight $x_i$ in pb for momenta in GeV. Report its mean
and the sampling error $\sqrt{\sum_j(x_{2j}-x_{2j+1})^2}/n$,
with zero-based indices. The virtual and real integrations use
separate random seeds. Increase both sample counts to refine a rate.

## Batch jobs and regression checks

For concurrent jobs use a separate fresh `--output` below the job's
scratch directory for each process. The driver builds a private MG
copy there and removes it after success. To retain it, set
`--work /path/to/private/project` on the first run and add `--reuse`
for subsequent runs with the same MadLoop project. Reuse requires
exclusive access because parameter cards change between evaluations.

The following command compares the generated SPINAS coefficients
against the three saved MadLoop events per family. It creates private
temporary projects and works with a read-only source checkout.
Add `--poles-only` to check just the exported crossings and soft poles.

```sh
python3 -B tests/checks/sm-boson-virtual.py --build "$b" \
  --spinas ../spinas --full --scratch "${SLURM_TMPDIR:-${TMPDIR:-/tmp}}"
```
