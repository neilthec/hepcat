# Electroweak counterterms from MadLoop

This independent check reads the renormalization constants that enter
MadLoop's UV vertices. It does not evaluate the full virtual scattering
amplitudes. MG5_aMC 3.8.1 generates the QED virtual corrections to
$hh\to W^+W^-$, $\gamma\gamma\to W^+W^-$ and $W^+W^-\to Zh$ in Feynman
gauge. Together these processes make it retain all twelve constants.
A small Fortran program calls the generated library's `SETPARA` and
prints its double-precision fields. No HEPCAT code enters this calculation.

Use the prerequisites and official
[loop_qcd_qed_sm model](../sm-loop-madloop/README.md) from the
loop-induced checks. The SHA-256 of the original UFO archive is
`87ede03c1a9bfe938f5217d57f6e8b4482dd72bae9e999f09413f7f8124aa999`.
Start from the repository root and supply absolute paths to the
installation and extracted UFO. The build runs in a new private directory.

```sh
root="$PWD"
MG5=/path/to/MG5_aMC_v3_8_1
UFO=/path/to/loop_qcd_qed_sm
mkdir -p tests/results/ew-madloop
cd "$(mktemp -d tests/results/ew-madloop/run.XXXXXX)"
python3 "$root/tests/checks/ew-madloop/generate.py" "$MG5" "$UFO"
```

The default output files are `ew-madloop.csv` and `ew-madloop-mh140.csv`.
Pass `--reuse` in the same directory to test other masses or scales with
the existing build. The reference inputs in GeV are $M_W=80.419$,
$M_Z=\mu_R=91.188$, $m_t=173$, $M_H=125,140$. All other fermions are
massless. Widths and flavor mixing vanish. The charge definition uses
$\alpha^{-1}(M_Z)=132.507$. Changing the Higgs mass cancels the
fermionic contributions in the differences of the W and Z mass and
field counterterms. The individual rows include the full SM.

The columns give the UV pole, IR pole and finite term. The reader holds
`epsUV=1` and subtracts the `epsIR=0` pole from the `epsIR=1` pole to
obtain the IR part. It requires identical finite terms for both settings.
The mixed field constants use the UFO sign convention, opposite to
HEPCAT. `ECOUP` is $\delta e/e$ and `SWCOUP` is $\delta s_W$.
Mass counterterms refer to squared masses.
