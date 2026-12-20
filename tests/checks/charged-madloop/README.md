# Electroweak W decays with MadLoop

The [Z decay driver](../neutral-madloop/README.md) also generates
`w+ > ve e+ [virt=QED]` (`ne`) and `w+ > u d~ [virt=QED]` (`u`)
with MG5_aMC 3.8.1. The W is on shell. All widths and all fermion
masses except the top mass vanish. The CKM matrix is the identity.
The inputs, column definitions and scan are shared with the Z decays,
including the two scales $M_Z$ and $2M_Z$.

The `virtual.csv` file records the spin-averaged Born square and the
three Laurent coefficients of the electroweak virtual interference.
These include the quark color sum. The driver checks all 12 spin and
helicity combinations for each row. Only a left-handed fermion and
a right-handed antifermion contribute. The right-handed channel is
zero in these massless kinematics, so we keep only the spin sum here.

Define $a=|B|^2\alpha/(2\pi)$, $L=\log(\mu_R^2/M_W^2)$, and let $C$
be the sum of the squared final charges, 1 or $5/9$. The driver checks
the double pole $-a C$ and single pole $-a[1+(3/2+L)C]$. The 1 in the
latter comes from the incoming charged W. The rotation, reduction
and finite scale checks are the same as for the Z decays. Neither
sample includes real radiation.

## Reproduction

Use the [same installation and UFO archive](../sm-loop-madloop/README.md)
as the other electroweak tests. From the repository root run

```sh
root="$PWD"
MG5=/path/to/MG5_aMC_v3_8_1
UFO=/path/to/loop_qcd_qed_sm
mkdir -p tests/results/charged-ml
cd "$(mktemp -d tests/results/charged-ml/run.XXXXXX)"
python3 "$root/tests/checks/neutral-madloop/neutral.py" "$MG5" "$UFO" --charged
```

The script uses a fresh private copy of MadGraph. Add `--reuse` to
repeat the comparison there with an existing export. The raw outputs,
`virtual.csv` and the temporary helicity table `chiral.csv` are written
in the scratch directory.
