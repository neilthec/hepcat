# Massive quark transfers

The signed Feynman amplitudes and the direct MadLoop projections are
produced separately. The crossed processes use their own physical momenta,
masses and spin states. Each signed amplitude has a singlet and an octet
coefficient along the directed fundamental currents. The squared color
norms are 9 and 2. The fixed-spin tables sum colors and the averages
divide by 36. Apply an identical-particle divisor only in the phase space.

The [project table](channels.py) orders the reactions by beam charges.
Each MadLoop process represents three generation choices, using simultaneous
permutations of masses and Yukawa couplings in whole weak doublets. The
indices 0 through 15 cover different generations, 16 through 19 the
charged partners and 20 through 23 the equal-charge identical quarks.
For partners the crossed $W$ current carries $s$ or $u$ according to
the beams. Its color coefficients in the direct basis are $-1/3$ and
$-2$. For identical quarks the exchanged gluon gives $-4/9$ and $+1/3$.
Keep these signs before interference.

Use the [inverse check setup](../inverse.md#independent-phase-space-points)
and run from the HEPCAT root with a fresh scratch directory.

~~~sh
d="$PWD/tests/SM-1-loop-inventory/scattering/quark-transfer"
out="$PWD/tests/results/quark-transfer"
mkdir -p "$out/ml"
for i in {0..23}
do
    mkdir -p "$out/signed/$i"
    python3 -B "$d/reference.py" "$LIBS" "$out/signed/$i/reference.csv" --slot "$i"
    mkdir -p "$out/ml/work-$i"
    (cd "$out/ml/work-$i" && python3 -B "$d/madloop.py" "$MG5" "$UFO" --index "$i")
done
python3 -B "$d/merge.py" "$out/ml" "$out/signed" "$out/distinct" --slots {0..15}
python3 -B "$d/merge.py" "$out/ml" "$out/signed" "$out/partners" --slots {16..19}
python3 -B "$d/merge.py" "$out/ml" "$out/signed" "$out/identical" --slots {20..23}
~~~

The merged grids contain signed EW, mixed and QCD loop coefficients for
each spin, the three Born orders and the real and imaginary projections
of four interference orders. The local subtractions are evaluated from
the two chiral currents, independently of the loop samples. The probe
also records individual bare, rational and counterterm contributions.
Both scales test the six-active-flavor strong-coupling subtraction.
The integrated tests use [separate MadFKS runs](../quark-fks/).

For a fresh integration grid, use [the public command](../../../../Documentation/Source/SM-loop-hosts.md#elastic-quark-transfer-and-compton-scattering).
The [sampler](virtual.py) reconstructs the ordered Born projections at
the requested energy and sampled angles. In this basis the
direct pair is 1,3. The color weights for 1,2 and 1,4 interchange
when one beam is replaced by its antiparticle. The unpolarized metric
includes the initial divisor 36. Run `test_sampler.py` to check
color conservation and the full sum of the complex soft poles.
