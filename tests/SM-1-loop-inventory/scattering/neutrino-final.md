# Charged lepton annihilation into neutrinos

These nine reactions have one physical helicity for each final
neutrino and both initial charged spins. The `exchange-pair`
[construction](../../../Documentation/Source/SM-neutral-pair.md) keeps the
charged exchange for partners. In the independent validation the
initial state is a charged lepton and its antiparticle throughout.

Build `hepcat-loop` and `test_sm_pair_exchange` with one-loop
integration enabled. Use the [library and UFO setup](inverse.md)
for `LIBS`, `UFO`, `MG5`, `SPINAS` and `CALCHEP`. In particular, link
both signed reference libraries to the extended-precision COLLIER build.
Run these commands from the HEPCAT root, using absolute paths for the
external installations.

~~~sh
d="$PWD/tests/SM-1-loop-inventory/scattering"
b="$PWD/tests/results/sm-ir"
out="$PWD/tests/results/neutrino-final"
p="$out/points"
mkdir -p "$p"
python3 -B "$d/nu_reference.py" "$LIBS" "$p/reference.csv"
(cd "$p" && python3 -B "$d/nu_final.py" "$MG5" "$UFO")
python3 -B "$d/nu_rates.py" points --records "$p" --build "$b" > "$out/points.tsv"
python3 -B "$d/nu_rates.py" counterterms --records "$p"
~~~

The two energies and angles are $(500\ {\rm GeV},0.4)$ and
$(800\ {\rm GeV},-0.27)$, each at $M_Z$ and $2M_Z$. These give
144 signed amplitudes, 144 MadLoop helicity interferences and
36 averages. The native subtraction test also exchanges the two
daughters and applies a transverse boost. The physical charged mass
is retained in both the ISR kinematics and the soft subtraction.

~~~sh
python3 -B "$d/nu_rates.py" list
for i in 0 1 2 3 4 5 6 7 8
do
  python3 -B "$d/nu_rates.py" native --index "$i" --work "$out/native/1/$i" \
    --mg "$MG5" --ufo "$UFO"
  python3 -B "$d/nu_rates.py" hosts --index "$i" --project "$out/project-$i" \
    --records "$out/hosts" --build "$b" --spinas "$SPINAS" --mg "$MG5" \
    --calchep "$CALCHEP"
done
python3 -B "$d/nu_rates.py" report --work "$out/native" \
  --records "$out/hosts" --output "$out/summary" --require-complete
~~~

The two user-facing hosts and independent MadFKS use the same
[photon veto and recoil cut](../native-neutral/veto.f). Compare the
signed total including the Born term once. The native tree, virtual,
real-emission and subtraction programs are generated independently.
