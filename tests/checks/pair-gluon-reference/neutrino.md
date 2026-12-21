# Neutrino beams with a virtual gluon on the produced pair

[neutrino.py](neutrino.py) uses the same two-component Feynman
calculation and numerical inputs as the [charged beam](README.md).
The incoming particle has zero mass, zero charge and $T_3=1/2$.
Only the Z supports exchange at this order. The calculation requires
the scalar tree to vanish and checks the unused spin components before
selecting $(h_1,h_2)=(-1,1)$. The [signed table](neutrino.csv)
contains 144 physical helicity rows at $\mu=M_Z$ for the three beams,
six quark flavors and two energy-angle choices. The photon and gluon
couplings have the same normalization as in the charged-beam check.

The UV and soft-pole residuals divided by the norm of the Born spin
array are at most $3.56\times10^{-18}$ and $1.61\times10^{-16}$
respectively. All inactive beam projections vanish exactly.
Use $6B^*V$ for the final color sum at each helicity and sum over
the four outgoing spin pairs with no initial average.
[MadLoop results](../pair-gluon-madloop/neutrino.md) give these
projections at both scales.

Build the binary128 integral bridge as in the [main instructions](README.md).
Then run from the HEPCAT root.

~~~sh
r=tests/checks/pair-gluon-reference
b=tests/results/pair-gluon-reference
python3 -B "$r/neutrino.py" "$b/tensor.so" "$b/neutrino.csv"
cmp "$b/neutrino.csv" "$r/neutrino.csv"
~~~
