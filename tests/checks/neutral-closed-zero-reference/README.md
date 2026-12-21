# On-shell Zhh and ZZZ projections

From the HEPCAT root run the following command with NumPy and SymPy.

~~~sh
python3 -B tests/checks/neutral-closed-zero-reference/project.py
~~~

There is no real decay phase space in either channel. We use complex
on-shell momenta and exact polynomial arithmetic over the Gaussian
rationals. The program imports the two-component Feynman contractions
from the [neutral decay reference](../neutral-decay-zero-reference/README.md).
It requires no HEPCAT amplitudes or generated numerical files.

## External spin states

Use units of $M_Z/2$. We take

$$
p_1=(2,0,0,0),\quad p_2=(-1,A,B,0),\quad p_3=(-1,-A,-B,0).
$$

For three Z bosons $A=2i$ and $B=1$. For the two Higgs bosons we take
$A=i(1+w)/2$ and $B=(1-w)/2$, so $p_2^2=p_3^2=1+w$ is arbitrary.
The three transverse spin dyads on a Z have spatial parts along the
three unit axes and time components fixed by $p_j\cdot e_j=0$.
These form a basis, with no need to normalize the separate states.

## Feynman triangles and contacts

For a fermion circulating in the triangle take the three links after
the vertices to carry $k-p_1,k+p_3,k$ in order. Write
$k=\ell+a p_1-b p_3$ and use Feynman weights $a,b,1-a-b$. The code
contracts the denominators directly, checking that the result is
independent of $\ell$ after removal of its square. The remaining mass
polynomial is

$$
\Delta=m^2-(1-a-b)a p_1^2-abp_2^2-b(1-a-b)p_3^2 .
$$

It is the same for either order of the Higgs ends or for all six
orders of the three Z ends. For ZZZ this counts both loop orientations
and all three cyclic choices of the first link. Cyclic copies are
equivalent after integration. Their common factor of three is immaterial
to a zero check.

An end of vector type uses $P(e)=e^0 1+\mathbf e\cdot\boldsymbol\sigma$
or its adjugate. A scalar end interchanges the two chiralities. A link
of unchanged chirality contributes the momentum matrix with opposite
index placement, and a change contributes $m+iu$ or $m-iu$ with $u$
the magnitude of the extra-dimensional loop momentum. We keep the
internal mass, both Feynman parameters and the left and right coupling
monomials independent. The numerator has degree at most three in the
loop momentum. Odd powers integrate to zero. For every coupling and
spin state the program checks separately the constant term, the angular
trace of the quadratic part in four dimensions and the $u^2$ term.
Before summing identical ends, 4 projected spin and coupling slots for
Zhh and 104 for ZZZ are nonzero in the first ordering. After the sum
all three radial coefficients vanish identically. No scalar integral
values or assignments of the internal fermion mass are needed.

For W loops the independent Feynman reference uses the massive spin
product including its longitudinal part. Reversing a link transposes
the spin product. With its W ends exchanged a ZWW cubic gives minus
its transpose, whereas an hWW cubic or a two-neutral contact gives its
transpose. The code checks these identities with arbitrary loop
momentum for every spin basis, including the orthogonal loop direction
and a further spin direction. Any additional directions obey the same
transpose identities. Each triangle has an odd number of ZWW ends.
Its reversed charge order cancels it. For a contact bubble the change
of loop variable exchanging the two W lines cancels the integrand with
its own relabeled copy. Purely neutral bosonic vertices in this
massive-vector representation contain an even number of Z bosons and
cannot form either of the two processes.

## Independent tensor check

After loop integration the scalar coefficients of an ordered tensor
are unchanged when the identical external legs are relabeled. All
their scalar momentum products are fixed by the three masses.
For Zhh the three possible contractions are $e_1\cdot p_j$. The first
vanishes and the other two cancel under the Higgs interchange.

For ZZZ the code evaluates an overcomplete set of 66 projected tensors.
The even terms are the 27 products of three spin-momentum contractions
and 9 products of a spin-spin and spin-momentum contraction. The odd
terms are the 3 alternating traces on three spins and one momentum,
and 27 products of an alternating two-spin, two-momentum trace with
one spin-momentum contraction. Three momenta inside one alternating
trace are dependent. Pairs of alternating traces reduce to scalar
products. Thus these structures suffice also for local terms.
The program checks every sum over identical legs, including the odd
terms. There are 280 nonzero entries in the first ordering across
the 27 spin triples. Every Bose projection vanishes. These results
concern transverse on-shell amplitudes only. A virtual neutral-current
form factor need not vanish.
