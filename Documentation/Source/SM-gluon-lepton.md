# Gluon fusion into a lepton pair

This is a loop-induced amplitude. The quantity to compare with MadLoop
is its square. Every charged fermion has its model 1 mass and all widths
are zero. Build the native library with tests and SPINAS enabled.

~~~
build=tests/results/build
"$build/hepcat-loop-formulas" models sm gluonlepton.e.--++.loop mathematica
"$build/hepcat-sm-loop" models gluon-lepton --spinas tests/results/gluon-lepton
dir=tests/results/gluon-lepton
cmake -S "$dir" -B "$dir/build" -DHEPCAT_BUILD="$PWD/$build" -DSPINAS_ROOT="$PWD/../spinas"
cmake --build "$dir/build"
"$dir/build/gluon_lepton-run" models
ctest --test-dir "$build" -R sm_gluon_lepton --output-on-failure
~~~

Use lepton names e, m, l, ne, nm, nl. The spin signs label the two
incoming gluons along the positive and negative z axes, followed by
the outgoing lepton and antilepton. The first daughter lies in the
xz plane at positive x. The 60 formulas include all physical spins.
In C++ use doubled helicities. Per adjoint color delta take

$$
 \mathcal M=\delta_{\lambda_1\lambda_2}\delta_{h_3h_4}
 (h_3 H-i\lambda_1 Z),\qquad \lambda_i,h_j=\pm1.
$$

The reduced values H and Z multiply equal and crossed transverse
linear polarizations respectively. At fixed model couplings set
$a_s=g_s^2/(16\pi^2)$, $T_R=1/2$. With $x,y\ge0$, $x+y\le1$, write
$J_q[f]=\int dx\,dy\,f/(1-sxy/m_q^2-i0)$. Then

$$
 H=\frac{4T_R a_s s\,m_\ell\sqrt{s-4m_\ell^2}}{v^2(s-M_h^2)}
     \sum_q J_q[1-4xy],\qquad
 Z=\frac{16i T_R a_s\sqrt{s}\,m_\ell T_3^\ell}{v^2}
     \sum_q T_3^q J_q[1].
$$

The two orientations remove the vector current. In the axial term
the total momentum contracts the spin sum on the neutral link.
The resulting zero cancels its pole before evaluation. A constant
from the axial divergence cancels between the two quarks of each
doublet. The evaluation requires a complete, anomaly-free sum.
The remaining longitudinal contraction is proportional to the
external mass. Both contributions vanish for massless neutrinos.

The generated point contracts transverse spin components in SPINAS.
Its amp method accepts two adjoint labels from zero to seven.
The amp2 method averages over the incoming spins and colors and sums
the final spins. It gives $(|H|^2+|Z|^2)/8$. Neither method includes
flux or phase space. At zero width the physical Higgs pole must be
avoided. The neutral link is regular at $s=M_Z^2$.

The [signed checks](../../tests/checks/gluon-lepton-reference) use
independent linear polarizations, including auxiliary zero slots
for neutrinos. The [MadLoop checks](../../tests/checks/gluon-lepton-madloop)
use circular polarization, the physical spin space and three energies
on both sides of the top threshold.
