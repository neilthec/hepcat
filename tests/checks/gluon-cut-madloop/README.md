# The massless gluon contribution between conserved quark currents

We compare the conventional two-point insertion with a separate
background-field insertion in $u\bar u\to d\bar d$ and $ud\to ud$.
The first process has one timelike exchange. The second has one
spacelike exchange. In each, MadLoop calculates the coefficient of
the complete Born amplitude $B$ for the selected gluon and ghost
loops. This is a check of the transverse insertion at $q^2\ne0$.
It does not determine a field residue at zero momentum or give the
complete four-quark correction.

## Three independent exports

[gluon.py](gluon.py) prepares private copies of the electroweak UFO.
It uses the [same external quarks, couplings and kinematics as the
massive quark loop comparison](../gluon-quark-vacuum-madloop/README.md).
The two external currents have the model 1 quark masses. We use
zero widths, $g_s=1.117$ and $\mu=M_W/\sqrt{1-s_W^2}$.

1. **Conventional.** In Feynman gauge the driver selects two gluon
   attachments and either two internal gluons or a ghost pair. It
   retains the native `lhv=1` local rational vertex but no UV
   counterterms. The massless tadpole is scaleless.
2. **Control.** An auxiliary adjoint label identifies the exchanged
   gluon at the quark, three-gluon and ghost vertices. The two
   internal gluons remain ordinary gluons. All current factors,
   color tensors and the rational term are unchanged. We require
   agreement with the first export in all coefficients.
3. **Background.** Keep the label, change just the three-boson and
   ghost currents to their background-field forms at quantum gauge
   parameter one, and turn off the conventional local term. MadLoop
   generates both loops again. The finite restoration of the
   dimensional spin trace is recorded separately below.

The auxiliary label makes the leg assignment unambiguous. All
changes are confined to the independent validation. HEPCAT neither
imports these rules nor supplies any coefficients to this generator.

## Two currents and the dimensional trace

Let $q,p,r$ be incoming at the tagged vertex, with $q+p+r=0$.
Write $J$ for the conserved color current with momentum $q$ and
$U,V$ for the two other ends. Dots between four-dimensional
quantities can be read as $\operatorname{tr}(X\bar Y)/2$ for the
corresponding two-component momentum matrices. With the common
coupling and color factor suppressed, the background vertex is

$$
 J\cdot(p-r)\,U\cdot V+
 2\big[(J\cdot U)(q\cdot V)-(J\cdot V)(q\cdot U)\big].
$$

The conventional vertex also contains
$(J\cdot U)(r\cdot V)-(J\cdot V)(p\cdot U)$.
With $p$ the ghost momentum and $r$ the antighost momentum the
two ghost factors are $J\cdot(r+q)$ in the conventional case and
$J\cdot(r-p)$ in the background case. The two vertex changes are
made **before** MadLoop generates and integrates the amplitudes.

Only the product of the two $U\cdot V$ terms traces over the
internal spin dimension. With the Bose factor its coefficient is
$D/2$ instead of $4/2$ for a four-dimensional numerator. The ghost
loop has no such trace. For $D=4-2\epsilon$ the difference is
$-\epsilon$. Write $K=2\ell+q$. Since $K\cdot q$ is a difference
of the two denominators and
$K^2=2\ell^2+2(\ell+q)^2-q^2$, dropping the scaleless one-denominator
integrals gives

$$
 \int\frac{(J\cdot K)(J'\cdot K)}{\ell^2(\ell+q)^2}
 =-\frac{q^2 J\cdot J'}{D-1} B_0(q^2;0,0).
$$

The integral has the normalization of $B_0$, whose UV pole is
$1/\epsilon$. Multiplication by $-\epsilon$ therefore adds
$C_A\alpha_s/(12\pi)$ to $V/B$. This is the only separate
background contribution. No pole, logarithm or discontinuity is
supplied by the driver.

## Reading the data

[gauge.csv](gauge.csv) gives $|B|^2$ and the signed interference
$2B^*V$, with final color and spin sums and a divisor of 36 for the
initial state. `ordinary_pole` and `background_pole` are simple
poles. `ordinary_re` and `ordinary_im` are the conventional finite
coefficients. `background_raw` is the real finite MadLoop result.
`trace_shift` is the restoration above multiplied by $2|B|^2$.
`background_re` is their sum and `background_im` is the absorptive
part directly from MadLoop.

Writing $L=\log(\mu^2/(-q^2-i0))$, the 16 comparisons give the
following coefficients of $V/B$ in units of $C_A\alpha_s/(4\pi)$.

| Insertion | Simple pole | Finite |
| --- | ---: | ---: |
| Conventional | $5/3$ | $5L/3+31/9$ |
| Background | $11/3$ | $11L/3+67/9$ |

Their difference is twice the massless scalar bubble in these
units. The second row is the background-field check of the
pinch-technique coefficient used for the physical cut. The first
row alone would test a different quantity. In HEPCAT’s inverse
coefficient convention the exchange contribution is $V/B=-\Pi$.

## Reproduction

Use [MadGraph5_aMC 3.8.1 and the electroweak UFO](../sm-loop-madloop/README.md).
From the repository root, supply absolute paths without spaces.

```sh
MG5=/path/to/MG5_aMC_v3_8_1
UFO=/path/to/loop_qcd_qed_sm
ref="$PWD/tests/checks/gluon-cut-madloop"
mkdir -p tests/results
work=$(mktemp -d "$PWD/tests/results/gluon-cut.XXXXXX")
cd "$work"
python3 "$ref/gluon.py" "$MG5" "$UFO"
```

Use `--reuse` to rebuild the probes and `--replay` to regenerate
the table from the 36 raw outputs. The driver checks status 120,
reversed reduction order, absence of a double or imaginary pole,
absence of a spacelike discontinuity and the scale change of the
finite coefficient when doubling $\mu$. The largest discrepancy in
these checks divided by the Born square was below $2.28\times10^{-16}$.
