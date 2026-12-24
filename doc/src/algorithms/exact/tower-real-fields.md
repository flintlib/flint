---
title: Real and algebraic fields in tower arithmetic
summary: How the real and algebraic `tca` fields restrict the complex one — four fields as views of one shared state, membership checks where values enter, sign tests; real forms of elements involving roots of unity and the tangent normal form of real trigonometric constants; real trigonometric functions through tangents and arctangents with a real angular relation search; real-first merging; and conjugation, real and imaginary parts.
complexity: A realness check costs one enclosure, and an exact test $\overline{x} = x$ when the imaginary part cannot be separated from zero; the tangent normal form at level $M$ costs arithmetic modulo the minimal polynomial of $\tan(\pi/M)$, of degree $\varphi(c)/2$.
order: 38
---

The `tca` module has four fields: the complex field of all the numbers
the towers can represent, its real subfield, and the complex and real
algebraic numbers ([](tca#contexts)). This page describes how the
subfields are enforced and how their numbers are represented in real
terms.

## Four fields, one implementation {#subfields}

`gr_ctx_init_tca` creates the complex field; flags restrict it to the
real field, the field of algebraic numbers $\overline{\mathbb{Q}}$, or
the real algebraic numbers. These are not separate implementations but
*views* (`gr_ctx_init_tca_view`) of one shared state: the registry of
towers, the caches and the lock are shared and reference counted, and a
view adds a membership condition.

Converting an element between views of one state is a copy followed by
a membership check:

- for the real fields, exact realness;
- for the algebraic fields, that all generators the element involves
  (with their definitions) are algebraic.

In a real context, an operation whose result would not be real fails
with `GR_DOMAIN`: $i$, roots and logarithms of negative numbers, inverse
trigonometric functions outside their real domains, conversions of
nonreal numbers. Nonreal polynomial roots are dropped by
`gr_poly_roots`, and `gr_factor` gives quadratic factors for the pairs
of nonreal roots; since all elements are real, the tests are sign tests.
For rational polynomials, only the real roots are isolated: 0.1 s rather
than 1.4 s for $x^{100} - 2(101x - 1)^2$, which has 4 of them.

In an algebraic context, $\pi$ is not available, and the elementary
functions are available only at the arguments where their values are
algebraic ($\exp(0)$, $\log(1)$, $\cos(0)$, $1^y$, $x^{p/q}$, and so
on). These arguments are decided by the Lindemann–Weierstrass and
Gelfond–Schneider theorems; at the others the functions fail with
`GR_DOMAIN`.

The restrictions apply to the *outermost* operation only (a depth
counter in the locking layer), not to the intermediate values of the
implementations: $\operatorname{acos}(1/2)$ in the real field may pass
through complex logarithms and still return $\pi/3$.

Following the `gr` convention that operands are valid elements of their
context, a real view does not check that its inputs are real: `gr_floor`
of $2 + i$ evaluated in the real view returns 2, which is the value FLINT
defines for the floor of a complex number (it acts on the real part).
Checking realness on every input would make every field operation pay
for an exact test.

*Example (one state, four views).* With $C$ a complex `tca` field and
$R$, $A$, $A_{\mathbb{R}}$ its real, algebraic and real algebraic views,
the same calls give (– for `GR_DOMAIN`):

| | $C$ | $R$ | $A$ | $A_{\mathbb{R}}$ |
|---|---|---|---|---|
| $\sqrt{-1}$ | $i$ | – | $i$ | – |
| $(-8)^{1/3}$ | $2\zeta_3 + 2$ | – | $2\zeta_3 + 2$ | – |
| $\operatorname{acos}(1/2)$ | $\pi/3$ | $\pi/3$ | – | – |
| $\log(-1)$ | $\pi i$ | – | – | – |
| $e^0$, $1^{\sqrt 2}$ | 1 | 1 | 1 | 1 |
| $\sqrt 2^{\sqrt 2}$ | $t_2 = \exp(\sqrt 2\,t_1)$, $t_1 = \log\sqrt 2$ | same | – | – |

The principal cube root of $-8$ is $1 + \sqrt{-3} = 2\zeta_3 + 2$, which
is not real. In $A$, $\operatorname{acos}(1/2)$ fails because its value
$\pi/3$ is transcendental. Converting $2 + i$ from $C$ to $R$ fails the
membership check, but `gr_floor` called with the context $R$ on the
element $2 + i$ of the shared state returns 2.

## Views {#views}

A view shares the towers, registry, generator names and lock of its
parent (and hence its elements), restricted further by its flags
(`TCA_REAL`, `TCA_ALGEBRAIC`, added to those of the parent). The
shared state is reference counted: the parent and its views may be
cleared in any order.

`gr_set_other` between contexts of the same state
(`tca_ctx_same_state`) copies the element and checks that it lies in
the target field. Between different states it transfers the element
structurally: the generators it involves are recreated in the target
state from their definitions, with the roots matched by their
enclosures, so that even roots closer than their printed approximations
keep their identity.

The real field is thus the real subfield of a complex field whose
computations it shares: its values are computed through the complex
numbers where that is the natural way, and only the values entering it
are checked. Membership of the subfield is enforced where values enter
it from outside the operations:

- conversions;
- `gr_set_str`, whose definitions may introduce auxiliary nonreal
  generators, as long as the value is real;
- `gr_gens`, which lists only the definitions lying in the subfield (in
  a real field, not $i$ or $\exp(i)$).

The realness test is numerical when the imaginary part is separated
from zero, and otherwise the exact test $\overline{x} = x$
([](#conj)).

## Real forms {#real-forms}

A real element whose representation involves roots of unity $\zeta_j =
e^{2\pi i/n_j}$ and otherwise only real generators is converted to a
*real form*. The roots of unity are cleared from the denominator
(through the nested representation if needed), and $x = \operatorname{Re}
x = \sum A \cos(2\pi \sum_j e_j/n_j)$ is computed over the terms $A
\prod_j \zeta_j^{e_j}$ of the numerator, the cosines being written in the
tangent normal form ([](#tangent-form)).

This is applied to elementary function results, real roots of
polynomials, factor coefficients and values entering a real field:
$\cos(\pi/5) = (\sqrt 5 + 1)/4$, $\sin(\pi/12) = \sqrt{2 - \sqrt 3}/2$,
and the real factors of $x^4 + 1$ are $x^2 \mp \sqrt 2 x + 1$.

*Example (real forms).* In the complex field, $\zeta_8 + \zeta_8^{-1}$ is
the element $\zeta_8 - \zeta_8^3$; converted to the real view it becomes
$2\cos(\pi/4) = \sqrt 2$, a quadratic level in square root form.
Likewise $\zeta_9 + \zeta_9^{-1} = \zeta_9 - \zeta_9^2 - \zeta_9^5$ becomes

$$
2\cos\tfrac{2\pi}{9} = \frac{\tau^4 - 34\tau^2 + 29}{16}, \qquad \tau = \tan\tfrac{\pi}{9}.
$$

With a nonreal denominator: $q = (\zeta_8 + \sqrt 3)/(\zeta_8 - \sqrt 3)$
is rationalized in the complex field to $-(\sqrt 3\zeta_8^3 + 3\zeta_8^2 +
3\sqrt 3\zeta_8 + 4)/5$, and $q + \overline q = 2\sqrt 3(\zeta_8^3 -
\zeta_8)/5 - 8/5$ becomes $-(2\sqrt 2\sqrt 3 + 8)/5$ in the real view.

## The tangent normal form {#tangent-form}

For angles in $(\pi/D)\mathbb{Z}$ the values of $\sin$, $\cos$ and $\tan$
lie in the maximal real subfield of $\mathbb{Q}(\zeta_c)$, with $c = 4D$
for odd $D$ and $c = 2D$ for even $D$. Let $M$ be the smallest positive
integer with $\operatorname{lcm}(M, 4) = c$ ($M = D$ for odd $D$, $D/2$
for $D \equiv 2 \bmod 4$, $2D$ for $4 \mid D$), and $\tau = \tan(\pi/M)$.
Since

$$
\frac{(1 + i\tau)^2}{1 + \tau^2} = \frac{1 + i\tau}{1 - i\tau} = e^{2\pi i/M},
$$

the field $\mathbb{Q}(i, \tau)$ contains $e^{2\pi i/M}$ and $i$, hence all
roots of unity of order dividing $c$, and $\tau \in \mathbb{Q}(\zeta_c)$.
Hence $\mathbb{Q}(i, \tau) = \mathbb{Q}(\zeta_c)$, and since $\tau$ is
real and $i \notin \mathbb{Q}(\tau)$, $\mathbb{Q}(\tau) =
\mathbb{Q}(\zeta_c) \cap \mathbb{R}$.

A real element written as a polynomial in roots of unity is thus a
polynomial in $\tau$, computed modulo the minimal polynomial of $\tau$
with Gaussian arithmetic (binary powering of $1 + ix$, sparse Horner
evaluation over the nonzero terms).

The generator $\tan(\pi/M)$ is a definition kind of its own
(`GR_TOWER_TAN_PI`, printed `tan(pi/M)`). Each level has exactly one
generator:

- quadratic $\tau$ use their square root forms ($\tan(\pi/3) = \sqrt
  3$, $\tan(\pi/8) = \sqrt 2 - 1$, $\tan(\pi/12) = 2 - \sqrt 3$);
- other values in a quadratic subfield also go through $\tau$
  ($\cos(\pi/5) = (7 - \tau^2)/8$).

Tangents are computed at the level of the doubled angle, $\tan(r\pi) =
\sin(2r\pi)/(1 + \cos(2r\pi))$, whose field is smaller ($\tan(\pi/12) =
2 - \sqrt 3$, not through $\tan(\pi/24)$).

The tangent normal form is the algebraic counterpart of the half-angle
substitution used for the trigonometric functions at other real
arguments ([](#trig)), and the real counterpart of the principle "one
number field, one generator"
([](algorithms/exact/field-towers#radicals)). It is used by

- the real trigonometric functions at rational multiples of $\pi$
  (denominators up to 240);
- the conversion of real elements to real forms ([](#real-forms));
- the sines, cosines and cotangents that occur in the special function
  formulas: $\Gamma(3/5) = \pi(15\tau - \tau^3)/(10\,\Gamma(2/5))$,
  $\psi'(4/5) = (15 - \tau^2)\pi^2/5 - \psi'(1/5)$ with $\tau =
  \tan(\pi/5)$, and $\psi(1/7)$ through $\tan(\pi/7)$ and the logarithms
  of its polynomials
  ([](algorithms/exact/tower-special-functions#gamma)).

*Example (levels 5, 7 and 12).* For $D = 5$, $c = 20$ and $M = 5$: $\tau
= \tan(\pi/5)$ has the minimal polynomial $x^4 - 10x^2 + 5$, and the real
field gives

$$
\cos\frac{\pi}{5} = \frac{7 - \tau^2}{8}, \qquad \sin\frac{\pi}{5} = \frac{7\tau - \tau^3}{8}, \qquad \sin\frac{2\pi}{5} = \frac{11\tau - \tau^3}{8},
$$

which are $(1 + \sqrt 5)/4$, $\sqrt{(5 - \sqrt 5)/8}$ and $\sqrt{(5 + \sqrt
5)/8}$, since $\tau^2 = 5 - 2\sqrt 5$.

For $D = 7$, $c = 28$, $M = 7$, and $\tau = \tan(\pi/7)$ has degree $6 =
\varphi(28)/2$ (minimal polynomial $x^6 - 21x^4 + 35x^2 - 7$). Then
$\cos(2\pi/7) = (\tau^4 - 22\tau^2 + 25)/32$, $\sin(\pi/7) = (\tau^5 -
20\tau^3 + 19\tau)/16$, and the product $\sin\frac\pi7 \sin\frac{2\pi}7
\sin\frac{3\pi}7$ is computed in the tower of the single generator
$\tau$ as $(\tau^5 - 22\tau^3 + 49\tau)/64$, which compares equal to
$\sqrt 7/8$.

For $D = 12$, $c = 24$ and $M = 24$: $\sin(\pi/12) = (\tau^2 + 8\tau +
1)/8$ with $\tau = \tan(\pi/24)$, whereas $\tan(\pi/12) = 2 - \sqrt 3$
is computed at the level of the doubled angle.

## Real trigonometric functions {#trig}

Values such as $\cos 1$ or $\operatorname{atan} 2$ are not expressible
through roots of unity; in the complex field they are written through
$e^i$ and $\log(1 \pm 2i)$. Real views use real transcendental
generators instead:

- $\tan(u)$ for real $u$, with $\sin x = 2q/(1 + q^2)$ and
  $\cos x = (1 - q^2)/(1 + q^2)$ for $q = \tan(x/2)$;
- $\operatorname{atan}(u)$, with $\arcsin y = \arctan(y/\sqrt{1 - y^2})$
  and $\arccos = \pi/2 - \arcsin$.

The following normalizations apply.

- Odd functions are normalized to positive arguments.
- Arguments affine in $\pi$ with rational coefficient are split by the
  addition formulas with the algebraic values at $r\pi$, so that no
  generator has $\pi$ in its argument. Otherwise $\tan((\pi/3 - a)/2)$
  would produce a relation with coefficient 3 and a degree-six dynamic
  step, and the identity $\sin 3a = 4\sin a\sin(\pi/3 - a)\sin(\pi/3 +
  a)$ would not be decided.
- $\arctan(y)$ is recognized as $r\pi$ for a rational $r$ with a small
  denominator when $\tan(r\pi) = y$ (verified exactly).

*Example ($\cos 1$ and $\operatorname{atan} 2$ in both fields).* In the
real view, $\sin 1 = 2q/(1 + q^2)$ and $\cos 1 = (1 - q^2)/(1 + q^2)$ with
the single generator $q = \tan\frac12$, and $\operatorname{atan} 2$ is a
generator. In the complex field, $\cos 1 = (t^2 + 1)/(2t)$ with $t =
e^i$, and $\operatorname{atan} 2 = \frac\pi2 + \frac i2\bigl(2\log(2 + i) -
\log 5\bigr)$ in the Gaussian logarithm basis of
[](algorithms/exact/field-towers#logarithms).

### The real angular relation search {#angular}

Without $i$ in the tower, Richardson's search
([](algorithms/exact/zero-testing#richardson)) runs on the *angles* $A =
2u$ of $\tan u$ and $A = 2\operatorname{atan} u$ of $\operatorname{atan}
u$, together with $\pi$. When $\pi$ is absent from the tower, it is
included numerically, and adjoined in front when a candidate needs it;
this is what makes $\operatorname{atan}(\tan 2)$ print as $2 - \pi$ at
once.

Below, $c_j$ denotes the coefficient of the angle $A_j$ in a candidate
relation, and $g$ the index of the generator on top. The verification
of a candidate depends on that generator:

- with a tangent on top, an additive zero test below (the angles live
  there);
- with an arctangent on top, the product of the points $((1 - q^2)/(1 +
  q^2), 2q/(1 + q^2))$ is checked to be $(1, 0)$ by pair arithmetic,
  together with the branch condition $|\sum_j c_jA_j| < 1$.

The eliminations are the following.

- An arctangent on top becomes linear: $\theta = -\sum_{j \ne g}
  c_jA_j/(2c_g)$.
- A tangent with coefficient $\pm 1$ becomes $S/(1 + C)$ for the point
  $(C, S)$ of the other angles.
- A tangent with $|c_g| > 1$ is swapped with another tangent of unit
  coefficient when the order allows.

  Otherwise a basis of the lattice of angles is computed (Hermite normal
  form of the scaled coordinate matrix, with the unimodular transform
  inverted), new generators $\tan(B_r/2)$ are inserted before the
  tangents involved, and these become rational functions of them, so
  that the degree of the tower does not grow. When the arguments of the
  tangents involve the first of them (as $\tan(u)$ and $\tan(5/7 + u)$
  with $u = \sin(1/8)$ do $\tan(1/16)$), the basis is in echelon form
  instead (the columns reversed), each $\tan(B_r/2)$ just before the
  tangent of its pivot, which is kept when its coefficient is one
  ([](algorithms/exact/zero-testing#angles)).

  The last resort is the degree-$2|c|$ real polynomial $C
  \operatorname{Im}((1 + ix)^{2c}) - S\operatorname{Re}((1 + ix)^{2c})$
  as a dynamic step.

The basis step terminates because each insertion is paid for by a
decrease in the number of transcendental generators, unless an
arctangent is involved, in which case new tangents of old arguments are
refused. Without the basis step, random rational arguments (whose
tangents are all algebraic over each other) produce degree-12 dynamic
steps and multi-megabyte norms.

*Example (angular relations).* For $\operatorname{atan}\frac12 +
\operatorname{atan}\frac13$ the angles are $A_1 = 2\operatorname{atan}
\frac12$ and $A_2 = 2\operatorname{atan}\frac13$, with the relation
$2A_1 + 2A_2 - \pi = 0$. Its verification multiplies the points
$(\frac35, \frac45)$ and $(\frac45, \frac35)$ of $A_1$ and $A_2$ as
complex numbers: $(3 + 4i)^2(4 + 3i)^2/625 = -1$, the point of $\pi$.

The arctangent on top becomes the linear step $\operatorname{atan}\frac13
= \pi/4 - \operatorname{atan}\frac12$, and the sum is $\pi/4$; in the
same way Machin's formula makes $\operatorname{atan}\frac{1}{239} =
4\operatorname{atan}\frac15 - \pi/4$ a linear step. For tangents:

- $\tan\frac12$ then $\tan 1$ (relation $A_2 - 2A_1 = 0$, unit
  coefficient on top): $\tan 1 = 2q/(1 - q^2)$ with $q = \tan\frac12$.
  Created in the opposite order, $\tan\frac12$ is on top with coefficient
  2; the two tangents are swapped, with the same result.
- $\tan\frac23$ and $\tan\frac12$: the angles $\frac43$ and 1 satisfy
  $3A_1 - 4A_2 = 0$, and neither coefficient is $\pm 1$. The lattice
  $\frac43\mathbb{Z} + \mathbb{Z}$ has the basis $\frac13$, the generator
  $\tau = \tan\frac16$ is inserted, and

  $$
  \tan\tfrac23 = \frac{4\tau(1 - \tau^2)}{1 - 6\tau^2 + \tau^4}, \qquad \tan\tfrac12 = \frac{3\tau - \tau^3}{1 - 3\tau^2},
  $$

  so that the tower keeps one transcendental generator and degree 1.
- $\operatorname{atan}(\tan 2)$: the angles 4 of $\tan 2$ and
  $2\operatorname{atan}(\tan 2)$, with $\pi$, give
  $\operatorname{atan}(\tan 2) = 2 - \pi$.

A complex field computing with the same state keeps its exponential
forms; relations between the two forms are found when both occur in a
tower (which then contains $i$).

::: remark Real forms do not mix with complex forms {#rem-forms}
Real forms must not be mixed into the complex field. Richardson's search
relates complex exponentials of the same angle only when the forms
agree; with tangent generators in the complex field, relations with
$e^{ix}$ would be missed. The complex field uses complex forms
throughout, and real views use real forms; an option
(`GR_TOWER_OPT_TRIG_FORM`, after Calcium's option of the same name)
selects the tangent forms for real arguments in the complex field.
:::

## Real-first merging {#real-first}

In a state that has real views, a real algebraic generator that a merge
could only express through nonreal generators is adjoined and moved
before the first of them, provided its minimal polynomial lies below
that position (`GR_TOWER_MERGE_REAL_FIRST`). The steps after it become
dynamic and are proven or refined by Trager's method
([](algorithms/exact/dynamic-evaluation#trager)). Also in such a state,
a root of unity that its definition places in front of a tower is
placed after the tangent generators already there.

Thus the real factors of $x^5 - 3$ are $x^2 + a(1 \mp \sqrt 5)x/2 +
a^2$ with $a = \sqrt[5]{3}$, rather than expressions in $\zeta_5$.

*Example ($\zeta_5$ and $\sqrt 5$).* Let $C$ be a complex `tca` field
with a real view $R$, $z = \zeta_5$ computed in $C$ and $s = \sqrt 5$ in
$R$. In $z + s$, the merge finds $\sqrt 5$ only through $\zeta_5$;
instead of the Gauss sum of
[](algorithms/exact/field-towers#gauss-sums), $\sqrt 5$ is moved in
front, and Trager's method refines the modulus of $\zeta_5$:

$$
\sqrt 5 : x^2 - 5, \qquad \zeta_5 : x^2 + \tfrac{1 - \sqrt 5}{2}x + 1,
$$

both proven, so that $z + s$ prints as $\zeta_5 + \sqrt 5$. The result
depends on the direction of the merge: in a fresh state, $s + z$ gives
the Gauss sum form, with $\sqrt 5$ a linear step after $\zeta_5$.

For $x^5 - 3$ the real factors are returned in tangent normal form,

$$
x^2 + \frac{(\tau^2 - 3)a}{4}x + a^2, \qquad x^2 + \frac{(7 - \tau^2)a}{4}x + a^2, \qquad a = \sqrt[5]{3}, \; \tau = \tan\tfrac\pi5,
$$

which are the factors above since $(\tau^2 - 3)/4 = (1 - \sqrt 5)/2$;
their coefficients live in a tower that still contains $\zeta_5$, with
$\tan(\pi/5)$ as a dynamic step after it, and involve only the real
generators $a$ and $\tau$.

## Conjugation and parts {#conj}

`gr_conj` acts on the generators as follows.

- Real generators are fixed.
- $i$ is sent to $-i$, and roots of unity to their inverses.
- $\exp$, $\log$ and root generators are conjugated through their
  definitions (away from the branch cut of $\log$, or with the cut
  handled when the argument is a negative real number).
- Any other algebraic generator is conjugated as an algebraic number:
  the conjugate, a root of the same polynomial, is adjoined next to the
  generator, building a splitting tower
  ([](algorithms/exact/tower-roots#conjugates)). The operation is
  restarted when this changes the tower.
- Special function generators are conjugated through their arguments,
  $F(u) \mapsto F(\overline u)$ ($W_k(u) \mapsto W_{-k}(\overline u)$)
  off the branch cuts, and the values at real points where the
  function is real are real generators, which the real fields accept.
  The functions with cuts on the real axis (the polylogarithms, the
  branches of the Lambert $W$ function, the complete elliptic
  integrals, and the hypergeometric functions ${}_{q+1}F_q$, with the
  cut $z \ge 1$) are examined at an argument whose enclosure meets the
  real axis: the argument is tested for realness exactly, and an
  argument which is not real is off the cuts, however close it is
  ($K(3/2 - i \operatorname{erfc} 9)$, which is $\tfrac{\pi}{2}\,
  {}_2F_1(\tfrac12, \tfrac12; 1; \cdot)$ at a point $4 \cdot 10^{-37}$
  below the cut).
  At a real argument on a cut, the value is the one of the numerical
  evaluation, a limit from one side, and its conjugate is the limit
  from the other side:

  - $\overline{W_k(u)} = W_{-k}(u)$ for $u > 0$, and
    $\overline{W_k(u)} = W_{-k-1}(u)$ for $u < -1/e$ and every $k$,
    and for $-1/e < u < 0$ and $k \ne 0, -1$ (the values on the
    negative real axis are limits from above, and the limit of $W_k$
    from below is that of $W_{-k-1}$ from above; so
    $\overline{W_0(-1)} = W_{-1}(-1)$);
  - for $m > 1$, $\overline{K(m)} = 2 K(1/m)/\sqrt m - K(m)$ and
    $\overline{E(m)} = 2(\sqrt m\, E(1/m) - (m - 1) K(1/m)/\sqrt m) -
    E(m)$, from the real parts $\operatorname{Re} K(m) = K(1/m)/\sqrt
    m$ and $\operatorname{Re} E(m) = \sqrt m\, E(1/m) - (m - 1)
    K(1/m)/\sqrt m$;
  - a polylogarithm at a real $x > 1$ is not a generator: it is
    expressed by the inversion formula through $\operatorname{Li}_s(1/x)$,
    $\log x$ and $\pi i$ when it is constructed;
  - for ${}_2F_1$ at a real $z > 1$, where the value is the limit from
    below, the conjugate is the limit from above of the function with
    conjugated parameters, and the two differ by
    $$F(a, b; c; z + i0) - F(a, b; c; z - i0) = \frac{2\pi i\,
    \Gamma(c)}{\Gamma(a)\Gamma(b)\Gamma(c - a - b + 1)} (z - 1)^{c-a-b}
    F(c - a, c - b; c - a - b + 1; 1 - z)$$
    (for $K(m) = \tfrac{\pi}{2} F(\tfrac12, \tfrac12; 1; m)$ this is
    $2 i K(1 - m)$). When $m = c - a - b$ is a negative integer the third
    parameter on the right is a pole, and the right side is its limit
    $2\pi i\, \Gamma(c)/(\Gamma(a)\Gamma(b))\, (-1)^m (c-a)_{-m}
    (c-b)_{-m}/(-m)!\; F(a, b; 1 - m; 1 - z)$. This case occurs for
    $K$ and $E$ at arguments which are not algebraic, which are
    hypergeometric generators with contiguous parameters. The other
    ${}_{q+1}F_q$ on their cuts give `GR_UNABLE`.

  At a real argument which cannot be compared with the branch point
  ($-1/e$ for $W$), the result is `GR_UNABLE`.

*Conjugation as a map of the tower.* For most generators which are not
real, the conjugate is a monomial in the generator itself:

| generator | condition | conjugate |
|---|---|---|
| $i$ | | $-i$ |
| $\zeta_n$ | | $\zeta_n^{-1}$ |
| $t = \exp(u)$ | $\overline u = -u$ | $1/t$ |
| $\log v$ | $v \overline v = 1$ | $-\log v$ |
| $\sqrt[n]{v}$ | $v \overline v = 1$ | $1/\sqrt[n]{v}$ |
| $\sqrt v$ | $v$ real, $v < 0$ | $-\sqrt v$ |
| $\exp(u)$, $\log v$, $\sqrt[n]{v}$, $F(u)$ | $u$ real, $v$ real and positive, $F$ real at $u$ | itself |

(for the principal branches: a number of absolute value one has its
argument in $(-\pi, \pi]$ and its conjugate the opposite argument, also
for $-1$, whose logarithm $\pi i$ and roots $e^{\pi i/n}$ follow the
rule). The first rows are the common case: in a complex field the
cosine and the sine of a real number $a$ are written with $t = e^{ia}$.
The last row is for real generators whose enclosures do not show it,
because the argument is written with generators which are not real.
The class of a generator is a fact about the number. It is decided
once, when a conjugate of the generator is first needed, by
conjugating the argument and testing $\overline u = \pm u$ or
$v \overline v = 1$ exactly (an enclosure of the argument excludes most
candidates before that), and it is recorded on the generator
(`conj_kind` in `gr_tower_gen_struct`), which keeps it when it is
copied or absorbed into another tower.

An element all of whose generators have such images is conjugated by a
map of exponents within its tower: $e \mapsto -e \bmod n$ for a root
of unity, $e \mapsto -e$ for an inverted generator (the numerator and
the denominator are multiplied by the monomials which make the
exponents nonnegative), a sign for a negated one. No generator is
adjoined, no towers are merged and no relation is looked for. Signs
and inversions of variables are an automorphism of the ring of Laurent
polynomials, so that the image of a canonical fraction is canonical up
to its sign and no gcd is computed (the map of exponents of a root of
unity is not a map of polynomials, and its result is canonicalised).
If an inverted generator is algebraic and is left in the denominator,
the quotient is formed by the division of the field.

Before this, the image of $e^{ia}$ was the new generator $e^{-ia}$, in
a tower of its own, and the conjugate of an element lived in a tower
other than the element's; $\overline x = x$ was then decided by merging
the two towers and finding the relations $e^{ia} e^{-ia} = 1$ again,
for each element. With $x = \sum_{k < 8} \cos(a_k) \sin(a_{k+1})$ for
eight incommensurable real numbers $a_k$, the realness of $x^2 + 1$
(computed in 0.1 ms) took 59 ms and takes 0.1 ms; that of $1/(x^2 + x +
1)$ (computed in 15 ms, with 17 000 terms) took 4.1 s and takes 6 ms.

When some generators of an element have other images (the logarithm of
a Gaussian prime, $\overline{\log(2 + i)} = \log 5 - \log(2 + i)$; a
value $F(u)$ of a special function, with the image $F(\overline u)$),
the map of exponents is applied for the generators which have monomial
images, and the numerator and the denominator are then evaluated at
the images of the others, with their terms grouped by the exponents of
those generators: the number of operations of the field is the number
of such exponent vectors, not the number of terms.

*Real arguments written with generators which are not real.* In a
complex field $\cos(3/4)$ is $(t + 1/t)/2$ with $t = e^{3i/4}$, and the
enclosure of $u = -(\cos(3/4) + 2)$ has an imaginary part $[\pm
10^{-38}]$ at every precision. For the logarithm and the roots a cut on
the real axis is avoided by a transformation to a point where the
function is continuous ($\log u = \log(-u) + \pi i$ once $u$ is known
to be real and negative). A special function has no such
transformation in general: the values of $W_k$ on the two sides of
$(-\infty, -1/e)$ (and of $(-1/e, 0)$ for $k \ne 0$) belong to
different branches, and $K$, $E$ and ${}_2F_1$ are discontinuous across
$(1, \infty)$, so that a generator at such a point had no enclosure,
and nothing numerical could be done with it. Off the cuts ball
arithmetic may still do badly at a complex ball where it does well at
a real one (`acb_polylog` returns $[\pm 6 \cdot 10^4]$ for
$\operatorname{Li}_3$ at $0.73 + [\pm 10^{-30}] i$), and the value is
not recognized as real.

When the enclosure of the argument of a special function meets the
real axis without having an exactly zero imaginary part, the argument
is therefore tested for realness exactly (by the conjugation map
above, at about the cost of a copy when it is real), and the generator
of a real argument is marked (`arg_real` in `gr_tower_gen_struct`): its
enclosures are computed from the real part of the enclosure of the
argument, which gives the value at the real point (on a cut, the limit
of the numerical evaluation there: from above for $W_k$, from below
for $K$, $E$ and ${}_2F_1$). The mark is a fact about the argument; it
is kept when the generator is copied or absorbed into another tower.
If the realness is not decided and the point may lie on a cut, the
result is `GR_UNABLE`. $\log \Gamma(x)$ is not a generator but
$\log(\Gamma(x)) + 2\pi i k$ with $k$ read from enclosures; its cut is
the negative real axis, and an $x$ whose enclosure meets it is tested
in the same way, the value at a real $x$ being the limit from above
(imaginary part $-\pi \lceil -x \rceil$).

The position of the argument of a logarithm or of a root with respect
to the cut is read from an enclosure, at doubling precisions up to the
limit of the numerical separation of the argument
([](algorithms/exact/zero-testing#prec-limit)) when the enclosure
contains zero. The argument of the logarithm in $\overline{\log\Gamma(-3
+ i e^{-267})}$ has $e^{2\pi e^{-267}} - 1$ in its denominator and no
finite enclosure below 400 bits: its limit is 2800 bits, from the
degree 7 in $e^{-267}$. Likewise
the algebraic number $j(1/3 + i) = 260.4 - 210.0 i$, a polynomial of
degree 11 with coefficients of 30 digits in its generator, has no
accurate digit at the default precision, and the conjugates of its
square root and of its logarithm (hence its argument) could not be
computed.

*The images are cached.* The image of a generator under conjugation is
an element of a tower which extends the generator's (by $F(\overline
u)$, or by a conjugate root), and each of `gr_conj`, `gr_re`, `gr_im`,
`gr_abs` and `gr_arg` needs the images of the generators of its
argument. The context keeps the last 64 nontrivial images, by the
identifier of the definition of the generator, in the tower of the
result of the conjugation that computed them, so that the following
operations on elements of that tower find the images there without
merging towers again. Without the cache, each operation on an element
of a field containing $\operatorname{asin}(u)$, for a $u$ next to the
cut, took 1.7 s, the time of rebuilding and merging the image of the
logarithm of the definition.

`gr_re`, `gr_im`, `gr_arg`, `gr_abs` (as $\sqrt{x\overline x}$) and
`gr_sgn` (as $x/|x|$) follow. For a real $x$ they are decided by the
sign of $x$: $|x| = \pm x$, $\operatorname{sgn} x \in \{-1, 0, 1\}$,
$\arg x \in \{0, \pi\}$. The general formulas are valid for real
numbers too, but $x/\sqrt{x^2}$ is a division in the field of $x$:
for $x = \sin(6\pi/43) - \pi - 4/3$ it did not finish in a minute,
in the real field (an inverse in $\mathbb{Q}(\tan(\pi/43))(\pi)$) and
in the complex field.

*Absolute values of exponentials.* For $x = m y$ with $m = \prod_j
g_j^{e_j}$ the monomial content of $x$ in its exponential generators
$g_j = e^{u_j}$ (the lowest exponents in the numerator minus those in
the denominator; an exponential which became algebraic over other
generators counts, being $e^{u_j}$ still),

$$
|x| = \prod_j \bigl(e^{\operatorname{Re} u_j}\bigr)^{e_j}\, |y| ,
$$

where $e^{\operatorname{Re} u_j}$ is $g_j$ itself for a real $u_j$ (so
that a negative exponent is an inverse power of the generator, not a
new exponential $e^{-u_j}$) and 1 for a purely imaginary one. So
$|e^z| = e^{\operatorname{Re} z}$ by construction, an exponential with a
real argument, where
$\sqrt{e^z e^{\overline z}}$ is an algebraic generator over a field
with both exponentials, whose relation to $e^{\operatorname{Re} z}$ the
zero test has to find. It did not for $z = \frac95 W(\frac25) + i
(\Gamma(\frac56) + 5)$ in a field which held $|z|$, another square
root.

*Absolute values of fractions.* For a fraction $x = N/D$ whose
denominator is not a rational number, $|x| = |N|/|D|$: the square root
of $x \overline x$ would otherwise be looked for, and adjoined, as that
of a fraction of its own, unrelated to $|N|$ and $|D|$ until a zero
test relates them. When $1/x$ is a polynomial in the generators, which
is the case for an inverse $x = 1/z$ whose denominator was rationalized
($x = z^\sigma/N(z)$, and neither $|z^\sigma|$ nor $|N(z)|$ is in the
field of $|z|$ in general), $|x| = 1/|1/x|$, with the square root that
$|z|$ has or will have. The inverse is computed for this by the norms of
the flat representation only. For $z = \operatorname{Li}_2(1/4 + 5i/3)$,
whose expression in the generators is a polynomial with $i$ and
logarithms of Gaussian primes, $|1/z|$ took 44 s and takes 6 ms, as
$|z|$ does, and $|1/z| = 1/|z|$ holds by construction.

*How realness is decided.* In the complex field, an operation that
needs a real argument (`gr_cmp`, `gr_sgn`, `gr_abs` as above) tests it,
in this order (the rounding functions and `gr_csgn` do not: they are
defined through the real part, see below):

1. $x$ is fixed by the conjugation map of its tower, when conjugation
   is a map of exponents there: the image is compared with $x$ as a
   reduced fraction, and no enclosure of $x$ is computed (for a large
   element the enclosure costs several times more than the map);
2. an enclosure of $x$ has an exactly zero imaginary part, which is
   the case when all the generators involved have real enclosures, or
   an imaginary part which excludes zero (at doubling precisions up to
   the limit of [](algorithms/exact/zero-testing#prec-limit), so that
   an imaginary part $10^{-19}$ is seen without the conjugate);
3. $\overline x = x$ is tested exactly, with the conjugate built from
   the images of the generators, which may adjoin generators and merge
   towers.

*Realness is proved once.* The quantities derived from the
argument ($x - y$, $\operatorname{Re} x$, $x + \overline x$) are real
by construction and are not tested again
(`_tca_real_sign_known_locked`). In a real field the arguments of an
outermost operation are elements of the field, and are not tested at
all (the test is free when the generators are real, but an element of
a real field may involve non-real generators: $\sin(\operatorname{atan}
(-3/2)/2)$ with exponential forms is an element of $\mathbb{Q}(13^{1/4},
\zeta_8, \sqrt{3 + 2i})$, and each test of it took 0.05 s).

The trigonometric and hyperbolic functions and their inverses are
expressed through $\exp$, $\log$ and $\sqrt{\cdot}$ in the complex field
(the inverse functions being checked against the principal branch
numerically, with `GR_UNABLE` on the branch cuts).

*Rounding functions.* `gr_floor`, `gr_ceil`, `gr_trunc` and `gr_nint`
act on the real part of their argument, as for `qqbar` and `acb`, and
neither test whether the argument is real nor compute its real part
as an element. Each of them is constant between its jumps (the
integers; the half-integers for `gr_nint`), so one enclosure of $x$
answers when the enclosure of $\operatorname{Re} x$ contains no jump:
the two ends round to the same integer. Otherwise the precision is
doubled up to the limit of
[](algorithms/exact/zero-testing#prec-limit), and when one jump $b$ is
still inside, the sign of $\operatorname{Re}(x - b)$ is computed
exactly ([](#cmp-parts): the conjugation map, an enclosure, or $x - b
+ \overline{x - b}$) and decides between the two values, with the tie
of `gr_nint` going to the even one. The exact step is taken when
$\operatorname{Re} x$ is an integer or a half-integer, or closer to
one than the precision limit resolves; an enclosure with several jumps
inside is refined further. (The enclosure used to give a candidate $n
= \lfloor m \rfloor$ from its midpoint $m$, which was then verified by
the exact signs of $x - n$ and $x - n - 1$ for a real $x$, after a
proof that $x$ is real or the computation of $\operatorname{Re} x$:
three enclosures of elements where one suffices, and for an argument
which is not real, its conjugate. The floor of a fraction of 17,000
terms took 0.35 s and takes 0.07 s, the time of its enclosure.)
`gr_csgn` is two signs of parts in the same way.

`gr_cmp` is decided for real elements by enclosures and the exact sign
of the difference.

### Signs and comparisons of parts {#cmp-parts}

`gr_sgn_re`, `gr_sgn_im`, `gr_cmp_re`, `gr_cmp_im`, `gr_cmpabs_re`,
`gr_cmpabs_im` and `gr_cmpabs` answer with an integer $-1$, $0$ or $1$
(as `qqbar_sgn_re`, ..., `qqbar_cmpabs` do for algebraic numbers), and
do not compute the parts they compare unless they must.

*The sign of a part* of $x$:

1. by the conjugation map of the tower of $x$, without an enclosure:
   $x$ fixed by it is real, $x$ mapped to $-x$ is purely imaginary, so
   one of the two parts is zero and the other is $x$ or $x/i$, a real
   number whose sign is taken as below;
2. by enclosures of $x$, up to the limit of
   [](algorithms/exact/zero-testing#prec-limit): the part is positive,
   negative, or exactly zero;
3. as the sign of the real number $x + \overline x$ or $(x - \overline
   x)/i$.

Only the last step computes a conjugate.

*The sign of a real number* $x$ is read from enclosures; when they
contain zero up to the limit of $x$, the exact zero test is tried once,
and if it does not decide the enclosures continue to
`GR_TOWER_OPT_NUMERIC_PREC_LIMIT`.

*Comparisons.* The parts (or the absolute values) of $x$ and $y$ are
compared by enclosures of $x$ and $y$, each in its own tower, up to the
larger of their two limits (1024 bits at most: the exact comparison
evaluates the difference at the same precisions). Forming $x - y$
merges the towers: two
roots of a polynomial of degree 20 are ordered here without their
compositum. When the enclosures do not decide:

- `gr_cmp_re`, `gr_cmp_im`: the sign of the part of $x - y$ (one
  difference and at most one conjugate, where $\operatorname{Re} x -
  \operatorname{Re} y$ computed from the parts takes two conjugates);
- `gr_cmpabs_re`, `gr_cmpabs_im`: with the signs $s$, $t$ of the two
  parts, the sign of the part of $s x - t y$; a part which is zero is
  the smaller one unless both are;
- `gr_cmpabs`: for two real numbers (by the conjugation map, or in a
  real field) as `gr_cmpabs_re`; otherwise the sign of $x \overline x -
  y \overline y$;
- `gr_csgn`: the sign of the real part, then of the imaginary part.

For random pairs of elements of a field with eight generators (the test
`t-arith`), every one of these is decided, and agrees with the
comparison of the parts computed as elements.

In the generic interface (`gr.h`) the six functions for the parts have
fallbacks which compute `gr_re` and `gr_im` and call `gr_cmp` or
`gr_cmpabs` (in an ordered ring they compare the elements themselves),
and `qqbar`, `acb`, `acf`, `fmpzi` and the generic complex rings
overload them.

Relations found in one tower are shared: when towers are merged,
generators are identified by their definitions (arguments compared
exactly), so that $\exp(ia)$ computed twice is one generator.

## Exponential forms in real fields {#exp-real}

The tangent forms are dense where the exponential forms are sparse: a
multiple $cA$ of an angle is a rational function of degree $2|c|$ in
$\tan(A/2)$ and the monomial $(e^{iA})^c$, and the minimal polynomial
of $\tan(\pi/M)$ is dense where sines and cosines are sums of two roots
of unity. Angles in a large ratio and rational multiples of $\pi$ with
large composite denominators are therefore slow in the real fields:

| Problem | Real field, tangent | Real field, exponential | Complex field |
| --- | --- | --- | --- |
| $\cos 2^{12}$ by twelve double angles | undecided (13 s) | 2 ms | 1 ms |
| $\cos 2 > \cos 2 - (1 - \cos\frac{1}{1000})$ | 4 to 8 s | 2 ms | 4 ms |
| $\prod_{k \le 48} 2\sin(\pi k/97) = \sqrt{97}$ | 0.5 s | 0.2 s | 5 ms |
| $\sum_{n \le 64} \cos n$ in closed form | 0.1 s | 0.8 s | 0.9 s |

With the option `GR_TOWER_OPT_TRIG_FORM` set to
`GR_TOWER_TRIG_EXPONENTIAL_REAL` (experimental), the trigonometric
functions and their inverses in a real field take the forms of the
complex field. Nothing else changes: the views already restrict only
the outermost operation ([](#views)), so that the arguments and results
are real numbers, domain errors are reported as before ($\sqrt{-1}$,
$\operatorname{acos} 2$), and comparisons and rounding functions act on
enclosures and exact sign tests. The elements are real numbers whose
representation involves the non-real generators $i$, $e^{iA}$ and
logarithms of non-real numbers.

In a test of 4715 random problems of comparison and rounding (integers
in disguise, ties, near-integers, order relations between close
numbers; `stepfuzz.py`), each run in the three fields with the same
expected answers, no answer differed. The times per problem:

| Field | Median | 90% | 99% | Largest | Total |
| --- | --- | --- | --- | --- | --- |
| real, tangent | 0.2 ms | 1.5 ms | 20 ms | 10 s, and one above 30 s | 26 s |
| real, exponential | 0.3 ms | 1.7 ms | 34 ms | 3.4 s | 15 s |
| complex | 0.5 ms | 4.6 ms | 64 ms | 28 s | 54 s |

The tangent forms are slightly faster on most problems and much slower
on a few (the five slowest problems take 20 of the 26 s); the complex
field pays for proving that its arguments are real ([](#conj)), and 28
of its 54 s are one problem. Two identities of the random zero tests
that did not finish in 90 s with tangent forms, $B(18/11, 8/9) =
\Gamma(18/11)\Gamma(8/9)/\Gamma(250/99)$ and the addition formula for
$\tan(-\frac12 + \frac57\operatorname{atan} 9^{1/5})$, take 0.03 s and
3.8 s with exponential forms. The sum of cosines of the first table
shows that the exponential forms are not uniformly better: they are
eight times slower there.

*What is missing.* An element of a real field with exponential forms
prints with its non-real generators, as $(t_1^2 + 1)/(2t_1)$ with $t_1 =
e^{i}$ for $\cos 1$, which is not an expression that the real field
can parse. A real expression exists: conjugation acts on the generators
by $i \mapsto -i$, $e^{iA} \mapsto e^{-iA}$ for real $A$, and fixes the
real generators, and an element fixed by it is, after its denominator
$D$ is replaced by $D\overline D$, a combination with real coefficients
of the functions $\cos(k \cdot A)$ and $\sin(k \cdot A)$ of integer
combinations of the angles, one pair for each pair of conjugate
monomials $\prod_j e^{i k_j A_j}$ and $\prod_j e^{-i k_j A_j}$. These
functions, not the single number $x + \overline x$, are the real
generators of the fixed field: for one angle it is $K(\cos A, \sin A)$,
of degree 2 over $K(e^{iA} + e^{-iA})$. Printing in this basis is not
implemented.

## Use in FLINT {#use}

- `gr_ctx_init_tca` with `TCA_REAL` and `TCA_ALGEBRAIC`, and
  `gr_ctx_init_tca_view`, create the subfields ([](tca#contexts)).
- The generators $\tan(\pi/M)$ have the kind `GR_TOWER_TAN_PI`; merges
  in a state with a real view use `GR_TOWER_MERGE_REAL_FIRST`.
- `src/tca/real.c` and `src/tca/conj.c` implement the real forms and
  conjugation.
