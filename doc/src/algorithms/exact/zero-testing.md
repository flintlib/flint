---
title: Zero testing
summary: Why deciding x = 0 is hard for exact real and complex numbers and what is known about decidability; how `tca` proves x ≠ 0 numerically and x = 0 exactly, by dynamic evaluation for algebraic numbers and by Richardson's algorithm (relation searches between the generators, proved and eliminated) for exponentials, logarithms and trigonometric functions; and the zero test of the legacy Calcium design.
complexity: Proving $x \ne 0$ costs evaluations at doubling precisions up to about $-\log_2 |x|$ bits; proving $x = 0$ costs one evaluation at the precision limit of the round plus the exact tests, of which a relation search costs LLL reductions of dimension at most the number of generators involved plus one, and dynamic evaluation the inversions and refinements of the tower.
order: 40
---

The zero test is the core of exact real and complex arithmetic. Every
decision of tower arithmetic ([](tca)), from comparisons and
divisions to degrees of polynomials and ranks of matrices, reduces to
deciding whether some number $x$ equals zero. This page describes the
zero test of the `tca` fields ([](#tca)) and, at the end, that of
Calcium, the legacy implementation of tower arithmetic ([](ca),
[](#legacy)).

## Decidability {#decidability}

For algebraic numbers the problem is decidable. A number given by an
expression with rational numbers, arithmetic operations and roots can
be decided in two ways:

- it is evaluated to its minimal polynomial and an isolating ball (see
  [](algorithms/exact/qqbar-arithmetic)), and it is zero if and only if
  the minimal polynomial is $t$;
- or it is decided by dynamic evaluation in a tower, without computing
  any minimal polynomial
  ([](algorithms/exact/dynamic-evaluation#thm-complete)).

With transcendental functions the situation is different. Richardson
[@Ric1968] showed that it is undecidable whether an expression built
from a variable $x$, rational numbers, $\pi$, $\log 2$, $+$, $\times$,
$\sin$ and $|\cdot|$ vanishes identically on $\mathbb{R}$.

For *constants*, the *constant problem* asks whether equality of numbers
built from rational numbers with arithmetic, $\exp$ and $\log$ is
decidable. Richardson [@Ric1992; @RF1994; @Ric1997; @Ric2007] gave
algorithms for such exp-log constants that are correct whenever they
terminate and that terminate if Schanuel's conjecture holds; see also van
der Hoeven [@vdH2006]. The structure theorems of Risch [@Ris1979] and of
Rothstein and Caviness [@RC1979] are the foundation of this approach.

Schanuel's conjecture has been proved [@OAI2026], so that these
algorithms decide equality of exp-log constants, and questions such as
the transcendence of $e + \pi$ are settled: $e$ and $\pi$ are
algebraically independent.

::: theorem Schanuel {#thm-schanuel}
If $z_1, \ldots, z_n \in \mathbb{C}$ are linearly independent over
$\mathbb{Q}$, then $\operatorname{trdeg}_{\mathbb{Q}} \mathbb{Q}(z_1,
\ldots, z_n, e^{z_1}, \ldots, e^{z_n}) \ge n$.
:::

Lang [@Lan1966] states the conjecture and derives classical
consequences; Ax proved its analogue for power series [@Ax1971]. The
proof [@OAI2026] treats $z$ as an integral of $du/u$ along a path from 1
to $e^z$ and uses arithmetic estimates for periods; the statement is
also formalized in Lean.

The way the theorem is used in exact computation goes back to
Richardson. For a tower whose transcendental generators are exponentials
$e^{u_j}$ and logarithms $\log v_j$, define the *log side* as the
multiset of numbers $u_j$ and $\log v_j$, together with $2\pi i$ when
$\pi$ and $i$ are both present in the tower.

::: proposition {#prop-schanuel-towers}
Let $T$ be a tower over $\mathbb{Q}$ whose
transcendental generators are $e^{u_1}, \ldots, e^{u_a}, \log v_1,
\ldots, \log v_b$, all other generators being algebraic. If the numbers
$u_1, \ldots, u_a, \log v_1, \ldots, \log v_b$ are linearly independent
over $\mathbb{Q}$, then the transcendental generators are algebraically
independent over $\overline{\mathbb{Q}}$.
:::

::: proof
Put $z = (u_1, \ldots, u_a, \log v_1, \ldots, \log v_b)$. The field
$\mathbb{Q}(z, e^z)$ is contained in the field generated over
$\mathbb{Q}$ by the generators of $T$, since each $u_j$ and $v_j$ lies
in the field of the earlier generators and $e^{\log v_j} = v_j$. That
field is algebraic over $\mathbb{Q}(e^{u_1}, \ldots, e^{u_a}, \log v_1,
\ldots, \log v_b)$. By [](#thm-schanuel) its transcendence degree is at
least $a + b$, so the $a + b$ transcendental generators are
algebraically independent.
:::

Hence an element of a tower that reduces to a nonzero rational function
of the transcendental generators (the outcome we call *field-nonzero*)
is a nonzero number *unless* the log side satisfies a nontrivial
$\mathbb{Q}$-linear relation. The zero test looks for such a relation.

- When one exists (if the element is zero, there must be one), it is
  eventually found by integer relation search at sufficient precision
  and verified exactly; it is then used to eliminate a generator.
- When none exists, the element is nonzero, and numerical evaluation at
  increasing precision eventually proves it.

The theorem thus guarantees that the alternation between the two
searches terminates. It is also used to conclude, without numerical
evaluation, when the absence of a relation on the log side can be proved
exactly ([](#lem-schanuel-baker)).

*Example (an exponential becomes algebraic).* Let $u = \exp(\tfrac12
\log 2 + 1)$ and $v = \sqrt 2 e$. In a fresh context $u$ is a generator
$t_2 = \exp((t_1 + 2)/2)$ over $t_1 = \log 2$, both of status Schanuel
(independent unless the log side has a relation). When the towers are
merged to form $u - v$, the log side $\{\log 2, \tfrac12\log 2 + 1,
1\}$ (without $2\pi i$: neither $\pi$ nor $i$ occurs) satisfies

$$
2\bigl(\tfrac12 \log 2 + 1\bigr) - \log 2 - 2 \cdot 1 = 0, \qquad \text{that is,} \qquad t_2^2 = 2e^2,
$$

and $e$ enters the tower not as a transcendental generator but as an
algebraic one, $t_3 = e$, with the dynamic modulus $x^2 - t_2^2/2$ over
$\mathbb{Q}(t_1, t_2)(\sqrt 2)$.

The difference $t_2 - \sqrt 2 t_3$ is a zero divisor of the tower, since
$(t_2 - \sqrt 2 t_3)(t_2 + \sqrt 2 t_3) = t_2^2 - 2t_3^2 \equiv 0$. The
zero test refines the modulus to the factor $x - \tfrac{\sqrt 2}{2} t_2$
that vanishes at $e$
([](algorithms/exact/dynamic-evaluation#lem-split)), and returns
`T_TRUE`.

For generators whose arguments are algebraic numbers, the absence of a
relation on the log side can be decided exactly, which together with
Baker's theorem on linear forms in logarithms [@Bak1975] gives a proof of
independence:

::: lemma Schanuel–Baker rule {#lem-schanuel-baker}
Let $t_1, \ldots, t_n$ be transcendental generators of a tower, each
equal to $\pi$, to $e^u$ or $\tan u$ with $u$ algebraic, or to $\log v$
or $\operatorname{atan} v$ with $v$ algebraic, and suppose:

1. the $u$ of the exponentials, and those of the tangents, are linearly
   independent over $\mathbb{Q}$ (exponentials and tangents not both
   occurring), and
2. the numbers $v$ of the logarithms and $(1 + iv)/(1 - iv)$ of the
   arctangents are multiplicatively independent modulo roots of unity,
   unless there is only one of them and $\pi$ is not among the $t_j$.

Then $t_1, \ldots, t_n$ are algebraically independent over
$\overline{\mathbb{Q}}$.
:::

::: proof
Let $z$ consist of the $u$ of the exponentials, $2iu$ for the tangents,
the logarithms $\log v$, $2i \operatorname{atan} v = \log((1 + iv)/(1 -
iv))$, and $2\pi i = 2\log(-1)$ if $\pi$ occurs. By the second condition
the logarithms of algebraic numbers in $z$, with $\log(-1)$, are
linearly independent over $\mathbb{Q}$ (a relation would make a product
of powers of the numbers a root of unity), so by Baker's theorem they
are linearly independent over $\overline{\mathbb{Q}}$ together with 1. A
rational relation between the entries of $z$, whose algebraic entries
combine to an algebraic coefficient of 1, therefore involves only the
$u$, and it is trivial by the first condition. By [](#thm-schanuel),
$\mathbb{Q}(z, e^z)$ has transcendence degree at least $n$; it is
contained in the algebraic closure of $\mathbb{Q}(t_1, \ldots, t_n)$
($\tan u$ is a rational function of $i$ and $e^{2iu}$), so the $t_j$ are
independent.
:::

Both conditions are decided exactly.

- The first is linear algebra over $\mathbb{Q}$ on the coordinates of
  the $u$ in their number field, in which the reduced representation is
  canonical when the algebraic steps are proven.
- The second uses the valuations at the Gaussian primes when the $v$ are
  Gaussian rational numbers, which is the form of the logarithms of
  rational and Gaussian rational numbers in a `tca` field
  ([](algorithms/exact/field-towers#logarithms)): $\mathbb{Z}[i]$ is a
  principal ideal domain whose units are the roots of unity, so the
  numbers are multiplicatively independent modulo roots of unity if and
  only if their valuation vectors are linearly independent. Other cases
  of the second condition, which need the $S$-units of general number
  fields, are not attempted.

With a single generator over a number field the rule is the
Hermite–Lindemann theorem (Lindemann's for $\pi$).

The zero test applies the rule to the generators an element involves
([](#involved)): when they are independent and the involved algebraic
steps are proven, the reduced representation is canonical and a nonzero
numerator is a nonzero number. This decides $e^{10^{-10000}} - 1 \ne 0$
at once, where numerical evaluation would need about 33000 bits, and
equally $\pi \log 2 \, (e^{\varepsilon} - 1) \ne 0$ and $e^{\varepsilon} +
e^{\sqrt 2 \varepsilon} - 2 \ne 0$ for $\varepsilon = 10^{-10^6}$, which
are beyond any reasonable precision.

The rule does not apply when a relation exists: a relation such as
$e^{1 + \sqrt 2} e^{1 - \sqrt 2} = e^2$ fails the first condition, and
Machin's formula the second.

Values of $\Gamma$ at rationals and other special values are treated by
the conjectural relations of
[](algorithms/exact/tower-special-functions). Known transcendence
results such as the algebraic independence of $\pi$, $e^\pi$ and
$\Gamma(1/4)$ [@Nes1996] or of $\pi$ and $\Gamma(1/3)$ [@Chu1984] are
consistent with, but not needed by, the implementation.

For the values of other special functions, the known relations come
from functional equations, special values and transformations.
Conjectures such as that of Rohrlich and Lang for the gamma function at
rational arguments assert that these are all
([](algorithms/exact/tower-special-functions#principles)).

`tca` implements Richardson's approach throughout: *every answer is
proved; conjectures affect only completeness*. The implementation never
returns `T_TRUE` or `T_FALSE` on the strength of a conjecture or a
heuristic. When a conjecture is false or a resource limit is reached,
the outcome is `T_UNKNOWN` (`GR_UNABLE` for operations), never a wrong
answer.

## Proving inequality {#numerical}

If $x \ne 0$, then evaluating $x$ in ball arithmetic at a sufficiently
high precision gives a ball that excludes zero: the radius of the
computed ball tends to zero as the precision grows, for the operations
that occur, as long as no function is evaluated on a branch cut or at a
singularity. A ball that excludes zero is a proof.

The enclosures of the generators of a tower are computed recursively
from their definitions, refined by interval Newton iteration for
algebraic generators, and cached ([](gr_tower#numerical-evaluation)); an
element is evaluated from them (`gr_tower_flat_get_acb`).

The required precision is about $-\log_2 |x|$ plus the precision lost in
the evaluation, so numbers that are extremely close to zero without
being zero are expensive. Ramanujan's constant $e^{\pi \sqrt{163}} -
640320^3 - 744 \approx -7.5 \cdot 10^{-13}$ needs about 100 bits and is
decided numerically before any exact stage is entered.

Numerical evaluation alone can never prove $x = 0$: a ball containing
zero is compatible with both answers.

### How much precision before an exact method {#prec-limit}

An enclosure that contains zero says nothing, and the question is when
to stop asking for better ones and use an exact method (the zero test,
a conjugate, a difference of two elements in a merged tower). The
enclosures are tried at 64 bits and at doubling precisions up to a
limit which depends on the element (`gr_tower_flat_prec_limit`):

$$
L(x) = 64 + \max_{P \in \{N, D\}} \Bigl( h(P) + \lceil \log_2 n(P) \rceil
  + \sum_g \deg_g(P)\, w(g) \Bigr), \qquad
w(g) = \bigl|\log_2 |g|\bigr| + b(g),
$$

for $x = N/D$, where $h$ is the number of bits of the largest
coefficient, $n$ the number of terms, the sum is over the generators,
and $b(g)$ is the number of bits of the largest coefficient in the
arguments that define $g$ (ignored below 8 bits, as is $|\log_2 |g||
\le 1$). The limit is kept between half and 64 times
`GR_TOWER_OPT_PREC_LIMIT` (128 and 16384 bits), and lowered for very
large elements so that the number of terms times the precision stays
below $2^{28}$.

The quantity in parentheses is the dynamic range of the terms of $P$: a
sum cannot be separated from zero by an enclosure of fewer bits than
its terms differ by, and cancellation which is structural leaves a
value of the size of the smallest terms.

- $(\cos 1 + \cos\sqrt 2 + \cos\log 2 - q)^{12}$ with $q$ a 40-bit
  approximation of the sum is $2^{-495}$, a dense polynomial of 2625
  terms in three exponentials with coefficients of 476 bits. It is
  separated at 1024 bits.
- A polynomial of degree 7 in $e^{-267} \approx 2^{-385}$ spans 2700
  bits whatever its coefficients.
- $e^{10^{-200}} - 1$ has one generator, which is 1 to 664 bits, defined
  by a number of 665 bits; $\operatorname{atan}(10^{-19})$ is a
  combination of logarithms of Gaussian integers of 60 bits which
  cancels to 63 bits.

Conversely, a sum of five terms with coefficients of five bits which
contains zero at 128 bits is zero for all practical purposes, and the
exact test is the cheaper way to prove it.

The limit replaces a fixed one of 256 bits (and a fixed point of 512
bits at which the sign of a real number went to the exact zero test).
On the catalog of [](#decided), the fixed limit was rarely what sent a
nonzero number to an exact test: of 34864 zero tests, 33925 are decided
by the representation (a zero numerator, or a nonzero one in a tower
whose generators are all proven), 811 by the first enclosure or the
structure theorem, and 128 reach the exact stage, of which 124 are
zeros. In two random samples of the test of complex parts (38482
tests), 461 are decided at 128 or 256 bits and 722 reach the exact
stage, 717 of them zeros. Elements with large coefficients are another
matter. For $(c - q)^n$ expanded, with $c$ a sum of cosines or of
constants and $q$ a 40-bit approximation, the zero test took:

| $c$ | $n$ | terms | bits | value | $L(x)$ | fixed limit | with $L(x)$ |
|---|---|---|---|---|---|---|---|
| $\cos 1 + \cos\sqrt 2 + \cos\log 2$ | 12 | 2625 | 476 | $2^{-495}$ | 552 | 0.070 s | 0.016 s |
| | 24 | 19649 | 957 | $2^{-991}$ | 1036 | 0.97 s | 0.23 s |
| | 40 | 88641 | 1598 | $2^{-1651}$ | 1679 | 7.7 s | 1.7 s |
| $\cos 1 + \cos\sqrt 2 + \cos\log 2 + \cos\pi^2$ | 20 | 118721 | 835 | $2^{-806}$ | 916 | 8.7 s | 1.6 s |
| $e + \pi + \log 2 + \zeta(3)$ | 30 | 46376 | 1269 | $2^{-1212}$ | 1349 | 1.75 s | 0.22 s |

and the sign, a comparison with zero and the floor changed in the same
proportion. The time that remains is that of the enclosure at the
precision which decides.

The limit is used by the numerical stage of the zero test, by the sign
of a real number (the exact zero test is tried when the enclosures
contain zero up to $L(x)$, and the enclosures continue afterwards), by
the comparisons of [](algorithms/exact/tower-real-fields#cmp-parts), by
the realness test, by the position of the argument of a logarithm or a
root with respect to its branch cut when it is conjugated, and by the
choice of the sign of a square root.

For a zero the enclosures up to $L$ are wasted, and they are not
computed twice: a zero test which is restarted because the relation
search changed the tower skips the precisions it has had
(`gr_tower_flat_num_is_zero_tried`), and the enclosures of two elements
of different towers, which are compared before the towers are merged,
stop at 1024 bits, since the zero test of the difference evaluates it
at the same precisions. The catalog problem which is undecided ($\cos
4096$ as a polynomial of degree 8192 in $\tan\frac12$ with
coefficients of thousands of bits) takes 19 s instead of 18 s to remain
undecided.

## The zero test of `tca` fields {#tca}

An element $x$ of a `tca` field is a fraction $p/q$ in the flat
representation of a tower
([](algorithms/exact/field-towers#representations)), and $x = 0$ if and
only if the reduced numerator $p$ vanishes at the generators.
[](#alg-tower-zero) summarizes the zero test as it is run on a flat
element of a tower. The fields add a few shortcuts before it:

- rational elements and dense elements of proven number fields are
  canonical;
- comparisons of enclosures between elements of different towers avoid
  merging towers merely to learn that two numbers differ.

The sections below explain the individual stages.

::: algorithm Zero test of a flat element (outline) {#alg-tower-zero}
**Input:** an element $x$ of a tower $T$.

**Output:** `T_TRUE`, `T_FALSE` or `T_UNKNOWN`.

1. Reduce $x$ modulo the triangular set; if the numerator is 0, return
   `T_TRUE`.
2. If an enclosure of $x$ at low precision excludes 0, return `T_FALSE`.
3. Restrict attention to the generators $x$ involves, closed under the
   dependencies of their definitions and moduli ([](#involved)).
4. Try cheap irreducibility certificates for the involved dynamic steps
   ([](algorithms/exact/dynamic-evaluation#certificates)).
5. If $x$ is algebraic, the tower is large and $x$ splits into parts with
   disjoint generators, return the split zero test ([](#split)).
6. If the numerator is linear in an algebraic generator of degree at
   most 16, try the norm test of [](#linear-root); if it proves the
   numerator zero, return `T_TRUE`.
7. Run the field zero test in the nested representation, refining by
   dynamic evaluation ([](algorithms/exact/dynamic-evaluation#alg-d5)),
   with the outcome `T_TRUE`, `T_FALSE` or *field-nonzero*.
8. If field-nonzero: if the involved transcendental generators are proven
   independent, by their status or by [](#lem-schanuel-baker), return
   `T_FALSE`.
   Otherwise run the relation rounds: the Hurwitz and polygamma
   relations, gamma at rationals, gamma and polygamma on lines, the
   elliptic and dilogarithm relations
   ([](algorithms/exact/tower-special-functions)), then the logarithmic
   (and, in real towers, angular) integer relation search ([](#richardson),
   [](#angles)). If a verified relation was found, eliminate the top
   generator in place ([](#elimination)) and go to step 1.
9. Evaluate $x$ at increasing precision up to
   `GR_TOWER_OPT_NUMERIC_PREC_LIMIT` ([](#precision)); return `T_FALSE` if
   an enclosure excludes 0, else `T_UNKNOWN`.
:::

::: theorem Soundness {#thm-tower-zero}
Every `T_TRUE` or `T_FALSE` answer of [](#alg-tower-zero) is correct.
:::

::: proof
`T_TRUE` is returned by step 6 according to [](#lem-linear-root), and
otherwise only when the reduced representative is zero in a
ring all of whose relations are true relations among the values: the
moduli vanish at the generator values, and refinements and eliminations
preserve this, as each new modulus is verified to vanish at the
generator — refinements by
[](algorithms/exact/dynamic-evaluation#lem-split), eliminations by an
exact verification of the relation ([](#richardson)). `T_FALSE` is
returned only when an enclosure excludes zero, when the ring is proven
to be a field in which the evaluation map is injective on the involved
generators, when $x$ is a unit
([](algorithms/exact/dynamic-evaluation#thm-complete)), or by the
theorems of transcendence cited above, among them [](#thm-schanuel).
:::

::: theorem Completeness {#thm-tower-complete}
Let $T$ be a tower over $\mathbb{Q}$ whose transcendental generators are
exponentials and logarithms, and assume that no precision or size limit
is reached. Then [](#alg-tower-zero) terminates with `T_TRUE` or
`T_FALSE` for every element of $T$.
:::

::: proof
(Sketch.) Each elimination reduces the number of transcendental
generators by one (the insertion of a primitive exponential adds one
generator and turns two into algebraic ones), so there are at most $r$
eliminations. Between eliminations, the algebraic part terminates by
[](algorithms/exact/dynamic-evaluation#thm-complete). If $x$ is
field-nonzero and $x = 0$, the transcendental generators involved are
algebraically dependent over $\overline{\mathbb{Q}}$, so by
[](#prop-schanuel-towers) the log side satisfies a nontrivial
$\mathbb{Q}$-linear relation, which an integer relation algorithm finds
once the precision is large compared with the size of the relation, and
which then verifies. If $x \ne 0$, numerical evaluation at sufficient
precision excludes zero.
:::

With special function generators the corresponding statements hold for
the relations that each round knows (the distribution relations of
$\Gamma$, the Hurwitz zeta values, and so on), and completeness rests on
the conjectures that these generate all relations.

In the unlimited mode ([](algorithms/exact/effort-limits)) the precision
and size limits grow, so that the hypothesis "no limit is reached" holds
for every zero test that terminates at all. For towers of exponentials
and logarithms the zero test is then a decision procedure.

*Example (a run of the zero test).* Build a fixed tower with the
generators $a = \sqrt 2$, $t_1 = e$, $t_2 = e^{1+a}$, $t_3 = e^{1-a}$, in
this order, and test $x = e^{1+\sqrt 2}e^{1-\sqrt 2} - e^2$, that is, $x =
t_2t_3 - t_1^2$, with `gr_tower_flat_num_is_zero`.

- Step 1: the reduced numerator $t_3t_2 - t_1^2$ is not 0.
- Step 2: the enclosure of $x$ at 256 bits has radius about $2 \cdot
  10^{-76}$ and contains 0.
- Step 3: all four generators are involved ($a$ through the definitions
  of $t_2$ and $t_3$).
- Steps 4 and 6: the step of $a$ is proven; in the field $\mathbb{Q}(t_1,
  t_2, t_3)(\sqrt 2)$, $x$ is a nonzero element, and the outcome is
  field-nonzero.
- Step 7: the exponentials are not proven independent, and
  [](#lem-schanuel-baker) does not apply, since their arguments are
  linearly dependent over $\mathbb{Q}$. The relation rounds run:
  - The log side consists of the arguments $1$, $1 + \sqrt 2$, $1 -
    \sqrt 2$, and LLL at 64 bits returns the single relation $(-2, 1,
    1)$.
  - Its top generator $t_3$ is an exponential, and the relation is
    verified by the zero test of $-2 + (1 + a) + (1 - a)$ in
    $\mathbb{Q}(a)$, whose numerator reduces to 0.
  - The coefficient of $t_3$ is 1, so $t_3$ becomes algebraic with the
    linear modulus $x - t_1^2/t_2$ (with the option
    `GR_TOWER_OPT_VERBOSE`, the implementation prints `t3 = t1^2/t2`).
- Step 1 again: $x$ now reduces to 0, and the answer is `T_TRUE`.

### Involved generators {#involved}

The zero test, the relation search and root finding consider only the
generators that the element involves, together with the generators that
their definitions and moduli involve. Searching over the whole tower
would have two kinds of cost:

- In long-running contexts a tower accumulates unrelated generators,
  and searches over all of them would dominate.
- Worse, a relation found among unrelated generators may be eliminated
  in a way that blocks the relevant one. With $\exp(i)$ in the tower, a
  test of $\operatorname{atan}(\tan(260515)) - 260515 + 82924\pi$ over
  the whole tower finds $\exp(260515i) = \exp(i)^{260515}$, eliminates
  it, and cannot proceed.

Likewise, a conjectural logarithm elsewhere in the tower must not
prevent the conclusion that an element involving only proven generators
is nonzero.

*Example (three of seven generators).* A fixed tower with the generators
$\pi$, $t_1 = e$, $t_2 = \log 3$, $a_1 = \sqrt 5$, $a_2 = \sqrt 2$, $t_3 =
\log(1 + a_2)$, $t_4 = \log(3 + 2a_2)$, in this order, contains
$x = 2t_3 - t_4$. The generators that $x$ involves, closed under
definitions, are $a_2$, $t_3$ and $t_4$.

The relation search therefore runs on a log side of two entries, $t_3$
and $t_4$, rather than on the four of the whole tower, which also has
the argument 1 of $t_1$ and the logarithm $t_2$ (there is no entry
$2\pi i$, since $i$ is absent). LLL returns $(-2, 1)$, the relation is
verified as in the example of the next section, and the zero test
returns `T_TRUE`. Afterwards $t_4$ has the modulus $x - 2t_3$, and
$\pi$, $t_1$, $t_2$ and $a_1$ are unchanged.

### Integer relations on the log side {#richardson}

The log side of the involved generators consists of:

- the arguments $u$ of exponential generators;
- the logarithm generators $\log v$;
- the number $2\pi i$ when $\pi$ and $i$ are both present;
- the Lambert $W$ generators $w = W(z)$, whose exponential is $z/w$
  ([](#lambertw));
- in complex towers, $iA$ for each angle $A$ of a tangent or arctangent
  generator ($A = 2u$ for $\tan u$, $A = 2\operatorname{atan}(u)$),
  whose exponential is the point $(1 + iq)/(1 - iq)$ of the unit circle
  with $q = \tan(u)$ or $q = u$ ([](#angles)).

Each entry has an *exponential side* in the field of the earlier
generators: $e^u$, $v$, $1$, $z/w$, and so on.

*Search.* The candidates are computed in three stages.

1. The values of the entries are computed with adaptive precision: the
   exponential of a huge argument needs the argument to absolute rather
   than relative precision, so the working precision is doubled until
   the requested relative accuracy is reached. An entry computed with
   cancellation is evaluated again at a higher working precision (at
   most eight times the precision of the search), since the lattice
   reduction works at the accuracy of the least accurate entry: the
   logarithm of a quotient by a polynomial in eight logarithms whose
   value is $10^{-10}$ has 30 accurate bits at a working precision of
   64, and among a dozen numbers known to 30 bits no relation is
   visible, not even $e^u = w$ for the entry $u = \log w$ itself. An
   entry that cannot be evaluated is dropped from the lattice rather
   than aborting the search.
2. The integer relation search applies LLL [@LLL1982] to the real and
   imaginary parts and keeps *every* reduced row that is numerically a
   relation, not just the first. It uses `acb_lindep`, which returns all
   relations of the reduced basis; PSLQ [@FB1992] would be an
   alternative. Candidates whose coefficients exceed $\max(3, p/(2n))$
   bits at precision $p$ with $n$ entries are discarded.
3. The remaining rows are brought into Hermite normal form with the
   columns ordered by decreasing definition order. The leading entry of
   each row is then the gcd of the possible coefficients of its top
   generator, which gives the best elimination for that generator.
   Candidates are tried by increasing level.

*Near-relations.* A relation which holds to more bits than the search
uses is a relation as far as the lattice reduction can tell: $\log w$
and $\overline{\log w} + 2\pi i$ agree to 64 bits for $w$ at the
distance $10^{-19}$ from the negative real axis. The exact verification
refutes such a candidate, at a cost; worse, the Hermite form reduces
the true relations of the same entries by it, and none of the rows it
returns holds (the true relation $e^u = w$ for $u = \overline{\log w} +
2\pi i$ was the difference of two rows, and $e^u$ stayed a generator).
Two measures are taken:

- before the Hermite form, the candidates are evaluated at four times
  the precision of the search, and those which are numerically nonzero
  are removed; when several remain, at sixteen times;
- a row which fails its verification after another row has failed is
  tried again with that row added or subtracted (at most four such
  attempts in a round).

The second covers perturbations too small for the first ($e^{-1000}$).

*Verification.* Let $g$ be the latest generator occurring in a candidate
$\sum_j c_j z_j = 0$.

- If $g = e^{u_g}$, all entries lie in the field of the generators
  before $g$, and the relation is verified by a recursive zero test of
  $\sum_j c_j z_j$ restricted to that prefix.
- If $g = \log v_g$, the relation is verified multiplicatively, by a
  recursive zero test of $\prod_j \exp(z_j)^{c_j} - 1$ in the prefix,
  which proves $\sum_j c_j z_j \in 2\pi i\mathbb{Z}$; the branch is then
  fixed by checking $|\sum_j c_j z_j| < 2$ numerically (with increasing
  precision, since huge terms may cancel; [](#lem-tower-log)).

  The product is formed as a quotient $N/D$ of polynomials, without the
  gcds of canonical fractions at each multiplication, and tested as $N
  - D$. When the coefficients $c_j$ of the generators have a gcd $g > 1$
  (the coefficient $k$ of $2\pi i$ need not be divisible by it), the
  test is on $P = \prod_j \exp(z_j)^{c_j/g}$, which must be the root of
  unity $e^{-2\pi i k/g} = e^{2\pi i r/m}$ in lowest terms: $P^{m/4} =
  i^r$ when $4 \mid m$ and $i$ is present, $P^{m/2} = -1$ for other even
  $m$, $P^m = 1$ for odd $m$. Each of these implies $P^g = 1$, that is,
  the product above, while the $g$-th power of $P$ would be far larger:
  in $\arctan x + \arctan(1 + \sqrt 2) - \arctan((x + 1 + \sqrt
  2)/(1 - x(1 + \sqrt 2))) = 3\pi/4$ with $x = \arctan(-1/3)$, the
  logarithms of the arctangents have rationalized arguments, $g = 8$,
  and $P^2 = i$ is tested instead of $P^8 = 1$.

  When a root of unity $\omega = e^{2\pi i/n}$ is a generator defined
  before $g$, and $e = m/\gcd(m, n)$ is less than the exponent above,
  the test is $P^e = \omega^t$ with $t = rn/\gcd(m, n)$: $P^e$ must be
  $e^{2\pi i r/\gcd(m, n)}$, a power of $\omega$, and $(P^e)^{\gcd(m,
  n)} = P^m$. The $\omega$ with the least $e$ is used. So the argument of
  $z = \rho\,e^{-19\pi i/7}$, which is $(\log z - \log\bar z)/2i$, is
  found equal to $-5\pi/7$ by testing that $z/\bar z = \omega^2$ for
  the generator $\omega = e^{2\pi i/7}$ of the tower of $z$; the
  seventh power of $z/\bar z$, for $\rho = \pi/(\log^2\frac{21}{2} +
  1) + \frac34$, is beyond the cost limit, and the relation was not
  found. With $z = e^{8\pi i/21}$ and $w = \sin\frac{\pi}{25} + \sqrt{22}
  + i\sinh\frac{7}{20}$, $\arg(zw) - \arg z - \arg w$ is zero as an
  element, by a first power in a tower with the roots of unity of
  orders 3 and 7, where it was a 21st power in a field of degree 80.
- For $W$ on top, the relation $w^* e^{w^*} = z$ is verified below, and
  the branch is certified by a Krawczyk test [@Kra1969] on $we^w - z$
  around both enclosures ([](#lambertw)).

A verification whose products would exceed a cost limit
(`GR_TOWER_OPT_RELATION_COST_LIMIT`) is skipped, as is one whose product
grows beyond it while it is formed (the powers of dense multivariate
fractions can be far larger than the sizes of the factors suggest), and
an elimination whose image cannot be rationalized is not performed.
A power of a fraction of monomials counts as one term, being one, with
an exception: an algebraic generator $a$ of degree $d$ whose modulus
has $L$ terms with coefficients in other generators ($a^2 = N/D$ for
the square root of an element of the field, as an absolute value is)
counts as $L^{\lfloor E/d \rfloor}$ for its exponent $E$ in the power,
the size of the reduced $a^E = (N/D)^{E/d}$. A candidate relation with
the coefficient 36 on the logarithm of such a monomial gave $a^{36}$,
one term, whose reduction asked for 4 GB.

::: lemma {#lem-tower-log}
Let $S = \sum_j c_j \log z_j + c \cdot 2\pi i$ with integers $c_j, c$.
If $\prod_j z_j^{c_j} = 1$ and $|S| < 2\pi$, then $S = 0$.
:::

::: proof
$e^S = \prod_j z_j^{c_j} = 1$, so $S \in 2\pi i \Z$, and the only
element of $2\pi i \Z$ of absolute value less than $2\pi$ is 0.
:::

*Example (verifying logarithmic relations).* In the example of
[](#involved), the candidate $2t_3 - t_4 = 0$ has the logarithm $t_4$ on
top. It is verified multiplicatively: $(1 + \sqrt 2)^2/(3 + 2\sqrt 2) - 1
= 0$ in $\mathbb{Q}(\sqrt 2)$, which proves $2\log(1 + \sqrt 2) - \log(3 +
2\sqrt 2) \in 2\pi i\mathbb{Z}$. The enclosure of the left side lies in a
disk of radius less than 2 about 0, so the multiple is 0.

With $\pi$ and $i$ (as $\zeta_4$) present and $t = \log i$, the log side
is $(2\pi i, t)$, and LLL at 64 bits returns $(1, -4)$, that is,
$2\pi i - 4t = 0$. The top generator is $t$; the product $\exp(t)^4
\exp(2\pi i)^{-1} - 1 = i^4 - 1$ is zero, and the numerical check of
$|4t - 2\pi i| < 2$ excludes the other branches of the logarithm. The
elimination gives $t$ the linear modulus $x - \tfrac12\pi i$ (printed
`t = i*pi/2` with the verbose option), and $2t - \pi i$ is zero.

A relation search at the default precision also runs when an exponential
or a logarithm is adjoined, so that $\exp(\log x) = x$ at once, and after
a merge which brings transcendental generators together
([](algorithms/exact/field-towers#merge-devices)). These searches are
cheap: their candidates are verified by reduction and numerical
evaluation only, and a relation whose verification needs the nested
zero test (the dynamic evaluation of a reducible step) is left to the
zero tests that need it. In $\arcsin(\sin(\arccos u))$ with $u =
\arctan(-4/3) + \cos(30\pi/17) < 0$, $\sin(\arccos u) = \sqrt{1 - u^2}$,
and $\arcsin$ adjoins $\sqrt{1 - (1 - u^2)}$ with the reducible modulus
$x^2 - u^2$ over a field of degree 64 over $\mathbb{Q}(\log(2 + i), \log
5)$; the relation between the logarithms of $\arcsin$ and $\arccos$
holds through the factor $x + u$, which an inversion found in minutes,
while the expression is nonzero and decided numerically.

### Elimination {#elimination}

A verified relation with top generator $g$ is used to make $g$
algebraic over the earlier generators, by changing its kind and giving
it a modulus:

- a logarithm on top: $\log v_g = -\frac{1}{c_g}\sum_j c_j z_j$, a linear
  modulus with rational coefficients;
- an exponential on top with coefficient $\pm 1$: $e^{u_g} = \prod_j
  \exp(z_j)^{\mp c_j}$, a linear modulus;
- an exponential on top with $|c_g| > 1$: the radical modulus $X^{c_g} -
  \prod_j \exp(z_j)^{-c_j}$, a dynamic step since it may factor.

  When $u = r w^c$ with $r$ rational and $w$ a monomial in the
  generators, the modulus is the factor of $x^c - u$ vanishing at $g$,
  $w^e f(x/w)$ with $f$ the factor of $y^c - r$ over $\mathbb{Q}$ (so
  that $\exp(i\pi/3)$ gets the modulus $x^2 - x + 1$);
- or, when the relation is between two exponentials, $c_g u_g + c_j u_j
  = 0$ with $|c_g| > 1$ (as for $\exp(x/2)$ adjoined after $\exp(x)$),
  the *primitive exponential* of the argument $u_j/(c_g/\gcd(c_g, c_j))$
  is inserted as a new generator before both, which then become powers
  of it with linear moduli, so that the degree of the tower does not
  grow.

Eliminated generators are kept, as algebraic generators, so that
elements in the flat representation remain valid: the reduction modulo
the new modulus performs the substitution
([](algorithms/exact/dynamic-evaluation#prop-refine)). The relations are
thus recorded in the tower, shared by all the elements built on it, and
later zero tests need no search. No element is migrated, and no
versioning of elements is needed beyond the lazy conversion between
polynomial contexts.

This extends the dynamic evaluation philosophy from algebraic
factorizations to transcendental relations: the tower is refined in
place, and everything computed before remains correct.

When $2\pi i$ is the top entry, $\pi$ and $i$ (which depend on nothing)
are moved to the front of the definition order and the search restarts.

The nested API (`gr_tower_is_zero`) runs the search on a copy of the
tower, because nested elements do not survive a rebuild. The flat and
`tca` paths run it in place, so that a `tca` field *learns* relations:
once $\exp(\log 2 + \log 3)$ has been found equal to 6, every element
involving it benefits.

The primitive exponentials matter for trigonometric sums. Without them,
$\sum_{n=1}^{N} \cos(na) = \sin((N + \frac12)a)/(2\sin(a/2)) -
\frac12$ would produce a tower whose degree doubles with $N$; with them,
the degree stays 4 up to $N = 16$, and the identity is decided in a few
hundredths of a second.

*Example (radical moduli).* With $t_1 = \log 3$ and $t_2 = e^{t_1/2}$ in
a fixed tower, the zero test of $t_2^2 - 3$ finds the relation $2 \cdot
\frac{t_1}{2} - \log 3 = 0$, with the exponential $t_2$ on top and the
coefficient 2. The modulus of $t_2$ becomes $x^2 - \exp(t_1) = x^2 - 3$,
a dynamic step, so that $t_2$ is now $\sqrt 3$. Variants of this tower
behave as follows:

- With $\log 4$ in place of $\log 3$, the right side 4 is a square,
  $x^2 - 4$ is factored over $\mathbb{Q}$ and $t_2$ receives the linear
  modulus $x - 2$.
- With $\log 2$ and $t_2 = e^{t_1/3}$, the modulus is $x^3 - 2$.
- With $\pi$ and $i$ present, $t = \exp(\pi i/3)$ satisfies $2\pi i - 6
  \cdot \frac{\pi i}{3} = 0$ (LLL returns $(1, -6)$). The radical modulus
  $x^6 - 1$ factors as $(x - 1)(x + 1)(x^2 + x + 1)(x^2 - x + 1)$, and
  $t$ receives the factor $x^2 - x + 1$, which vanishes at $e^{\pi
  i/3}$.

The example of [](#decidability) shows a radical modulus over a field
with transcendental generators.

*Example (a primitive exponential).* With $a = \sqrt 2$, $t_1 = e^{a/2}$
and $t_2 = e^{a/3}$, the log side $(a/2, a/3)$ satisfies $2 \cdot
\frac a2 - 3 \cdot \frac a3 = 0$, a relation between two exponentials
with $|c_g| = 3$. The primitive exponential $t_3 = e^{a/6}$ is inserted
before both, which become $t_1 = t_3^3$ and $t_2 = t_3^2$ with linear
moduli (the definition order is now $a, t_3, t_1, t_2$), and $t_1^2 -
t_2^3$ reduces to $t_3^6 - t_3^6 = 0$.

In a `tca` field the same happens as soon as $e^{\sqrt 2/3}$ is created
in a context that holds $e^{\sqrt 2/2}$: the latter then prints as
`t1 {a1 = sqrt(2); t3 = exp(a1/6); t1 = exp(a1/2)}`, still in terms of
its own generator, now of degree one over $t_3$.

Calcium also finds integer relations among logarithms and exponents by
LLL and verifies them exactly ([](#legacy),
[](algorithms/exact/field-towers#ideal)), and `tca` inherits this part
of the design. What `tca` adds is the elimination in place, which keeps
the field consistent as relations are discovered after elements were
created, and the systematic reduction of everything to a triangular set
rather than an ideal to be completed.

### Torsion {#torsion}

Arguments with rational parts in $\pi i$, $u_j = y_j + r_j \pi i$, lead
to relations $\sum_j c_j u_j + c_k 2\pi i = 0$ which are resolved
modulo the roots of unity: when $\sum_j c_j r_j + 2c_k = 0$, the
exponentials become $\exp(y_j) \exp(r_j \pi i)$ with a root of unity of
order $\operatorname{lcm}(2 \operatorname{den}(r_j))$, placed first in
the tower. Thus $\exp((16 + 30\pi i)/225)$ and $\exp((5 + 42\pi i)/60)$
are expressed through $\exp(1/900)$ and $\zeta_{60}$ (degree 16), not
through a radical of degree 375 over a root of unity of order 125.

The rational part may be hidden, with $\pi$ in a denominator of the
argument, as in the transformation factors of the theta functions. A
relation in which $c_g$ divides the $c_j$ then still gives a modulus of
degree one when $\exp(-2\pi i k/c_g)$ is $\pm 1$ or $\pm i$ with $i$
present: $\exp(u + \pi i/2) = i \exp(u)$ rather than a root of the
reducible $X^2 + \exp(u)^2$.

### Trigonometric generators {#angles}

The real trigonometric generators enter through their *angles*: $A = 2u$
for $\tan(u)$ and $A = 2\arctan(u)$, whose points on the unit circle
$(\cos A, \sin A) = ((1 - q^2)/(1 + q^2), 2q/(1 + q^2))$, with $q =
\tan(u)$ or $q = u$, are rational functions of the generators.

When $i$ is present, the angles are on the log side as $iA$, with
$e^{iA} = (1 + iq)/(1 - iq)$, so that relations with the complex
exponentials are found ($e^{2i} = (1 + i\tan 1)/(1 - i\tan 1)$).

Without $i$, a separate *real angular search* runs on the angles and
$\pi$. A relation $\sum_j c_j A_j = 0$ is verified in one of two ways:

- directly below its top generator when that is a tangent;
- otherwise through the product of the points, $\prod_j (\cos A_j +
  i\sin A_j)^{c_j} = 1$ computed with pairs of real elements, plus
  $|\sum_j c_j A_j| < 1$.

The elimination depends on the top generator:

- for an arctangent it is linear ($\arctan(u) = -\sum_{j \ne g} c_j
  A_j/(2c_g)$);
- for a tangent with a unit coefficient it is linear as well, by the
  half-angle formula;
- a tangent with a larger coefficient is first swapped with another
  tangent of unit coefficient when the order allows it (so that
  $\tan(2x)$ becomes a rational function of $\tan(x)$). Otherwise the
  lattice of the angles involved gets a basis (Hermite normal form) of
  new generators $\tan(B_r/2)$ inserted before the tangents involved,
  which become rational functions of them by the addition formulas.
  When the arguments of the tangents do not all lie below the first of
  them, the basis is in echelon form: $B_r$ involves the angles up to
  its pivot, and goes just before the generator of the pivot, which is
  kept as a basis element when its coefficient is one. For
  $\tan(5/7 + u)$ and $\tan(u)$ with $u = \sin(1/8)$, a rational
  function of $\tan(1/16)$, the relation $7A_4 = 7A_3 + 80A_1$ gives the
  new generator $\tan(1/112)$ before $\tan(1/16)$, keeps $\tan(u)$, and
  makes $\tan(5/7 + u)$ linear.

  The points of the angles are raised to powers by binary powering of
  pairs of polynomials. The coefficients of the generators in a relation
  are bounded (by 2048, an effort limit), since the point of a multiple
  $cA$ is a dense fraction of degree $2|c|$: in the real field, $\cos
  2^k$ computed from $\cos 1$ by doubling is decided in 0.5 s at $k = 10$
  and 4 s at $k = 11$, while $k = 12$ would take a minute (the complex
  field, where $\cos 1 = (e^i + e^{-i})/2$ and the doublings are sparse,
  decides $k = 20$ in milliseconds). The coefficient of $\pi$ is not
  bounded, its point being $-1$.

Thus $4\arctan(1/5) - \arctan(1/239) = \pi/4$, $\arctan(\tan 2) = 2 -
\pi$ and the addition formulas are decided without complex numbers. The
real angular search, its eliminations and its termination are described
in [](algorithms/exact/tower-real-fields#angular).

### Lambert W {#lambertw}

Lambert $W$ values $w = W_k(z)$ are on the log side as well, with $e^w =
z/w$ in place of the exponential generator, so that their relations with
exponentials and logarithms are found in the same way: $W(2\log 2) =
\log 2$, $W(3e^3) = 3$, $e^{W(z)} = z/W(z)$, $\log W(z) = \log z - W(z)$.

When $w$ is the top generator of a relation, the candidate value $w^*$
below it is verified exactly as a solution, $w^* e^{w^*} = z$, and
identified with the branch of the generator by a Krawczyk test [@Kra1969]
on a ball containing the enclosures of both. The two branches
$W_0(-\log(2)/2) = -\log 2$ and $W_{-1}(-\log(2)/2) = -2\log 2$ are thus
distinguished.

With a coefficient $c \ne \pm 1$ on $w$, the candidate $w^* = -\sum_j
c_j l_j / c$ is still an element of the field below, but $e^{w^*}$ is a
root of one, and need not be in it. It is not adjoined. With $n = |c|$,

$$
(z/w^*)^n = \prod_j \bigl(e^{l_j}\bigr)^{-c_j \operatorname{sgn} c}
$$

is decided exactly, which says that $e^{w^*} = \zeta z/w^*$ for an
$n$-th root of unity $\zeta$, and $\zeta = 1$ is read from an enclosure
of $e^{w^*} w^*/z$ which contains no other $n$-th root of unity ($n \le
64$). So $W_0(-\pi/2) = \pi i/2$, from the relation $4w = 2\pi i$: $z^4
= {w^*}^4$, and $e^{w^*} w^*/z = 1$; likewise $W(\sqrt e/2) = 1/2$ and
$W(\sqrt 2 \log(2)/2) = \log(2)/2$.

The period $2\pi i$ is on the log side only in a tower which contains
$i$ ([](#richardson)). A value $W_k(z)$ which is not real is therefore
adjoined to a tower with $i$ even when $z$ lives in a real one: the
tower of $-\pi/2$ is $\mathbb{Q}(\pi)$, in which $W_0(-\pi/2)$ and its
conjugate $W_{-1}(-\pi/2)$ are related by $w + \overline w = 0$ only,
a relation whose verification needs $w^2 = -\pi^2/4$, that is, the
relation which cannot be written there.

By Schanuel's theorem the zero test is complete for towers with $W$
generators as for $\exp$ and $\log$: for algebraic $z \ne 0$, $W_k(z)$
is transcendental by the Lindemann–Weierstrass theorem (if $w$ were
algebraic, so would be $e^w = z/w$).

*Example (relations with $W(1)$).* With $w = W(1)$, the products and
functions $we^w = 1$, $e^w = 1/w$ and $\log w = -w$ are returned
directly; in the tower, $\exp(w)$ and $\log(w)$ appear as steps of degree
1 over $\mathbb{Q}(w)$. The value $t = \exp(w/2)$ is not a new
transcendental: since $t^2 = e^w = 1/w$, it is adjoined as an algebraic
step with modulus $t^2 - 1/w$ (not known to be irreducible), and $t^2 w =
1$ is decided. Similarly $W(2\log 2) = \log 2$, $W(\pi e^\pi) = \pi$, the
two real branches at $-\log 2/2$, and $\log W(2) + W(2) - \log 2 = 0$ are
proved.

### Special functions {#special-relations}

The values of other special functions are generators of *conjectural*
status: distinct generators are assumed independent unless a relation is
known. This keeps the zero test sound: a number which is not separated
from zero and has no explaining relation gives `T_UNKNOWN`.

The relations come from identities rather than lattice searches. The
zero test computes

- the distribution relations between gamma values at rationals of a
  level,
- the reflection and multiplication relations of gamma and Hurwitz zeta
  values on rational lines,
- Legendre's relation and Landen's transformation between complete
  elliptic integrals,
- the distribution and five-term relations of polylogarithms,

and eliminates a generator in terms of the others. See
[](algorithms/exact/tower-special-functions).

### The split zero test {#split}

Dynamic-evaluation inversions in a tower of very large nominal degree
can be prohibitively expensive even when the field actually generated is
moderate. The motivating example is the comparison of $\cos(\pi/257)$,
which lies in $\mathbb{Q}(\zeta_{257})$ (degree 256), with its
expression by nested square roots (twelve square roots, nominal degree
4096, actual degree 1024, as two of the radicals lie in the field below
them). The difference lives in the compositum of the two towers, of
nominal degree $2^{20}$, where the nested inversions are out of reach.

The split zero test applies to an algebraic element $x$ of a tower under
the following conditions:

- the nominal degree of the tower is above a threshold
  (`GR_TOWER_OPT_SPLIT_DEGREE_LIMIT`, 4096 by default);
- not all steps of the tower are proven;
- the numerator of $x$ splits as $f + g$ with $f$ and $g$ involving
  disjoint sets of generators (connected components of the terms, each
  generator taken with the closure of its dependencies).

Then $x = 0$ if and only if $f = -g$, and each part lies in a tower of
its own generators (`gr_tower_set_subset`).

Let $P \in \mathbb{Z}[x]$ be the minimal polynomial of the part in the
smaller tower, computed from the flat representation by integer linear
algebra up to a degree limit (`GR_TOWER_OPT_MINPOLY_DEGREE_LIMIT`). Then
$f = -g$ if and only if

- $P(-g) = 0$, a zero test in the other tower alone, and
- $-g$ is the particular root $f$ of $P$, which is decided by isolating
  the roots of $P$ numerically.

A sum of three or more parts with pairwise disjoint generators would
need the minimal polynomial of a sum and is not handled
([](algorithms/exact/tower-design#open)).

*Example (Gauss's construction of $\cos(\pi/257)$).* A variant of the
motivating input is Gauss's construction of $\cos(\pi/257)$ by square
roots with each period named once (127 square roots in 7 levels, about
15 kB of text). It evaluates in a `tca` field to an element $g$ of a
tower of 10 square roots, of nominal degree 1024, starting with $\sqrt
{17}$, $\sqrt 2$, $\sqrt{1289}$, $\sqrt{257}$ and $\sqrt{257 + \sqrt{257}}$.
The number $\cos(\pi/257)$ lies in $\mathbb{Q}(\zeta_{257})$, of degree
256.

The difference $g - \cos(\pi/257)$ lives in the stacked tower of 11
steps and nominal degree $2^{18}$. Its numerator splits into the terms
in $\zeta_{257}$ and those in the square roots, and the split test
applies:

- the smaller tower is $\mathbb{Q}(\zeta_{257})$, and the minimal
  polynomial $P$ of $\cos(\pi/257)$ has degree $\varphi(514)/2 = 128$;
- $P(g) = 0$ is decided in the tower of $g$;
- the root isolation of $P$ at 64 bits finds the enclosures of $g$ and
  $\cos(\pi/257)$ in the same isolating disk.

The answer is `T_TRUE`. The fully written-out construction (643 kB of
text with 15712 square roots) is decided the same way.

### A numerator linear in a root {#linear-root}

A root adjoined with a modulus that is not irreducible is the standard
case for dynamic evaluation: $\sqrt{c}$ with $c$ a square in the field,
or $(ab)^{1/4}$ next to $a^{1/4} b^{1/4}$. The nested test finds the
factor of the modulus by an inversion, which is cheap in a number field
of moderate degree and hopeless in a field of degree 30 or 60 over
several transcendental generators, where each step of Euclid's algorithm
inverts a coefficient over a function field. In these cases the
numerator is usually *linear* in one of the roots, and an inversion is
not needed.

::: lemma Zero test of a numerator linear in a root {#lem-linear-root}
Let $g$ be an algebraic generator with the modulus $m = \sum_{i \le d}
m_i z^i$, and let $p = ug + v$ with $u$, $v$ and the $m_i$ polynomials in
the other generators. Put $N = \sum_i m_i (-v)^i u^{d-i}$. If

1. $N$ reduces to zero modulo the triangular set,
2. an enclosure of $u$ excludes zero, and
3. an enclosure of $h(g)$ excludes zero, where $h(z) = m(z)/(z - r)$
   with $r = -v/u$,

then $p = 0$.
:::

::: proof
All statements are about the values. By 1 and 2, $m(r) = N/u^d = 0$, so
that $m(z) = (z - r) h(z)$ with the coefficients of $h$ given by the
division, $h_{d-1} = m_d$ and $h_{i-1} = m_i + r h_i$. The modulus
vanishes at its generator: $0 = m(g) = (g - r) h(g)$, and by 3, $g = r$,
that is $ug + v = 0$. Nothing is assumed about the irreducibility of any
modulus, and $u$, $v$ may involve generators adjoined after $g$.
:::

The coefficients of $h$ and the value $h(g)$ are computed in ball
arithmetic from enclosures of $u$, $v$, the $m_i$ and $g$, at doubling
precisions up to the precision limit. Condition 3 fails when $g$ is a
multiple root of its modulus; the test then proves nothing and the
nested test follows. The generators in which the numerator is linear
are tried from the last one down, and $N$ is computed by Horner's rule
with a reduction at each step. The test is abandoned when a reduced
intermediate result exceeds 20000 terms, before a product of more than
$2^{22}$ pairs of terms is formed, and when a product has more than
200000 terms: the products are computed in full before they are
reduced, and the reduction multiplies by the leading coefficients of
the moduli. The square of a $v$ with 7661 terms (in the test of $|1/z|
= 1/|z|$ for a dilogarithm $z$, in a field with a history) needed more
than 3 GB, and so did the reduction of $m_0 u^4$, of 3.5 million terms
in 82 variables, for a $u$ with 48 terms.

When the test succeeds for the highest algebraic generator of the
numerator and $r$ is cheap to compute in the nested field (when $u$
involves no algebraic generator, or the field below $g$ has degree at
most 8), the step of $g$ is replaced by the linear modulus $z - r$, as
the nested test would have done
([](algorithms/exact/dynamic-evaluation#alg-d5)). Otherwise the tower
keeps the step, and the next test involving $g$ is again a norm.

*Example.* With $x = 2\log(28/3)/(\operatorname{atan} 7 -
\sin(59\pi/62))$ in a complex field, whose denominator involves
$\zeta_{62}$ (degree 30) and four transcendental generators, $\sqrt{x^2}$
is a multiple of a generator $g$ with $g^2 = c$, and $\sqrt{x^2} - |x|$
has the numerator $ug + v$. Here $N = v^2 - u^2 c$ reduces to zero,
$h(z) = z - v/u$ and $h(g) = 2g$: the test takes a millisecond. The
nested test did not finish in a minute. The same holds for
$((\pi - \sin\frac{32\pi}{67}) \sqrt[3]{5})^{1/4} = (\pi -
\sin\frac{32\pi}{67})^{1/4}\, 5^{1/12}$, where the numerator is linear
in the fourth root of the product, of degree 4 over a field containing
$\zeta_{67}$, but cubic in the last generator $5^{1/4}$.

### Precision beyond the separation stage {#precision}

When no structure theorem decides an element, more precision is the only
remaining way to prove it nonzero. The default numerical separation
stage stops at `GR_TOWER_OPT_CERTIFY_PREC_LIMIT` (4096 bits). After the
exact stages have failed, the sign computation and the zero test
continue to `GR_TOWER_OPT_NUMERIC_PREC_LIMIT` (65536 bits), returning
`T_FALSE` when an enclosure excludes zero. A true zero that no relation
explains still ends as `T_UNKNOWN`, after a few more evaluations.

*Example (how far the extra precision reaches).* Since
$\operatorname{erfc}(n) = 1 - \operatorname{erf}(n) \approx
e^{-n^2}/(n\sqrt\pi)$, the number $1 - \operatorname{erf}(n)$ needs about
$n^2 \log_2 e$ bits to be separated from zero (the `tca` fields
represent $\operatorname{erfc}$ as $1 - \operatorname{erf}$). In fresh
fields:

- $1 - \operatorname{erf}(60) \approx 3.3 \cdot 10^{-1566}$ (about 5200
  bits), $1 - \operatorname{erf}(100) \approx 6.4 \cdot 10^{-4346}$
  (about 14500 bits) and $1 - \operatorname{erf}(170) \approx 2.6 \cdot
  10^{-12554}$ (about 41700 bits) are decided nonzero;
- $1 - \operatorname{erf}(250) \approx 8.9 \cdot 10^{-27147}$ (about
  90200 bits) is undecided.

With `GR_TOWER_OPT_NUMERIC_PREC_LIMIT` set to 4096, $1 -
\operatorname{erf}(60)$ is undecided as well; in the unlimited mode, the
limits grow until it is decided
([](algorithms/exact/effort-limits#measurements)).

A general treatment of numbers that are tiny or huge for structural
reasons, such as Taylor models [@MB2003], is missing
([](algorithms/exact/tower-design#open)).

## What is decided in practice {#decided}

`tca` decides:

- **inequality of distinct numbers**, given enough precision
  ([](#numerical)), within the precision limits of the context or
  without limit in the unlimited mode;
- **equality of algebraic numbers**, always (within the effort limits:
  the precisions and degrees of refinements and proofs, which the
  unlimited mode lifts);
- **equality of exp-log numbers**, when the relations that make them
  equal are $\mathbb{Q}$-linear relations between logarithms and
  multiplicative relations between exponentials, which is always the
  case by Schanuel's theorem: Machin-like formulas with 48 terms,
  $\log(\sqrt 2 + 1) + \log(\sqrt 2 - 1) = 0$,
  $\arccos(\cos(\sqrt 2 - 1)) = \sqrt 2 - 1$;
- **identities between special function values** that follow from the
  relations it knows: $\Gamma(1/3)\Gamma(2/3) = 2\pi/\sqrt 3$,
  $\psi'(1/4) = \pi^2 + 8G$, $\operatorname{Li}_2(1/2) = \pi^2/12 -
  \log^2(2)/2$, Legendre's relation, $j((1 + \sqrt{-163})/2) =
  -640320^3$, the addition formulas of the theta functions.

An identity that needs a relation which `tca` does not know (Landen's
relations of the trilogarithm, isogenies of elliptic integrals beyond
Landen's transformation, a hypergeometric identity outside its table) is
not decided: the answer is `T_UNKNOWN` in the default mode, and the test
does not terminate in the unlimited mode.

Among the open issues of Calcium's tracker, `tca` settles the
following:

- $a^{50} - a^{51}a^{-1}$ for $a = 417/(962\pi + 80808)$ is zero (Calcium
  proves $n = 50$ and returns `T_UNKNOWN` from $n = 100$);
- $\exp((\log 2i - \pi i/2)/2)$ is the canonical $\sqrt 2$;
- $\cos(\operatorname{acos}(\sqrt 2 - \sqrt 3)/3)$ is recognized as an
  algebraic number of degree 12, the root $0.807193\ldots$ of
  $256x^{12} - 768x^{10} + 864x^8 - 592x^6 + 321x^4 - 90x^2 + 1$. `tca`
  computes it through the principal cube root $w$ of $\sqrt{1 - a^2} +
  ia$ for $a = \sqrt 2 - \sqrt 3$, where $1 - a^2 = 2\sqrt 6 - 4$ and
  $\sqrt{1 - a^2} = \sqrt 2\sqrt{\sqrt 6 - 2}$.

The identity examples that Calcium leaves undecided are decided by
`tca` in a few milliseconds:

- $\operatorname{acos}(\cos 1) = 1$;
- tan and cos identities at $\sqrt{2\pi}$;
- $\sqrt{e^{2\sqrt 2} + e^{-2\sqrt 2} - 2} = (e^{2\sqrt 2} - 1)/e^{\sqrt
  2}$;
- $\sin 3a = 4\sin a \sin(\pi/3 - a) \sin(\pi/3 + a)$;
- $\exp(\log M) = M$ for a $2 \times 2$ matrix.

On a benchmark of 871 zero-testing and simplification problems drawn
from the literature and from other systems, `tca` decides every case
([](algorithms/exact/tower-design#measurements)).

## Consequences for the API {#api}

Since a zero test can fail, every function whose result depends on one
reports this: predicates return `T_UNKNOWN`, and operations which need a
predicate (division, inversion, comparisons, the generic polynomial and
matrix algorithms of [](gr_poly) and [](gr_mat)) return `GR_UNABLE`.

Comparisons $x < y$ of real numbers compare enclosures at increasing
precision and, when $x$ and $y$ cannot be separated, test $x = y$
exactly. Functions that need many zero tests, such as Gaussian
elimination, choose the algorithm and the order of the tests to keep
them few (see [](algorithms/exact/linear-algebra)).

## Use in FLINT {#use}

- `gr_tower_flat_num_is_zero` and `gr_tower_is_zero` implement the
  `tca` zero test; `gr_is_zero`, `gr_equal` and all predicates of the
  `tca` fields are built on it.
- `gr_tower_flat_get_acb` and `gr_tower_get_acb` evaluate elements in
  ball arithmetic.
- The options `GR_TOWER_OPT_PREC_LIMIT`,
  `GR_TOWER_OPT_CERTIFY_PREC_LIMIT`, `GR_TOWER_OPT_NUMERIC_PREC_LIMIT`
  and `GR_TOWER_OPT_RELATION_COST_LIMIT` bound the effort
  ([](gr_tower#tuning-options), [](algorithms/exact/effort-limits)).

## The legacy zero test (Calcium) {#legacy}

Calcium ([](ca)) represents numbers in formal fields with an ideal of
relations built when the field is created
([](algorithms/exact/field-towers#legacy)). Its zero test is
`ca_check_is_zero`, with the user-level summary [](ca/check-is-zero).
It proves inequality numerically as above (up to `CA_OPT_PREC_LIMIT`)
and equality by the following methods, in order of increasing cost
[@Joh2021calcium].

### Proving equality {#exact}

::: algorithm Legacy zero test {#alg-zero}
**Input:** a `ca_t` value $x$.

**Output:** `T_TRUE`, `T_FALSE` or `T_UNKNOWN`.

1. *Representation.* If $x$ is a special value, return `T_FALSE`
   (`T_UNKNOWN` for *Unknown*). If $x \in \mathbb{Q}$ or $x$ is an element
   of a field with one algebraic generator, return whether its canonical
   representation is zero.
2. Otherwise $x = p/q$ in a field $\mathbb{Q}(a_1, \ldots, a_n)$; replace
   $x$ by the numerator $p$, which is zero if and only if $x$ is.
3. *Numerical evaluation.* For precisions $64, 128, \ldots$ up to
   `CA_OPT_PREC_LIMIT`: evaluate $p$ in ball arithmetic and return
   `T_FALSE` if the ball excludes zero. At the first precision, if every
   generator can be evaluated as an algebraic number, evaluate $p$ exactly
   with [](qqbar) (`ca_get_qqbar`) and return the answer, unless the
   degree limit `CA_OPT_QQBAR_DEG_LIMIT` is exceeded.
4. *Normal form.* Rewrite the generators recursively in a normal form
   (see below) and evaluate $p$ on the rewritten generators; if the
   result is represented as zero, return `T_TRUE`.
5. *Factoring.* Factor $p$ as a polynomial in the generators; if it has
   at least two nonconstant factors, apply steps 1 to 4 to each factor
   and return `T_TRUE` if one of them is proved zero.
6. Return `T_UNKNOWN`.
:::

::: theorem Correctness of the legacy test {#thm-zero}
If [](#alg-zero) returns `T_TRUE`, then $x = 0$; if it returns
`T_FALSE`, then $x \ne 0$.
:::

::: proof
`T_FALSE` is returned only for a special value or when a ball computed
in ball arithmetic, which is guaranteed to contain $p(a_1, \ldots,
a_n)$, excludes zero, or when the canonical representation in
$\mathbb{Q}$, in a number field, or of an exact algebraic evaluation is
nonzero. `T_TRUE` is returned when an exact representation is zero. The
representations of steps 1, 3 and 4 are elements of formal fields
reduced modulo ideals of proved relations, so by
[](algorithms/exact/field-towers#prop-sound) a zero representation
implies a zero value. The rewriting of step 4 replaces each generator by
an expression with the same value, so the rewritten $p$ has the value of
$p$. In step 5, $p$ is the product of its factors, so it vanishes if one
of them does.
:::

The normal form of step 4 (`ca_rewrite_complex_normal_form`, internal)
makes relations visible that the original generators hide:

- $\sin z$, $\cos z$, $\tan z$ become rational functions of $e^{iz}$, and
  $\operatorname{atan} z$, $\operatorname{asin} z$ and
  $\operatorname{acos} z$ become logarithms;
- $\operatorname{Re} z$, $\operatorname{Im} z$, $\overline{z}$, $|z|$,
  $\operatorname{sgn} z$ and $\arg z$ are expressed with $z$ and its deep
  conjugate $\overline{z}$, with $|z| = \sqrt{z \overline{z}}$ and $\arg z
  = -i \log(z/|z|)$;
- algebraic generators that lie in a cyclotomic field are expressed with
  a root of unity (`qqbar_try_as_cyclotomic`);
- the arguments of $\exp$, $\log$ and $\sqrt{\cdot}$ are rewritten
  recursively.

Creating the fields of the rewritten expression triggers the relation
searches of [](algorithms/exact/field-towers#ideal), which find
multiplicative relations between exponentials and linear relations
between logarithms. In this way, for example, $\cos^2 x + \sin^2 x - 1$
is proved zero even when the trigonometric functions are represented
directly (`CA_TRIG_DIRECT`), and $16 \operatorname{atan}(1/5) - 4
\operatorname{atan}(1/239) - \pi$ (Machin's formula) is proved zero.

The legacy test is sound because the ideal consists of true relations,
and incomplete because the ideal may not contain all of them, in which
case a nonzero representative of a zero number cannot be distinguished
from zero. Typical failures are:

- identities that need a relation discovered only later (after the field
  was created);
- relations that require factoring a minimal polynomial over a field
  containing other algebraic numbers;
- transcendental identities in which an exponential becomes algebraic
  over other generators.

*Example (where the legacy test fails).* For $\sqrt{5 + 2\sqrt 6} -
\sqrt 2 - \sqrt 3$, the reduced representative is $x_1 - x_3 - x_4 \ne 0$
in the field of [](algorithms/exact/field-towers#ideal), the enclosure
contains zero, and Calcium answers `T_TRUE` through the conversion to
[](qqbar). Calcium does not decide the following inputs:

- The same situation with $\pi$ in place of an algebraic number has no
  such fallback: for $\sqrt{\pi^2 + 2\sqrt 3\pi + 3} - \pi - \sqrt 3$
  the field is $\mathbb{Q}(x_1, x_2, x_3)/(x_1^2 - x_2^2 - 2x_2x_3 - 3,
  x_3^2 - 3)$ with $x_2 = \pi$, $x_3 = \sqrt 3$, the representative
  $x_1 - x_2 - x_3$ does not reduce to zero, and the answer is
  `T_UNKNOWN`.
- For $\log(e^2e^3) - 5$ the logarithm is an extension number of its
  own, in the field $\mathbb{Q}(x_1)$ with no relations, and the answer
  is again `T_UNKNOWN`.

`tca` decides both. The first square root is $\pi + \sqrt 3$ as soon as
it is created ([](algorithms/exact/field-towers#express)). In the second
case $e^2$ and $e^3$ are written as powers of $e$, the logarithm is that
of $e^5$, and its generator becomes algebraic with the linear modulus
$x - 5$.

### What is decided in practice {#in-practice}

With the methods above, the following questions are always decided,
within the limits set in the context (see [](ca/options)).

- **Inequality of distinct numbers**, given enough precision
  ([](#numerical)). The precision is bounded by the context option
  `CA_OPT_PREC_LIMIT` (4096 bits by default), so a nonzero number
  smaller than about $2^{-4096}$ in absolute value is not recognised as
  nonzero by default.
- **Equality of algebraic numbers.** A number all of whose generators
  are algebraic can be evaluated exactly as a [](qqbar) number, whose
  minimal polynomial decides equality. This is limited by
  `CA_OPT_QQBAR_DEG_LIMIT` (degree 120 by default). With [](qqbar)
  itself, all predicates are decided without limit, at a cost that grows
  quickly with the degree.
- **Elements of one field.** If $x$ and $y$ belong to the same number
  field, or more generally if their difference is reduced to zero by the
  known relations of their field, equality is recognised formally.

For numbers involving transcendental functions, equality is decided
only sometimes: `ca_check_is_zero` proves $x = 0$ when it finds the
relations that make $x$ vanish, that is, algebraic relations, linear
relations between logarithms, multiplicative relations between
exponentials, the functional equations of some special functions, and
the rewriting of trigonometric functions as exponentials.

This succeeds for many identities that occur in practice, such as
$\sqrt{5 + 2\sqrt{6}} = \sqrt{2} + \sqrt{3}$,
$\log(\sqrt 2 + 1) + \log(\sqrt 2 - 1) = 0$ or Machin's formula
$16 \operatorname{atan}(1/5) - 4 \operatorname{atan}(1/239) = \pi$, and
fails for identities that need deeper knowledge, such as
$\Gamma(1/3) \Gamma(2/3) = 2\pi/\sqrt{3}$. [](ca/check-is-zero) shows
these cases in a program and explains what to do when the answer is
`T_UNKNOWN`.

In `tca`, these methods have counterparts:

- the exact algebraic evaluation by [](qqbar) is replaced by dynamic
  evaluation, which has no degree limit and does not compute minimal
  polynomials;
- the normal form of step 4 by the representation of the trigonometric
  functions through their angles and the relation searches on the log
  side ([](#richardson), [](#angles)), which run on the generators of
  one tower rather than on a rewritten copy;
- the factoring of step 5 by the refinement of dynamic steps.

The examples above, including $\Gamma(1/3) \Gamma(2/3) = 2\pi/\sqrt{3}$,
are decided by `tca` ([](#decided)).

### Use in FLINT (legacy) {#legacy-use}

- `ca_check_is_zero` implements [](#alg-zero); `ca_is_zero_check_fast`
  is its first step, and `ca_check_equal`, `ca_check_is_one` and the
  other predicates are built on it.
- `ca_get_acb_raw` and `ca_ext_get_acb_raw` evaluate numbers and
  generators in ball arithmetic; `ca_get_acb` adds precision control and
  uses the zero test to return exact zeros.
- `ca_get_qqbar` performs the exact algebraic evaluation, and
  `ca_factor` the factorisation of step 5.
- [](qqbar) decides equality of algebraic numbers completely; see
  [](algorithms/exact/qqbar-representation#predicates).
