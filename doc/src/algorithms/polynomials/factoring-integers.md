---
title: Factoring polynomials over the integers
summary: The Zassenhaus algorithm (factor modulo a prime, Hensel lift, recombine subsets of the modular factors) and van Hoeij's knapsack method with CLD data and gradual feeding to LLL, as implemented in fmpz_poly_factor, with the reductions that come first (content, powers of x, deflation with Capelli certificates, certificates for sums of radicals, squarefree factorisation), the choice of the prime, the bounds that make the result provable, and the methods of Ye and Zhang's Prism used in front of van Hoeij's algorithm (a precision ladder with fast tests for small factors and blocks, and a knapsack lattice reduced in machine words with an exact certificate).
complexity: Zassenhaus recombination tries up to $2^{r-1}$ subsets of the $r$ modular factors; van Hoeij's algorithm with gradual feeding runs in time polynomial in the degree and the coefficient size, and in practice its cost is dominated by the modular factorisation and the Hensel lifting.
order: 70
---

Factoring a polynomial $f \in \Z[x]$ means writing it as $f = c
\prod_i f_i^{e_i}$ with $c \in \Z$ and distinct primitive irreducible
$f_i$ of positive degree. By Gauss' lemma this is the same as
factoring over $\mathbb{Q}$, up to the content. All practical methods
follow the plan of Zassenhaus [@Zas1969]: factor $f$ modulo a small
prime $p$, which is easy ([](algorithms/polynomials/factoring-finite-fields)),
lift the modular factorisation to one modulo a large power $p^a$
([](algorithms/polynomials/hensel-lifting)), and find out which
products of modular factors are true factors. The last step, the
*recombination*, is the difficult one: a polynomial with $r$ modular
factors has $2^r$ candidate subsets. Lenstra, Lenstra and Lovász showed
that factoring is possible in polynomial time [@LLL1982], but their
algorithm was not competitive. Van Hoeij [@vHo2002] turned the
recombination into a knapsack problem solved by lattice reduction,
which is fast in practice and, with the refinements of Belabas, van
Hoeij, Klüners and Steel [@BHKS2009], van Hoeij and Novocin
[@vHN2010], and Hart, van Hoeij and Novocin [@HvHN2011], provably
polynomial. The implementation of van Hoeij's algorithm in FLINT is
due to Novocin and Hart and follows [@HvHN2011] and [@Nov2008].

Since 2026, `fmpz_poly_factor` incorporates methods of the Prism
implementation of Ye and Zhang [@YZ2026]: the choice of the prime
([](#prime)), certificates for sums of radicals ([](#radical-sums)),
lifting in word arithmetic, a *precision ladder* that finds most
factors far below the precision of the final method ([](#ladder)), a
symmetry split, and a knapsack lattice reduced in machine words with an
exact certificate, which replaces van Hoeij's algorithm for up to 512
local factors ([](#knapsack)), reduced here column by column with
certified removal of rows. Van Hoeij's and Zassenhaus' algorithms
remain the final methods for whatever these leave over.

Throughout, $f$ has degree $n$ and leading coefficient $\ell =
\operatorname{lc}(f) > 0$, and $\|f\|_2$ is the Euclidean norm of its
coefficient vector.

## Reductions {#reductions}

`fmpz_poly_factor` first reduces to the factorisation of squarefree
primitive polynomials with nonzero constant term:

1. The content is removed, with the sign of $\ell$. Polynomials of
   degree at most 3 are handled directly: a quadratic splits if and
   only if its discriminant is a square, and a cubic is reducible if
   and only if it has a rational root, which `_fmpz_poly_factor_cubic`
   locates from real and 2-adic approximations of the roots
   ([](#cubic)).
2. The factor $x^k$ is split off.
3. If $f$ is monic and recognised as a translated sum of radicals, it is
   irreducible ([](#radical-sums)).
4. If $f = g(x^d)$ with $d > 1$, the polynomial $g$ of degree $n/d$ is
   factored, and the inflation $h(x^d)$ of each irreducible factor $h$
   of $g$ is handled separately ([](#deflation)).
5. Otherwise, if one of a few primes $p \nmid \ell$ (growing
   geometrically after a failure) gives a squarefree image of $f$, then
   $f$ is squarefree up to its content, since a repeated factor would
   survive the reduction (`_fmpz_poly_factor_squarefree_by_prime`), and
   only the content is removed. Failing that,
   `fmpz_poly_factor_squarefree` computes the squarefree
   factorisation $f = \prod_i g_i^i$ by Yun's algorithm [@Yun1976]
   ([](algorithms/polynomials/squarefree)), with the GCDs and cofactors
   of [](algorithms/polynomials/gcd-integers) (`fmpz_poly_gcd_cofactors`,
   which saves the exact divisions). Each squarefree part is
   factored by `_fmpz_poly_factor_zassenhaus`.

### Deflation and Capelli's theorem {#deflation}

If $h$ is irreducible, $h(x^d)$ need not be: $x - 4$ is irreducible
but $x^2 - 4$ is not. For prime exponents, Capelli's theorem decides
the question [@Sch2000].

::: theorem Capelli {#thm-capelli}
Let $h \in \mathbb{Q}[x]$ be irreducible, $\theta$ a root of $h$, $K =
\mathbb{Q}(\theta)$ and $p$ a prime. Then $h(x^p)$ is irreducible over
$\mathbb{Q}$ if and only if $\theta$ is not a $p$-th power in $K$.
:::

FLINT applies the prime case along a chain $h(x^d) = U(x^{d/p})$ with
$U = h(x^p)$. A *witness* that $\theta$ is not a $p$-th power is a
prime $q$ and a residue field $\mathbb{F}_{q^f}$ of $K$ above $q$ in
which the image of $\theta$ is not a $p$-th power, which by Euler's
criterion means $\theta^{(q^f - 1)/p} \ne 1$ when $p \mid q^f - 1$.
`_fmpz_poly_factor_inflation_is_irreducible_capelli` searches for a
witness with a budget linear in $\deg h$ (for $q \le 127$ and $\deg h
\ge 32$, the factor degrees modulo $q$ come from the byte
distinct-degree factorisation of
[](algorithms/polynomials/factoring-finite-fields#ddf-u8)); if it finds one, $h(x^p)$ is
irreducible, and otherwise $h(x^p)$ is factored by the general
algorithm at degree $p \deg h$, which is still smaller than factoring
$f$ from scratch. When $d \deg h \le 128$, $h(x^d)$ is factored
directly by the general algorithm, which is then cheaper than the chain
of tests.

### Sums of radicals {#radical-sums}

The Swinnerton-Dyer polynomials and their relatives, the minimal
polynomials of $\sqrt{a_1} + \cdots + \sqrt{a_k}$, have degree $n =
2^k$ and split into factors of degree at most 2 modulo every prime, the
worst case for every recombination method. They are recognised and
certified directly, following [@YZ2026].

::: lemma {#lem-radical-sum}
Let $a_1, \ldots, a_k$ be integers that are multiplicatively
independent modulo squares (together with $-1$: no nonempty product of
them is a square, up to sign). Then $\theta = \sum_i \sqrt{a_i}$ has
degree $2^k$ over $\mathbb{Q}$, and its minimal polynomial is
$\prod_{e \in \{\pm 1\}^k} (x - \sum_i e_i \sqrt{a_i})$.
:::

::: proof
By Kummer theory $K = \mathbb{Q}(\sqrt{a_1}, \ldots, \sqrt{a_k})$ has
degree $2^k$, and its Galois group acts on the $\sqrt{a_i}$ by all sign
changes. The $2^k$ conjugates $\sum_i e_i \sqrt{a_i}$ of $\theta$ are
distinct (two of them coinciding would give a linear relation between
the $\sqrt{a_i}$ over $\mathbb{Q}$), so $\theta$ generates $K$.
:::

`_fmpz_poly_factor_is_radical_sum` takes a monic $f$ of degree $n = 2^k
\ge 64$, shifts it to $g(x) = f(x + c)$ with $c = -f_{n-1}/n$, which must
be an integer, and requires $g$ to be even (the coefficient of
$x^{n-3}$ is checked before the Taylor shift). If $g$ is the polynomial
of the lemma, its roots $\beta$ satisfy
$$
\log \Bigl( 2^{-k} \sum_\beta e^{t \beta} \Bigr) = \sum_{i=1}^k \log
\cosh (t \sqrt{a_i}),
$$
so the power sums of the roots of $g$ determine the power sums of the
$a_i$, hence a polynomial of degree $k$ with roots $a_i$. If this
polynomial has $k$ distinct integer roots (of at most 128 bits) that are
independent modulo squares, which is decided by factoring them and
Gaussian elimination over $\mathbb{F}_2$, the product of the lemma is
rebuilt and compared with $g$. Only an exact match is accepted, so the
test is a proof of irreducibility; otherwise nothing is claimed.

### Root scaling {#scaling}

Minimal polynomials of algebraic numbers with a denominator, such as
$2^m \prod (x - \cos(2 \pi k / N))$, have a large leading coefficient
$\ell$ but simple roots after scaling. If $s^k \mid a_k$ for all
coefficients $a_k$ of $f$, where $s > 1$ is built from the primes below
1000 dividing $\ell$, then $f(x) = F(s x)$ with
$F = \sum_k (a_k / s^k)\, y^k \in \Z[y]$, and the factors of $f$ are
the primitive parts of $G(s x)$ for the factors $G$ of $F$.
`_fmpz_poly_factor_zassenhaus` factors $F$ instead, which is often
monic: the lifting precision then drops by $n \log_2 s$ bits and the
trace-based methods below, which need a small leading coefficient,
apply.

### Cubics {#cubic}

`_fmpz_poly_factor_cubic` looks for rational roots instead of factoring
modulo a prime, by a method from Schultz's notes [@Sch-mpoly]. Let $f =
a x^3 + b x^2 + c x + d$ with $a > 0$. With $X = 3a x + b$,
$$
27 a^2 f = X^3 - 3 A X - B, \qquad A = b^2 - 3ac, \qquad B = (9ac - 2b^2) b -
27 a^2 d,
$$
and a rational root of the monic $g = X^3 - 3AX - B \in \Z[X]$ is an
integer. Each integer root $r$ of $g$ gives the factor
$\operatorname{pp}(3a x + b - r)$ of $f$. The integer roots of $g$ are
found as follows (the cases $B = 0$ and $B = \pm 1$ are immediate).

1. *Small primes.* If $A$ and $B$ are odd, $g \equiv X^3 + X + 1 \pmod 2$
   has no root, so $f$ is irreducible. If $g$ has no root modulo one of
   the primes $5, 7, \ldots, 29$, $f$ is irreducible; this is tested at
   once by computing $\prod_{x=0}^{28} g(x)$ modulo the product of these
   primes, which fits in a word.
2. *Discriminant.* Let $D = B^2 - 4A^3$, so that the discriminant of $g$
   is $-27D$. If $D = 0$, the roots are $B/A$ and the double root
   $-B/(2A)$. If $D > 0$, $g$ has one real root, $\bigl(\sqrt[3]{4B + 4\sqrt
   D} + \sqrt[3]{4B - 4\sqrt D}\bigr)/2$ by Cardano's formula; it is
   computed with integer square and cube roots, and the three integers
   around the approximation are tested.
3. *Three real roots* ($D < 0$, hence $A > 0$). With $X = 2\sqrt{A} \cos
   \theta$ the equation becomes $2 A^{3/2} \cos 3\theta = B$, so all roots
   satisfy $|r| \le 2\sqrt A$. After a test modulo the primes $31, \ldots,
   47$, the roots are computed in the 2-adic integers $\Z_2$ to a
   precision $2^k$ with $2^{k - 1} > 2\sqrt A$, reduced to the symmetric
   range, and tested exactly.

For the 2-adic roots write $-3A = 2^{\alpha} a'$ and $-B = 2^{\beta} b'$ with
$a', b'$ odd, so that $g = X^3 + 2^\alpha a' X + 2^\beta b'$. The Newton
polygon of $g$ at 2 gives three cases.

- $2\beta = 3\alpha$: with $X = 2^{\beta/3} Y$, $g = 2^\beta (Y^3 + a' Y +
  b')$, which has no root modulo 2; $g$ has no root in $\Z_2$, and $f$ is
  irreducible.
- $2\beta < 3\alpha$: all roots have valuation $\beta/3$, so if $3 \nmid
  \beta$ there is none in $\Z_2$. Otherwise $X = 2^{\beta/3} Y$ gives
  $2^\beta (Y^3 + 2^{\alpha - 2\beta/3} a' Y + b')$, which is $(Y + 1)(Y^2 + Y
  + 1)$ modulo 2 with an irreducible quadratic factor, so there is
  exactly one root in $\Z_2$, found by Hensel lifting.
- $2\beta > 3\alpha$: with $X = 2^{\beta - \alpha} Y$ and $e = 2\beta - 3\alpha >
  0$, $g = 2^\beta (2^e Y^3 + a' Y + b')$, which has the simple root $Y \equiv
  1$ modulo 2. Newton iteration, doubling the precision at each step,
  lifts the factorisation
  $$
  2^e Y^3 + a' Y + b' = (Y + r)(2^e Y^2 - 2^e r Y + s), \qquad r, s \in
  \Z_2 \text{ odd},
  $$
  that is, $g = (X + 2^{\beta - \alpha} r)(X^2 - 2^{\beta - \alpha} r X +
  2^\alpha s)$. The roots of the quadratic have valuation $\alpha/2$. If
  $\alpha$ is odd, $-2^{\beta - \alpha} r$ is the only root in $\Z_2$. If
  $\alpha$ is even, the other roots are
  $$
  2^{\beta - \alpha - 1} r \pm 2^{\alpha/2} \sqrt{2^{2\beta - 3\alpha - 2} r^2 -
  s},
  $$
  with a 2-adic square root (an odd 2-adic integer is a square if and
  only if it is $1$ modulo 8). The square root loses precision, so $r$
  and $s$ are lifted further when the result is not precise enough.

Once an integer root $r_0$ has been found, the other roots are those of
$X^2 + r_0 X + r_0^2 - 3A$, rational if and only if $3(4A - r_0^2)$ is a
square. The method costs a bounded number of integer square and cube
roots and 2-adic Newton iterations on numbers of the size of the
coefficients, so it is much faster than the general algorithm for
cubics with large coefficients.

## The modular factorisation {#prime}

Let $f$ be squarefree and primitive with $f(0) \ne 0$. A prime $p$ is
*admissible* if $p \nmid \ell$, $p \nmid f(0)$ and $f \bmod p$ is
squarefree; all but finitely many primes are, since $f \bmod p$ is
squarefree when $p$ divides neither $\ell$ nor the discriminant. For an
admissible prime,

$$
f \equiv \ell \, g_1 g_2 \cdots g_r \pmod p
$$

with distinct monic irreducible $g_i \in \mathbb{F}_p[x]$, and every
irreducible factor $g$ of $f$ in $\Z[x]$ reduces to $\operatorname{lc}(g)
\prod_{i \in S} g_i$ for a subset $S$, the subsets of distinct factors
being disjoint. In particular $f$ has at most $r$ irreducible factors,
and it is irreducible if $r = 1$.

`_fmpz_poly_factor_choose_prime` examines several admissible primes,
keeps the one with the fewest factors, since the cost of recombination
grows with $r$, and combines the factor degrees of all of them: a true
factor of degree $k$ is a product of modular factors of total degree
$k$ modulo each prime, so $k$ must be a subset sum of the modular
degrees for every prime examined. The `zassenhaus_prune` functions
maintain the set of such degrees; if it contains no degree strictly
between 0 and $n$, the polynomial is irreducible, and otherwise subsets
of an impossible degree are skipped during recombination. Following
[@YZ2026], the prime is chosen as follows.

- Only the distinct-degree factorisation of each image is computed,
  which suffices for the degree sets; the equal-degree splitting is
  done once, for the chosen prime. For $p \le 127$ the images are
  handled in bytes: the squarefree test (from degree 64), and the
  distinct-degree factorisation by the byte DDF for small degrees and by
  the byte version of Berlekamp's algorithm for larger ones (448 to 2560
  for $13 < p \le 127$), which itself first separates the factors of
  small degree by the byte DDF
  ([](algorithms/polynomials/factoring-finite-fields#berlekamp-u8)).
- From degree 128, a further prime is examined only while the
  distinct-degree factorisations together cost less than an estimate of
  the work after the prime choice: lifting to the precision of the final
  method (the Mignotte bound if Zassenhaus recombination will be used,
  van Hoeij's starting precision otherwise, or for at most 20 local
  factors the precision of the trace certificate below if that is
  lower), plus the recombination. The estimate is checked again for the
  actual next admissible prime, which can be much larger than the
  last.
- The number of primes depends on the cost of what they can save: one
  to three primes when the degree is large compared with the coefficient
  size $H$ (in bits), since a modular factorisation then costs more than
  the lifting that a better prime would save, and up to 8 (16 when $H
  \ge 8n$) while the lifting is expensive and the degree set keeps
  shrinking, or when the best image has unusually many factors, all of
  the same degree. With a large leading coefficient at least three
  primes are examined.
- Inadmissible primes come in runs: products of many low-degree factors
  are not squarefree modulo many small primes, and the leading
  coefficient or the constant term may be divisible by all small primes
  (a primorial, say). After three consecutive failures of squarefreeness,
  or sixteen of the two coefficients (which are checked first, at little
  cost), the candidate primes grow geometrically instead of
  consecutively. Since only the primes dividing $\ell$, $f(0)$ or the
  discriminant are inadmissible, the search always ends. By Chebotarev's density
theorem, the factor degrees modulo a random prime are the cycle lengths
of a random element of the Galois group, so for a polynomial with
Galois group $S_n$, the typical case, $r$ is about $\log n$ on
average.

## Bounds and precision {#bounds}

Recombination recovers a factor from its image modulo $p^a$, which
requires a bound for its coefficients.

::: theorem Mignotte {#thm-mignotte}
If $g = \sum_{j=0}^m b_j x^j \in \Z[x]$ divides $f$ in $\Z[x]$, then
for all $j$

$$
|b_j| \le \binom{m-1}{j} \|f\|_2 + \binom{m-1}{j-1} |\operatorname{lc}(f)|,
$$

and in particular $\|g\|_\infty \le 2^m \|f\|_2$ [@Mig1974],
[@Coh1996, Theorem 3.5.1].
:::

`fmpz_poly_factor_mignotte` computes $B$, the maximum of this bound
over $1 \le j < n$ with $\|f\|_2$ rounded up, of $|f(0)|$ and of
$\ell$, so that every proper factor of $f$ has coefficients bounded by
$B$ (the extreme coefficients of a factor divide those of $f$).

::: lemma Recovering a factor {#lem-recover}
Let $g \in \Z[x]$ be a primitive divisor of $f$ with positive leading
coefficient, let $f \equiv \ell \prod_{i=1}^r g_i \pmod{p^a}$ with
monic $g_i$, and suppose that $g \equiv \operatorname{lc}(g) \prod_{i
\in S} g_i \pmod{p^a}$. If $p^a > 2 \ell B$, then $g$ is the primitive
part of the polynomial $\tilde g$ with coefficients in $(-p^a/2,
p^a/2]$ that is congruent to $\ell \prod_{i \in S} g_i$ modulo $p^a$.
:::

::: proof
The polynomial $(\ell / \operatorname{lc}(g))\, g$ has integer
coefficients, because $\operatorname{lc}(g) \mid \ell$, and it is
congruent to $\ell \prod_{i \in S} g_i$ modulo $p^a$, since
$\operatorname{lc}(g)$ is invertible modulo $p$. Its coefficients are
bounded by $\ell B < p^a/2$ in absolute value, so it is equal to
$\tilde g$, and its primitive part is $g$.
:::

The Zassenhaus algorithm therefore lifts to the least $a$ with $p^a
\ge 2 \ell B + 1$.

## Zassenhaus recombination {#zassenhaus}

::: algorithm Zassenhaus recombination {#alg-zassenhaus}
**Input:** squarefree primitive $f$, monic $g_1, \ldots, g_r$ with $f
\equiv \ell \prod g_i \pmod{p^a}$, where $p^a > 2 \ell B$.

**Output:** the irreducible factors of $f$.

1. $T \gets \{1, \ldots, r\}$, $F \gets f$, $k \gets 1$.
2. While $2k \le |T|$: for each $S \subseteq T$ with $|S| = k$ and a
   possible total degree, let $h$ be the primitive part of the
   symmetric residue of $\operatorname{lc}(F) \prod_{i \in S} g_i$
   modulo $p^a$; if $h \mid F$, output $h$ and set $F \gets F/h$ and $T
   \gets T \setminus S$. Then $k \gets k + 1$.
3. Output $F$ if $\deg F > 0$.
:::

::: theorem {#thm-zassenhaus}
[](#alg-zassenhaus) outputs the irreducible factors of $f$.
:::

::: proof
Every irreducible factor of $F$ corresponds to a subset of $T$, and the
subsets of distinct factors partition $T$. A factor $h$ found for a
subset $S$ divides $F$; if it were reducible, its irreducible factors
would correspond to proper subsets of $S$, which were tried earlier
and would have been removed from $F$. So every output is irreducible.
Since $F \mid f$, the bound $B$ applies to the factors of $F$, and
$\operatorname{lc}(F) \mid \ell$; by [](#lem-recover) (with $F$ and
$\operatorname{lc}(F)$ in place of $f$ and $\ell$) the factor of $F$
with subset $S$ is found when $S$ is tried. When all subsets of size at
most $|T|/2$ have been tried, $F$ is irreducible, since a reducible $F$
would have a factor with at most half of the remaining modular
factors.
:::

The number of subsets tried is at most $\sum_{k \le r/2}
\binom{r}{k} \le 2^{r-1}$, and each test is a trial division, made
cheap by `fmpz_poly_divides`, which first compares the constant
coefficients and the values at 1. This is fast when $r$ is small, the
typical case, and hopeless when $r$ is large. FLINT uses Zassenhaus
recombination when few local factors remain after the precision ladder
([](#ladder)): at most 5 at degree at most 64, or at most 8 when the
Mignotte precision is less than about four times van Hoeij's starting
precision; for the few classes left by the knapsack reduction
([](#knapsack)); and in `fmpz_poly_factor_zassenhaus`.

## Van Hoeij's algorithm {#van-hoeij}

Van Hoeij's idea [@vHo2002] is to represent subsets by indicator
vectors $v \in \{0, 1\}^r$ and to find the vectors of the true factors
as short vectors of a lattice. Let $g_1, \ldots, g_r$ be monic with
$f \equiv \ell \prod g_i \pmod{p^a}$, and for $S \subseteq \{1,
\ldots, r\}$ let $g_S = \prod_{i \in S} g_i$.

### Logarithmic derivatives {#cld}

The map $g \mapsto f g'/g$ turns products into sums:

$$
\frac{f g_S'}{g_S} = \sum_{i \in S} \frac{f g_i'}{g_i}.
$$

The *coefficients of the logarithmic derivative* (CLD) are the
coefficients of the polynomials $f g_i' / g_i$, which have degree less
than $n$ and are well defined modulo $p^a$, since $g_i$ divides $f$
there. If $g$ is a true factor of $f$, then $f g'/g = (f/g) g' \in
\Z[x]$, and its coefficients are much smaller than $p^a$: on $|x| =
\rho$, $f g'/g = f \sum_\alpha 1/(x - \alpha)$ over the roots $\alpha$
of $g$, and splitting the coefficients of $f$ at index $j$ gives the
bound computed by `fmpz_poly_CLD_bound` [@HvHN2011]: with $f = \sum
a_i x^i$ and any $\rho > 0$, the coefficient of $x^j$ in $f g'/g$ is at
most

$$
n \max\left( \rho^{-(j+1)} \sum_{i \le j} |a_i| \rho^i,\;
\rho^{-(j+1)} \sum_{i > j} |a_i| \rho^i \right),
$$

which is minimised numerically over $\rho$. For the $k$ lowest and
$k$ highest coefficients $j$, let $c_{ij}$ be the coefficient of $x^j$
in $f g_i'/g_i$ reduced into $(-p^a/2, p^a/2]$
(`_fmpz_poly_factor_CLD_mat`). If $v$ is the indicator vector of a true
factor $g$, then $\sum_i v_i c_{ij} \equiv [x^j]\, f g'/g \pmod{p^a}$
is small. The low coefficients are computed with `fmpz_poly_mullow`
and `fmpz_poly_divlow_smodp`, the high ones with
`fmpz_poly_mulhigh_n` and `fmpz_poly_divhigh_smodp`, so that only
$O(k)$ coefficients of each product are needed.

### The knapsack lattice {#lattice}

For a set $J$ of CLD columns, let $L$ be the lattice spanned by the
rows of

$$
\begin{pmatrix} 2^U I_r & C \\ 0 & p^a I_{|J|} \end{pmatrix},
\qquad C = (c_{ij})_{i \le r,\, j \in J},
$$

with each column of $C$ scaled down so that the values produced by
true factors become small. The vector $(2^U v, \ldots)$ of a true
factor then has length at most about $2^U \sqrt{r + 1}$, while a
random 0-1 combination produces entries of the size of $p^a$. The
vectors of the true factors span a sublattice $W$ whose rank is the
number of irreducible factors, and the reduced echelon basis of $W$
consists of the indicator vectors of the factors, a *0-1 basis*.
Lattice reduction finds a basis of a lattice $L' \supseteq W$ of
decreasing rank, by the following lemma.

::: lemma Short vectors after reduction {#lem-lll-removal}
Let $b_1, \ldots, b_m$ be a basis of a lattice with Gram–Schmidt
vectors $b_1^*, \ldots, b_m^*$, and suppose $\|b_i^*\| > \beta$ for all
$i > k$. Then every lattice vector of norm at most $\beta$ lies in the
span of $b_1, \ldots, b_k$.
:::

::: proof
Write $v = \sum_{i \le j} c_i b_i$ with integers $c_i$ and $c_j \ne 0$.
The component of $v$ orthogonal to $b_1, \ldots, b_{j-1}$ is $c_j
b_j^*$, so $\|v\| \ge |c_j| \|b_j^*\| \ge \|b_j^*\|$. If $\|v\| \le
\beta$, then $\|b_j^*\| \le \beta$, so $j \le k$.
:::

After each LLL reduction, `fmpz_lll_with_removal_ulll` drops the final
basis vectors whose Gram–Schmidt norm exceeds the bound $\beta^2 = (r
+ 1) 2^{2U}$ ([LLL with removals](algorithms/linear-algebra/lll#removals), with the
truncation strategy [](algorithms/linear-algebra/lll#ulll));
by the lemma, $W$ survives. Each new column of CLD data
can only lower the rank of $L'$, and enough columns at enough precision
make $L' = W$ [@vHo2002], [@HvHN2011].

::: algorithm Van Hoeij's algorithm with gradual feeding {#alg-van-hoeij}
**Input:** squarefree primitive $f$ of degree $n$ and its factorisation
modulo an admissible prime $p$ into $r$ monic factors.

**Output:** the irreducible factors of $f$.

1. Choose an initial precision $a$ (see below) and lift the factors to
   precision $p^a$. Set $M \gets 2^U I_r$ with $U = \lceil \log_2
   (\max(r, 20) + 1) \rceil$.
2. If the first $r$ columns of $M$ define a partition of $\{1, \ldots,
   r\}$, form the corresponding products; if they all divide $f$,
   output them and stop.
3. Compute the CLD data for $k$ low and $k$ high coefficients, leaving
   out coefficients whose CLD bound is too large compared to $p^a$.
4. For each new column, taken alternately from the low and the high
   end: append it to $M$, keeping only the bits of the entries above
   the CLD bound (`fmpz_mat_next_col_van_hoeij`); if this makes the
   matrix worth reducing, run LLL with removal, and go to step 2.
5. When the columns are used up, double $k$ (up to about $n/2$); when
   all coefficients have been used, double the precision $a$, continue
   the Hensel lift, and go to step 2.
:::

The test in step 2 is `fmpz_poly_factor_van_hoeij_check_if_solved`:
it reads a partition from the echelon form of the first $r$ columns
(`fmpz_mat_col_partition`), forms the products of the lifted factors
in each part, multiplied by $\ell$ and reduced modulo $p^a$, and
checks that their primitive parts divide $f$, first modulo 2 and then
over $\Z$. Since the answer is verified by division, the output is
always correct; the bounds only ensure that the algorithm makes
progress and terminates.

*Gradual feeding*, adding one column at a time, keeps each LLL call on
a matrix whose new column has only a few more bits than the reduced
basis, which is what makes the total work polynomial [@vHN2010],
[@HvHN2011]. The starting precision is about the least $a$ with

$$
p^a \ge 2^{2.5 r + b} \sqrt{n + 1},
$$

where $b$ is the bit size of the smaller of the CLD bounds of the
lowest and the highest coefficient, but not more than the Zassenhaus
precision. This is usually far below the Mignotte bound and enough for
the first few columns to determine the factorisation; otherwise the
precision is doubled and the Hensel lift continued with
`_fmpz_poly_hensel_continue_lift`. The first rounds use $k = 30$ (or
50 for $r > 200$) coefficients from each end instead of 10 when $3r >
n + 1$.

## The precision ladder {#ladder}

`_fmpz_poly_factor_lift_recombine` performs the lifting and
recombination for `fmpz_poly_factor`. It uses methods of the Prism
implementation [@YZ2026] to remove as many factors as possible at low
precision, and hands whatever is left to one of the final methods,
which certify the result. Let $f$ be squarefree and primitive with
$r$ local factors modulo $p$.

1. *Symmetry split.* If $r \ge 64$ and $n \ge 192$, the gcds of $f$
   with $f(-x)$ and with the reversal of $f$ are computed modulo $p$;
   if one has large degree, the gcd over $\Z$ is a proper factor of
   $f$, and both parts are factored from scratch. This removes, at the
   cost of a few multiplications, the factors $h$ that occur together
   with $h(-x)$ or with their reversal, which would otherwise multiply
   the number of local factors.
2. *Lifting in word arithmetic.* The local factors are lifted to the
   largest power $P = p^a < 2^{\mathrm{FLINT\_BITS} - 2}$ by
   `_fmpz_poly_hensel_start_lift_nmod`, which runs the quadratic
   multifactor lift with `nmod_poly` arithmetic and produces the same
   Hensel tree as `_fmpz_poly_hensel_start_lift`. Later lifts reduce $f$
   modulo the target power first, and lift the two subtrees of a node in
   parallel when threads are available and both are large enough.
3. *Single factors and pairs.* Each local factor $g_i$, and each pair of
   local factors of total degree at most 4, is tested as a true factor
   (see below).
4. *Block search by traces*, for more than 10 local factors and a
   leading coefficient of at most 20 bits (see below).
5. *The ladder.* The precision is doubled, continuing the Hensel lift,
   and the single factors (and the block search, when the tables are
   small) are tested again at each level, until the precision reaches
   that of the final method for the remaining cofactor: van Hoeij's
   starting precision, or the Mignotte precision if Zassenhaus
   recombination will finish. When the knapsack reduction will be the
   final method for at least 64 local factors, the target is instead
   the precision its cheapest columns need, if that is less than half.
   For 2 to 20 local factors whose final precision is expensive, the
   lift first goes only as far as the trace certificate below needs
   (one power sum, then two).
6. *The final method.* The cofactor is irreducible if one local factor
   remains or if the degree sets admit no proper factor; a remaining
   sum of radicals is certified as in [](#radical-sums). Otherwise
   the knapsack reduction ([](#knapsack)) is tried for 14 to 512 local
   factors, and then van Hoeij's algorithm, continuing the lift of the
   ladder when no factor has been removed (after a failed knapsack on
   more than 128 local factors, first up to van Hoeij's starting
   precision), or Zassenhaus recombination on the lift of the ladder. Before van Hoeij's algorithm on at least
   128 local factors of a polynomial of degree at least 512, 12 more
   primes are examined, and one with at most 90% of the local factors
   is used instead.

**Tests for factors.** A candidate $G$ for a set $S$ of local factors
is reconstructed from the monic product $h \equiv \prod_{i \in S} g_i$
modulo $P$ by rational reconstruction of its coefficients, scaled by
a common denominator ([](algorithms/number-theory/rational-reconstruction)):
if $G$ is primitive with $\|G\|_\infty \le N$, $\operatorname{lc}(G)
\le D$ and $2 N D < P$, then $\operatorname{lc}(G)\, h \equiv G$ is
recovered. This requires only about twice the size of the
coefficients of $G$, however large $\ell$ is, whereas the Zassenhaus
bound of [](#lem-recover) includes the factor $\ell$. Before that, the
primitive part of the symmetric residue of $\ell h$ is tried: for a
factor $G$ with $\operatorname{lc}(G) \mid \ell$ it equals $G$ as soon
as $P > 2^{16} |\ell| \|G\|_\infty$, about half the precision when
$\ell$ is small. A candidate is
accepted if $G \bmod p$ is a scalar multiple of $\prod_{i \in S} g_i
\bmod p$ and $G$ divides the cofactor modulo a word-size prime $q$.
For a single local factor $G$ is then irreducible, since $G \bmod p$
is irreducible of the same degree; a pair or block is factored again
(by the small-degree methods, the degree sets or Zassenhaus' algorithm),
since it could be a product of true factors. The accepted factors are
divided out of the cofactor exactly, by one division (by their product,
built as a balanced tree) when the cofactor is next needed. If that division fails, which needs a false positive
modulo $q$, everything found by the ladder is discarded and van Hoeij's
algorithm is run on the original local factors.

**Block search by traces.** Let $s_i = \ell \sum \alpha$ over the
$p$-adic roots $\alpha$ of $g_i$, computed modulo $P$ from the
subleading coefficient of $g_i$. For the set $S$ of local factors of a
true factor $G$ of degree $k$, the sum $\sum_{i \in S} s_i =
-(\ell / \operatorname{lc}(G))\, G_{k-1}$ is an integer of the size of
the coefficients of $G$ times $\ell$, hence small when $\ell$ and $G$
are, whereas the sum over any other set is a random residue modulo $P$.
The sums over all sets of at most 3 active local factors (of total
degree at most half the degree of the cofactor) are tabulated and
sorted by a one-pass bucket sort; blocks of up to 6 local factors are
found as single entries with a small sum or as pairs of entries with
a small sum (meet in the middle). Every proposal must pass two more
necessary conditions: the second power sum of the roots, times
$\ell^2$, must be small, and the product of the constant terms, times
$\ell$, must divide $\ell f(0)$. It is then tested as above. The work
is bounded by a budget, and the search is abandoned when many
proposals fail, which happens for structured inputs whose traces sum
to zero identically.

**Trace certificate.** Every complex root of $g$ has absolute value
below $2^R$, with $R$ from Fujiwara's bound. If $G$ is a proper factor
of the cofactor $g$ with $\operatorname{lc}(G) \mid \ell$ and local
factors $S$, then $\ell$ times the $k$-th power sum of its roots is an
integer of absolute value less than $|\ell|^k \deg(G)\, 2^{kR}$, and it
is congruent to the sum over $S$ of the corresponding values $t_{i,k}$
of the local factors. When $P$ exceeds twice the bound, a set $S$ whose
symmetric residue is larger cannot come from a factor. For at most 20
local factors, all sets of total degree at most $n/2$ are enumerated
in Gray code order, with a word-size filter on $\lfloor 2^{64} t / P
\rfloor$ before the exact test, for the first power sum and then the
first two; if no set passes, $g$ is irreducible. Beyond 12 local
factors the lift goes this far only if the final method needs that
precision anyway. This needs
about $\log_2 |\ell| + R$ bits per power sum instead of the Mignotte
precision, which proves irreducible polynomials with large coefficients
and few local factors much sooner.

### Knapsack reduction in machine words {#knapsack}

For 14 to 512 remaining local factors,
`_fmpz_poly_factor_knapsack_classes` finds the knapsack structure of
[](#lattice) by lattice reduction in machine words, following [@YZ2026]
for the data and the word-size arithmetic. Its output is not a factorisation but a partition of the
local factors into *classes* that is certified to refine the true one:
local factors of different irreducible factors are never in the same
class. One class proves that the cofactor is irreducible.

*Data.* Columns are CLD coefficients of $f g_i'/g_i$ at both ends,
taken in order of increasing CLD bound $B_t$ (computed lazily);
columns whose values are small for every local factor carry no
information (for instance half of them when $f$ is even) and are
dropped. With $s$ usable bits for a column, each value $v_i \in [0, P)$
is rounded to $x_i = \lfloor v_i 2^s / P \rceil \bmod 2^s$.

::: lemma {#lem-knapsack-rounding}
If $P \ge 2^{s+2} B_t$ and $S$ is the set of local factors of a true
factor, then $\sum_{i \in S} x_i$ is congruent modulo $2^s$ to an
integer of absolute value at most $\lfloor |S|/2 \rfloor$. The same
holds for the slices $\lfloor x_i / 2^{W j} \rceil \bmod 2^W$ of $x_i$,
$j \ge 0$, provided that $s \ge W (j + 1)$ and $2^{W j} > |S|$ for $j >
0$.
:::

::: proof
$\sum_{i \in S} v_i = V + mP$ with $|V| \le B_t$ the integer
coefficient of $f G'/G$. Hence $\sum_i x_i = m 2^s + V 2^s / P + E$
with $|V 2^s / P| \le 1/4$ and $|E| \le |S|/2$ from the roundings, and
the integer $\sum_i x_i - m 2^s$ has absolute value at most $|S|/2 +
1/4$, so at most $\lfloor |S|/2 \rfloor$. For a slice, the sum is $m
2^{s - Wj} + \epsilon / 2^{Wj} + E'$ with $|\epsilon| \le \lfloor
|S|/2 \rfloor$ and $|E'| \le |S|/2$; the first term vanishes modulo
$2^W$, and the rest is less than $\lfloor |S|/2 \rfloor + 1$ in
absolute value when $2^{Wj} > |S|$.
:::

*Lattice.* With $K$ slice columns of $W_c \le 44$ bits each, the lattice
$L$ is generated by the rows $(2^w e_i, a_i)$, $1 \le i \le r$, where
$a_i$ holds the slices of local factor $i$, and by $2^{W_c}$ times the
unit vectors of the slice coordinates. The number of bits, the weight
$w$ and the LLL parameter $\delta$ depend on $r$ (about $r \log_2 r +
r^2/64$ bits, $w$ from 4 to 7, $\delta$ from 0.82 to 0.96, the tuning
of [@YZ2026]). By [](#lem-knapsack-rounding), the indicator vector of a
true factor with at most $\lfloor r/2 \rfloor$ local factors, extended
by its first $c$ slice sums, has squared norm at most
$$
\beta_c = \lfloor r/2 \rfloor 4^w + c \lfloor r/4 \rfloor^2.
$$

*Gradual reduction.* The slice columns are added one at a time. Stage
$c$ starts from a basis $y_1, \ldots, y_d$ of a lattice $L_{c-1}$ in
the first $r + c - 1$ coordinates that contains all the targets
(initially the rows $2^w e_i$). Each row is extended by the exact value
of its slice combination modulo $2^{W_c}$, reduced to the symmetric
range, and the row $2^{W_c} e_{r+c}$ is inserted first; projecting out
its direction leaves the Gram–Schmidt data of the other rows unchanged.
These rows generate the lattice of vectors $(x, z)$ with $x \in
L_{c-1}$ and $z$ congruent to the slice combination of $x$, which
contains the extended targets. The basis is LLL-reduced with a
floating-point Gram–Schmidt system and exact integer row operations;
the entries are kept below $2^{60}$ in absolute value (checked), and
when a size reduction by single words would overflow in an intermediate
step, the combined update is computed with two words per entry. After
the stage, trailing rows whose Gram–Schmidt norms provably exceed
$\beta_c$ are removed:

::: theorem Certificate {#thm-knapsack-certificate}
Let $Y$ be a basis with rows $y_1, \ldots, y_m$, and suppose that $U =
T Y$ for an integral lower triangular $T$ with diagonal entries
$2^{b_i}$, and that $U U^{\mathsf T} \succeq \operatorname{diag}(D_1,
\ldots, D_m)$ with $D_i > 0$. Then $\|y_i^*\|^2 \ge D_i / 4^{b_i}$, and
every vector of the lattice of squared norm at most $\beta$ is an
integer combination of $y_1, \ldots, y_k$, where $k$ is the largest
index with $D_k \le 4^{b_k} \beta$ (or 0).
:::

::: proof
The squared Gram–Schmidt lengths of $U$ are $\det G_i / \det G_{i-1}$
for the leading principal submatrices $G_i$ of $U U^{\mathsf T}$, that
is $1 / (G_i^{-1})_{ii} \ge D_i$, since $G_i \succeq
\operatorname{diag}(D_1, \ldots, D_i)$. As $T$ is lower triangular,
$u_i^* = 2^{b_i} y_i^*$, so $\|y_i^*\|^2 \ge D_i / 4^{b_i}$. For $i >
k$, $\|y_i^*\|^2 > \beta$, and the second statement follows from
[](#lem-lll-removal).
:::

Since the rows are exact, they are a basis of the stage lattice by
construction, and only these lower bounds are needed. The transformation
$T$ is obtained by rounding the inverse Gram–Schmidt transformation
computed in floating point, with the scaling chosen row by row from
known bounds for the entries so that $|U_{ij}| < 2^{56}$ and all inner
products fit in 128 bits; the bound $U U^{\mathsf T} \succeq
\operatorname{diag}(D)$ comes from weighted Gershgorin bounds on the
exact Gram matrix, rounded in the safe direction. Nothing computed in
floating point is trusted.

The removal is attempted when enough trailing rows look long, and
always at the stages where the reduction may stop. When the local
factors combine into few true factors, the dimension soon drops to
about the number of true factors, and the later stages are cheap. The
reduction stops after the requested columns if fewer than $r/2$ rows
remain; otherwise further columns, with as many bits again, are added
in the same way. The intermediate stages are reduced with $\delta \le
0.75$, the stages where the reduction may stop with $\delta \ge 0.9$,
and all stages with $\delta = 0.99$ from dimension 150, where a weakly
reduced basis makes the floating-point data inaccurate. The dimension
is at most 1024.

::: corollary {#cor-knapsack-classes}
Call two local factors equivalent if they have the same coordinates in
$y_1, \ldots, y_k$. Then the classes refine the true factorisation.
:::

::: proof
At most one irreducible factor has more than $r/2$ local factors. Two
local factors $i, j$ of different irreducible factors therefore lie in
the same set and not the other for some irreducible factor with at most
$r/2$ local factors. Its indicator vector is a combination of $y_1,
\ldots, y_k$, so one of these rows has different coordinates $i$ and
$j$.
:::

If the precision is too low for the required bits, the function
reports the precision that would suffice; the ladder then continues the
lift once and retries. With $r \ge 48$ and as many classes as local
factors, or with more than 128 local factors and a failure, it retries
with a quarter more bits, and if that fails too, with columns that are
random combinations of up to 32 CLD coefficients with multipliers below
$2^{16}$ (the bound of a combination is the same combination of the
bounds), which avoids structural relations between individual
coefficients. The local factors are ordered by decreasing degree, which
makes the reduction faster.

The classes are used as follows. The product of each class but the
largest is reconstructed and divided out, as in van Hoeij's solution
check; if all divide, they are the irreducible factors (a class
product that divides $f$ is a product of true factors whose local
factors form that class, hence a single true factor, since the classes
refine the factorisation), and the cofactor is the last one. Otherwise
the class products are taken as new local factors, and the ladder is
run on them; for at most 6 classes, single classes are tested as the
precision doubles, which finds the factors at about twice their size,
and the subset search of Zassenhaus' algorithm finishes.

The word-size implementation needs 64-bit words; on 32-bit
configurations `_fmpz_poly_factor_knapsack_classes` returns no
information and van Hoeij's algorithm is used.

## Complexity {#complexity}

For a polynomial of degree $n$ with $b$-bit coefficients, the
Mignotte precision is $a \log p = O(n + b)$ bits, and the Hensel lift
to that precision costs $O(M(n) \log r)$ operations on integers of
that size ([](algorithms/polynomials/hensel-lifting)). Zassenhaus
recombination adds up to $2^{r-1}$ trial divisions. Van Hoeij's
algorithm with gradual feeding runs in time polynomial in $n$ and $b$
[@HvHN2011], and usually needs much less than the Mignotte precision;
the LLL work is small unless $r$ is large and there are many factors
of similar degree. The classical worst cases of the Zassenhaus
algorithm, such as the Swinnerton-Dyer polynomials of degree $n = 2^k$,
which have $n/2$ factors modulo every prime, are easy: they and their
translates are certified irreducible directly ([](#radical-sums)), in
about 10 milliseconds for $S_{10}$ of degree 1024 on the x86-64 machine
used for this documentation, and van Hoeij's algorithm alone needs about
0.1 seconds for $S_7(x + 1)$ of degree 128.

## Use in FLINT {#use}

- `fmpz_poly_factor` performs the reductions of [](#reductions) and
  calls `_fmpz_poly_factor_zassenhaus` with cutoff 8 and van Hoeij's
  algorithm enabled; `fmpz_poly_factor_zassenhaus` uses only the
  Zassenhaus recombination.
- `_fmpz_poly_factor_zassenhaus` chooses the prime with
  `_fmpz_poly_factor_choose_prime`. With van Hoeij's algorithm enabled
  it calls `_fmpz_poly_factor_lift_recombine` ([](#ladder)), which uses
  `_fmpz_poly_hensel_start_lift_nmod`,
  `_fmpz_poly_factor_knapsack_classes` and, as final methods,
  `_fmpz_poly_factor_van_hoeij_with_lift` and
  `fmpz_poly_factor_zassenhaus_recombination_with_prune`. Otherwise it
  lifts with `fmpz_poly_hensel_lift_once` to the Mignotte precision and
  calls `fmpz_poly_factor_zassenhaus_recombination_with_prune`.
- `fmpz_poly_factor_van_hoeij` uses `_fmpz_poly_hensel_start_lift`,
  `_fmpz_poly_hensel_continue_lift`, `_fmpz_poly_factor_CLD_mat`,
  `fmpz_mat_next_col_van_hoeij`, `fmpz_lll_with_removal_ulll` (with
  $\delta = 0.75$ and $\eta = 0.81$; see [](algorithms/linear-algebra/lll))
  and `fmpz_poly_factor_van_hoeij_check_if_solved`.
- `fmpz_poly_factor_squarefree`, `fmpz_poly_factor_mignotte`,
  `fmpz_poly_CLD_bound`, `_fmpz_poly_factor_inflation_is_irreducible_capelli`,
  `_fmpz_poly_factor_quadratic` and `_fmpz_poly_factor_cubic` provide
  the remaining steps.
- Multivariate polynomials over $\Z$ are factored by `fmpz_mpoly_factor`,
  which reduces to univariate factorisations of this kind
  ([](algorithms/multivariate/overview)); polynomials over number fields
  and finite fields have their own modules.

::: functions fmpz_poly_factor fmpz_poly_factor_zassenhaus _fmpz_poly_factor_zassenhaus fmpz_poly_factor_van_hoeij fmpz_poly_factor_squarefree fmpz_poly_factor_zassenhaus_recombination_with_prune _fmpz_poly_factor_inflation_is_irreducible_capelli _fmpz_poly_factor_choose_prime _fmpz_poly_factor_lift_recombine _fmpz_poly_factor_knapsack_classes _fmpz_poly_factor_knapsack_word _fmpz_poly_factor_is_radical_sum :::
