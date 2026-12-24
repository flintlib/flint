---
title: The gamma function
summary: Rigorous evaluation of Γ, 1/Γ and log Γ in ball arithmetic — the Stirling series with Olver's error bound and argument reduction, rising factorials by rectangular and binary splitting, a tabulated Taylor series of 1/Γ for low and medium precision, fast formulas for rational arguments, and the principal branch of log Γ.
complexity: Stirling series at p bits — O(p) terms and an argument shift by O(p), with O(p^{1/2}) full multiplications for each part using rectangular splitting; rational arguments with small denominators — O(M(p) log² p) by binary splitting.
order: 30
---

FLINT computes $\Gamma(z)$, $1/\Gamma(z)$ and
$\log\Gamma(z)$ for real and complex balls with a combination of four
methods:

| Method | Arguments | Implemented by |
|---|---|---|
| [Stirling series](#stirling) with argument reduction | general; large arguments; high precision | `arb_hypgeom_gamma_stirling`, `acb_hypgeom_gamma_stirling` |
| [Taylor series of $1/\Gamma$](#taylor) with tabulated coefficients | $\lvert z\rvert \lesssim 160$ near the real axis, up to about 3400 bits | `arb_hypgeom_gamma_taylor`, `acb_hypgeom_gamma_taylor` |
| [Rational arguments](#rational) | exact $p/q$ | `arb_hypgeom_gamma_fmpq` |
| [Rising factorials](#rising) | argument reduction $\Gamma(z) = \Gamma(z+r)/(z)_r$ | `arb_hypgeom_rising_ui_rec`, `acb_hypgeom_rising_ui_rec` |

and computes the [principal branch of $\log\Gamma$](#lgamma) with a
branch correction. The methods are described by Johansson [@Joh2023g];
the Stirling series code goes back to Arb [@Joh2017; @Joh2014a].
[Choosing a method](#choosing) summarizes which one is used when.

## The Stirling series {#stirling}

For $z \notin (-\infty, 0]$ and $n \ge 1$,
$$
\log \Gamma(z) = \left(z-\frac{1}{2}\right)\log z - z +
\frac{\log 2 \pi}{2} + \sum_{k=1}^{n-1}  \frac{B_{2k}}{2k(2k-1)z^{2k-1}}
+ R_n(z),
$$
where $B_{2k}$ are Bernoulli numbers and the remainder is exactly
[@Olv1997, pp. 293–295]
$$
R_n(z) = \int_0^{\infty} \frac{B_{2n} - \tilde B_{2n}(x)}{2n(x+z)^{2n}} dx,
$$
with $\tilde B_{2n}(x)$ the periodic Bernoulli function. To evaluate
the gamma function of a power series (as `arb_poly_gamma_series` and
`acb_poly_gamma_series` do), $z$ is replaced by $z + t \in \mathbb{C}[[t]]$.

::: lemma {#lem-olver}
Let $z = |z| e^{i\theta}$ with $|\theta| < \pi$ and $x \ge 0$. Then
$|x + z| \ge (x + |z|) \cos(\theta/2)$.
:::

::: proof
$|x+z|^2 - (x+|z|)^2 \cos^2(\theta/2) = x^2 + 2x|z|\cos\theta + |z|^2 -
(x+|z|)^2 (1 + \cos\theta)/2 = (1 - \cos\theta)(x - |z|)^2/2 \ge 0$.
:::

::: theorem Error bound for the Stirling series {#thm-stirling}
Let $b = 1/\cos(\arg(z)/2)$. For $n \ge 1$ and $k \ge 0$, the
coefficients of the remainder of the Stirling series at $z + t$
satisfy
$$
|[t^k] R_n(z+t)| \le 2 |B_{2n}|
\frac{\Gamma(2n+k-1)}{\Gamma(k+1) \Gamma(2n+1)}
\; |z| \; \left(\frac{b}{|z|}\right)^{2n+k}.
$$
:::

::: proof
The numerator of the integrand satisfies $|B_{2n} - \tilde B_{2n}(x)|
\le 2|B_{2n}|$, since $|\tilde B_{2n}(x)| \le |B_{2n}|$. Expanding
$(x+z+t)^{-2n}$ in powers of $t$ gives $|[t^k](x+z+t)^{-2n}| =
\frac{(2n)_k}{k!} |x+z|^{-2n-k}$, and by [](#lem-olver) $|x+z|^{-1} \le
b/(x+|z|)$. Hence
$$
|[t^k] R_n(z+t)| \le \frac{2|B_{2n}|}{2n} \frac{(2n)_k}{k!} b^{2n+k}
\int_0^\infty \frac{dx}{(x+|z|)^{2n+k}} = \frac{2|B_{2n}|}{2n}
\frac{(2n)_k}{k!} \frac{b^{2n+k}}{(2n+k-1)|z|^{2n+k-1}},
$$
and $\frac{(2n)_k}{2n (2n+k-1) k!} = \frac{\Gamma(2n+k-1)}{\Gamma(2n+1)
\Gamma(k+1)}$.
:::

For $z = x + yi$ in the right half-plane, $b = \sqrt{1 + u^2}$ with $u =
y/(\sqrt{x^2+y^2} + x)$, and in the left half-plane $u = (\sqrt{x^2+y^2}
- x)/y$; these are the two forms of $\tan(\arg(z)/2)$ that avoid
cancellation. The bound is computed by `acb_gamma_stirling_bound` in
[`acb`](acb), with upper and lower bounds for $|z|$ and $|\arg z|$ over
the ball. On the positive real line $b = 1$. The bound is infinite if
the ball contains points of $(-\infty, 0]$.

### Argument reduction {#reduction}

Since $|B_{2n}| \approx 2 (2n)!/(2\pi)^{2n}$, the terms of the series
decrease only while $2n \lesssim 2\pi |z|$, and the smallest term is
about $e^{-2\pi|z|}$. An error below $2^{-p}$ therefore requires $|z|
\ge \beta p$ with $\beta > \log 2/(2\pi) \approx 0.11$. If $z$ is
smaller, it is shifted with
$$
\Gamma(z) = \frac{\Gamma(z+r)}{(z)_r}, \qquad (z)_r = z(z+1)\cdots(z+r-1),
$$
until $\operatorname{Re}(z) + r \ge 1$ and $|z + r| \ge \max(1, \beta
p)$. A larger $\beta$ means fewer terms but a longer rising factorial;
FLINT uses $\beta = 0.17$ up to 32768 bits, $0.20$ up to 131072 bits
and $0.24$ above, which balances the two costs. The number of terms
$n$ is the smallest one for which the bound of [](#thm-stirling) with
$k = 0$, estimated in double precision with `bernoulli_bound_2exp_si`,
is below $2^{-p}$. For $\operatorname{Re}(z) < -5$ the reflection
formula
$$
\Gamma(z) = \frac{\pi}{\sin(\pi z)\, \Gamma(1-z)}
$$
is applied first. Arguments with a huge real or imaginary part need no
shift and few terms; this case is detected from the exponents without
converting to doubles.

The working precision is the target precision plus a few guard bits,
plus the number of bits in the exponent of $z$ for large $|z|$ (to
compensate for the cancellation in $(z - \tfrac12)\log z - z$), but at
most the relative accuracy of the input plus 20 bits.

The Bernoulli numbers $B_2, \ldots, B_{2n}$ come from the global cache
of the [`bernoulli`](bernoulli) module
([](algorithms/number-theory/bernoulli)). Since $n = O(p)$ and $B_{2n}$
has $O(n \log n)$ bits, filling the cache costs more than one
evaluation at the same precision, but it is done only once. The cache
takes $O(n^2 \log n)$ bits, so it is filled only up to a size limit
($B_0, \ldots, B_{99999}$ by default, about 3.7 GB, reached at about
$1.1 \cdot 10^6$ bits; see [](bernoulli#cache-limit)); the sum reads the Bernoulli
numbers in decreasing order of index, and those beyond the limit are
generated on the fly by the reverse iterator at each evaluation.

### Evaluating the sum {#stirling-sum}

The sum $\sum_{k=1}^{n-1} B_{2k}/(2k(2k-1)z^{2k-1})$ is computed by
`arb_hypgeom_gamma_stirling_sum_horner` (and its complex counterpart)
up to 128 bits, and for moderately many terms up to about 2048 bits:
Horner's scheme in $w = 1/z^2$, where the small terms are added at a
reduced precision.

At higher precision `arb_hypgeom_gamma_stirling_sum_improved` uses the
following reformulation [@Joh2023g]. With $B_{2k} = (-1)^{k+1} 2
(2k)!\, \zeta(2k)/(2\pi)^{2k}$ and $\zeta(2k) = \sum_{j \ge 1}
j^{-2k}$, each term of the sum splits into the contributions
$$
\frac{(-1)^{k+1} \, 2 (2k-2)!\, z}{(2\pi j z)^{2k}}, \qquad j = 1, 2,
\ldots
$$
The terms with $k < M$ are computed with the exact Bernoulli numbers,
by rectangular splitting in $w$ with coefficients combined over common
denominators in groups of up to four. For $k \ge M$, the contributions
of $j = 1, \ldots, K$ are summed separately: for fixed $j$ they form a
polynomial in $u_j = -1/(2\pi j z)^2$ whose consecutive coefficients
differ by the small integer factors $(2k)(2k-1)$, so that the sum needs
one full multiplication only every $\sqrt{n}$ terms. The contributions
of $j > K$ are bounded with the Hurwitz zeta function $\zeta(2M,
K+1)$, and the cutoffs $M_j \ge M$ for each $j$ are chosen so that all
omitted parts are below $2^{-p}$. The splitting parameter $K$ (at most
100) grows like $\sqrt{p}$.

## Rising factorials {#rising}

FLINT has four algorithms for the rising factorial $(x)_n$.

- **Forward recurrence.** $n-1$ multiplications at a precision of $p +
  \log_2 n$ bits, enough to absorb the rounding errors. The increments
  $x + k$ are formed in place, without a full addition, when the
  exponent permits.
- **Binary splitting.** The product $\prod_{k<n}(x+k)$ as a balanced
  tree ([](algorithms/integers/binary-splitting)). If $x$ has $b$
  bits, the subproducts of length $\ell$ have about $\ell b$ bits until
  they reach the precision $p$, so the method costs $O(M(p) \log n)$
  when $nb \le p$, much less than $n$ full multiplications.
- **Rectangular splitting** [@Smi2001; @Joh2014b]. Split the product
  into $n/m$ blocks of $m$ factors and expand each block as a
  polynomial in $x$:
  $$
  (x + k)_m = x^m + \sum_{i=0}^{m-1} c_{k,i}\, x^i,
  $$
  with integer coefficients $c_{k,i}$ computed by the recurrence of
  `_arb_hypgeom_rising_coeffs_1` (in one word if they fit, in two
  words, or as `fmpz`). With the powers $x^2, \ldots, x^m$ computed
  once, each block is one dot product (`arb_dot_ui`, `arb_dot_uiui` or
  `arb_dot_fmpz`) of $m$ balls with small integers, and the blocks are
  multiplied together. The cost is about $m + n/m$ multiplications of
  full-precision numbers and $n$ multiplications of balls by small
  integers (plus $O(nm)$ word operations for the coefficients), instead
  of $n$ full multiplications; with $m \approx \sqrt n$ this is
  $O(\sqrt n)$ full multiplications. In practice $m$ is limited to 60
  so that the coefficients stay small.
- **Baby-step giant-step with an exact giant step**
  (`arb_hypgeom_rising_ui_bsgs`, real case). Let $m \ge 1$ be the
  midpoint of $x$ and $g \approx \sqrt n$, $w = \lfloor n/g \rfloor$.
  The polynomial $Q(t) = (gt)_g$ has integer coefficients and does not
  depend on $x$, and with $m/g = t_0 + a$, $t_0 = \lfloor m/g \rfloor$,
  $$
  (m)_{gw} = \prod_{k=0}^{w-1} Q(t_0 + a + k).
  $$
  The values $Q(t_0), \ldots, Q(t_0 + g)$ and their forward differences
  $\beta_\ell = \Delta^\ell Q(t_0)$ are exact integers. Newton's
  formula gives the differences at the shifted point, $\gamma_j =
  \Delta^j Q(t_0 + a) = \sum_\ell \beta_\ell \binom{a}{\ell - j}$,
  and the binomial transform $V_k = Q(t_0 + a + k) = \sum_j
  \binom{k}{j} \gamma_j$ gives all $w$ values; after scaling by
  factorials, both sums are products of an integer polynomial with a
  polynomial of balls, done in fixed point with one integer polynomial
  (middle) product each. The $V_k$ are then multiplied in a balanced
  tree and the remaining $n - gw$ factors are appended. The total is
  about $\sqrt n$ full multiplications instead of $n/60$.

  The sums cancel: the $V_k$ range over $(m)_g$ to $(m + gw)_g$, and the
  binomial sums have terms up to about $2^g$ and $3^w$ times larger than
  the result. The working precision is raised by a bound for these
  losses, $\log_2 ((m + g(w-1))_g/(m)_g) + g + 1.6 w + 2 \log_2 n$
  bits, computed as a sum of $\log(1 + d/(m+i))$ to avoid cancellation;
  when the $V_k$ decay (large $t_0$), the differences are first
  balanced by an exact power of two per index. The midpoint is
  evaluated exactly, and the input radius $\varepsilon$ is propagated
  at the end by $|(m+\varepsilon)_n - (m)_n| \le |(m)_n|
  (\exp(\varepsilon S) - 1)$ with $S = \sum_{k<n} 1/(m+k) \le 1/m +
  \log(1 + (n-1)/m)$. The result therefore has the accuracy of a
  numerically stable product (in tests, within a few bits of
  rectangular splitting). Since the integers $Q(t_0 + i)$ have about
  $g \log_2 (m+n)$ bits, the method is used only for $m \le
  2^{64} n^2$, and arguments $x < 1$ are first reduced to $x \ge 1$ by
  splitting off and reflecting the factors that are negative or below
  one.

`arb_hypgeom_rising_ui_rec` uses the forward recurrence for small $n$,
binary splitting when $x$ has at most $p/8$ bits, the baby-step
giant-step algorithm for $n \ge 5000$ and $p \ge 5000$, and
rectangular splitting otherwise; the complex version is analogous
(with the baby-step giant-step algorithm from $n \ge 4000$ and $p \ge
3000$, using complex shifts of the exact real or Gaussian integer
giant-step values and Gaussian integer polynomial products, and $g
\approx 0.7 \sqrt n$). Measured speedups of the
baby-step giant-step algorithm over rectangular splitting are 1.2 to 2
at $n \approx p \approx 10^4$, 3 to 4 at $n = p = 10^5$, and 4 to 8 at $n
= p = 3 \cdot 10^5$. Since the Stirling series for $\Gamma(x)$ uses
`arb_hypgeom_rising_ui_rec` for the argument reduction $x \to x + r$
with $r \approx 0.2p$, the shift becomes a minor part of the cost at
high precision (at $p = 3 \cdot 10^5$, the real gamma function is about
twice as fast). For $n \ge \max(p, 100)$, `arb_hypgeom_rising_ui`
computes $\Gamma(x+n)/\Gamma(x)$ instead, except that above $p =
40000$ the direct algorithm is kept up to $n = \min(p/20000, 4)\, p$
when $|x| < p/4$.

The jets $(x+t)_n \in \mathbb{R}[t]/(t^\ell)$ (`arb_hypgeom_rising_ui_jet`)
use the same methods with truncated polynomial arithmetic (including
the baby-step giant-step algorithm, applied to each Taylor coefficient
of the giant-step polynomial), plus a direct method for small $n$: the
coefficients of $(x+t)_n$ are integer combinations of the powers of $x$
(with Stirling numbers of the first kind as coefficients). They are
used for the power series gamma function and for the log-rising
factorial, whose coefficients $[t^j]\log(x+t)_n = (-1)^{j-1} j^{-1}
\sum_{k<n} (x+k)^{-j}$ are the reduction terms for the derivatives of
$\log\Gamma$. In the baby-step giant-step version
(`arb_hypgeom_rising_ui_jet_bsgs`) every Taylor coefficient of the
giant-step polynomial $Q(t + \tau)$ has positive coefficients, so
that the shifts of its values do not cancel; the jets of the giant
steps are multiplied in a balanced product tree, and the input radius
is propagated by a Cauchy bound at the end.
`arb_hypgeom_rising_ui_jet` uses it for length 2 from $n \ge 4000$ and
$p \ge 24000$, and for lengths 3 to 8 from $n \ge 3000$ and $p \ge
16000$, where it is up to 2 times faster than rectangular splitting at
$6.5 \cdot 10^4$ bits and 3 times at $1.3 \cdot 10^5$ bits; binary
splitting is used for length at least 64, or for $n \ge 32$ and $x$
with fewer than $p/1024$ bits.

**Complex arguments.** In `acb_hypgeom_rising_ui_bsgs` the exact
giant-step polynomial is evaluated at the integer nodes $t_0 + i$, $t_0
= \lfloor \operatorname{Re}(m)/g \rfloor$, or at Gaussian integer
nodes if $|\operatorname{Im}(m)| \ge 4g$; only the shift of the
Newton interpolation is complex, and the two products of an exact
vector by a ball vector are single Gaussian integer polynomial products
(`_fmpzi_poly_mulmid`). The giant step is $g \approx 0.7\sqrt n$, the
measured optimum (the polynomial products cost more relative to the
complex multiplications than in the real case), and the propagated
error uses $|x + k| \ge \max(\operatorname{Re}(x) + k,
|\operatorname{Im}(x)|)$. `acb_hypgeom_rising_ui_rec` uses it for $n
\ge 4000$ and $p \ge 3000$ (1.2 to 1.5 times faster than rectangular
splitting at $n = 5000$, 2 to 2.4 times at $n = 20000$), and so does
the jet version for lengths up to 8 (up to 2.3 times faster at $n =
20000$). Rectangular splitting and the forward recurrence also lose
accuracy for large $n$ when $|\operatorname{Im} x|$ is not small, since
every complex multiplication of rectangular balls enlarges the error
bounds (the wrapping effect); binary splitting and the baby-step
giant-step algorithm do not. From 16000 bits, `acb_hypgeom_rising_ui`
keeps the direct algorithm instead of two gamma functions for $n < c\,
p$, $c = \min(1 + p/30000, 3)$, if $|\operatorname{Re} x|$ and
$|\operatorname{Im} x|$ are below $p/4$.

### Derivatives {#stirling-derivatives}

Differentiating the Stirling series $j$ times gives
$$
\frac{d^j}{dz^j} \sum_{k=1}^{N-1} \frac{B_{2k}}{2k(2k-1) z^{2k-1}} =
(-1)^j \sum_{k=1}^{N-1} \frac{B_{2k} (2k+j-2)!}{(2k)!\, z^{2k+j-1}},
$$
with the remainder bounded by [](#thm-stirling). The improved
summation carries over unchanged: the coefficients
$B_{2k}(2k+j-2)!/(2k)!$ are exact rationals (combined over common
denominators as before), and in the $\zeta$ part the ratio of
consecutive coefficients becomes $(2k+j)(2k+j-1)$.
`arb_hypgeom_lgamma_jet` sums the series for each needed $j$, which
gives $\psi(x)$, $\psi^{(m)}(x)$ and jets of $\log\Gamma$, $\psi$ and
$\Gamma$ at about the cost of $\log\Gamma$ per coefficient. The
cancellation in the logarithm of a rising factorial jet amplifies the
input radius but not the rounding errors, so the reduction sums are
evaluated at the midpoint with a propagated error bound.

The shift and the number of terms are chosen per coefficient: absolute
accuracy $2^{-p}$ for $j \le 1$, and $2^{-p}$ relative to the leading
term $1/(j(j-1) z^{j-1})$ at the shifted point $z$ for $j \ge 2$. The
reduction sums come from `arb_hypgeom_rising_ui_jet` or, for a single
coefficient of high order, from direct summation at reduced precision.
Arguments below $-5$ use the reflection formula, with the coefficients
of $\log\sin \pi(x + \varepsilon)$ (in the complex case of $\cot
\pi(x + \varepsilon)$) from power series. In the complex version
(`acb_hypgeom_lgamma_jet`) the remainder is bounded by
`acb_gamma_stirling_bound` and the number of terms accounts for its
factor $1/\cos(\arg(z)/2)^{2n+j}$.

The power series functions `arb_poly_gamma_series`,
`arb_poly_lgamma_series`, `arb_poly_digamma_series` and
`arb_poly_rgamma_series` use these jets at points other than the poles
for lengths up to between 3 (at 64 bits) and 140 (above 4096 bits),
where they are about 1.5 to 8 times faster than the power series
Stirling algorithm (`arb_poly_rgamma_series` within $1/8$ of a pole
$-k$ evaluates at $h + k + 1$ and multiplies by the linear factors $h +
j + \varepsilon$ one at a time, which do not cancel). The complex
versions use them at non-real points up to length 5 at 64 bits, 16 at
256 bits, 64 at 1024 bits, 140 at 4096 bits and 240 above, where they
are 1.5 to 10 times faster and more accurate. The polygamma functions
`arb_hypgeom_polygamma_ui` and `acb_hypgeom_polygamma_ui` compute
$\psi^{(m)}$ as $(m+1)!$ times a single coefficient, so that the cost
does not grow with $m$ apart from the larger shift and the direct
summation of the reduction sum; `acb_polygamma` uses them for integer
$0 \le s \le \max(5, p/16)$, where they are faster than the Hurwitz
zeta function (2 to 4 times at 64 bits for $s \le 5$, about 4 to 12
times for the trigamma function from 1024 to 65536 bits in the real
case, and 3 to 9 times in the complex case). The digamma functions
`arb_digamma` and `acb_digamma` use Horner's rule up to 300 bits and
the improved summation above, with the reduction sum $\sum_{k<r}
1/(x+k)$ from a rising factorial jet.

## Taylor series of the reciprocal gamma function {#taylor}

The reciprocal gamma function is entire, and
$$
\frac{1}{\Gamma(1+x)} = \sum_{k=0}^{\infty} c_k x^k, \qquad c_0 = 1,
\; c_1 = \gamma, \; c_2 = \frac{\gamma^2}{2} - \frac{\pi^2}{12}, \ldots
$$
with coefficients that decrease faster than geometrically. FLINT
stores the first 536 coefficients to 3456 bits as static data
(`arb_hypgeom_gamma_coeffs`) and evaluates $1/\Gamma(1+u)$ for $|u|
\le 1/2$ with Horner's scheme (`arb_hypgeom_gamma_taylor`) or with
rectangular splitting and dot products (`acb_hypgeom_gamma_taylor`),
at a precision that decreases with the size of the terms; when the
target precision is low, the first terms are summed in double
precision. The number of terms $N$ is the first one for which the
tabulated exponent of $c_N$ and $|u|^N$ show that the tail is below
$2^{-p}$. Since the coefficients decay super-exponentially over the
range of the table, the first omitted term bounds the tail up to a
small factor, which is included; the complex version uses an explicit
bound for the tail that is valid for $|u| \le 16$ and the truncation
orders in the table.

For $x = u + r$ with an integer $r \ge 1$,
$$
\Gamma(x) = \frac{(1+u)_{r-1}}{1/\Gamma(1+u)},
$$
and for negative $r$ the formula is combined with $\Gamma(x) =
\Gamma(x + 1 - r)/(x)_{1-r}$. The method is fast because it needs no
logarithm, exponential or Bernoulli numbers. It is used for $|x| <
160$, precisions up to 3456 bits, and shifts that are not long
compared to the precision ($-(40 + (p - 40)/4) \le r \le 70 + (p -
40)/8$). For complex $z$ the imaginary part must also be small (at most
4 to 10, depending on the precision).

For inexact real input, the result is computed at the midpoint and the
propagated error is bounded with $|\Gamma'(x)| = |\Gamma(x)\psi(x)|$,
using a piecewise polynomial upper bound for $|\psi|$ taken as the
larger of its values at the two endpoints (the bound is not monotone
near $x_0$, where balls closer than $1/16$ to $x_0$ are left to the
methods of [](#inexact)). Wide real balls (radius above $2^{-16}$ or
precision below 40 bits) are enclosed directly from double-precision
upper and lower bounds for $\Gamma$ at the endpoints, using that
$\Gamma$ decreases on $(0, x_0)$ and increases on $(x_0, \infty)$ with
$x_0 \approx 1.4616$.

## Rational arguments {#rational}

For $x = p/q$ with small $q$, faster methods exist.

**Integers.** $\Gamma(n) = (n-1)!$ is computed exactly with
`fmpz_fac_ui` when $n < 1200$ or $n\log n$ is small compared to the
precision.

**Denominators 2, 3, 4 and 6.** With $x = a + m$, $0 < a \le 1$, the
rising factorial $(a)_m$ (computed with `arb_rising_fmpq_ui`) reduces
the problem to $\Gamma(a)$, and
$$
\Gamma(\tfrac12) = \sqrt\pi, \qquad
\Gamma(\tfrac23) = \frac{2 \pi}{\sqrt 3\, \Gamma(1/3)}, \qquad
\Gamma(\tfrac34) = \frac{\sqrt 2\, \pi}{\Gamma(1/4)},
$$
$$
\Gamma(\tfrac16) = \frac{\Gamma(1/3)^2}{(\pi/3)^{1/2}\, 2^{1/3}},
\qquad
\Gamma(\tfrac56) = \frac{2 \pi (\pi/3)^{1/2}\, 2^{1/3}}{\Gamma(1/3)^2}
$$
reduce it to the two constants $\Gamma(1/3)$ and $\Gamma(1/4)$. These
are computed by the [`mp_real`](mp_real) module and cached.
$\Gamma(1/3) = (810^{1/4} \pi / X)^{1/3}$, where $X$ is a rapidly
convergent hypergeometric series found by Guillera (2023), summed by
binary splitting in parallel with $\pi$. $\Gamma(1/4)$ comes from a
series of Ebisu for the lemniscate constant and, from about four
million bits, from
$$
\Gamma(\tfrac14) = \sqrt{\frac{(2\pi)^{3/2}}{\operatorname{agm}(1, \sqrt 2)}},
$$
whose arithmetic-geometric mean costs $O(M(p) \log p)$. Formulas for
other small fractions through elliptic integrals are given by Borwein
and Zucker [@BZ1992].

**General rational numbers at high precision.** For other denominators,
above about $7000 + 300\log_2 q$ bits and for $|x|$ not too large,
`arb_hypgeom_gamma_fmpq` writes $x = a + m$ with $0 < a \le 1$,
computes $\Gamma(1 + a)$ and splits it at $N \approx \alpha p\log 2$
(with $\alpha = 0.52$, and $N$ rounded to a number with trailing zero
bits) as $\Gamma(s) = \gamma(s, N) + \Gamma(s, N)$, $s = 1 + a$:
$$
\Gamma(s) = N^s e^{-N} \left(\frac{1}{s}\,{}_1F_1(1; 1+s; N) +
\frac{1}{N}\,{}_2F_0(1, 1-s; ; -1/N)\right).
$$
The convergent series is truncated after $n$ terms and bounded by its
first omitted term times a geometric series; the asymptotic series is
truncated after $n_2$ terms, with error at most $n_2!/N^{n_2}$, and is
computed at a lower precision since its contribution is multiplied by
$1/N$. The numbers of terms are determined with the Lambert $W$
function. Both series have rational term ratios in $N$ and the numerator
and denominator of $s$, so they are summed by binary splitting in
$O(M(p) \log^2 p)$ [@Bor1987; @Bre1976]. Below this precision, or for
large denominators, the Taylor or the Stirling series is applied to
the rational number rounded to a ball, with the working precision
raised by the size of $x$.

## Baby-step giant-step evaluation at high precision {#bsgs}

The Stirling series needs $O(p)$ Bernoulli numbers of $O(p \log p)$
bits each and $O(p)$ operations on them, so its cost grows like $p^2$
up to logarithms. For real $x$ of moderate size, `arb_hypgeom_gamma_bsgs`
instead evaluates the incomplete gamma split used for rational
arguments ([](#rational)),
$$
\Gamma(z) = N^z e^{-N} \left[ \frac{{}_1F_1(1; 1+z; N)}{z} +
\frac{{}_2F_0(1, 1-z;; -1/N)}{N} \right], \qquad z \in [1, 2],
$$
with $N = \lfloor 0.52 \log(2) p \rfloor$; the convergent series
needs $n \approx 1.3 \cdot 0.69 p$ terms (where $N^n/n! < 2^{-p}$),
and the asymptotic series is needed only to $p(1 - 0.52)$ bits, with
the number of terms chosen by the Lambert W function and at most $N$,
and its truncation error is bounded by the first omitted term,
$n_2!/N^{n_2}$. The argument is reduced to $z \in [1,2]$ by
$\Gamma(x) = (z)_k \Gamma(z)$ or $\Gamma(x) = \Gamma(z)/(x)_{|k|}$,
where for $k < 0$ the rising factorial is written as $(-1)^{|k|+1}
t\,(s)_{|k|-1}$ with $t = x + |k| - 1 \in [0, 1)$ and $s = 2 - |k| - x
\in (0, 1]$ computed from $x$, so that it has positive factors and full
relative accuracy near the poles.

Both series are summed by baby-step giant-step with exact giant steps,
as for the rising factorial ([](#rising)). A block of $g$ consecutive
terms with term ratio $r(x + l)$ acts on the pair (partial sum, term)
as an upper triangular $2 \times 2$ matrix whose entries are integer
polynomials in $x$ that do not depend on $z$:
$$
\frac{1}{P(x)} \begin{pmatrix} P(x) & A(x) \\ 0 & N^g \end{pmatrix},
\quad P(x) = (x)_g, \quad A(x) = \sum_{i<g} N^i (x+i)_{g-i}
$$
for ${}_1F_1$, and similarly with $B(x) = \sum_{l<g} N^{g-l} (-1)^l
(x)_l$ and the diagonal $N^g$, $(-1)^g P(x)$ for ${}_2F_0$. The values
of these polynomials at the $w$ giant-step points $x = y + jg$ ($y =
1 + z$, resp. $y = 3 - z$ after splitting off two terms of the
${}_2F_0$ series so that $(x)_g$ stays away from zero) are computed
from their exact values at the integer nodes $g(t_0 + i)$, $i \le g$
(binary splitting of the $2 \times 2$ products), by the Newton shift
and the binomial transform of `_arb_hypgeom_bsgs_values`, scaled by
$g!\,(w-1)!/j!$. A projective Horner pass then combines the blocks
with exact integer multipliers and no divisions until the end, at
about two full multiplications per block. With $g \approx 0.7\sqrt n$
the cost is about $\sqrt n$ full multiplications plus a few integer
polynomial products with $\sqrt n$ coefficients of $p$ bits, that is
$O(\sqrt p\, M(p) \log p)$.

Each giant-step value enters the Horner pass multiplicatively and needs
full relative accuracy, while it is computed with an error relative to
the largest value of its vector; the working precision is therefore
raised by the spread $\log_2(\max_j V_j / \min_j V_j)$ of each vector
(estimated with the logarithm of the gamma function in double
precision), by the excess of the largest node value over the largest
giant-step value when the nodes extend further than the points (for
$w < g$), and by $g + 1.6 w$ bits for the growth of the binomial sums.
In tests the result is within 4 bits of the target precision.

The input radius $r$ is propagated separately: $\Gamma$ is evaluated at
the exact midpoint of $z$ and the error $|\Gamma(z)| (\exp(2r) - 1)$ is
added, which is valid since $|\psi| \le 2$ on $[1/2, 5/2]$; the rising
factorial is evaluated on the ball. The reciprocal and the logarithm
are computed from the same pieces.

The algorithm needs no Bernoulli numbers. Measured against the Stirling
series with the Bernoulli numbers cached, it is 0.8 times as fast at
$1.5$ to $2 \cdot 10^5$ bits, about as fast at $2.5 \cdot 10^5$ bits,
1.2 to 1.5 times faster at $3 \cdot 10^5$ bits and 2.3 times faster at
$10^6$ bits (20 s against 46 s; the first Stirling evaluation, which
fills the cache, takes 100 s), with the same ratios for $|x|$ up to a
few thousand. `arb_hypgeom_gamma`, `arb_hypgeom_rgamma` and
`arb_hypgeom_lgamma` use it from 250000 bits of effective precision for
$|x| < p/64$. Exact dyadic arguments with more than $p/400$ fractional
bits also go to this algorithm rather than to the binary splitting
for rational arguments, whose cost grows with the size of the
denominator (at $3 \cdot 10^5$ bits, 1.5 s for a denominator of
$2^{300}$ and 2.9 s for $2^{800}$, against about 2.7 s).

**Complex arguments.** `acb_hypgeom_gamma_bsgs` writes $x = z + k$ with
$\operatorname{Re}(z) \in [1, 2)$ and evaluates the same split at the
midpoint, with the exact block polynomials of the real case and complex
giant-step values (computed as for `acb_hypgeom_rising_ui_bsgs`). The
truncation bounds of the real case remain valid since $|(1+z)_k| \ge
k!$ for $\operatorname{Re}(z) \ge 1$, and the remainder of the
asymptotic series is bounded by $|(1-z)_n|/N^n$, from $|\Gamma(z-n,
N)| \le \Gamma(\operatorname{Re}(z) - n, N) \le N^{\operatorname{Re}(z)
- n - 1} e^{-N}$. The sums cancel by about $\pi |\operatorname{Im}
z|/\log 2$ bits, which are added to the working precision, and the
input radius is propagated with a bound for $|\Gamma'| = |\Gamma\psi|$
on the ball computed at low precision. `acb_hypgeom_gamma`,
`acb_hypgeom_rgamma` and `acb_hypgeom_lgamma` use it from 300000 bits
for $|\operatorname{Re} x|, |\operatorname{Im} x| < p/64$, where it is
1.2 times faster than the Stirling series with the Bernoulli numbers
cached at 300000 bits and 1.2 to 1.5 times at 400000 bits. For the
logarithm, $\log\Gamma(z)$ is taken at the midpoint (as $\log(-\Gamma(z))
+ \pi i$ if $\operatorname{Re}\Gamma(z) < 0$, so that values near the
negative real axis cause no loss), the multiple of $2\pi i$ is
determined by a low-precision evaluation, the shift is corrected with
`acb_hypgeom_log_rising_ui`, and the input radius is propagated with a
bound for $|\psi|$; balls that straddle the branch cut are left to the
Stirling series.

## The saddle-point series {#saddle}

For large $x$, the substitution $t = x(1+v)$ in Euler's integral and
the Laplace method give
$$
\Gamma(x) = \sqrt{2\pi}\, x^{x-1/2} e^{-x}\, \Gamma^*(x), \qquad
\Gamma^*(x) \approx \sum_{j<J} (2j-1)!!\, b_{2j}\, x^{-j},
$$
where $g(v) = (1+v)^{x-1} e^{-xv + xv^2/2} = \sum b_k v^k$ is the
integrand with the Gaussian factored out. The coefficients satisfy
$b_{k+1} = (x b_{k-2} - (k+1) b_k)/(k+1)$, so this rearrangement of the
Stirling series by powers of $v$ has P-recursive coefficients; it
needs about $6p \log 2 / \log(e x / 2J)$ coefficients $b_k$. The
truncation error is bounded rigorously by estimating $|b_k|$ with
Cauchy's inequality on a circle $|v| = r$, using the exact maximum of
$|g|$ there: writing $c = \cos \arg v$, the maximum of
$\operatorname{Re}(\log(1+v) - v + v^2/2)$ is attained at $c = -(r +
\sqrt{r^2+4})/4$. This makes the number of terms within a few percent
of the observed minimum (the cruder bound $\sum_{j \ge 3} r^j/j$ costs
10 to 35 percent more terms for $x$ between $50p$ and $20p$), and lets
the series be used from about $x \ge 12p$; smaller arguments are first
shifted by a rising factorial.

**Rational arguments.** For $x = a/b$ the steps of the recurrence,
taken two at a time, are $3 \times 3$ integer matrices, and
`arb_hypgeom_gamma_fmpq_saddle` sums the series by binary splitting of
these matrices in chunks applied to a ball state (forking the products
when threads are enabled). The cost grows linearly with the bit size of
$a$, that is with both the size of $x$ and the size of $b$.
`arb_hypgeom_gamma_fmpq` uses it from $2 \cdot 10^5$ bits for $x \ge
50p$ below $3 \cdot 10^5$ bits and for $x \ge 30p$ above (or $x \ge
20p$ where the reductions for small denominators do not apply), when
$\log_2 |a| \le p/2400$. Against the best of the other methods (the
Stirling series with a warm Bernoulli cache, or the reduction by an
exact rising factorial, whose cost grows with $x$), this was measured
to be 1.0 to 1.2 times faster at $2 \cdot 10^5$ bits, 1.1 to 1.6 times
at $3 \cdot 10^5$ bits, 1.15 to 3.2 times at $6 \cdot 10^5$ bits and 2.5
to 6.4 times at $10^6$ bits (and 1.3 to 2 times faster than the Stirling
series with a cold Bernoulli cache from $10^5$ bits).

`arb_hypgeom_lgamma_fmpq` needs $\Gamma(x)$ only to about $p - \log_2 x$
bits for $x \ge 4$, since $|\log\Gamma(x)| \ge x/3$ there. It computes
$\Gamma^*(x)$ by the saddle-point series where `arb_hypgeom_gamma_fmpq`
would use it at that precision and adds the logarithm of the factor in
front, uses `arb_hypgeom_gamma_fmpq` followed by a logarithm for $x$ of
at most 62 bits, and the Stirling series for $\log\Gamma$ otherwise.
For $x < 4$ it takes the logarithm of $\Gamma(x)$. Near the zeros at
$c = 1$ and $c = 2$, where $|\log\Gamma(c + d)| \ge |d|/4$ for
$|d| < 1/4$, it computes $\Gamma(x)$ to about $p + \log_2(1/|d|)$ bits
(at most $2p$, as `arb_hypgeom_lgamma` does), so that the error is
relative.

The digamma function of a large rational argument follows from the jet
of length 2 of the same series: $\psi(x) = \log x - 1/(2x) + (\log
\Gamma^*)'(x)$, with the series evaluated over $\mathbb{Z}[\tau]/\tau^2$
using $1/(x+\varepsilon) = (1+\tau)/x$ and bounded by the Cauchy estimate
on a disk in $\varepsilon$. `arb_hypgeom_digamma_fmpq` uses this for $x
\ge 25p$, above about $5.5 \cdot 10^5$ bits for $x \ge 100p$ and $8
\cdot 10^5$ bits for $x \ge 25p$ (larger for large denominators); at
$10^6$ bits it is 1.4 to 2.2 times faster than the Stirling series with
cached Bernoulli numbers.

**Real arguments.** For a full-precision real $x$ the series cannot be
summed by binary splitting of integer matrices: the step matrix has the
entries $(2j+1)(2j+2)/x$, so the products of many steps have
coefficients that depend on $x$. `arb_hypgeom_gamma_saddle_bgs` instead
works in the value domain (Bostan, Gaudry and Schost): it keeps the
values of the product $P_d(t)$ of $d$ consecutive step matrices at the
points $t = i d$, $i = 0, \ldots, 2d$ (12 polynomial entries of degree
$2d$ in $t$ and an exact scalar entry), and doubles $d$ by $P_{2d}(2dj)
= P_d((2j+1)d)\, P_d(2jd)$, which needs the values at $2d+1, \ldots,
8d+1$: one Lagrange extension per entry, a middle product of the
weighted values in fixed point by an exact integer kernel
$\operatorname{lcm}(1, \ldots, L)/(t+1)$ (the chunked middle product of
`_fmpz_poly_mulmid_split` applies), with an error bound from window
sums of the kernel, followed by $4d+1$ block products ($4 \times 3$ by
$3 \times 3$, in fixed point with transformed `fmpz_mat` products above
20000 bits). The Lagrange denominators are kept as a common scale of
all values instead of being divided out. At the last level the values
of $P_{h/2}$ are extended to as many points as needed and applied to
the state vector one by one, so that the cost is $O(\sqrt J)$ full
multiplications plus $O(\log J)$ middle products of length $O(\sqrt J)$
for $J$ terms, against $O(J)$ for the step-by-step recurrence; it does
not depend on the bit size of $x$. The working precision is raised by
$2\log_2 J + 2\log_2 h + 26$ bits ($h \approx \sqrt{J/2}$ the block
length), which in tests leaves the result within a few bits of the
target; any larger loss shows in the radius of the result. The
truncation bound is that of the rational version, evaluated over the
ball of $x$; the input radius $r$ is propagated through the factor
$\sqrt{2\pi}\, x^{x-1/2} e^{-x}$ evaluated on the ball and by
$|\Gamma^*(m+e) - \Gamma^*(m)| \le |e|/m^2$ at the midpoint $m$.
Measured at $x \approx 10^9$: 1.2 s at $10^5$ bits and 6.6 to 7 s at $3
\cdot 10^5$ bits (most of it in the middle products of the last
levels), against 0.053 s and 0.54 s for the Stirling series with the
Bernoulli numbers cached. The ratio decreases like $\sqrt p$, and
`arb_hypgeom_gamma`, `arb_hypgeom_rgamma` and `arb_hypgeom_lgamma` use
the method from $10^8$ bits for $20p \le x \le 2^{\sqrt p}$; this cutoff
is an extrapolation.

## Polygamma functions of rational arguments {#polygamma-rational}

For exact rational arguments at high precision, the polygamma functions
have a series with rational terms. With
$$
\psi(z) - \psi(z - \varepsilon) = \sum_{n \ge 1} \frac{(\varepsilon)_n}{n
\, (z)_n}, \qquad \psi^{(m)}(z) = (-1)^{m+1} m! \, [\varepsilon^m],
$$
which is the expansion of $\psi^{(m)}(z) = -\int_0^1 t^{z-1}
\log^m(t)/(1-t)\, dt$ in powers of $1-t$ and has nonnegative terms,
`arb_hypgeom_polygamma_fmpq_ui` evaluates $\psi^{(m)}(x)$ at $z = x + r
\ge 0.7p$, with the shift sums $\sum_{i<r} (x+i)^{-m-1}$ taken from
the logarithm of the exact rising factorial jet. All orders up to $m$
come out of one binary splitting over $\mathbb{Z}[\varepsilon]/\varepsilon^m$,
exact while the integers are below about $2p$ bits and in ball
arithmetic above, with $K = \beta z$ terms where $z H(\beta) \approx p
\log 2$, $H(\beta) = (1+\beta)\log(1+\beta) - \beta\log\beta$, and a
rigorous tail bound from the Cauchy estimate. It is used for $1 \le m <
p$ from about 7000 bits for $m = 1$ and $x$ of small height; the
crossover grows by about 2700 bits per order, in proportion to $1 +
h/50$ for $x$ of height $h$ bits, and logarithmically in $x$ for $x >
0.7p$. For $m \le 5$ the factorial series is 1.3 to 3 times faster than
the Stirling series at 65536 bits and 2.6 to 7.6 times at 262144 bits.
`arb_hypgeom_lgamma_fmpq_jet` takes the coefficients $j \ge 2$ of the
jet of $\log\Gamma$ from one such series (above about 6000 bits for
small height; the jet of length 4 at $x = 1/3$ is about 5 times faster
than the Stirling series at 65536 bits and 16 times at 262144 bits).

The digamma function itself has two more methods in
`arb_hypgeom_digamma_fmpq`. Integers use harmonic numbers. A
denominator $q$ up to 12 at 64 bits, 20 up to 256 bits, 30 up to 2048
bits and $\min(30 + p/400, 60)$ above uses Gauss's digamma theorem
$$
\psi(a/q) = -\gamma - \log(2q) - \frac{\pi}{2} \cot\frac{\pi a}{q} + 2
\sum_{n=1}^{\lceil q/2 \rceil - 1} \cos\frac{2\pi n a}{q} \log\sin\frac{\pi
n}{q}, \qquad 0 < a < q,
$$
with closed forms in $\gamma$, $\pi$, $\log 2$, $\log 3$ and $\sqrt 3$
for $q = 2, 3, 4, 6$, and the exact rational sum $\sum_k 1/(a/q + k)$
(by binary splitting) for the integer part, which is used up to $50 +
p/4$. The cost is about $q/2$ logarithms of algebraic numbers (for $q =
3$, 14 times faster than the Stirling series at 64 bits and 800 times at
32768 bits). Other $x$ with $|x| \le 2p$ use, above about 10000 bits
(times $1 + h/50$ for height $h$), the factorial series with a parameter
difference: with $z = x + r \ge 0.7p$, $c = \lfloor z \rfloor$ and $f =
z - c$,
$$
\psi(x) = H_{c-1} - \gamma - \sum_{i<r} \frac{1}{x+i} + \sum_{n \ge 1}
\frac{(f)_n}{n \, (z)_n},
$$
whose terms decay as those of the trigamma series (2.5 times faster
than the Stirling series at 65536 bits, 7 to 8 times at 262144 bits).
Large positive $x$ at very high precision use the saddle-point jet of
[](#saddle).

## The logarithm of the gamma function {#lgamma}

$\log\Gamma(z)$ denotes the analytic continuation of the real function
from $(0, \infty)$ to $\mathbb{C} \setminus (-\infty, 0]$, which differs from
$\log(\Gamma(z))$ by multiples of $2\pi i$. The Stirling series gives
this branch directly. The difficulty lies in the argument reduction,
which needs the log-rising factorial
$$
\log\,(z)_r = \sum_{k=0}^{r-1} \log(z + k)
$$
with the sum of the principal logarithms, not the principal logarithm
of the product. `acb_hypgeom_log_rising_ui` computes $(z)_r$, takes
the principal logarithm and adds $2\pi i m$, where $m$ is found with
Hare's algorithm [@Hare1997]: the partial products $(z)_k$ are formed
in double precision, rescaled to avoid overflow, and $m$ counts the
crossings of the negative real axis. This is valid when the input is
accurate enough and not too close to the real axis, so that each
partial product is determined to within a quadrant; otherwise the
imaginary part is computed as $\sum_k \arg(z + k)$, first at low
precision to identify $m$. The reflection formula becomes
$$
\log\Gamma(z) = \log \pi - \log\sin(\pi z) - \log\Gamma(1-z),
$$
where `acb_log_sin_pi` computes the branch of $\log \sin(\pi z)$ that
is analytic in the upper and lower half-planes.

At low and medium precision near the real axis, `acb_hypgeom_lgamma`
uses the Taylor series instead: it reduces the real part to about
$[1/2, 3/2]$, computes $-\log(1/\Gamma(u))$, adds $k\pi i$ according to
a table of linear approximations of the curves where
$\operatorname{Im}\log\Gamma(u) = (k + \tfrac12)\pi$, and undoes the
shift with the log-rising factorial (or the reflection formula for
real part below $-3$).

For real $x > 0$, `arb_hypgeom_lgamma` applies the Stirling series to
$\log\Gamma$ directly; for exact small fractions and for arguments in
the range of the Taylor series it takes the logarithm of $\Gamma(x)$.

## Inexact input {#inexact}

Evaluating the algorithms above in ball arithmetic on an inexact
argument $x = [m \pm r]$ gives a valid enclosure, but often not a tight
one: the argument reduction, the rising factorials and the reflection
formula multiply the input radius by factors that cancel in the exact
result. For example, the reduction terms $\sum_{k<K} (x+k)^{-j}$ of the
derivatives of $\log\Gamma$ cancel for negative $x$, rectangular
splitting evaluates the block polynomials $(x+k)_\ell$ with nonnegative
coefficients at a point where they cancel, and products of complex
balls grow their rectangular radii by up to $\sqrt 2$ per
multiplication. The functions $\Gamma$, $1/\Gamma$, $\log\Gamma$,
$\psi^{(n)}$ and the jets of $\log\Gamma$ therefore evaluate inexact
input that is not narrow (see below) as the exact midpoint $m$ plus a
propagated error bound:

- the midpoint is evaluated at the precision $\min(p, a + 20)$, where
  $a$ is the relative accuracy of $x$ in bits (as for the working
  precision of the Stirling series), so that the rounding error is
  typically $2^{-15}$ of the propagated error or less; there are no
  adaptive retries, and any unexpected loss shows in the radius;
- for $\Gamma$ and $1/\Gamma$, $|F(z) - F(m)| \le |F(m)|\,(\exp(rS) -
  1)$ where $S \ge \sup |\psi|$ on the ball, for $\log\Gamma$ the bound
  is $rS$, and for $\psi^{(n)}$ (and the coefficients
  $[t^j] \log\Gamma(x+t)$, $j \ge 1$) it is $r \sup |\psi^{(n+1)}|$;
- for wide complex balls ($rS > 1/16$), the real and imaginary parts of
  $L = \log\Gamma(z) - \log\Gamma(m)$ are bounded separately, using
  $\log\Gamma(z) - \log\Gamma(m) = \log\Gamma(z+K) - \log\Gamma(m+K)
  - \sum_{k<K} (\log(z+k) - \log(m+k))$, with the pole factors
  $\log(|m+k|/|z+k|)$ and the change of argument of $z + k$ bounded
  directly, and the error of $\Gamma$ is at most $|F(m)| \min(e^{rS} -
  1, e^{\sup \operatorname{Re} L} + 1)$.

The suprema $\sup |\psi^{(n)}|$ on a ball come from a shift: with $K \ge
0$ such that $\operatorname{Re}(z) + K \ge 1$ on the ball (or $K = 0$
in the sector $|\operatorname{Im} z| \ge \max(1, -\operatorname{Re}
z)$, where the Stirling remainder is bounded uniformly),
$\psi^{(n)}(z) = \psi^{(n)}(z+K) - (-1)^n n! \sum_{k<K} (z+k)^{-n-1}$.
The unshifted part is bounded by $|\psi(w)| \le |\log|w|| + |\arg w|
+ 1/(2|w|) + E$ and $|\psi^{(n)}(w)| \le n!\,(|w|^{-n-1} + \min(1/(n
\alpha^n), \pi/\beta^n))$ with $\alpha$, $\beta$ lower bounds for
$\operatorname{Re} w$ and $|\operatorname{Im} w|$, where $E$ is the
Stirling remainder after the first term, at most $0.4718\, D_u /
D_l^3$ in the right half-plane and $2.98\, D_u/D_l^3$ in the sector
($D_l$, $D_u$ the lower and upper bounds for $|w|$). The shift sum is
evaluated at the midpoint (where it may cancel) with a bound for its
variation over the ball. For real balls in $(0, \infty)$, $\psi^{(k)}$
has constant sign and decreasing modulus, and $|\psi^{(k)}(y)| \le
\min(k!/y^{k+1} + (k-1)!/y^k, (k-1)!/(y-1/2)^k)$ (the first term plus
an integral, or the midpoint rule for the convex terms when $y > 1/2$)
at the lower endpoint gives the bound directly. All these bounds are
computed in double precision with rounding margins when the numbers
are moderate, and with `mag_t` arithmetic otherwise.

For positive real balls, $S$ for $\Gamma$, $1/\Gamma$ and $\log\Gamma$
is the larger of $|\psi|$ at the two endpoints (evaluated to 40 bits),
since $|\psi|$ is unimodal there. Wide real balls (radius above $1/64$
of the distance to the nearest pole, or of $x$ for positive $x$, or
$rS > 1/64$) and positive balls within $1/16$ of $x_0$ use
monotonicity instead: $\Gamma$, $1/\Gamma$ and $\log\Gamma$ are
monotone on $(0, x_0]$ and on $[x_0, \infty)$, $\psi$ increases on
every interval free of poles, and $\psi^{(n)}$ is monotone on $(0,
\infty)$; the function is evaluated at the two endpoints. If the ball
$[a, b]$ may contain $x_0$, the enclosure of the endpoint values is
extended by $|\log\Gamma(x_0) - \log\Gamma(a)| \le C w^2$, $C = 1/a^2 +
1/a$, $w = b - a$ (from $|\psi(t)| \le \psi'(a) |t - x_0|$ for $t \ge
a$), which needs no high-precision value of $x_0$.

For a midpoint with real part below $-5$ (and, in the complex case, a
radius below $1/16$), the reflection formula is evaluated in ball
arithmetic: the reflected value at $1 - x$ is computed tightly as
above, and $\sin(\pi x)$ or $\cot(\pi x)$ and the products are
evaluated in ball arithmetic, which loses only a few bits. In the real
case the products are formed as interval products of the endpoints,
so that wide balls between two poles give finite results.

**Narrow balls.** If the radius is at most $2^{-24}$ of the distance of
the midpoint to the nearest pole (and at most $2^{-24}$), ball
arithmetic in the algorithms above is accurate and the midpoint
evaluation is skipped: the complex $\Gamma$ and $\log\Gamma$ use it for
narrow balls only from 512 bits, where it avoids the rounding errors of
the ball arithmetic in long rising factorials. For $\psi^{(n)}$ and the
jets of $\log\Gamma$, whose algorithms overestimate the propagated
error by several bits at high precision, a ball counts as narrow only
if the radius is also below $2^{-p+4}$ times the distance to the
nearest pole, that is, if the propagated error is not larger than the
rounding error.

In the rising factorials themselves, rectangular splitting raises the
working precision by an estimate of the cancellation in the block
polynomials, $\max_k \sum_{j<\ell} \log_2 ((|x| + k + j)/|x + k + j|)$
over the first block and the block containing $-\operatorname{Re} x$,
and the complex version accumulates the error of the block products as
a single disk ($|tu - t'u'| \le |t'|\varepsilon_u + |u'|\varepsilon_t
+ \varepsilon_t \varepsilon_u$) instead of rectangular radii.

## Choosing a method {#choosing}

| Argument | Method |
|---|---|
| exact integer $n$ | exact factorial for moderate $n$; otherwise as a real number |
| exact $p/q$, $q \in \{2,3,4,6\}$, moderate $p$ | rising factorial and the constants $\sqrt\pi$, $\Gamma(1/3)$, $\Gamma(1/4)$ |
| exact $p/q$, other $q$, very high precision | hypergeometric series by binary splitting |
| real or complex, $\lvert z\rvert < 160$, precision $\le 3456$ bits, near the real axis | Taylor series of $1/\Gamma$ |
| real, $\lvert x\rvert < p/64$, precision $\ge 250000$ bits | incomplete gamma split by baby-step giant-step ([](#bsgs)) |
| complex, $\lvert\operatorname{Re} z\rvert, \lvert\operatorname{Im} z\rvert < p/64$, precision $\ge 300000$ bits | incomplete gamma split by baby-step giant-step with complex giant-step values (`acb_hypgeom_gamma_bsgs`) |
| exact $p/q$, $x \ge 20p$ to $50p$, precision $\ge 2 \cdot 10^5$ bits, small height | saddle-point series by binary splitting ([](#saddle)) |
| real, $20p \le x \le 2^{\sqrt p}$, precision $\ge 10^8$ bits | saddle-point series by baby-step giant-step ([](#saddle)) |
| everything else | Stirling series with reflection and argument reduction |

`arb_hypgeom_gamma` tries the methods in the order of the table (exact
multiples of $1/4$ go to the rational code), and `acb_hypgeom_gamma`
uses the real code for real input. The reciprocal gamma function uses
the same methods with the reciprocal formulas; it is zero at the poles,
and for real balls containing 0 it is computed as $x \cdot
(1/\Gamma(x+1))$. For complex balls on which the Stirling series gives
no finite result, `acb_hypgeom_rgamma` returns the bound $|1/\Gamma(z)|
\le R^{R+1/2} e^{\pi R/2}$ for $|z| \le R$.

## Use in FLINT {#use}

- `arb_hypgeom_gamma`, `arb_hypgeom_rgamma`, `arb_hypgeom_lgamma`,
  `arb_hypgeom_gamma_fmpq`, `arb_hypgeom_gamma_fmpz` and the complex
  `acb_hypgeom_gamma`, `acb_hypgeom_rgamma`, `acb_hypgeom_lgamma` are
  the implementations; `arb_gamma`, `arb_rgamma`, `arb_lgamma`,
  `arb_gamma_fmpq`, `arb_gamma_fmpz`, `acb_gamma`, `acb_rgamma`,
  `acb_lgamma` and the generic `gr_gamma`, `gr_rgamma` and `gr_lgamma`
  for ball contexts call them.
- `arb_hypgeom_gamma_stirling`, `arb_hypgeom_gamma_taylor`,
  `arb_hypgeom_gamma_stirling_sum_horner`,
  `arb_hypgeom_gamma_stirling_sum_improved` and their complex
  counterparts expose the individual methods.
- The digamma functions `arb_digamma` and `acb_digamma` and the power
  series functions `arb_poly_gamma_series`, `arb_poly_lgamma_series`,
  `arb_poly_rgamma_series`, `arb_poly_digamma_series` and their complex
  versions use the same parameter choice and the bound of
  [](#thm-stirling) for higher derivatives (`acb_gamma_stirling_bound`).
  In the real case, `arb_hypgeom_lgamma_jet` and
  `arb_hypgeom_polygamma_ui` sum the derivatives of the series as in
  [](#stirling-derivatives); `arb_digamma`, `acb_polygamma` (real $z$)
  and the real power series functions for short jets use them, and
  rational arguments with small denominators use Gauss's digamma
  theorem (`arb_hypgeom_digamma_fmpq`). At high precision, exact
  arguments of moderate height use instead the factorial series
  $\psi(z) - \psi(z - \varepsilon) = \sum_{n \ge 1} (\varepsilon)_n / (n
  \, (z)_n)$ by binary splitting (`arb_hypgeom_polygamma_fmpq_ui`,
  `arb_hypgeom_lgamma_fmpq_jet`, and with a parameter difference for
  the digamma function), and the digamma function of very large rational
  arguments at very high precision uses a jet of the saddle-point series
  of `arb_hypgeom_gamma_fmpq`.
- The rising factorials `arb_hypgeom_rising_ui` and
  `acb_hypgeom_rising_ui` and their jets implement `arb_rising_ui`,
  `acb_rising_ui` and the related functions of [`arb`](arb) and
  [`acb`](acb).
- `arb_hypgeom_central_bin_ui` uses the analogous asymptotic expansion
  of the central binomial coefficient with Brent's error bound
  [@Bre2016].
