---
title: bernoulli.h
header: bernoulli.h
description: Exact Bernoulli numbers — isolated values by the zeta function and Harvey's multimodular algorithm, ranges by a reverse zeta iterator, residues modulo primes, and a global cache.
category: Number theory
order: 2
---

This module computes the Bernoulli numbers, defined by the exponential
generating function

$$
\frac{x}{e^x - 1} = \sum_{n=0}^{\infty} B_n \frac{x^n}{n!},
$$

as exact fractions: $B_0 = 1$, $B_1 = -1/2$, $B_2 = 1/6$, and $B_n = 0$
for odd $n \ge 3$. It provides isolated values (from the Riemann zeta
function, or for very large $n$ combined with Harvey's multimodular
algorithm), $B_n$ modulo a prime, ranges of consecutive values generated
in reverse order, and a cache used by the special functions of `arb` and
`acb` (gamma function, zeta function, Euler–Maclaurin summation) that
need many Bernoulli numbers repeatedly. The `arith` functions
`arith_bernoulli_number` and `arith_bernoulli_number_vec` are wrappers
and alternatives.

All algorithms are described in [](algorithms/number-theory/bernoulli),
and [](bernoulli/isolated) explains the choice of method for one value.

::: summary algorithms/number-theory/bernoulli :::

## Isolated Bernoulli numbers {#isolated}

::: function
void bernoulli_fmpq_ui(fmpq_t b, ulong n)
void _bernoulli_fmpq_ui(fmpz_t num, fmpz_t den, ulong n)

Set the result to $B_n$ in lowest terms with a positive denominator. The
value is copied from the cache if it is there; the cache is not
extended. Otherwise odd $n$ and $n < 18000$ use
`_bernoulli_fmpq_ui_zeta`, and larger even $n$ use
`_bernoulli_fmpq_ui_multi_mod` with the default tuning.
:::

::: function
void _bernoulli_fmpq_ui_zeta(fmpz_t num, fmpz_t den, ulong n)
void _bernoulli_fmpq_ui_multi_mod(fmpz_t num, fmpz_t den, ulong n, double alpha)

Set `num` and `den` to the numerator and denominator of $B_n$ in lowest
terms, by two methods.

::: details
The `zeta` version computes the denominator $d$ with
`arith_bernoulli_number_denom` (von Staudt–Clausen), approximates $B_n$
with `arb_bernoulli_ui_zeta` from $|B_n| = 2\, n!\, \zeta(n)/(2\pi)^n$ at
a precision slightly above the size of $d B_n$, and rounds $d B_n$ to
the unique integer in the resulting ball, increasing the precision if
needed.

The `multi_mod` version computes the numerator modulo the product $M$ of
the primes $5 \le p$ with $(p - 1) \nmid n$ (residues by
`bernoulli_mod_p_harvey`, in parallel with the threads of
`flint_set_num_threads`) up to a fraction `alpha` of the bits of the
numerator, and the remaining high bits from the zeta function: the
numerator is $r + tM$ where $r$ is the residue and $t$ the unique integer
in a ball for $(d B_n - r)/M$. The parameter $0 \le \alpha \le 1$
balances the two parts; a negative value selects the default, 0 for $n <
18000$, $0.005 + 3.6 \cdot 10^{-6} n$ for $n < 60000$ and $\min(0.18 +
0.5 \cdot 10^{-6} n, 0.28)$ above. For $n < 10$ or odd $n$ the zeta
version is called.
:::
:::

::: function
ulong bernoulli_mod_p_harvey(ulong n, ulong p)

Returns $B_n \bmod p$ for a prime $p < 2^{\mathtt{FLINT\_D\_BITS}}$
($2^{53}$ on 64-bit machines), computed with Harvey's algorithm
[@Har2010] in time $O(p \log^{O(1)} p)$, independent of $n$. If $p$
divides the denominator of $B_n$ (that is, $n \ge 2$ even with $(p - 1)
\mid n$, or $n = 1$ and $p = 2$), returns `UWORD_MAX`.

::: details
A return value of 0 means that $p$ divides the numerator of $B_n$; for
$n$ even, $p \ge 5$ and $(p-1) \nmid n$ this happens if and only if $p$
is irregular with an index $\equiv n \pmod{p-1}$, or $p \mid n$. The
function reduces $n$ modulo $p - 1$ by Kummer's congruence and computes
$B_m/m \bmod p$ for $m = n \bmod (p-1)$.
:::
:::

## Ranges of Bernoulli numbers {#ranges}

::: type
bernoulli_rev_t

An iterator that generates the even-indexed Bernoulli numbers $B_n,
B_{n-2}, B_{n-4}, \ldots, B_0$ in decreasing order, without caching. An
array of length one of `bernoulli_rev_struct`, whose field `n` is the
index of the next number; the rest of the state is private.

::: details
The numbers are computed from the zeta function, in batches of 16
consecutive indices (8 below $n = 4000$): one pass over a table of the
odd powers $j^{-n}$ in fixed point, each multiplied by $j^2$ per step
[@Blo2009], gives the zeta values of the whole batch, and each number is
then the product of the prefactor $2\, n!/(2\pi)^n$, kept as a
floating-point number, by $\zeta(n)$, rounded to an integer with a
certified error bound. The precision and the number of terms decrease as
$n$ decreases. With several threads (`flint_set_num_threads`), the numbers
of a batch are computed in parallel, together with the table pass of the
next batch; the threads are requested when a batch starts, so that the
iterator runs serially if none are free (for example inside another
parallel computation). See
[](algorithms/number-theory/bernoulli#reverse).
:::
:::

::: function
void bernoulli_rev_init(bernoulli_rev_t iter, ulong n)

Initialises `iter` so that the first call to `bernoulli_rev_next` returns
$B_n$. An odd $n$ is replaced by $n - 1$. Throws if $n >$
`BERNOULLI_REV_NMAX`. The table is built on the threads available,
without temporaries beyond itself, and takes about $m^2/24$ bits of memory
for the current index $m$ (5 GB for $m = 10^6$), or about $8/15$ of that
from $n = 10^5$, where the powers of the $j$ divisible by 3 or 5 are left
out (see [](algorithms/number-theory/bernoulli#reverse)), being given back as the
iteration proceeds; each thread working in it adds some 60 numbers of the
size of $B_m$.
:::

::: function
void bernoulli_rev_next(fmpz_t numer, fmpz_t denom, bernoulli_rev_t iter)

Sets `numer` and `denom` to the numerator and denominator of $B_k$ in
lowest terms, where $B_k$ is the next number of the sequence, and
advances `iter` to $B_{k-2}$. Must not be called after $B_0$ has been
returned.
:::

::: function
void bernoulli_rev_clear(bernoulli_rev_t iter)

Frees the memory used by `iter`.
:::

::: function
void bernoulli_fmpq_vec_no_cache(fmpq * res, ulong a, slong num)

Sets `res` to the `num` consecutive Bernoulli numbers $B_a, B_{a+1},
\ldots, B_{a + \mathit{num} - 1}$, without reading or writing the cache.
To reuse a vector, use `bernoulli_cache_compute` and `bernoulli_fmpq_ui`
instead. Throws if $\mathit{num} > 10^9$ or if an index exceeds
`BERNOULLI_REV_NMAX`.

::: details
For $a = 0$ and $\mathit{num} \le 128$ the function calls
`arith_bernoulli_number_vec`. Otherwise it runs reverse iterators over
blocks of indices; for $\mathit{num} \ge 200$ the blocks (of size about
$(a + \mathit{num})/32$, at least 128) are distributed over the threads
of `flint_set_num_threads`. The function is not optimised for small
`num` at large $a$, where each block costs about as much as $B_{a +
\mathit{num}}$ alone.
:::
:::

## Cache {#cache}

The cache holds $B_0, \ldots, B_{N-1}$ as an array of `fmpq`. It is
thread-local if FLINT is built with thread-local storage, so that each
thread has its own copy, and it is freed by `flint_cleanup`.

::: variable
slong bernoulli_cache_num
fmpq * bernoulli_cache

The number $N$ of cached values and the array of cached values $B_0,
\ldots, B_{N-1}$.
:::

::: function
void bernoulli_cache_compute(slong n)

Makes sure that $B_0, \ldots, B_{n-1}$ are cached. The cache grows by at
least 32 entries (below 128) or 128 entries at a time; new entries are
computed with `arith_bernoulli_number_vec` up to 128 and with
`bernoulli_fmpq_vec_no_cache` beyond.
:::

::: macro
BERNOULLI_ENSURE_CACHED(n)

Makes sure that $B_n$ is cached, by calling `bernoulli_cache_compute(n +
1)` if needed.
:::

::: function
void bernoulli_cache_clear(void)

Frees the cache of the current thread. It is refilled on demand. Must
not be called while a `bernoulli_cached_rev_t` (or a function using
one) is reading from the cache.
:::

### Size limit {#cache-limit}

The functions that read long ranges of Bernoulli numbers in decreasing
order (the Stirling series of `arb_hypgeom_gamma` and
`acb_hypgeom_gamma` and the functions built on them, and the
Euler-Maclaurin tail of the Hurwitz zeta function in `acb_poly`) fill
the cache only up to a limit and generate the numbers beyond it on the
fly with a reverse iterator, through `bernoulli_cached_rev_t`. The cache
of $B_0, \ldots, B_{N-1}$ takes about $(N^2/32) \log_2(N/(2\pi e))$
bytes, so the default limit $N = 10^5$ corresponds to about 3.7 GB; the
real gamma function reaches it at about $1.1 \cdot 10^6$ bits (it uses
about $0.09p$ numbers at $p$ bits). Beyond the limit, each evaluation
pays for the generation of the missing numbers (for the gamma function
at $3 \cdot 10^4$ bits with the limit set to 2000, 60 ms instead of 38
ms), but the memory stays bounded by the limit plus the iterator (about
$n^2/24$ bits for the largest index $n$, see `bernoulli_rev_init`).
Other users of the cache (`arb_bernoulli_ui`, `arb_power_sum_vec`,
`acb_hypgeom_dilog_bernoulli`, the power series gamma function and so
on) are not limited.

::: variable
slong bernoulli_cache_max_num

The limit $N$: these functions cache at most $B_0, \ldots, B_{N-1}$,
where values below 128 count as 128. The default is $10^5$, and $5
\cdot 10^4$ (about 0.8 GB) on 32-bit systems; `WORD_MAX` means no limit.
The variable is global, not thread-local, and may be set at any time;
it applies to the cache of each thread separately. The cache keeps any
entries computed beyond a lowered limit until `bernoulli_cache_clear`
is called, and they are read when present.
:::

::: type
bernoulli_cached_rev_struct
bernoulli_cached_rev_t

Reads Bernoulli numbers in decreasing order of index: from the cache
below the size limit and from a reverse iterator above it. The fields
are private.
:::

::: function
void bernoulli_cached_rev_init(bernoulli_cached_rev_t B, ulong nmax)

Initialises `B` for reading $B_n$, $n \le \mathit{nmax}$. If
$\mathit{nmax}$ is below the limit `bernoulli_cache_max_num`, this fills the cache
up to $B_{\mathit{nmax}}$; otherwise it fills the cache up to the limit
and, if $B_{\mathit{nmax}}$ is not already cached, starts a reverse
iterator at $\mathit{nmax}$.
:::

::: function
const fmpq * bernoulli_cached_rev_get(bernoulli_cached_rev_t B, ulong n)

Returns a pointer to $B_n$. Indices that are cached may be read in any
order. The others are read in decreasing order up to a window of
`BERNOULLI_CACHED_REV_WINDOW` (8) even indices: an uncached index
smaller than all generated so far generates the numbers down to it,
and an uncached index can be read again as long as it is at most 14
more than the smallest index generated. For example, a loop can read
$B_{2k}, B_{2k-2}, B_{2k-4}, B_{2k-6}$ and then read them again before
moving on to $B_{2k-8}$. The pointer to an uncached value is valid
until the window moves past it, and a pointer to a cached value as
long as the cache is not cleared. Odd indices give 0 (they are always
cached for $n = 1$). Throws if $n > \mathit{nmax}$ or $n$ is outside
the window.
:::

::: function
void bernoulli_cached_rev_clear(bernoulli_cached_rev_t B)

Frees the memory used by `B` (not the cache).
:::

## Bounds {#bounds}

::: function
slong bernoulli_bound_2exp_si(ulong n)

Returns an integer $b$ with $|B_n| \le 2^b$, using a table for $n <
512$ and otherwise the inequality $|B_n| < 4\, n!/(2\pi)^n < 4
(n+1)^{n+1} e^{-n}/(2\pi)^n$ evaluated in integer arithmetic with a
table of logarithms. Returns `WORD_MIN` if $B_n = 0$. The bound exceeds
the true exponent by at most one percent. Throws if $n > 2^{\bits - 6}$
or the computation would overflow; the function is meant for $n$ small
enough that $B_n$ could be computed exactly.
:::

## Internal functions {#internal}

These inline helpers estimate the precision and number of terms for the
zeta series used by the reverse iterator.

::: function
slong bernoulli_denom_size(slong n)

Returns a crude estimate of the number of bits of the denominator of
$B_n$: by von Staudt–Clausen the denominator is at most $n^{\sigma_0(n)}$,
and the estimate is $\tfrac12 \log_2(n)\, n^{1.066/\log\log n}$, using
$\sigma_0(n) < n^{1.066/\log\log n}$ for large $n$.
:::

::: function
slong bernoulli_global_prec(ulong nmax)

Returns the working precision of the iterator for $B_{\mathit{nmax}}$:
`arith_bernoulli_number_size(nmax) + bernoulli_denom_size(nmax)`. No
guard bits are added, as the denominator estimate is pessimistic.
:::

::: function
slong bernoulli_zeta_terms(ulong s, slong prec)

Returns the number $N$ of terms of the zeta series $\sum_{j \le N}
j^{-s}$ needed for an error below $2^{-\mathit{prec}}$: about
$2^{(\mathit{prec} + 1)/(s - 1)}$, made odd.
:::

::: function
slong bernoulli_power_prec(slong i, ulong s1, slong wp)

Returns the precision for the term $i^{-s_1}$ in a sum computed to
absolute precision $\mathit{wp}$: $\mathit{wp} - s_1 \log_2 i$, at least
10.
:::

::: macro
BERNOULLI_REV_MIN

The reverse iterator uses a table for $n <$ `BERNOULLI_REV_MIN` (32).
:::

::: macro
BERNOULLI_REV_NMAX

The largest index of the reverse iterator: $2^{30}$ ($2^{24}$ on 32-bit
machines), so that the bit counts of the iterator fit a `slong` and the
integers $n (n - 1)$, $j^2$ and the divisors of its prefactors fit a few
limbs.
:::
