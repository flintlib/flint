---
title: Miller's primality test
summary: How `n_ll_is_prime` and, with AVX-512 IFMA, `fmpz_is_prime` decide primality up to 256 bits by strong probable prime tests to every prime base up to $(\ln n)^2$, a proof by the generalised Riemann hypothesis for Dirichlet L-functions, with many bases per vector and the bases spread over threads.
complexity: About $(\ln n)^2 / (2 \ln \ln n)$ bases, each one modular exponentiation: $O(\log^5 n / \log \log n)$ bit operations with schoolbook multiplication.
order: 20
---

Miller [@Mil1976] showed that, under the generalised Riemann hypothesis
(GRH) for Dirichlet L-functions, the
[strong probable prime test](algorithms/number-theory/strong-probable-prime)
becomes a proof of primality when it is run with every base up to a bound
of order $(\log n)^2$. GRH for Dirichlet L-functions has since been proved
[@Alp2026; @OAI2026ERH], and FLINT takes it as a theorem ([](guide/correctness/guarantees#grh)), so the
test is a deterministic polynomial-time proof of primality,
and since it needs nothing but modular exponentiations sharing one
exponent, it vectorises and parallelises perfectly. FLINT uses it between
the end of the unconditional tables and 256 bits, where with AVX-512 IFMA it
is faster than [ECPP](algorithms/number-theory/primality-proving#ecpp).

## Why the bases suffice {#bound}

::: lemma {#lem-subgroup}
Let $n$ be odd and composite. Then the bases $a$ coprime to $n$ for which
$n$ is a strong probable prime lie in a proper subgroup of
$(\Z/n\Z)^*$.
:::

::: proof
Write $n - 1 = 2^s d$ with $d$ odd. If $n = p^k$ with $k \ge 2$, every such
$a$ satisfies $a^{n-1} \equiv 1$, and these $a$ form a subgroup of order
$\gcd(n - 1, p^{k-1}(p - 1))$, which divides $p - 1 < \varphi(n)$.

Otherwise $n$ has two coprime factors $p^e \,\|\, n$ and $n / p^e > 1$.
Let $r$ be the largest integer such that $b^{2^r d} \equiv -1$ for some
strong liar $b$ (it exists since $b = -1$ gives $(-1)^d = -1$), and let
$m = 2^r d$. Each strong liar $a$ satisfies $a^m \equiv \pm 1$: either
$a^d \equiv 1$, or $a^{2^j d} \equiv -1$ with $j \le r$. The set
$G = \{a : a^m \equiv \pm 1\}$ is a subgroup. By the Chinese remainder
theorem take $x \equiv b \pmod{p^e}$ and $x \equiv 1 \pmod{n / p^e}$; then
$x^m \equiv -1 \pmod{p^e}$ and $x^m \equiv 1 \pmod{n/p^e}$, so
$x \notin G$.
:::

::: theorem Lamzouri, Li, Soundararajan {#thm-lls}
Let $q \ge 3000$ have no prime factor below $(\ln q)^2$. Then every
proper subgroup of $(\Z/q\Z)^*$ misses a prime $\ell \le (\ln q)^2$.
:::

This is Theorem 1.1 of [@LamLiSou2015], proved there under GRH for the
Dirichlet L-functions modulo $q$, which is now a theorem
[@Alp2026; @OAI2026ERH].

::: corollary Miller's test {#cor-miller}
If an odd $n \ge 3000$ is a strong probable prime to every prime base
$\ell \le (\ln n)^2$, then $n$ is prime.
:::

::: proof
If some prime $\ell \le (\ln n)^2$ divides $n$, then $\ell < n$ and every
power of $\ell$ is $0 \bmod \ell$, never $\pm 1 \bmod n$, so $\ell$ is a
witness. Otherwise [](#thm-lls) applies to $q = n$, and the subgroup of
[](#lem-subgroup) cannot contain all the bases tested.
:::

This halves the range $2 (\ln n)^2$ of Bach's bound [@Bach1990], which
also assumed GRH. The
number of bases, $\pi((\ln n)^2)$, is:

| $n$ near | $2^{82}$ | $2^{92}$ | $2^{128}$ | $2^{154}$ | $2^{192}$ | $2^{256}$ |
|---|---|---|---|---|---|---|
| bases | 457 | 560 | 993 | 1375 | 2033 | 3388 |

Below $\psi_{13} \approx 3.3 \cdot 10^{24}$ (about $2^{81.5}$) the first
13 primes are known to suffice unconditionally [@SorWeb2016], so FLINT uses
Miller's bases only above that bound; above it, and only there, the answer
relies on GRH. In the ranges where strong pseudoprimes have been
enumerated, far fewer bases are needed; whether the bound $(\ln n)^2$ can
be improved is open.

## Organisation {#organisation}

Callers reject almost all composites first, by trial division and a
base-2 test, so the test is essentially always run on primes and its cost
is that of all the bases. Since all of them share the exponent $d$ of
$n - 1 = 2^s d$, the exponentiations are done in lockstep:

1. The schedule of a left-to-right sliding window of width 4 on $d$ (runs
   of squarings, each followed by a multiplication by an odd power
   $b^{2k+1}$, $k < 8$) is computed once for $n$.
2. For a group of bases, the table $b, b^3, \ldots, b^{15}$ is built and
   the schedule is executed for all lanes at once, giving $x = b^d$.
3. The up to $s - 1$ squarings of the second stage are also run on all
   lanes, each lane recording whether it has met $\pm 1$ (first step) or
   $-1$ (later steps); the loop stops once every lane has passed.

Bases beyond the last full group are padded by repeating the last base.

## Arithmetic {#arithmetic}

With AVX-512 IFMA, the residues are held in $L$ limbs of 52 bits in 8-lane
vectors, one base per lane, and multiplied with `vpmadd52luq` and
`vpmadd52huq`, which add the low and high 52 bits of a $52 \times 52$-bit
product to a 64-bit accumulator. Reduction is Montgomery's with
$R = 2^{52 L}$ ([](algorithms/arithmetic/montgomery)), and residues are
kept lazily in $[0, 2n)$:

::: proposition {#prop-lazy}
If $4n \le R$, $0 \le a, b < 2n$ and $0 \le m < R$, then
$(ab + mn)/R < 2n$.
:::

::: proof
$ab < 4n^2 \le nR$ and $mn < nR$.
:::

So $L = 2, 3, 4, 5$ limbs serve $n < 2^{102}, 2^{154}, 2^{206}, 2^{258}$.
The accumulators are not normalised between multiply-adds: each column
receives at most $2L$ terms below $2^{52}$ plus a carry, far from
overflowing 64 bits, and the carries are propagated once, at the end of
each reduction. Residues are brought to $[0, n)$ only to compare them with
the Montgomery forms of $\pm 1$. Four vectors (32 bases) are processed
together, interleaved, to hide the latency of the dependent multiply-adds;
this was 10-20% faster than two vectors and as fast as eight on Sapphire
Rapids. For the 12 odd bases of the Sorenson–Webster test, which
`n_ll_is_prime_sw` runs with IFMA after its scalar base-2 test, two vectors
are used.

Without IFMA, two-limb $n$ use scalar code:

* below $2^{92.4}$, the "1.5-limb" Barrett arithmetic of
  `n_ll_small_powmod_triple` on three bases at a time, valid while
  $6 b n < B^{3/2}$, with an extra reduction after each multiplication by a
  base $b$ beyond that;
* above, two-limb Montgomery arithmetic on two interleaved bases, with
  lazy residues below $2^{126}$ and canonical residues above.

An AVX2 kernel with four 32-bit limbs on 4 bases per vector was 20-35%
slower than the scalar Montgomery code at 94 to 125 bits. Larger $n$ without IFMA are tested base by base with
`fmpz_is_strong_probabprime`.

## Threads {#threads}

The groups of 32 bases are independent. With more than one thread, they
are distributed by `flint_parallel_do` ([](algorithms/parallel/parallel-loops))
in a strided order, each writing its pass or fail to its own entry of an
array that is combined at the end; there is no early exit, which matters
little since the input is almost always prime. `n_ll_is_prime_miller` uses
threads from 103 bits, where the three-limb kernel takes over; below that,
two threads were no faster than one. `fmpz_is_prime_miller` always uses
the threads given by `flint_get_num_threads`, also for the inputs that
it tests base by base with `fmpz_is_strong_probabprime` (above $2^{256}$,
or above two limbs without IFMA), where each base is one task.

## Performance and use {#use}

Microseconds per random prime on an Intel Sapphire Rapids core at
2.1 GHz, for `fmpz_is_prime` with this test (IFMA) and with ECPP (its
tables warmed up on other primes of the same size):

| bits | Miller, 1 thread | ECPP, 1 thread | Miller, 2 threads | ECPP, 2 threads |
|---|---|---|---|---|
| 82–102 | 20–55 | 93–172 | 20–57 | 66–168 |
| 110–129 | 116–183 | 209–436 | 85–119 | 213–453 |
| 154 | 295 | 694 | 179 | 694 |
| 155–206 | 487–1031 | 718–1673 | 265–673 | 708–1652 |
| 207–256 | 1540–2821 | 1713–3059 | 843–1432 | 1705–3012 |

The jumps at 103, 155 and 207 bits are those of the limb count. ECPP gains
little from a second thread at these sizes (its up-run is parallel only
from 320 bits), while Miller's test nearly halves. Without IFMA, the scalar
kernels are 1.1 to 2.5 times slower than ECPP above $\psi_{13}$ (220-330 us
at 82-92 bits, 400-880 us at 93-125 bits and about 1.5 ms at 126-128 bits).
Base by base with `fmpz_is_strong_probabprime`, the test is an order of
magnitude slower: 30 ms at 257 bits (against 2.8 ms with IFMA at 256 bits
and 3.1 ms for ECPP), 130 ms at 384 bits and 460 ms at 512 bits on one
thread, 1.9-2 times less on two.

Hence:

* `n_ll_is_prime` always completes the Sorenson–Webster test with Miller's
  test above $\psi_{13}$, so it decides every two-limb $n$, but
  `fmpz_is_prime` calls it only with IFMA.
* With IFMA, `fmpz_is_prime` decides every $n < 2^{256}$ that passes trial
  division, the square check and the base-2 test by Miller's test, without
  the $n \pm 1$ tests ([](algorithms/number-theory/primality-proving#choice)).
* Without IFMA, it keeps the route that does not use GRH:
  `n_ll_is_prime_sw`, then the $n \pm 1$ tests and ECPP or APRCL.

ECPP itself still ends its chain at $2^{64}$: letting it stop at $2^{256}$
and finish with Miller's test saves at most about 8% at 100 digits and
nothing measurable at 512 or 1024 bits.

::: functions n_ll_is_prime n_ll_is_prime_sw n_ll_is_prime_miller fmpz_is_prime_miller fmpz_is_prime :::
