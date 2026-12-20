---
title: Primality proving: APRCL and ECPP
summary: How FLINT proves the primality of large integers, by $n \pm 1$ tests when the factorisations allow it, by the APRCL test with Jacobi sums, and by elliptic curve primality proving with verifiable certificates.
complexity: APRCL $(\log n)^{O(\log \log \log n)}$; ECPP heuristically $\tilde O(\log^4 n)$ (fastECPP), with certificates verifiable in $\tilde O(\log^3 n)$.
order: 25
---

A *probable prime* test such as BPSW
([](algorithms/number-theory/strong-probable-prime)) can show that a
number is composite, but not that it is prime. For word-size integers
the distinction disappears, because the tests have been verified for all
inputs ([](algorithms/number-theory/primality-word)). For larger integers
`fmpz_is_probabprime` runs BPSW, while `fmpz_is_prime` returns a proof:
it decides small inputs directly, tries the classical $n \pm 1$ tests,
which succeed when $n - 1$ or $n + 1$ is sufficiently factored, and
otherwise runs one of two general-purpose algorithms: the APRCL test,
based on Jacobi sums in cyclotomic rings, or elliptic curve primality
proving (ECPP), which also produces a certificate. With AVX-512 IFMA,
inputs below $2^{256}$ are instead decided by Miller's test, which relies
on GRH for Dirichlet L-functions, taken as proved in FLINT
([](algorithms/number-theory/primality-miller), [](guide/correctness/guarantees#grh)).

## Tests based on $n \pm 1$ {#n-pm-1}

::: theorem Pocklington {#thm-pocklington}
Let $n > 1$ and let $F \mid n - 1$ with $F > \sqrt n$ and $F$ completely
factored. If for every prime $q \mid F$ there is an $a$ with
$a^{n-1} \equiv 1 \pmod n$ and $\gcd(a^{(n-1)/q} - 1, n) = 1$, then $n$
is prime [@Poc1914].
:::

::: proof
Let $p$ be a prime divisor of $n$ and $q^e \| F$. With $a$ as in the
hypothesis, the order of $a$ modulo $p$ divides $n - 1$ but not
$(n-1)/q$, so $q^e$ divides it, and hence $q^e \mid p - 1$. Thus
$F \mid p - 1$ and $p > F > \sqrt n$. A composite $n$ would have a prime
divisor at most $\sqrt n$.
:::

The same idea with Lucas sequences gives Morrison's test for factored
parts of $n + 1$ [@Mor1975], and refinements allow smaller factored
parts: Brillhart, Lehmer and Selfridge [@BLS1975] need only
$F^3 > n$ (with a final check that a quadratic has no integer root), and
Lenstra's algorithm for divisors in residue classes [@Len1984] combines
the factored parts $F_1$ of $n - 1$ and $F_2$ of $n + 1$ when
$\mathrm{lcm}(F_1, F_2)^3 > n$.

`fmpz_is_prime` finds the small prime factors of $n - 1$ and $n + 1$ by
computing $n$ modulo all primes up to a bound (about
$(\log n)^3/100$, ten times more below 260 bits, increased up to three
times by factors of 10 if needed). Before running any of the tests, it
checks whether they can succeed at all: if neither cofactor is a probable
prime and the smooth parts do not satisfy $\mathrm{lcm}(F_1, F_2)^3 > n$,
it goes directly to APRCL or ECPP. For random inputs the $n \pm 1$ tests
succeed often below about 100 bits and essentially never above 260 bits.
When the proof would be done by ECPP (see [below](#choice)), which is
cheaper on average even than the $n \pm 1$ tests that succeed, only the
primes below 100 are used, and only the condition on
$\mathrm{lcm}(F_1, F_2)$: this still catches numbers of special form
such as $k \cdot 2^e \pm 1$.

## APRCL {#aprcl}

The test of Adleman, Pomerance and Rumely [@APR1983], in the form of
Cohen and Lenstra with Jacobi sums [@CL1984; @CL1987], generalises
Fermat's little theorem to cyclotomic rings. Choose an integer $R$ (a
product of small primes) and let $s$ be the product of the primes $q$
with $q - 1 \mid R$ (and suitable powers of 2 and 3), so that
$a^R \equiv 1 \pmod s$ for all $a$ coprime to $s$; $R$ is chosen so that
$s^2 > n$. Such an $s$ is huge compared with $R$: in FLINT, $R = 5040$
suffices for $n$ of up to 344 bits, and the largest tabulated value
$R = 6983776800$ gives $s$ of about 10000 bits.

For every pair $(p, q)$ with $q \mid s$ prime and $p^k \| q - 1$, let
$\chi$ be a character of order $p^k$ modulo $q$. The test checks, in the
ring $\Z[\zeta_{p^k}]/(n)$, that a certain product of Jacobi sums
$J_0^u J_v$, where $n = p^k u + v$, is a root of unity; if $n$ is prime
this is a consequence of the congruence $\tau(\chi)^{n} \equiv
\tau(\chi^n) \pmod n$ for Gauss sums. An additional condition
$(\mathcal L_p)$ must hold for every prime $p \mid R$; it usually follows
from the roots of unity found (when one of them is primitive), and is
otherwise established by an extra test with another prime $q$.

::: theorem {#thm-aprcl}
If $\gcd(n, Rs) = 1$, all the Jacobi sum conditions hold and
$(\mathcal L_p)$ holds for every prime $p \mid R$, then every divisor
$r$ of $n$ satisfies $r \equiv n^i \pmod s$ for some $0 \le i < R$
[@Coh1996, §9.1].
:::

::: proposition Final division {#prop-final}
Under the conclusion of [](#thm-aprcl), if $s > \sqrt n$ and no residue
$r_i = n^i \bmod s$ with $1 \le i < R$ satisfies $1 < r_i \le \sqrt n$ and
$r_i \mid n$, then $n$ is prime.
:::

::: proof
If $n$ were composite it would have a prime divisor $r$ with
$1 < r \le \sqrt n < s$. Then $r \equiv n^i \pmod s$ for some $i < R$,
and since $0 < r < s$, $r = n^i \bmod s$; $i \ne 0$ because $r > 1$. So
$r$ is one of the residues tested, a contradiction.
:::

The cost is dominated by the powerings $J^u$ in rings of degree
$\varphi(p^k)$ over $\Z/n\Z$, and is $(\log n)^{O(\log \log \log n)}$
[@APR1983]: in theory not polynomial, but in practice comparable to a few
hundred to a few thousand modular exponentiations. The tests for the
different pairs $(p, q)$ are independent and run in parallel.

In FLINT (`aprcl_is_prime`): $R$ comes from a table by the bit size of
$n$ (`aprcl_R_value`), and $s$ is then reduced by removing the prime
powers whose tests cost the most per bit of $s$, as long as $s^2 > n$
remains. The arithmetic in $\Z[\zeta_{p^k}]/(n)$ uses fixed-size
`mpn_mod` coefficients and delayed reduction for moduli of 2 to 16 limbs,
and hand-written formulas for the multiplications in degrees 2 to 8 for
$p^k \in \{3, 4, 5, 7, 8, 9, 16\}$. The final division walks through the
residues $n^i \bmod s$ in parallel. The table of $R$ goes up to inputs of
about 20000 bits; for larger $n$, `aprcl_config_jacobi_init` multiplies
$R$ by further primes until $s^2 > n$. The test functions check
$s^2 > n$ before they report a prime.

## Elliptic curve primality proving {#ecpp}

ECPP [@GolKil1986; @AtkMor1993] proves $n$ prime with a chain of steps
$n = n_0 > n_1 > \cdots > n_k$, $n_k < 2^{64}$. In step $i$ an elliptic
curve $E$ over $\Z/n_i\Z$ has $m = s\,n_{i+1}$ points, with
$n_{i+1} > (n_i^{1/4} + 1)^2$, and a point $P$ with $sP \neq 0$ and
$n_{i+1}(sP) = 0$; if $n_{i+1}$ is prime, so is $n_i$. The curve is
constructed by complex multiplication: if $4n = t^2 + |D| v^2$ for a
discriminant $D < 0$, the curves with CM by $D$ have $n + 1 \pm t$ points
(and a few more possibilities for $D = -3, -4$), and their $j$-invariants
are the roots modulo $n$ of the class polynomial of $D$.

The implementation (module [](ecpp)) follows the fastECPP organisation of
the search [@FKMW2004; @Morain2007]. In the *down-run*, the square roots
modulo $n$ of the small prime discriminants $p^* = \pm p$ with
$(p^*|n) = 1$ are computed once per step (with `flint_mpn_sqrtmod`, whose
cost does not grow with the power of 2 dividing $n - 1$), so that
$\sqrt D$ for any product $D$ of them is cheap, and Cornacchia's algorithm
decides whether $4n = t^2 + |D| v^2$ is solvable. Only primes $p$ with
$(p^*|n) = 1$ can occur in $D$; normally the first few dozen of them
suffice, but for $n$ that are quadratic nonresidues modulo all small
primes the search extends to prime discriminants up to about $18000$. Discriminants are tried in order of the
cost of the later root finding; the candidate orders are trial divided by
all primes up to about $(\log_2 n)^2/8$, at least 2048 (from 1700 bits on, their smooth
parts with respect to all primes up to about $2 (\log_2 n)^2$ are instead
found in batches by remainder trees [@BerSmooth2004]), collected in a pool, and tested
for primality of the cofactor in decreasing order of the number of bits
removed minus a penalty for the root finding cost (and, for small $n$, a
fraction of the cost of computing the class field tower of $D$ if it is
not cached yet). When no candidate is
found the run backtracks to the previous step and chooses a different
cofactor there. The *up-run* is independent for each step and runs in
parallel when threads are available. Among the 4 or 6 twists of the
curves with $D = -4$ or $D = -3$, the one with $m$ points is found
directly from the quartic or sextic residue symbol of its coefficient
modulo a prime of $\Z[i]$ or $\Z[\zeta_3]$ above $n$ [@IrelandRosen1990],
rather than by trying them; for other $D$, the wrong one of the two
quadratic twists is detected by a failed scalar multiplication. For $n$
of two words, the arithmetic modulo $n$ (in the scalar multiplications,
the square roots by Tonelli–Shanks and the probable prime tests of the
cofactors) is inlined Montgomery arithmetic.

Class polynomials are never formed. The class group of $D$ is computed
with binary quadratic forms; the genus field is generated by the
$\sqrt{p^*}$ whose values modulo $n$ are already known, and the principal
genus is decomposed into a chain of subgroups of prime index. The class
invariant is then described by a tower of relative extensions of prime
degree [@EngeMorain2003], whose defining polynomials are computed
numerically (with ball arithmetic and verified rounding) from the
conjugates of the invariant, in a representation with integer
coefficients that is cached per discriminant; modulo $n$ one root is
found for each level by the quadratic formula, by Cardano's formula, or
by random splitting (instead of Cardano's formula when $3^v$ with
$v > 32$ divides $n - 1$ or $n + 1$, since the cube root then costs
$O(v^2)$ operations). For $n$ of at least 4000 bits, a level of prime degree
$5 \le \ell \le 23$ with $n \equiv \pm 1 \pmod \ell$ is instead solved
by radicals: the Lagrange resolvents of the level are precomputed as part
of the tower, so that a root costs one $\ell$-th root in
$\mathbb{F}_n^*$ or in the norm one torus of $\mathbb{F}_{n^2}$
[@HanrotMorain2001]. Since the resolvents have to be computed at about
$\ell$ times the precision of the tower itself, this only pays off when
exponentiations modulo $n$ are expensive. The expected cost of
the root finding for the given $n$ enters the choice of the
discriminant. The invariants are Weber's functions $f$, $f_1$,
$f_2$ [@YuiZagier1997; @Schertz2002] and $\gamma_2 = j^{1/3}$,
$\gamma_3 = \sqrt{j - 1728}$; the best one for each $D$ and its
conjugates are found by Shimura's reciprocity law [@Gee1999], applied
to these functions as a family permuted by $\mathrm{SL}_2(\Z)$.

Certificates record $n$, $D$, the curve, $m$, $q$ and $P$ for each step;
verifying one costs one scalar multiplication per step, a small fraction
of the time to produce it. The verification is rigorous also for
composite $n$: the scalar multiplications use projective formulas without
case distinctions, for which every exceptional case modulo a prime
$p \mid n$ makes the $Z$-coordinate vanish modulo $p$ for good, so
checking that $sP$ has an invertible $Z$-coordinate and that
$(q - 1)(sP) = -sP$ with invertible $Z$-coordinate establishes the
conditions modulo every prime divisor.

## Choice of the method {#choice}

For $n$ beyond two words, `fmpz_is_prime` proceeds as follows:

1. Trial division by about as many primes as $n$ has bits, a test for
   being a square, and a base-2 strong probable prime test, which reject
   almost all composites cheaply.
2. With AVX-512 IFMA, if $n < 2^{256}$:
   [Miller's test](algorithms/number-theory/primality-miller), which is
   faster than both the $n \pm 1$ tests and ECPP at these sizes, and a
   proof by GRH for Dirichlet L-functions. Nothing else is tried.
3. The $n \pm 1$ tests, if the feasibility check says they can succeed
   (with the small factor base described above when step 4 would use
   ECPP).
4. Otherwise ECPP if $n$ has at least as many bits as a threshold that
   depends on the number of threads available (82 bits for one or two
   threads, so that ECPP gets every $n$ not certified by `n_ll_is_prime`,
   which covers all $n < 2^{81}$ and the 82-bit $n$ below
   $3.3 \cdot 10^{24}$; 65 bits with 32-bit limbs, where `n_ll_is_prime`
   decides every two-limb $n$; 1000 for
   three, 2000 for four, 8000 for up to eight and 12000 beyond), and
   APRCL below it or if ECPP fails. APRCL parallelises better than the
   largely serial ECPP chain, which moves the crossover up with more
   threads. With one thread, ECPP is about 1.6 times faster than APRCL at
   96 bits and 2 times at 400 bits.

For two-word $n$, `n_ll_is_prime_sw` first does trial division and a
base-2 strong probable prime test and certifies every $n < \psi_{13}$
directly; with IFMA, `n_ll_is_prime` decides the rest by Miller's test,
and otherwise they go through steps 3 and 4. Word-size $n$ are decided by
`n_is_prime`. To prove a number prime and keep the proof,
use `ecpp_prove`; a certificate can be checked by `ecpp_verify` or by
PARI/GP.

::: functions fmpz_is_prime aprcl_is_prime ecpp_prove ecpp_verify :::
