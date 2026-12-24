---
title: Multiplying polynomials
functions: nmod_poly_mul nmod_poly_mullow nmod_poly_mulhigh nmod_poly_mulmid
---

`nmod_poly_mul` is the function to use for products in
$(\Z/n\Z)[x]$. It chooses among the classical algorithm (also computed
by rows of scalar products, or by a vector kernel with AVX512-IFMA),
Karatsuba's algorithm with AVX2 or NEON, three variants of Kronecker
substitution and the small-prime FFT of `fft_small` according to the
lengths and the bit size of $n$. `nmod_poly_mullow`,
`nmod_poly_mulhigh` and `nmod_poly_mulmid` compute the low part, the high
part or an arbitrary range of coefficients of the product; the truncated
and middle products are the building blocks of power series arithmetic and
[Newton iteration](algorithms/polynomials/newton).

::: summary algorithms/polynomials/multiplication :::

## Algorithm selection {#selection}

`_nmod_poly_mul` uses the classical algorithm, or the rows described
below, if the shorter operand has length at most 5. Otherwise it uses the
IFMA kernel or the Karatsuba with AVX2 or NEON described below if they
apply, then asks
`_nmod_poly_mullow_want_fft_small` whether `fft_small` is faster, then
uses the rows if they apply, and otherwise, with $c =
\min(\mathit{len1}, 2\,\mathit{len2})$ and $b$ the number of bits of $n$:

- classical if $3c < 2 \max(b, 10)$, or if it accumulates its products
  in one word ($(n - 1)^2 \mathit{len2} < 2^{64}$, $n$ not a power of 2)
  and $\mathit{len2} < c(b)$, with $c(b) = \max(12, 2b)$ below 22 bits
  and $4b - 24$ from 22 bits, provided that $\mathit{len1} \ge
  2\,\mathit{len2}$; from 20 bits, also for balanced operands with
  $\mathit{len2} < c(b)$ and for squares with $\mathit{len2} < 8b - 96$;
  with NEON, where KS is faster at these lengths, only for squares from 22
  bits with $\mathit{len2} < 2b - 8$;
- [Kronecker substitution](algorithms/polynomials/kronecker) (`KS`) if
  $cb < 800$;
- `KS2`, evaluation at $\pm 2^k$, if $c(b+1)^2 < 100\,000$;
- `KS4`, evaluation at $\pm 2^k$ and $\pm 2^{-k}$, otherwise [@Har2009a].

For balanced operands of length $L$ and a few bit sizes this gives the
following ranges, measured with the installed library on x86-64 with
`fft_small`:

| Bits of $n$ | Classical | KS | KS2 | KS4 | `fft_small` |
|---|---|---|---|---|---|
| 8 | $L \le 6$ | 7–99 | 100–305 | — | $\ge 306$ |
| 16 | $\le 10$ | 11–49 | 50–98 | — | $\ge 99$ |
| 20 | $\le 39$ | — | 40–81 | — | $\ge 82$ |
| 30 | $\le 19$ | 20–26 | 27–104 | 105–184 | $\ge 185$ |
| 40 | $\le 26$ | — | 27–59 | 60–91 | $\ge 92$ |
| 50 | $\le 33$ | — | 34–38 | 39–161 | $\ge 162$ |
| 64 | $\le 42$ | — | — | 43–93 | $\ge 94$ |

With AVX512-IFMA, for $b \le 52$, the IFMA kernel takes the lengths from 8
up to its bound (192 to 511 coefficients by processor and bit size; low
products up to 511 to 1536, by pieces beyond 511). The Karatsuba takes the
lengths that nearly fill its blocks from 25 to 256 coefficients (by
processor and bit size), and every length beyond the kernel's bound, up to
512 to 4096 where `fft_small` takes over. Without AVX512-IFMA, the
Karatsuba takes most of the lengths from 12 to 320 for $b \le 29$ (544 on
Broadwell and Skylake-family cores, 1024 with NEON from 8 bits; up to 1024
or 2048 where `fft_small` needs two primes), 512 at 30 bits (with NEON
2048 below $2^{29.5}$ and about 1152 above), and on x86-64 from 12 to 192
above, up to 512 from about 46 bits. With NEON, which has no doubles, it
takes from 13 up to 544 coefficients at 31 bits and 304 at 32 bits (for
some block counts), and nothing beyond.

The `fft_small` cutoffs come from tables indexed by the bit size and are
somewhat higher for squaring. A modulus that is one of the 50-bit primes
of `fft_small` needs no Chinese remaindering, and `fft_small` is then used
from $c \ge 24$. For $n \le 23$, two coefficients are packed into one
before the FFT, which halves the transform length; this is used for
product lengths above 370, except just above the transform-length jumps
at 512 and 1024.

The classical algorithm computes each output coefficient as one dot
product with `_nmod_vec_dot_rev` and a single reduction (see
[](nmod_vec/dot)). Kronecker substitution packs the coefficients into
integers with fields wide enough for the unreduced coefficients of the
product, about $2b + \log_2 L$ bits, and multiplies them with
`flint_mpn_mul` ([](mpn_extras/mul)), which
is efficient when $b$ is small compared to the word size. `KS2` and
`KS4` replace one large integer product by two or four products of half
or a quarter of the field width.

For a shorter operand of length $\mathit{len2}$ from 3 to 16 (to 12 with
NEON, where longer rows lose), the products of the classical algorithm are
computed in rows: one `_nmod_vec_scalar_addmul_nmod` of the longer operand
per coefficient of the shorter one, rather than one dot product of at most
$\mathit{len2}$ terms per output coefficient, whose call, setup and final
reduction dominate for such short lengths. The rows run the vector kernels
of these scalar products ([](nmod_vec/simd)), so they are used where a
kernel exists for $b$ (`NMOD_VEC_SIMD_SCALAR_MAX_BITS`: up to 63 bits with
AVX-512, 50 with AVX2, 32 with NEON), the classical algorithm does not
accumulate its products in one word (from 30 to 32 bits on, depending on
$\mathit{len2}$) or $\mathit{len2} \le 4$, the product is not a square,
and every row has at least `NMOD_VEC_SIMD_MIN_LEN` coefficients and $r
\cdot \mathit{len2}$, with $r = 2$ for the 512-bit kernels and up to 32
bits and $r = 4$ for the AVX2 kernels above 32 bits; middle products use
$2r$, since all their dot products have $\mathit{len2}$ terms. They
replace the classical algorithm and Kronecker substitution, not
`fft_small`. For a power of 2, whose dot products need no reduction, the
rows must be twice as long, $n$ at most $2^{31}$ ($2^{48}$ with the
512-bit kernels), and full products keep KS below $2^{16}$ for
$\mathit{len2} > 8$ (with NEON, KS or the classical algorithm for
$\mathit{len2} > 6$). With NEON, and with AVX2 without AVX-512 above 32
bits, rows of at least 128 coefficients use the lazy scalar products
(`_nmod_vec_scalar_addmul_nmod_lazy`, [](nmod_vec/simd#lazy)), whose
entries stay in $[0, 2n)$ until one correction at the end: 1.01-1.40x on
Apple M4 and 1.07-1.35x on Meteor Lake (Dec 2026); with AVX-512 they did not
gain enough.

When FLINT is built for a processor with AVX512-IFMA (Intel from Ice Lake
on for some machines, AMD from Zen 4 on), the products for $n \le 2^{52}$ and a shorter
operand of 8 to $L$ coefficients (4 to $L$ for 52-bit moduli) go to a
vector kernel of the classical algorithm, which computes any range of the
product, in place of the rows, the classical algorithm, Kronecker
substitution and `fft_small`. It computes the output coefficients by
blocks of 48 or 64, whose sums stay in vector registers for all their
terms: each step multiplies one coefficient of the shorter operand,
broadcast, by 8 consecutive coefficients of the longer one with
`vpmadd52luq` and `vpmadd52huq`, which accumulate the low and the high
52-bit halves of the products (the low halves alone for $n \le 2^{26}$).
With at most 511 terms the sums stay below $2^{61}$, and each output
coefficient takes one reduction at the end: a Montgomery reduction in
radix $2^{52}$ for odd $n > 2^{26}$, the shorter operand having been
multiplied by $2^{104}$ modulo $n$ beforehand, and otherwise the reduction
of the IFMA kernel of `nmod_mat_mul`. Below 8 coefficients the rows are
faster (except for 52-bit moduli, where they run the slower scalar
products of 51 to 63 bits), and above $L$, the Karatsuba below or
`fft_small`. The bound $L$
depends on the processor (`FLINT_NMOD_POLY_IFMA_MAX_LEN` in
`flint-mparam.h`) and follows the number of 50-bit primes that `fft_small`
needs: on Ice Lake, $L = 192$ up to 20 bits (one prime), 511 for 21 to 26
bits (two primes, and one IFMA per product), 384 for 27 to 45 bits (two
primes) and 511 above (three primes), and 96 for the primes of `fft_small`
itself; on Zen 4, where `fft_small` is faster, 192, 384, 192, 384 and 64.
For balanced shapes, full products with $\mathit{len1} \le 2\,\mathit{len2}
+ 1$ and middle products of at most $3\,\mathit{len2}$ coefficients, the
bound is `FLINT_NMOD_POLY_IFMA_BALANCED_MAX_LEN`: on Zen 4, 256 for 27 to
45 bits, where the kernel is 1.2–2x faster than `fft_small` at 256 (but
for the primes that `fft_small` transforms directly, without CRT). Middle
products of few outputs, $m$ coefficients with $\mathit{len2} \ge 4m$, go
to the kernel up to 511 coefficients whatever the bound: it computes $m\,
\mathit{len2}$ products there.

For $2^{52} < n < 2^{64}$ the kernel writes each coefficient as $x_0 +
2^{52} x_1$ with $x_1 < 2^{12}$ and accumulates the products in three
limbs of weights $1$, $2^{52}$ and $2^{104}$, with seven IFMA instructions
per product of vectors. Where `vpmullq` is fast (Zen 4), from
`FLINT_NMOD_POLY_IFMA_CRT_MIN_LEN` coefficients, it computes instead the
exact sums modulo $2^{64}$ with `vpmullq` and `vpaddq`, modulo $p_1 =
2^{52} - 47$ with two IFMA and modulo $p_2 = 2^{26} - 5$ with one, and
recovers them by the Chinese remainder theorem (the sums are below $511
n^2 < 2^{137}$, and $2^{64} p_1 p_2 > 2^{141}$). The three limbs of each
output coefficient are reduced by a two-limb Montgomery reduction for odd
$n$, the shorter operand having been multiplied by $2^{104}$ modulo $n$,
and by a mask for powers of 2; other even moduli, which would need a
scalar reduction of each output, do not go to the kernel. The kernel is
used there for a shorter operand of 8 coefficients (12 on Zen 4, 4 for
64-bit moduli, which have no rows) to $L$, $L = 256$ on Intel and 128 on
Zen 4 (511 for low products), when the product has at least 16 output
coefficients, or for middle products with a shorter operand of at least 12
coefficients from 8 output coefficients, for low products from 14 (12
from 62 bits), and for every kind from 11 from 62 bits.

When FLINT is built for a processor with AVX2 (x86-64) or NEON (aarch64),
products modulo $n < 2^{50}$ ($n < 2^{32}$ with NEON, $n < 2^{52}$ with
AVX512-IFMA) whose shorter operand has from about 12 to a few hundred
coefficients (a few thousand with AVX512-IFMA) use Karatsuba's algorithm
[@KO1962], in place of the rows, the classical algorithm, Kronecker
substitution and `fft_small`. The shorter length is padded to a multiple of
16 (of 32 with AVX512-IFMA, below) and a longer operand is cut into blocks
of that length (a short last block is computed with shorter blocks). The
recursion halves the number of blocks of 16, an odd number $b$ into
$\lceil b/2 \rceil$ and $\lfloor b/2 \rfloor$, down to products of
$16 \times 16$ coefficients computed in vector registers: one coefficient
of an operand, broadcast, times 4 consecutive coefficients of the other. A
middle product of $m$ coefficients is computed by the transposed algorithm
[@HQZ2004] ([](algorithms/polynomials/middle-product)), at about the cost
of a product of size $\min(\mathit{len2}, m)$: as many $16 \times 16$
products when the number of blocks is $2^i$ or $2^i (2^j + 1)$, more for
others (29 instead of 25 for 7 blocks, 99 instead of 79 for 15, at most 36%
more up to 64 blocks). A low product is a full product of the truncated
operands.

Where all its sums fit in a word, the recursion runs on integers modulo
$2^{64}$ and each output coefficient is reduced once at the end. After $d$
halvings an operand coefficient is a sum of up to $2^d$ input coefficients,
which must stay below $2^{32}$ (below $2^{31}$ in absolute value for middle
products, whose recursion subtracts), and the coefficients of the product,
sums of $\mathit{len2}$ products, must stay below $2^{64}$: this allows $n$
up to $2^{26}$ for 1024 coefficients, $2^{28}$ for 256 and $2^{30}$ for 16
(up to one bit less for middle products, beyond 64 coefficients).
Otherwise, for $n \le 2^{30}$, only the
upper levels change: the products of the longest blocks where one word is
exact for operands below $n$ (1024 coefficients at 26 bits, 16 at 30 bits)
are computed as above and reduced, the levels above add and subtract their
operands modulo $n$ and combine their three products in signed words, and
the output is reduced at the end. With NEON, these levels go on up to
$n < 2^{32}$ ($2^{31}$ for middle products): their lowest products, of 16
or 32 coefficients, split one operand into 16-bit limbs,
$ab = ab_0 + 2^{16} ab_1$, each product exact in one word. For larger $n$,
on x86-64 with FMA, the recursion runs on doubles: each product $wb$ is
split exactly as $h + l$ by an FMA, $h$ is reduced at once with the
quotient $\operatorname{round}(w \cdot (b/n))$, and the sums are reduced
every 8 terms and at each level of the recursion. With AVX512-IFMA, odd
moduli $2^{11} \le n < 2^{52}$ take instead 52-bit products on blocks of 32
coefficients, each value kept in two words (its low 52 bits and the rest),
$b$ multiplied by $2^{104}$ modulo $n$ first and the outputs reduced at the
end by Montgomery's reduction in radix $2^{52}$; where two words would not
hold the values, the outputs of the longest blocks where they do are
reduced and the levels above run on one word as the reduced levels above.
Below $2^{26}$ the products of the leaves fit in 52 bits and the leaves
compute only their low halves. Which of these arithmetics runs for given
$n$ and lengths is described at `_kara_engine` in
`src/nmod_poly/mulmid_karatsuba.c`.

Roughly, without AVX512-IFMA, the Karatsuba is used from 12 coefficients (8
for unbalanced products and squares above 32 bits without AVX-512, and with
NEON for middle products of 6 to 11 outputs from 24 to 64 coefficients or
of 9 to 11 coefficients with many outputs) up to 320 coefficients for
moduli of at most 29 bits where `fft_small` needs one prime (544 on
Broadwell and Skylake-family cores, 1024 with NEON from 8 bits, middle
products 768; squares half of that from 14 bits, with NEON 544 from 8
bits) and 1024 where it needs two (2048 on these cores and with NEON), 512
at 30 bits (with NEON 2048 below $2^{29.5}$ and about 1152 above), 192 for
larger moduli and 512 from about 46 bits (with NEON, which has no doubles,
from 13 up to 544 coefficients at 31 bits and 304 at 32 bits, for some
block counts, and not beyond). The rules are stricter for moduli of 2 to 7 bits, where Kronecker
substitution packs several coefficients per word, and for lengths that pad
badly (5, 7 or 9 to 11 blocks, nearly empty last blocks). With AVX512-IFMA
the IFMA kernel comes first; the Karatsuba takes the longer blocks, from
`FLINT_NMOD_POLY_IFMA_KARA_MIN_LEN` (65 on Ice Lake servers; 64 on Sapphire
Rapids, 65 there up to 26 bits; 256 at 52 bits on both; 128 on Zen 4, 224
there up to 26 bits) where they fill blocks of 32 (for even moduli the
kernel comes first), and at 27 to 30 bits some products of one block. It
runs IFMA's code for odd moduli of 12 to 52 bits, but the one-word code on
cores with one 512-bit IFMA unit (such as Zen 4) at 27 to 29 bits, where
the leaves of IFMA's code compute both 52-bit halves of each product and
the one-word code is faster. It gives way to `fft_small` from 512 or 640
coefficients where `fft_small` needs one prime and from 1024 to 4096
otherwise. The exact rules are in `src/nmod_poly/impl.h` and
`src/nmod_poly/mulmid_karatsuba.c`, with a few parameters in
`flint-mparam.h`.

`nmod_poly_mullow` uses the IFMA kernel under the same conditions, up to
`FLINT_NMOD_POLY_IFMA_LOW_MAX_LEN` coefficients for a truncated product,
by pieces of at most 511 coefficients of the shorter operand beyond 511
(511 by default, 768 on Sapphire Rapids, 672 to 1536 on Zen 4 and Ice Lake
by bit size; for the primes of `fft_small` 320 on Zen 4 and 704 on Ice
Lake), the Karatsuba as above, and the rows under the same
conditions, its shortest row
having $\mathit{trunc} - \mathit{len2} + 1$ coefficients, otherwise the
classical algorithm for truncation lengths below $10 + b^2/10$ (from 16
for 8-bit to 419 for 64-bit moduli; with NEON below 10 up to 23 bits) and,
when it accumulates its products in one word ($2b + \lceil \log_2
(\mathit{len2} + 1) \rceil \le 64$), from 16 bits or for $\mathit{len2}
< c(b)$ below (with NEON, below 24 bits, for $\mathit{len2} < 6$ below
16 bits and $\mathit{len2} < 7$ from 16 bits), KS
otherwise, and `fft_small` from separately tuned cutoffs.
`nmod_poly_mulmid` first drops the operand coefficients that do not
contribute to the requested range and then uses the IFMA kernel, the
Karatsuba, the rows, the classical algorithm, `fft_small` (which computes a
middle product at the cost of a product of the output length,
[](algorithms/polynomials/middle-product)), or KS for small moduli. When
the sums of $\mathit{len2}$ products fit in one word ($(n - 1)^2
\mathit{len2} < 2^{64}$), a middle product of $m \ge \max(8,
\mathit{len2})$ coefficients that is not a square takes rows without
reduction instead, for $\mathit{len2}$ from 6 (from 3 where the rows above
do not apply) to 16 below 6 bits, 32 below 10 bits and 64 above (with
NEON, for $m \ge 16$ and $\mathit{len2}$ from 3 to 10 below 14 bits, 64
above; there KS is also taken up to 12 bits for $\mathit{len2} > 10$
and for squares):
each row is accumulated with
`_nmod_vec_nored_scalar_addmul_halflimb` and each output coefficient is
reduced once at the end, which the dot products of the classical
algorithm cannot do for a middle product.
`nmod_poly_mulhigh` calls `nmod_poly_mulmid` for all but tiny inputs and
sets the low coefficients to zero.

## Examples {#examples}

The parts of one product modulo 7:

```c example name=nmod_poly_mul_parts
#include <flint/flint.h>
#include <flint/nmod_poly.h>

int main(void)
{
    nmod_poly_t a, b, c;

    nmod_poly_init(a, 7);
    nmod_poly_init(b, 7);
    nmod_poly_init(c, 7);

    nmod_poly_set_str(a, "4 7  1 2 3 4");     /* 4x^3 + 3x^2 + 2x + 1 */
    nmod_poly_set_str(b, "3 7  5 0 6");       /* 6x^2 + 5 */

    nmod_poly_mul(c, a, b);
    flint_printf("a*b          = "); nmod_poly_print(c); flint_printf("\n");
    nmod_poly_mullow(c, a, b, 3);
    flint_printf("mullow 3     = "); nmod_poly_print(c); flint_printf("\n");
    nmod_poly_mulmid(c, a, b, 2, 5);
    flint_printf("mulmid [2,5) = "); nmod_poly_print(c); flint_printf("\n");
    nmod_poly_mulhigh(c, a, b, 4);
    flint_printf("mulhigh 4    = "); nmod_poly_print(c); flint_printf("\n");

    nmod_poly_clear(a);
    nmod_poly_clear(b);
    nmod_poly_clear(c);
    return 0;
}
```
```output
a*b          = 6 7  5 3 0 4 4 3
mullow 3     = 2 7  5 3
mulmid [2,5) = 3 7  0 4 4
mulhigh 4    = 6 7  0 0 0 0 4 3
```

The middle product consists of the coefficients 2, 3 and 4 of the
product, shifted down to start at 0. The truncated product ends in the
zero coefficient of $x^2$ and is normalised to length 2. The high product
has the full length; its coefficients below index 4 are zero here because
the classical algorithm was used, but in general they are only known to be
either zero or those of the product.

All algorithms give the same product. The program compares them for
random polynomials of length 2000 modulo a 60-bit prime, where
`nmod_poly_mul` uses `fft_small`:

```c example name=nmod_poly_mul_algorithms
#include <flint/flint.h>
#include <flint/ulong_extras.h>
#include <flint/nmod_poly.h>

int main(void)
{
    flint_rand_t state;
    nmod_poly_t a, b, c, d;
    ulong p = n_nextprime(UWORD(1) << 59, 1);

    flint_rand_init(state);
    nmod_poly_init(a, p);
    nmod_poly_init(b, p);
    nmod_poly_init(c, p);
    nmod_poly_init(d, p);

    nmod_poly_rand(a, state, 2000);
    nmod_poly_rand(b, state, 2000);

    nmod_poly_mul(c, a, b);
    nmod_poly_mul_classical(d, a, b);
    flint_printf("classical: %d\n", nmod_poly_equal(c, d));
    nmod_poly_mul_KS(d, a, b);
    flint_printf("KS:        %d\n", nmod_poly_equal(c, d));
    nmod_poly_mul_KS2(d, a, b);
    flint_printf("KS2:       %d\n", nmod_poly_equal(c, d));
    nmod_poly_mul_KS4(d, a, b);
    flint_printf("KS4:       %d\n", nmod_poly_equal(c, d));

    /* a truncated product is the truncation of the product */
    nmod_poly_mullow(d, a, b, 1500);
    nmod_poly_truncate(c, 1500);
    flint_printf("mullow:    %d\n", nmod_poly_equal(c, d));

    /* squaring in place */
    nmod_poly_mul(c, a, a);
    nmod_poly_mul(a, a, a);
    flint_printf("aliasing:  %d\n", nmod_poly_equal(c, a));

    nmod_poly_clear(a);
    nmod_poly_clear(b);
    nmod_poly_clear(c);
    nmod_poly_clear(d);
    flint_rand_clear(state);
    return 0;
}
```
```output
classical: 1
KS:        1
KS2:       1
KS4:       1
mullow:    1
aliasing:  1
```

## Moduli up to 23 {#small-moduli}

For $n \le 23$ the FFT product packs two coefficients into one and checks
with a Cauchy–Schwarz bound that the packed digits cannot overflow
([](algorithms/polynomials/multiplication#repack)). In FLINT 3.6
and earlier the last even-indexed coefficient of an operand of odd length entered that bound
unsquared, and `nmod_poly_mul` could return a wrong product for inputs
whose even coefficients are nearly all $n - 1$. The following program
prints `BUG` on affected versions and `ok` on fixed ones:

```c example name=nmod_poly_mul_repack_check
#include <flint/flint.h>
#include <flint/nmod_poly.h>

int main(void)
{
    nmod_poly_t a, c, d;
    slong i, k = 270;

    nmod_poly_init(a, 23);
    nmod_poly_init(c, 23);
    nmod_poly_init(d, 23);
    for (i = 0; i <= k; i++)              /* a = 22 (1 + x^2 + ... + x^2k) */
        nmod_poly_set_coeff_ui(a, 2 * i, 22);
    nmod_poly_mul(c, a, a);
    nmod_poly_mul_classical(d, a, a);
    flint_printf("%s\n", nmod_poly_equal(c, d) ? "ok" : "BUG");
    nmod_poly_clear(a);
    nmod_poly_clear(c);
    nmod_poly_clear(d);
    return 0;
}
```
```output
ok
```
