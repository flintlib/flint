---
title: Multiplying matrices
functions: nmod_mat_mul nmod_mat_addmul
---

`nmod_mat_mul` computes $C = AB$ for an $m \times k$ matrix $A$ and a
$k \times n$ matrix $B$ over $\Z/N\Z$ (here $N$ is the modulus,
since $n$ is a dimension). It is the function to call: it picks one of
about ten methods from the dimensions, the size of $N$, the number of
threads and the instruction set, and it accepts any modulus, prime or
not. `nmod_mat_addmul` and `nmod_mat_submul` add the product to, or
subtract it from, another matrix. Almost all of the linear algebra in
this module, from LU decomposition to triangular solving, reduces to
these three functions.

::: summary algorithms/linear-algebra/matrix-multiplication :::

## Usage {#usage}

- $C$ must be initialised as an $m \times n$ matrix with the same modulus
  as $A$ and $B$. The dimensions are checked only by `FLINT_ASSERT`.
- `nmod_mat_mul` allows $C$ to be the same matrix as $A$ or $B$, for
  example `nmod_mat_mul(A, A, A)` to square in place; the product is then
  computed into a temporary matrix. Windows are allowed, but $C$ must not
  partially overlap $A$ or $B$.
- `nmod_mat_addmul(D, C, A, B)` and `nmod_mat_submul(D, C, A, B)` allow
  $D$ to be $C$, which is the usual way to update a matrix in place, but
  not $A$ or $B$.
- With `flint_set_num_threads`, the large products and most kernels use
  several threads. Where vector code is available, a single one is used for
  $mkn <$ `FLINT_NMOD_MAT_MUL_THREADS_MIN_PRODUCTS` ($2^{20}$ on most
  processors, and an eighth of it for $N > 2^{52}$), and for $N > 2^{52}$
  when a dimension is below 20.

All methods compute the exact product modulo $N$, so the result never
depends on the method chosen.

## How the method is chosen {#dispatch}

On 64-bit machines `nmod_mat_mul` tests the following cases in order,
where $d = \min(m, k, n)$.

| Case | Method |
|---|---|
| $m, k, n \le 3$ | each entry is a dot product accumulated in one to three words and reduced once |
| $m = k = 1$ | `_nmod_vec_scalar_mul_nmod` |
| $N \le 255$ and $d \ge 8$ | `nmod_mat_mul_u8`: bit-packed for $N = 2, 3$, byte table lookups for $N \le 16$, `flint_sgemm` above |
| $n = 1$, $m \ge 8$, one thread | `nmod_mat_mul_nmod_vec` |
| $k = 1$, $m, n \ge 2$, one thread | one `_nmod_vec_scalar_mul_nmod` per row of $A$ (`nmod_mat_mul_fp50`, or register tiles, for some narrow $B$ and $m \ge 32$) |
| one thread, and $d$ at least a cutoff which depends on $N$, see below | `nmod_mat_mul_strassen`, whose products follow this table again |
| $k \ge 2$, one thread, $C$ not aliased, AVX2, AVX-512 or NEON: most small and medium shapes, see below | register tiles, which read $B$ in place |
| at most 8 rows in $A$ (4 without AVX2), $k \ge 2$, a vector code path for $N$ (on x86-64 with AVX2 every $N$ has one), $C$ not aliased, and $B$ not too narrow for it (for instance, the path of $N \ge 2^{50}$, of $N > 2^{52}$ with IFMA, and of $2^{32} < N < 2^{50}$ without FMA, needs $n \ge 6$, or $n \ge 4$ and $k \le 128$ for $N \le 2^{61}$; the next case is preferred for 2 columns and $k \ge 128$) | the rows of $B$ are streamed once for all rows of $A$, as in `nmod_mat_nmod_vec_mul` |
| 2 to 4 columns in $B$ (8 with AVX512-IFMA), one thread, a vector code path for $N$, $C$ not aliased | each row of $A$ is multiplied by all columns of $B$ at once |
| $N \le 2^{52}$, $n \ge 8$ and $m \ge 8$ (or $m \ge 4$ and $n \ge 32$) | a SIMD kernel, see below |
| $d > 100$ and $d$ above a cutoff | `nmod_mat_mul_blas` |
| several threads | `nmod_mat_mul_classical_threaded` |
| $d < 400$ ($N < 2048$) or $d < 200$ | `nmod_mat_mul_classical` |
| otherwise | `nmod_mat_mul_strassen` |

The cutoff for Strassen–Winograd is
`FLINT_NMOD_MAT_MUL_SIMD_STRASSEN_CUTOFF` (256 to 768 depending on the
processor) for $N < 2^{32}$ and, without AVX512-IFMA, for
$2^{50} \le N \le 2^{52}$, where the products below it use the SIMD kernels
mainly. For the other $N$ they use the register tiles, and the cutoff is
`FLINT_NMOD_MAT_MUL_TILES_STRASSEN_CUTOFF` (128 to 280): the tiles are
faster than the kernels on small blocks, since they have no packing, and
for a large $N$ a product costs more while an addition does not. This does
not apply where `nmod_mat_mul_blas` is preferred, nor when neither the
tiles nor the kernels exist for $N$.

The [register tiles](algorithms/linear-algebra/modular-matrix-kernels#tiles)
take the shapes where they were measured faster than the following cases,
with bounds on $m$, $k$, $n$ that depend on the size of $N$ and on the
instruction set. They leave to these cases mainly the tiniest shapes, the
narrow $B$ with $k > 8n$ (for $n < 8$, and for some sizes of $N$ up to
$n = 23$), very large $B$ with few rows ($m \le 8$ for
$N < 2^{31}$ and, with AVX512-IFMA, for $N < 2^{52}$; otherwise
$m \le 4$, or $m \le 3$ for $N > 2^{61}$ without AVX512-IFMA), and, except
with AVX512-IFMA, the products with $m \ge 12$ where $mk$ is
large (more than 512 to 8192 according to $N$; for $N < 2^{31}$ and a very
large $B$, only from $m = 24$ or $m = 64$; on x86-64, no bound for
$2^{32} < N < 2^{50}$ nor for $N > 2^{52}$; on AArch64, for
$2^{52} < N < 2^{62}$, the bound is $k \le 200$). `nmod_mat_addmul` and
`nmod_mat_submul` use them
for smaller shapes too, since the other methods need a temporary
matrix. There are no tiles for some even $N$ (with AVX512-IFMA, the
multiples of $2^{52}$ above $2^{52}$; otherwise, the multiples of $2^{32}$
above $2^{50}$).
With an external BLAS, they are not used from the dimensions where
`nmod_mat_mul_blas` is preferred.

The SIMD kernel depends on the bit size $b$ of $N$:

- $b \le 32$: `nmod_mat_mul_u32`, or `nmod_mat_mul_fp50` for a tiny inner
  dimension (by default $k \le 3$ with AVX2 and $k = 1$ otherwise), or
  `nmod_mat_mul_blas` when a single floating-point product is exact
  ($k \lfloor N/2 \rfloor^2 < 2^{53}$) and $d$ is at least
  `FLINT_NMOD_MAT_MUL_BLAS_1PASS_CUTOFF` (104 or 128 on most processors
  without AVX512-IFMA; with it, only an external BLAS is considered, from 800
  on Ice Lake and never on the others). With one thread and FLINT's own
  `gemm`, this is limited to $mk + kn + mn \le 2^{22}$ (32 MB of temporary
  memory); above, Strassen–Winograd comes first, on top of it.
- $33 \le b \le 50$: `nmod_mat_mul_fp50` on x86-64,
  `nmod_mat_mul_k52` on AArch64.
- $51 \le b \le 52$: `nmod_mat_mul_k52`.
- With AVX512-IFMA, `nmod_mat_mul_u52` replaces these for $b \ge 31$
  ($b \ge 32$ on Zen 4 and Tiger Lake) and on some processors for
  $b \le 26$, when $k \ge 12$ ($k \ge 4$ on Tiger Lake), and for
  $b \ge 51$ whatever $k$.
- With an external BLAS and without AVX512-IFMA, `nmod_mat_mul_blas`
  replaces `nmod_mat_mul_k52` and `nmod_mat_mul_fp50`, and the register
  tiles for $N > 2^{52}$, from dimension
  `FLINT_NMOD_MAT_MUL_K52_BLAS_CUTOFF` on, where this parameter is nonzero
  (384 on Apple M processors, 512 on Broadwell, 3000 on Skylake).

With several threads, the streaming of $B$ for few rows in $A$ (see
the table) is used for the shapes that the threaded SIMD kernels
below do not take, and for all the shapes of that case for
$N > 2^{52}$, which has no SIMD kernel (the classical algorithm is then
serial for so few rows).

For $N > 2^{52}$ and large matrices, `nmod_mat_mul_blas` reduces the
product to several floating-point products and a Chinese remainder
reconstruction. With one thread and no register tiles for $N$, it is used
from $d > 450$, where it competes with Strassen–Winograd; with several
threads, from
$d > 100 + 5 T \max(b, 32)/2$ with $T$ threads. Below, the classical
algorithm forms each entry as a dot product with a single reduction
([](algorithms/linear-algebra/dot-products)), and Strassen–Winograd is
used from $d = 200$.

The cutoffs are the `FLINT_NMOD_MAT_MUL_*` parameters of the
`flint-mparam.h` file selected for the build machine, measured with
`src/nmod_mat/profile/p-mul_tune.c`. On 32-bit machines only
`nmod_mat_mul_u8` (without bit packing), the classical algorithm and
Strassen–Winograd are available.

## Adding a product {#addmul}

`nmod_mat_addmul` and `nmod_mat_submul` compute $D = C \pm AB$. With one
thread, where `nmod_mat_mul` uses register tiles for the shape without
Strassen–Winograd (and $N > 255$), these add $C$ before the last reduction of
each entry; for $k = 1$, each row is one `_nmod_vec_scalar_addmul_nmod`.
Otherwise they compute $AB$ with `nmod_mat_mul` into a temporary matrix
and add it, except with one thread, a dimension below 400 ($N < 2048$) or 200, and a
product for which `nmod_mat_mul` has nothing faster than the classical
algorithm. In that case they use the classical algorithm and add each dot
product to the entry of $C$ before the final reduction.

On 64-bit machines the kernels of `nmod_mat_mul` are preferred for
$N \le 2^{32}$, and for $N \le 2^{52}$ when the AVX512-IFMA or the
floating-point kernels are available (on 32-bit machines only for
$N \le 255$), and above on x86-64 with AVX2 for $n \ge 8$ (and
$k \ge 32$ without AVX-512). The fused classical branch is kept for small products
(fewer than 4 columns of $B$, or $mk \min(n, 128) < 128$), for which the
temporary matrix and the extra pass cost as much as they save, and for
$N \le 255$ when $\min(m, k)$ and $n$ are at least 8 but one of them is
below 16, where `nmod_mat_mul_u8` does not pay for its conversions.

## Examples {#examples}

Products of $120 \times 90$ and $90 \times 110$ matrices for moduli of
several sizes, which go to different methods, checked against the
classical algorithm (64-bit only, since some moduli exceed $2^{32}$):

```c example name=nmod_mat_mul_moduli
#include <flint/flint.h>
#include <flint/nmod.h>
#include <flint/nmod_mat.h>

/* a simple deterministic pseudo-random generator (64-bit) */
static ulong next(ulong * x)
{
    *x = *x * UWORD(6364136223846793005) + UWORD(1442695040888963407);
    return *x >> 1;
}

int main(void)
{
    /* moduli of 7, 31, 45, 52 and 64 bits */
    ulong ns[5] = { 101, 2147483647, UWORD(35184372088777),
                    UWORD(4503599627370449), UWORD(18446744073709551557) };
    slong m = 120, k = 90, n = 110, i, j, t;
    ulong x = 1;

    for (t = 0; t < 5; t++)
    {
        nmod_mat_t A, B, C, D;

        nmod_mat_init(A, m, k, ns[t]);
        nmod_mat_init(B, k, n, ns[t]);
        nmod_mat_init(C, m, n, ns[t]);
        nmod_mat_init(D, m, n, ns[t]);

        for (i = 0; i < m; i++)
            for (j = 0; j < k; j++)
                nmod_mat_entry(A, i, j) = next(&x) % ns[t];
        for (i = 0; i < k; i++)
            for (j = 0; j < n; j++)
                nmod_mat_entry(B, i, j) = next(&x) % ns[t];

        nmod_mat_mul(C, A, B);              /* chooses the method */
        nmod_mat_mul_classical(D, A, B);    /* reference */

        flint_printf("%2wu bits: C[5][7] = %wu, agrees with classical: %d\n",
            NMOD_BITS(nmod_mat_mod(C)), nmod_mat_entry(C, 5, 7),
            nmod_mat_equal(C, D));

        nmod_mat_clear(A);
        nmod_mat_clear(B);
        nmod_mat_clear(C);
        nmod_mat_clear(D);
    }
    return 0;
}
```
```output
 7 bits: C[5][7] = 90, agrees with classical: 1
31 bits: C[5][7] = 696258119, agrees with classical: 1
45 bits: C[5][7] = 21009516881923, agrees with classical: 1
52 bits: C[5][7] = 3687877138422982, agrees with classical: 1
64 bits: C[5][7] = 12025067871927492558, agrees with classical: 1
```

Updating a matrix in place with `nmod_mat_submul` and
`nmod_mat_addmul`, and squaring in place with `nmod_mat_mul`:

```c example name=nmod_mat_addmul_inplace
#include <flint/flint.h>
#include <flint/nmod_mat.h>

int main(void)
{
    nmod_mat_t A, B, S;
    slong i, j;

    nmod_mat_init(A, 3, 3, 97);
    nmod_mat_init(B, 3, 3, 97);
    nmod_mat_init(S, 3, 3, 97);

    for (i = 0; i < 3; i++)
        for (j = 0; j < 3; j++)
        {
            nmod_mat_entry(A, i, j) = (i + 2 * j + 1) % 97;
            nmod_mat_entry(B, i, j) = (i == j) ? 2 : 1;
        }

    /* S = A*B, then S = S - A*B in place: the result is zero */
    nmod_mat_mul(S, A, B);
    nmod_mat_submul(S, S, A, B);
    flint_printf("A*B - A*B is zero: %d\n", nmod_mat_is_zero(S));

    /* S = B + A*A, then square A in place */
    nmod_mat_addmul(S, B, A, A);
    nmod_mat_mul(A, A, A);
    nmod_mat_add(A, A, B);
    flint_printf("addmul agrees: %d\n", nmod_mat_equal(S, A));
    nmod_mat_print_pretty(S);

    nmod_mat_clear(A);
    nmod_mat_clear(B);
    nmod_mat_clear(S);
    return 0;
}
```
```output
A*B - A*B is zero: 1
addmul agrees: 1
<3 x 3 integer matrix mod 97>
[24 41 59]
[29 54 77]
[35 65 96]
```
