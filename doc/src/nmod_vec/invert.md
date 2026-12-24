---
title: Inverting all entries
functions: _nmod_vec_invert
---

A modular inversion costs an extended Euclidean algorithm, much more than
a multiplication. Using Montgomery's simultaneous inversion trick
[@Mon1987; @BZ2011, §2.5.1], `_nmod_vec_invert` and its `_generic` and
`_shoup` variants invert all $\mathit{len}$ entries with a single
inversion and $3(\mathit{len} - 1)$ multiplications. A first pass forms
the prefix products $v_0 v_1 \cdots v_k$ and the last of them is inverted.
A second pass, from the last entry down, multiplies this inverse by the
prefix products and the entries to obtain each $v_k^{-1}$.

## Four chains {#chains}

In each pass, every product needs the one before it, so the passes run at
the latency of a multiplication rather than at its throughput. From 8
entries, `_nmod_vec_invert` forms instead four interleaved chains of
prefix products, $p_k = v_k p_{k-4}$ for $k \ge 4$ and $p_k = v_k$ for
$k < 4$, whose products do not wait on each other. The last products
$T_0, \ldots, T_3$ of the four chains share one inversion: with
$u = (T_0 T_1 T_2 T_3)^{-1}$, $(T_0 T_1)^{-1} = u T_2 T_3$ and
$T_0^{-1} = (T_0 T_1)^{-1} T_1$, and likewise for the others. The second
pass then runs the four chains together, as above. The number of
multiplications stays $3(\mathit{len} - 1)$. Against the single chain, this
was 0.95-1.40x at 8 entries (below 1 only at 63 bits) and 1.16-3.94x from
64 entries, on Ice Lake, Cascade Lake, Zen 4, Meteor Lake and Apple M4
(Dec 2026).

## Non-invertible entries {#impinv}

If one entry is not invertible modulo $n$, the product of all entries is
not invertible either, and the `FLINT_IMPINV` exception is raised by
`n_invmod` when it inverts that product. The exception does not tell which
entry failed. To find it, or to handle non-invertible entries, invert the
entries one by one with `n_gcdinv`.

## Aliasing {#aliasing}

The prefix products are kept in temporary storage, and the second pass
reads `vec[k]` before it writes `res[k]`, so `res` may be the same array
as `vec` (but not a partially overlapping one).

## Variants {#variants}

- `_nmod_vec_invert_generic` multiplies with `nmod_mul`. It allocates
  $\mathit{len}$ limbs of temporary storage.
- `_nmod_vec_invert_shoup` stores the precomputed Shoup quotients of the
  entries and of the prefix products. Those of the prefix products come
  from `n_mulmod_and_precomp_shoup` without a division. Every
  multiplication in the second pass is then a
  [Shoup multiplication](algorithms/arithmetic/shoup). It allocates
  $3 \, \mathit{len}$ limbs.
- `_nmod_vec_invert_naive` calls `nmod_inv`, and thus `n_invmod`, on each
  entry. It is used for testing.

`_nmod_vec_invert` uses the four chains ([](#chains)) from 8 entries,
with the products of `_nmod_vec_invert_generic`. Below, it calls
`_nmod_vec_invert_shoup` from 4 entries when $2^{32} < n < 2^{\bits - 1}$,
and `_nmod_vec_invert_generic` otherwise, which was faster up to 32 bits
(1.03-1.30x at 2 to 6 entries) and level or faster at 2 or 3 entries
above.

## Example {#example}

```c example name=nmod_vec_invert
#include <flint/flint.h>
#include <flint/nmod.h>
#include <flint/nmod_vec.h>

int main(void)
{
    nmod_t mod;
    ulong a[8], inv[8];
    slong i;

    nmod_init(&mod, 101);
    for (i = 0; i < 8; i++)
        a[i] = i + 2;

    /* one modular inversion for all eight entries */
    _nmod_vec_invert(inv, a, 8, mod);

    for (i = 0; i < 8; i++)
        flint_printf("1/%wu = %wu  (check %wu)\n", a[i], inv[i],
                     nmod_mul(a[i], inv[i], mod));
    return 0;
}
```
```output
1/2 = 51  (check 1)
1/3 = 34  (check 1)
1/4 = 76  (check 1)
1/5 = 81  (check 1)
1/6 = 17  (check 1)
1/7 = 29  (check 1)
1/8 = 38  (check 1)
1/9 = 45  (check 1)
```
