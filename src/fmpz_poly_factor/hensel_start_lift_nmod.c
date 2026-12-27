/*
    Copyright (C) 2026 Fredrik Johansson
    Copyright (C) 2026 Xuda Ye
    Copyright (C) 2026 Zhihan Zhang

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    Drop-in replacement for _fmpz_poly_hensel_start_lift when p^N fits in a
    word (below 2^(FLINT_BITS - 2)): the whole multifactor lift runs in
    nmod_poly arithmetic, the modulus growing p, p^e1, ..., p^N without
    leaving word arithmetic or converting between representations at each node. The
    output (tree, cofactors, lifted factors and the returned exponent) is in
    the same format, so _fmpz_poly_hensel_continue_lift can take over.
    (Lifting the first stage in word arithmetic is one of the optimisations
    of the Prism implementation of Ye and Zhang.)

    Each node uses the quadratic step of von zur Gathen and Gerhard
    (Algorithm 15.10): with f = g h and s g + t h = 1 modulo m, and h monic,
        e = f - g h,  (q, r) = divrem(s e, h),  g' = g + t e + q g,  h' = h + r,
        b = s g' + t h' - 1,  (c, d) = divrem(s b, h'),
        s' = s - d,  t' = t - t b - c g'
    all modulo m' (m' | m^2). In the tree, v[j] is the node polynomial
    (g for even j, h for odd j) and w[j] its cofactor (s, t).
*/

#include "ulong_extras.h"
#include "nmod.h"
#include "fmpz.h"
#include "fmpz_poly.h"
#include "nmod_poly.h"
#include "nmod_poly_factor.h"
#include "fmpz_poly_factor.h"

static void
_set_mod(nmod_poly_struct * a, nmod_t mod)
{
    a->mod = mod;
}

/* lift the pair (j, j+1) to the target F, then recurse */
static void
_lift_rec(const slong * link, nmod_poly_struct * V, nmod_poly_struct * W,
          const nmod_poly_t F, slong j, int inv, nmod_poly_struct * tmp)
{
    nmod_poly_struct * g = V + j, * h = V + j + 1;
    nmod_poly_struct * s = W + j, * t = W + j + 1;
    nmod_poly_struct * e = tmp + 0, * q = tmp + 1, * r = tmp + 2, * u = tmp + 3;

    if (j < 0)
        return;

    /* e = F - g h */
    nmod_poly_mul(e, g, h);
    nmod_poly_sub(e, F, e);

    /* (q, r) = divrem(s e, h); g' = g + t e + q g; h' = h + r */
    nmod_poly_mul(u, s, e);
    nmod_poly_divrem(q, r, u, h);
    nmod_poly_mul(u, t, e);
    nmod_poly_mul(e, q, g);
    nmod_poly_add(u, u, e);
    nmod_poly_add(g, g, u);
    nmod_poly_add(h, h, r);

    if (inv)
    {
        /* b = s g' + t h' - 1 */
        nmod_poly_mul(e, s, g);
        nmod_poly_mul(u, t, h);
        nmod_poly_add(e, e, u);
        nmod_poly_sub_ui(e, e, 1);
        /* (c, d) = divrem(s b, h') */
        nmod_poly_mul(u, s, e);
        nmod_poly_divrem(q, r, u, h);
        nmod_poly_sub(s, s, r);
        /* t' = t - t b - c g' */
        nmod_poly_mul(u, t, e);
        nmod_poly_sub(t, t, u);
        nmod_poly_mul(u, q, g);
        nmod_poly_sub(t, t, u);
    }

    if (link[j] >= 0)
        _lift_rec(link, V, W, g, link[j], inv, tmp);
    if (link[j + 1] >= 0)
        _lift_rec(link, V, W, h, link[j + 1], inv, tmp);
}

slong
_fmpz_poly_hensel_start_lift_nmod(fmpz_poly_factor_t lifted_fac, slong * link,
    fmpz_poly_t * v, fmpz_poly_t * w, const fmpz_poly_t f,
    const nmod_poly_factor_t local_fac, slong N)
{
    const slong r = local_fac->num;
    const ulong p = local_fac->p[0].mod.n;
    slong i, k, preve, ne, * e;
    ulong P;
    nmod_t mod;
    nmod_poly_struct * V, * W, tmp[4];
    nmod_poly_t F, F0;
    fmpz_t PP, c;

    P = n_pow(p, N);

    /* the tree modulo p, from FLINT's builder */
    fmpz_poly_hensel_build_tree(link, v, w, local_fac);

    V = flint_malloc((2 * r - 2) * sizeof(nmod_poly_struct));
    W = flint_malloc((2 * r - 2) * sizeof(nmod_poly_struct));
    /* the tree comes in symmetric representation: reduce modulo p */
    nmod_init(&mod, p);
    for (i = 0; i < 2 * r - 2; i++)
    {
        nmod_poly_init_mod(V + i, mod);
        nmod_poly_init_mod(W + i, mod);
        fmpz_poly_get_nmod_poly(V + i, v[i]);
        fmpz_poly_get_nmod_poly(W + i, w[i]);
    }
    nmod_init(&mod, P);
    for (i = 0; i < 4; i++)
        nmod_poly_init_mod(tmp + i, mod);

    /* monic f modulo P */
    fmpz_init(PP); fmpz_init(c);
    fmpz_set_ui(PP, P);
    nmod_poly_init_mod(F0, mod);
    nmod_poly_init_mod(F, mod);
    fmpz_poly_get_nmod_poly(F0, f);
    nmod_poly_make_monic(F0, F0);

    /* exponents N, ceil(N/2), ..., 1 */
    ne = FLINT_CLOG2(N) + 2;
    e = flint_malloc(ne * sizeof(slong));
    for (e[k = 0] = N; e[k] > 1; k++)
        e[k + 1] = (e[k] + 1) / 2;

    for (i = k - 1; i >= 0; i--)
    {
        slong j;
        nmod_t m1;

        /* work modulo p^e[i] */
        nmod_init(&m1, n_pow(p, e[i]));
        for (j = 0; j < 2 * r - 2; j++)
        {
            _set_mod(V + j, m1);
            _set_mod(W + j, m1);
        }
        for (j = 0; j < 4; j++)
            _set_mod(tmp + j, m1);
        _set_mod(F, m1);
        nmod_poly_fit_length(F, F0->length);
        for (j = 0; j < F0->length; j++)
            F->coeffs[j] = F0->coeffs[j] % m1.n;
        _nmod_poly_set_length(F, F0->length);
        _nmod_poly_normalise(F);

        _lift_rec(link, V, W, F, 2 * r - 4, i > 0, tmp);
    }
    preve = e[1];

    /* same representatives as _fmpz_poly_hensel_start_lift: the cofactors
       stay symmetric if they were never lifted */
    for (i = 0; i < 2 * r - 2; i++)
    {
        fmpz_poly_set_nmod_poly_unsigned(v[i], V + i);
        if (preve == 1)
            fmpz_poly_set_nmod_poly(w[i], W + i);
        else
            fmpz_poly_set_nmod_poly_unsigned(w[i], W + i);
    }

    fmpz_poly_factor_fit_length(lifted_fac, r);
    for (i = 0; i < 2 * r - 2; i++)
    {
        if (link[i] < 0)
        {
            fmpz_poly_scalar_smod_fmpz(lifted_fac->p + (-link[i] - 1), v[i], PP);
            lifted_fac->exp[-link[i] - 1] = 1;
        }
    }
    lifted_fac->num = r;

    for (i = 0; i < 2 * r - 2; i++)
    {
        nmod_poly_clear(V + i);
        nmod_poly_clear(W + i);
    }
    for (i = 0; i < 4; i++)
        nmod_poly_clear(tmp + i);
    nmod_poly_clear(F); nmod_poly_clear(F0);
    flint_free(V); flint_free(W); flint_free(e);
    fmpz_clear(PP); fmpz_clear(c);
    return preve;
}
