/*
    Copyright (C) 2026 Vincent Delecroix

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "ulong_extras.h"
#include "fmpz.h"
#include "fmpz_vec.h"
#include "fmpz_mpoly.h"
#include "qqbar.h"

void
_qqbar_evaluate_fmpz_mpoly_merge(fmpz_mpoly_t res, const fmpz_mpoly_t f,
    qqbar_srcptr x, const fmpz_mpoly_ctx_t ctx)
{
    slong n = ctx->minfo->nvars;
    slong i, j, k;
    slong * target;
    int * sign, * used;
    int merged = 0;
    qqbar_t neg;

    if (n == 0 || f->length == 0)
    {
        fmpz_mpoly_set(res, f, ctx);
        return;
    }

    target = flint_malloc(n * sizeof(slong));
    sign = flint_malloc(n * sizeof(int));
    used = flint_malloc(n * sizeof(int));
    qqbar_init(neg);

    fmpz_mpoly_used_vars(used, f, ctx);

    /* Each used variable is compared with the representatives found before
       it only: equality up to sign is an equivalence relation, so a match
       with any member of a class is a match with its representative. The
       comparisons are exact, as a numerical test could join distinct
       roots that are close. */
    for (j = 0; j < n; j++)
    {
        target[j] = j;
        sign[j] = 1;

        if (!used[j])
            continue;

        qqbar_neg(neg, x + j);

        for (k = 0; k < j; k++)
        {
            if (!used[k] || target[k] != k)
                continue;

            if (qqbar_equal(x + j, x + k))
            {
                target[j] = k;
                break;
            }

            if (qqbar_equal(neg, x + k))
            {
                target[j] = k;
                sign[j] = -1;
                break;
            }
        }

        if (target[j] != j)
            merged = 1;
    }

    if (!merged)
    {
        fmpz_mpoly_set(res, f, ctx);
    }
    else
    {
        fmpz_mpoly_t g;
        fmpz * e;
        fmpz ** ep;
        ulong * exp;
        fmpz_t c;

        fmpz_mpoly_init(g, ctx);
        fmpz_init(c);
        e = _fmpz_vec_init(n);
        ep = flint_malloc(n * sizeof(fmpz *));
        exp = flint_malloc(n * sizeof(ulong));

        for (j = 0; j < n; j++)
            ep[j] = e + j;

        for (i = 0; i < f->length; i++)
        {
            fmpz_mpoly_get_term_exp_fmpz(ep, f, i, ctx);
            fmpz_set(c, f->coeffs + i);

            for (j = 0; j < n; j++)
                exp[j] = 0;

            /* x_j = sign_j x_k turns x_j^e into sign_j^e x_k^e */
            for (j = 0; j < n; j++)
            {
                if (fmpz_is_zero(e + j))
                    continue;

                if (!fmpz_abs_fits_ui(e + j) ||
                    n_add_checked(exp + target[j], exp[target[j]], fmpz_get_ui(e + j)))
                {
                    flint_throw(FLINT_ERROR, "(%s): an exponent of the merged "
                        "polynomial does not fit a ulong\n", __func__);
                }

                if (sign[j] < 0 && fmpz_is_odd(e + j))
                    fmpz_neg(c, c);
            }

            fmpz_mpoly_push_term_fmpz_ui(g, c, exp, ctx);
        }

        fmpz_mpoly_sort_terms(g, ctx);
        fmpz_mpoly_combine_like_terms(g, ctx);
        fmpz_mpoly_swap(res, g, ctx);

        fmpz_mpoly_clear(g, ctx);
        fmpz_clear(c);
        _fmpz_vec_clear(e, n);
        flint_free(ep);
        flint_free(exp);
    }

    qqbar_clear(neg);
    flint_free(target);
    flint_free(sign);
    flint_free(used);
}
