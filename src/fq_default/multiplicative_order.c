/*
    Copyright (C) 2026 Jay Christie

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz.h"
#include "fmpz_factor.h"
#include "fq_default.h"

/* The order of x modulo the prime p, as in fq_templates */
static int
_prime_field_multiplicative_order(fmpz * ord, const fmpz_t x, const fmpz_t p)
{
    fmpz_factor_t fac;
    fmpz_t n, m, t;
    slong i, j;
    int is_primitive = 1;

    if (fmpz_is_zero(x))
    {
        if (ord != NULL)
            fmpz_zero(ord);
        return 0;
    }

    fmpz_init(n);
    fmpz_init(m);
    fmpz_init(t);
    fmpz_factor_init(fac);

    fmpz_sub_ui(n, p, 1);
    fmpz_factor(fac, n);

    for (i = 0; i < fac->num; i++)
    {
        for (j = fac->exp[i]; j > 0; j--)
        {
            fmpz_divexact(m, n, fac->p + i);
            fmpz_powm(t, x, m, p);
            if (!fmpz_is_one(t))
                break;
            fmpz_swap(n, m);
            is_primitive = -1;
        }
    }

    if (ord != NULL)
        fmpz_swap(ord, n);

    fmpz_factor_clear(fac);
    fmpz_clear(n);
    fmpz_clear(m);
    fmpz_clear(t);

    return is_primitive;
}

int fq_default_multiplicative_order(fmpz * ord, const fq_default_t op,
                                                    const fq_default_ctx_t ctx)
{
    if (_FQ_DEFAULT_TYPE(ctx) == _FQ_DEFAULT_FQ_ZECH)
    {
        return fq_zech_multiplicative_order(ord, op->fq_zech,
                                                  FQ_DEFAULT_CTX_FQ_ZECH(ctx));
    }
    else if (_FQ_DEFAULT_TYPE(ctx) == _FQ_DEFAULT_FQ_NMOD)
    {
        return fq_nmod_multiplicative_order(ord, op->fq_nmod,
                                                  FQ_DEFAULT_CTX_FQ_NMOD(ctx));
    }
    else if (_FQ_DEFAULT_TYPE(ctx) == _FQ_DEFAULT_NMOD)
    {
        fmpz_t x, p;
        int res;

        fmpz_init_set_ui(x, op->nmod);
        fmpz_init_set_ui(p, FQ_DEFAULT_CTX_NMOD(ctx).n);
        res = _prime_field_multiplicative_order(ord, x, p);
        fmpz_clear(x);
        fmpz_clear(p);

        return res;
    }
    else if (_FQ_DEFAULT_TYPE(ctx) == _FQ_DEFAULT_FMPZ_MOD)
    {
        return _prime_field_multiplicative_order(ord, op->fmpz_mod,
                          fmpz_mod_ctx_modulus(FQ_DEFAULT_CTX_FMPZ_MOD(ctx)));
    }
    else
    {
        return fq_multiplicative_order(ord, op->fq, FQ_DEFAULT_CTX_FQ(ctx));
    }
}
