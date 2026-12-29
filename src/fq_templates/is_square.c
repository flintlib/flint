/*
    Copyright (C) 2020 William Hart
    Copyright (C) 2024 Albin Ahlbäck

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#ifdef T

#include "templates.h"

int TEMPLATE(T, is_square)(const TEMPLATE(T, t) op,
                                      const TEMPLATE(T, ctx_t) ctx)
{
    fmpz_t norm;
    int is_square;

#if defined(FQ_NMOD_H) || defined(FQ_ZECH_H)
    if (TEMPLATE(T, is_zero)(op, ctx) || TEMPLATE(T, is_one)(op, ctx) ||
		              TEMPLATE(T, ctx_prime)(ctx) == 2)
#else
    if (TEMPLATE(T, is_zero)(op, ctx) || TEMPLATE(T, is_one)(op, ctx) ||
		              fmpz_cmp_ui(TEMPLATE(T, ctx_prime)(ctx), 2) == 0)
#endif
    {
        return 1;
    }

    /* a^((q-1)/2) = N(a)^((p-1)/2) */
    fmpz_init(norm);

    TEMPLATE(T, norm)(norm, op, ctx);
#if defined(FQ_NMOD_H) || defined(FQ_ZECH_H)
    is_square = n_jacobi_unsigned(fmpz_get_ui(norm),
                                      TEMPLATE(T, ctx_prime)(ctx)) == 1;
#else
    is_square = fmpz_jacobi(norm, TEMPLATE(T, ctx_prime)(ctx)) == 1;
#endif

    fmpz_clear(norm);

    return is_square;
}

#endif
