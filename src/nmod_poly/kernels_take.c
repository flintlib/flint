/*
    Copyright (C) 2026 Vincent Neiger

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "nmod.h"
#include "nmod_poly.h"
#include "impl.h"

/* see impl.h */
int
_nmod_poly_kernels_take(slong len1, slong len2, slong m, int kind,
                        nmod_t mod)
{
    slong bits = NMOD_BITS(mod);
    slong s = (kind == _NMOD_POLY_KIND_MID) ? FLINT_MIN(len2, m) : len2;
    int d;

    if (!_NMOD_POLY_HAVE_KERNELS
            || (s < _NMOD_POLY_DISPATCH_MIN_LEN(bits)
                && !_nmod_poly_karatsuba_from_8(s, m, kind, bits)))
        return 0;

    d = _nmod_poly_dispatch(len1, len2, m, kind, bits);
    if (d == _NMOD_POLY_DISPATCH_BY_N)
        d = _nmod_poly_dispatch_n(len1, len2, m, kind, mod);

    return d == _NMOD_POLY_DISPATCH_IFMA || d == _NMOD_POLY_DISPATCH_KARATSUBA;
}
