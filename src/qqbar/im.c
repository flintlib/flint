/*
    Copyright (C) 2020 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "qqbar.h"
#include "impl.h"

void
qqbar_im(qqbar_t res, const qqbar_t x)
{
    if (qqbar_sgn_im(x) == 0)
    {
        qqbar_zero(res);
    }
    else if (arb_is_exact(acb_imagref(QQBAR_ENCLOSURE(x))))
    {
        /* an exact part of an enclosure is the part of the number */
        _qqbar_from_exact_part(res, acb_imagref(QQBAR_ENCLOSURE(x)), 0);
    }
    else
    {
        qqbar_t t;
        acb_t z;
        int found = 0;

        qqbar_init(t);
        acb_init(z);

        if (qqbar_sgn_re(x) == 0)
        {
            qqbar_i(t);
            qqbar_mul(res, x, t);
            qqbar_neg(res, res);
        }
        else
        {
            /*
                The detection of a dyadic imaginary part is an exact
                subtraction of a dyadic, of degree at most twice the degree
                of x, where the conjugate operation works in degrees up to
                the square. The working precision is the gate plus 30 bits:
                a candidate that is not the imaginary part then needs 30
                trailing zero bits to reach the exact test.
            */
            slong wp = QQBAR_DEFAULT_PREC / 2 + 30;

            acb_set(z, QQBAR_ENCLOSURE(x));
            _qqbar_enclosure_raw(z, QQBAR_POLY(x), z, wp);
            _qqbar_enclosure_detect_dyadic(acb_imagref(z), x, wp,
                QQBAR_DEFAULT_PREC / 2, 1);
            found = arb_is_exact(acb_imagref(z));

            if (found)
            {
                _qqbar_from_exact_part(res, acb_imagref(z), 0);
            }
            else
            {
                /* (read before res is written: res may be aliased with x) */
                int sgn_im = qqbar_sgn_im(x);

                /* im(x) = (x - conj(x)) / (2i) */
                qqbar_conj(t, x);

                if (qqbar_degree(x) >= 9 && _qqbar_binary_op_structured(res, x, t, 6))
                {
                    /* conj(x) is in Q(x); we have computed im(x)^2 */
                    qqbar_sqrt(res, res);
                    if (sgn_im < 0)
                        qqbar_neg(res, res);
                }
                else
                {
                    _qqbar_conjugate_pair_op(res, x, t, 5);
                }
            }
        }

        arb_zero(acb_imagref(QQBAR_ENCLOSURE(res)));
        acb_clear(z);
        qqbar_clear(t);
    }
}
