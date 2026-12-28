/*
    Copyright (C) 2011, 2016 William Hart
    Copyright (C) 2011 Andy Novocin
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <math.h>
#include "fmpz.h"
#include "fmpz_mat.h"
#include "fmpz_poly.h"
#include "fmpz_poly_factor.h"

slong _fmpz_poly_factor_CLD_mat_ends(fmpz_mat_t res, const fmpz_poly_t f,
                              fmpz_poly_factor_t lifted_fac, fmpz_t P, ulong k,
                              slong * lo_n_out, slong * hi_n_out)
{
   /*
      The product of the lifted factors g is equal to f modulo P. Here P = p^a.
      We will compute the top k and bottom k coefficients of each logarithmic
      derivative fg'/g. The results are stored in res, along with an extra
      row for the CLD bounds for that column. The matrix res is required to be
      initialised to be of size (r + 1, 2k).
   */

   ulong i, lo_n, hi_n;
   slong bound;
   slong zeroes, r = lifted_fac->num;
   slong bit_r = FLINT_MAX(r, 20);
   fmpz_poly_t gd, gcld, temp;
   fmpz_poly_t trunc_f, trunc_fac; /* don't initialise trunc_f, trunc_fac */
   fmpz_t t;

   /*
      Compute the CLD bounds lazily from both ends and stop at the first
      index whose bound is too large for the current precision; only these
      prefixes are used, so computing further bounds is wasted work (each
      bound costs O(len(f))).
   */
   fmpz_init(t);
   /* log_2(p^a / 2^{1.5r}); computed signed, since at low precision it
      is negative (no column is usable), which an unsigned type would turn
      into a huge bound accepting every column */
   bound = (slong) fmpz_bits(P) - bit_r - bit_r/2;
   for (lo_n = 0; lo_n < k; lo_n++)
   {
      fmpz_poly_CLD_bound(fmpz_mat_entry(res, r, lo_n), f, lo_n);
      fmpz_mul_ui(t, fmpz_mat_entry(res, r, lo_n), (slong) sqrt(f->length));
      if (bound <= 0 || (slong) fmpz_bits(t) > bound)
         break;
   }
   for (hi_n = 0; hi_n < k; hi_n++)
   {
      fmpz_poly_CLD_bound(fmpz_mat_entry(res, r, 2*k - hi_n - 1), f, f->length - hi_n - 2);
      fmpz_mul_ui(t, fmpz_mat_entry(res, r, 2*k - hi_n - 1), (slong) sqrt(f->length));
      if (bound <= 0 || (slong) fmpz_bits(t) > bound)
         break;
   }
   fmpz_clear(t);

   if (lo_n_out != NULL)
      *lo_n_out = lo_n;
   if (hi_n_out != NULL)
      *hi_n_out = hi_n;

   /* now insert data into matrix */

   fmpz_poly_init(gd);
   fmpz_poly_init(gcld);
   /* do not initialise trunc_f */
   /* do not initialise trunc_fac */

   if (lo_n > 0)
   {
      for (i = 0; (slong) i < r; i++)
      {
         zeroes = 0;
         while (fmpz_is_zero(lifted_fac->p[i].coeffs + zeroes))
            zeroes++;

         fmpz_poly_attach_truncate(trunc_fac, lifted_fac->p + i, lo_n + zeroes + 1);
         fmpz_poly_derivative(gd, trunc_fac);
         fmpz_poly_mullow(gcld, f, gd, lo_n + zeroes);
         fmpz_poly_divlow_smodp(fmpz_mat_entry(res, i, 0), gcld, trunc_fac, P, lo_n);
      }
   }

   if (hi_n > 0)
   {
      fmpz_poly_init(temp);

      fmpz_poly_attach_shift(trunc_f, f, f->length - hi_n);

      for (i = 0; (slong) i < r; i++)
      {
         slong len = lifted_fac->p[i].length - hi_n - 1;

         if (len < 0)
         {
            fmpz_poly_shift_left(temp, lifted_fac->p + i, -len);
            fmpz_poly_derivative(gd, temp);
            fmpz_poly_mulhigh_n(gcld, trunc_f, gd, hi_n);
            fmpz_poly_divhigh_smodp(fmpz_mat_entry(res, i, lo_n), gcld, temp, P, hi_n);
         } else
         {
            fmpz_poly_attach_shift(trunc_fac, lifted_fac->p + i, len);
            fmpz_poly_derivative(gd, trunc_fac);
            fmpz_poly_mulhigh_n(gcld, trunc_f, gd, hi_n);
            fmpz_poly_divhigh_smodp(fmpz_mat_entry(res, i, lo_n), gcld, trunc_fac, P, hi_n);
         }
      }

      fmpz_poly_clear(temp);
   }

   if (hi_n > 0)
   {
      /* move bounds into correct columns */
      for (i = 0; i < hi_n; i++)
         fmpz_set(fmpz_mat_entry(res, r, lo_n + i), fmpz_mat_entry(res, r, 2*k - hi_n + i));
   }

   /* do not clear trunc_fac */
   /* do not clear trunc_f */
   fmpz_poly_clear(gd);
   fmpz_poly_clear(gcld);

   return lo_n + hi_n;
}

slong _fmpz_poly_factor_CLD_mat(fmpz_mat_t res, const fmpz_poly_t f,
                              fmpz_poly_factor_t lifted_fac, fmpz_t P, ulong k)
{
   return _fmpz_poly_factor_CLD_mat_ends(res, f, lifted_fac, P, k, NULL, NULL);
}
