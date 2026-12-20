/*
    Copyright (C) 2014 William Hart

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "ulong_extras.h"
#include "fmpz.h"

int fmpz_is_strong_probabprime(const fmpz_t n, const fmpz_t base)
{
   fmpz_t a, nm1, t, y;
   int res = 0;

   if (fmpz_cmp_ui(n, 1) <= 0)
      return 0;

   /* odd n of two limbs and a nonnegative base: two-limb Montgomery
      arithmetic (with the base reduced mod n, as below; negative bases
      take the generic path, which treats them slightly differently) */
   if (fmpz_size(n) == 2 && fmpz_is_odd(n) && fmpz_sgn(base) >= 0)
   {
      ulong n1, n0, a1, a0;

      fmpz_get_uiui(&n1, &n0, n);

      if (fmpz_cmp(base, n) < 0)
      {
         fmpz_get_uiui(&a1, &a0, base);
      }
      else
      {
         fmpz_init(a);
         fmpz_mod(a, base, n);
         fmpz_get_uiui(&a1, &a0, a);
         fmpz_clear(a);
      }

      return n_ll_is_strong_probabprime(n1, n0, a1, a0);
   }

   fmpz_init(a);
   fmpz_init(t);
   fmpz_init(nm1);

   fmpz_sub_ui(nm1, n, 1);

   if (fmpz_cmp(base, n) >= 0)
      fmpz_mod(a, base, n);
   else
      fmpz_set(a, base);

   if (fmpz_is_one(a) || fmpz_equal(a, nm1) || fmpz_is_zero(a))
      res = 1;
   else
   {
      slong s = 0;

      fmpz_init(y);
      s = fmpz_val2(nm1);

      fmpz_tdiv_q_2exp(t, nm1, s);
      fmpz_powm(y, a, t, n);

      if (fmpz_is_one(y))
         res = 1;
      else
      {
         res = fmpz_equal(y, nm1);
         
         for (s--; s > 0 && !res; s--)
         {
            fmpz_mul(t, y, y);
            fmpz_mod(y, t, n);
            
            res = fmpz_equal(y, nm1);
         }
      }

      fmpz_clear(y);
   }

   fmpz_clear(nm1);
   fmpz_clear(a);
   fmpz_clear(t);

   return res;
}
