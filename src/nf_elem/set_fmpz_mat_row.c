/*
    Copyright (C) 2010 Sebastian Pancratz
    Copyright (C) 2011 Fredrik Johansson
    Copyright (C) 2014 William Hart
    Copyright (C) 2015 Claus Fieker

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "fmpz_mat.h"
#include "nf_elem.h"
#include "fmpq_poly.h"

void nf_elem_set_fmpz_mat_row(nf_elem_t b, const fmpz_mat_t M,
                                      const slong i, fmpz_t den, const nf_t nf)
{
   if (nf->flag & NF_LINEAR)
   {
      fmpz_set(LNF_ELEM_NUMREF(b), fmpz_mat_entry(M, i, 0));
      fmpz_set(LNF_ELEM_DENREF(b), den);
      _fmpq_canonicalise(LNF_ELEM_NUMREF(b), LNF_ELEM_DENREF(b));
   } else if (nf->flag & NF_QUADRATIC)
   {
      fmpz * const bnum = QNF_ELEM_NUMREF(b);

      fmpz_set(bnum, fmpz_mat_entry(M, i, 0));
      fmpz_set(bnum + 1, fmpz_mat_entry(M, i, 1));
      fmpz_set(QNF_ELEM_DENREF(b), den);

      _fmpq_poly_canonicalise(bnum, QNF_ELEM_DENREF(b), 2);
   } else
   {
      slong j;
      for (j = nf->pol->length - 2; j >= 0; j--)
         if (!fmpz_is_zero(fmpz_mat_entry(M, i, j)))
            break;
      /* set the numerator coefficients directly: fmpq_poly_set_coeff_fmpz
         would multiply them by the old denominator of b */
      fmpq_poly_fit_length(NF_ELEM(b), j + 1);
      _fmpq_poly_set_length(NF_ELEM(b), j + 1);
      for (; j >= 0; j--)
         fmpz_set(NF_ELEM_NUMREF(b) + j, fmpz_mat_entry(M, i, j));
      fmpz_set(NF_ELEM_DENREF(b), den);
      fmpq_poly_canonicalise(NF_ELEM(b));
   }
}
