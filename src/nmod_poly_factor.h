/*
    Copyright (C) 2007, David Howden
    Copyright (C) 2010, 2011 William Hart
    Copyright (C) 2011 Sebastian Pancratz
    Copyright (C) 2011, 2026 Fredrik Johansson
    Copyright (C) 2015 Tommy Hofmann

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#ifndef NMOD_POLY_FACTOR_H
#define NMOD_POLY_FACTOR_H

#ifdef NMOD_POLY_FACTOR_INLINES_C
#define NMOD_POLY_FACTOR_INLINE
#else
#define NMOD_POLY_FACTOR_INLINE static inline
#endif

#include "limb_types.h"
#include "nmod_types.h"

#ifdef __cplusplus
extern "C" {
#endif


/* Factoring  ****************************************************************/

void nmod_poly_factor_init(nmod_poly_factor_t fac);

void nmod_poly_factor_clear(nmod_poly_factor_t fac);

void nmod_poly_factor_realloc(nmod_poly_factor_t fac, slong alloc);

void nmod_poly_factor_fit_length(nmod_poly_factor_t fac, slong len);

void nmod_poly_factor_set(nmod_poly_factor_t res, const nmod_poly_factor_t fac);

NMOD_POLY_FACTOR_INLINE
void nmod_poly_factor_swap(nmod_poly_factor_t a, nmod_poly_factor_t b)
{
    nmod_poly_factor_struct t = *a;
    *a = *b;
    *b = t;
}

void nmod_poly_factor_get_poly(nmod_poly_t a, const nmod_poly_factor_t b, slong i);

void nmod_poly_factor_insert(nmod_poly_factor_t fac,
                             const nmod_poly_t poly, slong exp);

void nmod_poly_factor_print(const nmod_poly_factor_t fac);

void nmod_poly_factor_print_pretty(const nmod_poly_factor_t fac,
                                                              const char *var);

void nmod_poly_factor_concat(nmod_poly_factor_t res,
                        const nmod_poly_factor_t fac);

void nmod_poly_factor_pow(nmod_poly_factor_t fac, slong exp);

void nmod_poly_factor_equal_deg(nmod_poly_factor_t factors,
                                const nmod_poly_t pol, slong d);


void nmod_poly_factor_distinct_deg(nmod_poly_factor_t res,
                                   const nmod_poly_t poly, slong * const *degs);

void nmod_poly_factor_distinct_deg_threaded(nmod_poly_factor_t res,
                                  const nmod_poly_t poly, slong * const *degs);

int nmod_poly_is_irreducible(const nmod_poly_t f);

int nmod_poly_is_irreducible_rabin(const nmod_poly_t f);

int nmod_poly_is_irreducible_ddf(const nmod_poly_t f);

int _nmod_poly_is_squarefree(nn_srcptr f, slong len, nmod_t mod);

int nmod_poly_is_squarefree(const nmod_poly_t f);

void nmod_poly_factor_cantor_zassenhaus(nmod_poly_factor_t res,
    const nmod_poly_t f);

void nmod_poly_factor_berlekamp(nmod_poly_factor_t factors,
    const nmod_poly_t f);

void nmod_poly_factor_kaltofen_shoup(nmod_poly_factor_t res,
                                     const nmod_poly_t poly);

void nmod_poly_factor_squarefree(nmod_poly_factor_t res, const nmod_poly_t f);

/* Berlekamp with a byte matrix for p <= 127 (f monic squarefree); the
   matrix products are about twice as fast for p <= 13 */
#define NMOD_POLY_FACTOR_BERLEKAMP_U8_MAX_P 13
#define NMOD_POLY_FACTOR_BERLEKAMP_U8_WIDE_MAX_P 127

slong _nmod_poly_factor_berlekamp_u8(nmod_poly_factor_t res,
    const nmod_poly_t f, flint_rand_t state);

/* as nmod_poly_factor_distinct_deg (entry i of res is the product of the
   factors of degree (*degs)[i]); factors of degree above a small bound are
   separated completely. Returns the number of irreducible factors. */
slong _nmod_poly_factor_berlekamp_u8_ddf(nmod_poly_factor_t res,
    slong ** degs, const nmod_poly_t f, flint_rand_t state);

/* whether _nmod_poly_factor_berlekamp_u8 is expected to beat the
   distinct-degree factorisation for degree n modulo p; measured with
   native, AVX2-only and baseline x86-64 builds. The upper limits also bound
   the memory, about n^2 (1 - 1/p) bytes. */
FLINT_FORCE_INLINE int
_nmod_poly_factor_berlekamp_u8_is_fast(ulong p, slong n)
{
    if (p == 2)
        return n >= 24 && n <= 32768;
    if (p == 3)
        return n >= 48 && n <= 16384;
    if (p <= 7)
        return n >= 96 && n <= 8192;
    if (p <= NMOD_POLY_FACTOR_BERLEKAMP_U8_MAX_P)
        return n >= 128 && n <= 8192;
    if (p <= NMOD_POLY_FACTOR_BERLEKAMP_U8_WIDE_MAX_P)
        return n >= 448 && n <= 2560;
    return 0;
}

/* whether f (squarefree, degree >= 2, p <= 13) is irreducible, by the rank
   of the compressed byte Berlekamp matrix */
int _nmod_poly_is_irreducible_berlekamp_u8(const nmod_poly_t f);

/* byte arithmetic for p <= 127 (f monic squarefree unless stated):
   squarefree test (any f), distinct-degree factorisation (complete, or
   of the factors of degree <= kmax with the cofactor dropped), and
   equal-degree factorisation of a product of factors of degree d */
int _nmod_poly_is_squarefree_u8_small(const nmod_poly_t f);
void _nmod_poly_factor_distinct_deg_u8_small(nmod_poly_factor_t res,
    slong * const * degs, const nmod_poly_t f);
void _nmod_poly_factor_distinct_deg_u8_partial(nmod_poly_factor_t res,
    slong * const * degs, const nmod_poly_t f, slong kmax);
void _nmod_poly_factor_equal_deg_u8_small(nmod_poly_factor_t res,
    const nmod_poly_t g, slong d, flint_rand_t state);

/* whether nmod_poly_is_irreducible uses it (after cheap filters) in place
   of Rabin's test; measured on x86-64 */
FLINT_FORCE_INLINE int
_nmod_poly_is_irreducible_berlekamp_u8_is_fast(ulong p, slong n)
{
    if (p == 2)
        return n >= 8 && n <= 8192;
    if (p == 3)
        return n >= 24 && n <= 4096;
    if (p <= 7)
        return n >= 32 && n <= 2048;
    if (p <= NMOD_POLY_FACTOR_BERLEKAMP_U8_MAX_P)
        return n >= 96 && n <= 1536;
    return 0;
}

ulong nmod_poly_factor_with_berlekamp(nmod_poly_factor_t result,
    const nmod_poly_t input);

ulong nmod_poly_factor_with_cantor_zassenhaus(nmod_poly_factor_t result,
    const nmod_poly_t input);

ulong nmod_poly_factor_with_kaltofen_shoup(nmod_poly_factor_t result,
    const nmod_poly_t input);

ulong nmod_poly_factor(nmod_poly_factor_t result,
    const nmod_poly_t input);


/* Roots *********************************************************************/

void nmod_poly_roots(nmod_poly_factor_t r,
                                   const nmod_poly_t f, int with_multiplicity);

int nmod_poly_roots_factored(nmod_poly_factor_t r,
             const nmod_poly_t f, int with_multiplicity, const n_factor_t * n);

/* Declare dead functions ****************************************************/

#define nmod_poly_factor_get_nmod_poly _Pragma("GCC error \"'nmod_poly_factor_get_nmod_poly' is deprecated. Use 'nmod_poly_factor_get_poly' instead.\"")

#ifdef __cplusplus
}
#endif

#endif
