/*
    Copyright (C) 2006, 2007, 2008, 2009, 2010, 2016 William Hart
    Copyright (C) 2009, 2011 Andy Novocin
    Copyright (C) 2010 Sebastian Pancratz
    Copyright (C) 2026 Fredrik Johansson
    Copyright (C) 2026 Xuda Ye
    Copyright (C) 2026 Zhihan Zhang

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#ifndef FMPZ_POLY_FACTOR_H
#define FMPZ_POLY_FACTOR_H

#ifdef FMPZ_POLY_FACTOR_INLINES_C
#define FMPZ_POLY_FACTOR_INLINE
#else
#define FMPZ_POLY_FACTOR_INLINE static inline
#endif

#include "nmod_types.h"
#include "fmpz_types.h"

#ifdef __cplusplus
extern "C" {
#endif

void fmpz_poly_factor_init(fmpz_poly_factor_t fac);

void fmpz_poly_factor_init2(fmpz_poly_factor_t fac, slong alloc);

void fmpz_poly_factor_realloc(fmpz_poly_factor_t fac, slong alloc);

void fmpz_poly_factor_fit_length(fmpz_poly_factor_t fac, slong len);

void fmpz_poly_factor_clear(fmpz_poly_factor_t fac);

void fmpz_poly_factor_set(fmpz_poly_factor_t res,
                                                 const fmpz_poly_factor_t fac);

void fmpz_poly_factor_insert(fmpz_poly_factor_t fac,
                             const fmpz_poly_t p, slong exp);

void fmpz_poly_factor_concat(fmpz_poly_factor_t res,
                             const fmpz_poly_factor_t fac);

void fmpz_poly_factor_print(const fmpz_poly_factor_t fac);

void fmpz_poly_factor_zassenhaus_recombination(
            fmpz_poly_factor_t final_fac, const fmpz_poly_factor_t lifted_fac,
                               const fmpz_poly_t F, const fmpz_t P, slong exp);

void fmpz_poly_factor_squarefree(fmpz_poly_factor_t fac,
                                                          const fmpz_poly_t F);

void fmpz_poly_factor_mignotte(fmpz_t B, const fmpz_poly_t f);

void _fmpz_poly_factor_zassenhaus(fmpz_poly_factor_t final_fac,
              slong exp, const fmpz_poly_t f, slong cutoff, int use_van_hoeij);

void fmpz_poly_factor_zassenhaus(fmpz_poly_factor_t fac,
                                                          const fmpz_poly_t G);

void _fmpz_poly_factor_quadratic(fmpz_poly_factor_t fac,
                                               const fmpz_poly_t f, slong exp);

void _fmpz_poly_factor_cubic(fmpz_poly_factor_t fac,
                                               const fmpz_poly_t f, slong exp);

slong _fmpz_poly_factor_CLD_mat(fmpz_mat_t res, const fmpz_poly_t f,
                             fmpz_poly_factor_t lifted_fac, fmpz_t P, ulong k);

slong _fmpz_poly_factor_CLD_mat_ends(fmpz_mat_t res, const fmpz_poly_t f,
                              fmpz_poly_factor_t lifted_fac, fmpz_t P, ulong k,
                              slong * lo_n_out, slong * hi_n_out);

int fmpz_poly_factor_van_hoeij_check_if_solved(fmpz_mat_t M,
          fmpz_poly_factor_t final_fac, fmpz_poly_factor_t lifted_fac,
                          const fmpz_poly_t f, fmpz_t P, slong exp, fmpz_t lc);

void fmpz_poly_factor_van_hoeij(fmpz_poly_factor_t final_fac,
        const nmod_poly_factor_t fac, const fmpz_poly_t f, slong exp, ulong p);

void fmpz_poly_factor(fmpz_poly_factor_t fac, const fmpz_poly_t G);

/* Irreducibility certificate ************************************************/

int _fmpz_poly_factor_inflation_is_irreducible_capelli(const fmpz_poly_t T, ulong p);
int fmpz_poly_factor_inflation_is_irreducible_capelli(const fmpz_poly_t T, ulong d);

/* Inlines *******************************************************************/

void fmpz_poly_factor_get_fmpz_poly(fmpz_poly_t z, const fmpz_poly_factor_t F, slong i);
void fmpz_poly_factor_get_fmpz(fmpz_t z, const fmpz_poly_factor_t F);

/* zassenhaus ****************************************************************/

void zassenhaus_subset_first(slong * s, slong r, slong m);

int zassenhaus_subset_next(slong * s, slong r);

slong zassenhaus_subset_next_disjoint(slong * s, slong r);

typedef struct {
    slong deg;
    unsigned char * pos_degs;   /* possible degrees: entries are 0 or 1*/
    slong new_length;
    slong new_total;
    slong * new_degs;
    slong alloc;
} zassenhaus_prune_struct;

typedef zassenhaus_prune_struct zassenhaus_prune_t[1];

FMPZ_POLY_FACTOR_INLINE
void zassenhaus_prune_init(zassenhaus_prune_t Z)
{
    Z->deg = 0;
    Z->pos_degs = NULL;
    Z->new_length = 0;
    Z->new_total = 0;
    Z->new_degs = NULL;
    Z->alloc = 0;
}

void zassenhaus_prune_clear(zassenhaus_prune_t Z);

void zassenhaus_prune_set_degree(zassenhaus_prune_t Z, slong d);

FMPZ_POLY_FACTOR_INLINE
void zassenhaus_prune_start_add_factors(zassenhaus_prune_t Z)
{
    Z->new_length = 0;
    Z->new_total = 0;
}

void zassenhaus_prune_add_factor(zassenhaus_prune_t Z,
                                                         slong deg, slong exp);

void zassenhaus_prune_end_add_factors(zassenhaus_prune_t Z);

int zassenhaus_prune_must_be_irreducible(const zassenhaus_prune_t Z);

FMPZ_POLY_FACTOR_INLINE
int zassenhaus_prune_degree_is_possible(const zassenhaus_prune_t Z, slong d)
{
    if (d <= 0)
        return d == 0;

    if (d >= Z->deg)
        return d == Z->deg;

    return Z->pos_degs[d];
}

int _fmpz_poly_factor_choose_prime(nmod_poly_factor_t fac, ulong * p,
                zassenhaus_prune_t Z, const fmpz_poly_t f, slong kfixed);

int _fmpz_poly_factor_squarefree_by_prime(const fmpz_poly_t f);

/* _fmpz_poly_hensel_start_lift in word arithmetic; requires
   p^N < 2^(FLINT_BITS - 2), N >= 2 and at least two local factors */
slong _fmpz_poly_hensel_start_lift_nmod(fmpz_poly_factor_t lifted_fac,
    slong * link, fmpz_poly_t * v, fmpz_poly_t * w, const fmpz_poly_t f,
    const nmod_poly_factor_t local_fac, slong N);

int _fmpz_poly_factor_is_radical_sum(const fmpz_poly_t f);

void _fmpz_poly_factor_van_hoeij_with_lift(fmpz_poly_factor_t final_fac,
         const nmod_poly_factor_t fac, const fmpz_poly_t f, slong exp, ulong p,
         fmpz_poly_factor_struct * lifted_in, slong * link_in,
         fmpz_poly_t * v_in, fmpz_poly_t * w_in, slong prev_in, slong a_in);

slong _fmpz_poly_factor_knapsack_word(slong * cls, const ulong * A,
                const int * W, slong r, slong K, int w, double delta);

slong _fmpz_poly_factor_knapsack_classes(slong * cls, const fmpz_poly_t f,
                const fmpz_poly_struct * g, slong r, const fmpz_t P,
                slong * need_bits);

void _fmpz_poly_factor_lift_recombine(fmpz_poly_factor_t final_fac,
            const nmod_poly_factor_t fac, const fmpz_poly_t f, slong exp,
            ulong p, const zassenhaus_prune_t Z, slong cutoff, int use_van_hoeij);

void fmpz_poly_factor_zassenhaus_recombination_with_prune(
            fmpz_poly_factor_t final_fac, const fmpz_poly_factor_t lifted_fac,
                                const fmpz_poly_t F, const fmpz_t P, slong exp,
                                                   const zassenhaus_prune_t Z);

#ifdef __cplusplus
}
#endif

#endif
