/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#ifndef TCA_H
#define TCA_H

/*
    tca: exact real and complex numbers by tower arithmetic, that is,
    as elements of towers of field extensions of Q (gr_tower.h), built
    on a common ground field and evaluated dynamically. A tca field is
    the complex field of the numbers the towers can represent, or its
    real or algebraic subfield, or a view of one. Elements carry a
    pointer to a shared tower which is created and extended on demand,
    and their data is converted and reduced lazily; the zero test is
    complete for algebraic numbers and, by Schanuel's theorem, for
    exp-log numbers. This is the current implementation of tower
    arithmetic; Calcium (ca.h) is the legacy implementation.
*/

#include "fmpq_poly.h"
#include "fmpz_mpoly_q.h"
#include "dirichlet.h"
#include "gr_tower.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
    Elements of the tca fields. The fields may be read (they are
    documented with the module) but not written. An element refers to
    a tower shared with other elements, which may change after the
    element was computed; the operations do not write to their operands
    (an operand whose tower changed is converted into temporary storage
    by each operation that reads it), so that an element is changed
    only by the operations of which it is the result. The accessor
    tca_get_data is the exception: it brings the element it is given up
    to date in place. The layout may change between versions of FLINT.
*/
#define TCA_REPR_FLAT 0       /* elem.flat: fmpz_mpoly_q in the polynomial context elem.flat.mctx */
#define TCA_REPR_RATIONAL 1   /* elem.q: a rational number (element of the trivial tower) */
#define TCA_REPR_DENSE 2      /* elem.dense: a polynomial in the first generator of the tower */
#define TCA_REPR_FACTORED 3   /* elem.factored: fmpz_mpoly_q_factored (a factored denominator) in elem.factored.mctx */

struct _gr_tower_dense_field_struct;

typedef struct
{
    gr_tower_flat_struct * F;       /* the tower (via F->T) and its flat machinery */
    slong level;                    /* prefix length, valid for structure_version of the tower */
    ulong structure_version;
    ulong reduced_version;          /* ideal version of F for which data is known to be reduced (0: unknown) */
    slong shallow;                  /* the data may be shared with another element (internal) */
    slong repr;                     /* TCA_REPR_* */
#ifdef CA_UNION_DEBUG
    struct
#else
    union
#endif
    {
        fmpq q;                                    /* RATIONAL */
        struct
        {
            fmpz_mpoly_q_struct data;
            fmpz_mpoly_ctx_struct * mctx;          /* context in which data is stored */
        }
        flat;                                      /* FLAT */
        struct
        {
            fmpq_poly_struct poly;                 /* canonical, of length < the degree of the field */
            const struct _gr_tower_dense_field_struct * nf;   /* the field: generator and modulus (internal) */
        }
        dense;                                     /* DENSE */
        struct
        {
            fmpz_mpoly_q_factored_struct data;
            fmpz_mpoly_ctx_struct * mctx;          /* context in which data is stored */
        }
        factored;                                  /* FACTORED */
    }
    elem;
}
tca_struct;

typedef tca_struct tca_t[1];

/* element printing (the GR_TOWER_PRINT_* flags of gr_tower.h) */
void tca_ctx_set_print(gr_ctx_t ctx, int flags, slong digits);

/* choice of generators in tca fields (tca_ctx_set_gen_flags):
   by default, the square root of a negative rational number -A B^2 (A
   squarefree) is B sqrt(-A) with sqrt(-A) a single generator (a root of
   x^2 + A; sqrt(-1) = i and sqrt(-3) = 2 zeta_3 + 1 are roots of unity);
   with GR_TOWER_GENS_SPLIT_IMAGINARY it is i B sqrt(A), with sqrt(A) the
   product of the roots of the primes dividing A. Roots of unity of
   composite orders are products of roots of prime power orders, and
   square roots of positive rationals products of square roots of primes,
   unless GR_TOWER_GENS_COMPOSITE_ROOTS (zeta_N as one generator, a root
   of Phi_N, of the least common multiple of the orders requested, as in
   Calcium) or GR_TOWER_GENS_COMPOSITE_RADICALS (sqrt(A) with A the
   squarefree part as one generator) is set */
#define GR_TOWER_GENS_SPLIT_IMAGINARY 1
#define GR_TOWER_GENS_COMPOSITE_ROOTS 2
#define GR_TOWER_GENS_COMPOSITE_RADICALS 4
#define GR_TOWER_COMPOSITE_ROOTS_DEGREE 128   /* the cyclotomic degree limit set by GR_TOWER_GENS_COMPOSITE_ROOTS when none is set */
void tca_ctx_set_gen_flags(gr_ctx_t ctx, int flags);
/* tuning options (GR_TOWER_OPT_*) of a tca field, shared by its towers
   and read whenever they apply (a change takes effect at once, also for
   existing elements); GR_DOMAIN for a value out of range */
int tca_ctx_set_option(gr_ctx_t ctx, slong option, slong value);
slong tca_ctx_get_option(gr_ctx_t ctx, slong option);
int tca_ctx_gen_flags(gr_ctx_t ctx);
int tca_ctx_print_flags(gr_ctx_t ctx);
int tca_ctx_field_flags(gr_ctx_t ctx);

/* tca field of algebraic and transcendental numbers over the base field
   (the rational numbers): elements
   carry a pointer to a shared tower, created and extended on demand.
   flags: TCA_REAL, TCA_ALGEBRAIC (subfields), and
   TCA_UNLIMITED: no operation fails because a precision,
   degree or number of tries was exhausted -- an operation which would
   fail for that reason is repeated with all such effort limits doubled
   (the tuning options are their starting values), so that it may take
   arbitrarily long, and does not terminate when no method decides it
   (an unknown identity between transcendental constants). */
void gr_ctx_init_tca(gr_ctx_t ctx, gr_ctx_t base, int flags);
/* A view of the tca context parent sharing its towers and elements,
   restricted to a subfield (TCA_REAL, TCA_ALGEBRAIC
   added to the restrictions of parent); parent may be cleared first. */
void gr_ctx_init_tca_view(gr_ctx_t ctx, gr_ctx_t parent, int field_flags);
int tca_ctx_same_state(gr_ctx_t ctx1, gr_ctx_t ctx2);

/* The methods of the gr interface of the tca fields, callable directly
   (the element functions of gr.h dispatch to them). Rational elements,
   and dense elements of the same field, take lock-free paths; other
   operations hold the context's lock. */
void tca_init(tca_t x, gr_ctx_t ctx);
void tca_clear(tca_t x, gr_ctx_t ctx);
void tca_swap(tca_t x, tca_t y, gr_ctx_t ctx);
void tca_set_shallow(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_randtest(tca_t res, flint_rand_t state, gr_ctx_t ctx);
int tca_write(gr_stream_t out, const tca_t x, gr_ctx_t ctx);
int tca_set_str(tca_t res, const char * s, gr_ctx_t ctx);
#ifdef FEXPR_H
int tca_get_fexpr(fexpr_t res, const tca_t x, gr_ctx_t ctx);
#endif
int tca_zero(tca_t res, gr_ctx_t ctx);
int tca_one(tca_t res, gr_ctx_t ctx);
int tca_pi(tca_t res, gr_ctx_t ctx);
int tca_i(tca_t res, gr_ctx_t ctx);
int tca_gens(gr_vec_t vec, gr_ctx_t ctx);
int tca_set(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_set_si(tca_t res, slong c, gr_ctx_t ctx);
int tca_set_ui(tca_t res, ulong c, gr_ctx_t ctx);
int tca_set_fmpz(tca_t res, const fmpz_t c, gr_ctx_t ctx);
int tca_set_fmpq(tca_t res, const fmpq_t c, gr_ctx_t ctx);
int tca_set_other(tca_t res, gr_srcptr x, gr_ctx_t x_ctx, gr_ctx_t ctx);
int tca_get_si(slong * res, const tca_t x, gr_ctx_t ctx);
int tca_get_ui(ulong * res, const tca_t x, gr_ctx_t ctx);
int tca_get_fmpz(fmpz_t res, const tca_t x, gr_ctx_t ctx);
int tca_get_fmpq(fmpq_t res, const tca_t x, gr_ctx_t ctx);
truth_t tca_is_zero(const tca_t x, gr_ctx_t ctx);
truth_t tca_is_one(const tca_t x, gr_ctx_t ctx);
truth_t tca_equal(const tca_t x, const tca_t y, gr_ctx_t ctx);
int tca_neg(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_add(tca_t res, const tca_t x, const tca_t y, gr_ctx_t ctx);
int tca_sub(tca_t res, const tca_t x, const tca_t y, gr_ctx_t ctx);
int tca_mul(tca_t res, const tca_t x, const tca_t y, gr_ctx_t ctx);
int tca_div(tca_t res, const tca_t x, const tca_t y, gr_ctx_t ctx);
int tca_inv(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_add_si(tca_t res, const tca_t x, slong c, gr_ctx_t ctx);
int tca_add_ui(tca_t res, const tca_t x, ulong c, gr_ctx_t ctx);
int tca_add_fmpz(tca_t res, const tca_t x, const fmpz_t c, gr_ctx_t ctx);
int tca_add_fmpq(tca_t res, const tca_t x, const fmpq_t c, gr_ctx_t ctx);
int tca_sub_si(tca_t res, const tca_t x, slong c, gr_ctx_t ctx);
int tca_sub_ui(tca_t res, const tca_t x, ulong c, gr_ctx_t ctx);
int tca_sub_fmpz(tca_t res, const tca_t x, const fmpz_t c, gr_ctx_t ctx);
int tca_sub_fmpq(tca_t res, const tca_t x, const fmpq_t c, gr_ctx_t ctx);
int tca_mul_si(tca_t res, const tca_t x, slong c, gr_ctx_t ctx);
int tca_mul_ui(tca_t res, const tca_t x, ulong c, gr_ctx_t ctx);
int tca_mul_fmpz(tca_t res, const tca_t x, const fmpz_t c, gr_ctx_t ctx);
int tca_mul_fmpq(tca_t res, const tca_t x, const fmpq_t c, gr_ctx_t ctx);
int tca_div_si(tca_t res, const tca_t x, slong c, gr_ctx_t ctx);
int tca_div_ui(tca_t res, const tca_t x, ulong c, gr_ctx_t ctx);
int tca_div_fmpz(tca_t res, const tca_t x, const fmpz_t c, gr_ctx_t ctx);
int tca_div_fmpq(tca_t res, const tca_t x, const fmpq_t c, gr_ctx_t ctx);
int tca_pow(tca_t res, const tca_t x, const tca_t y, gr_ctx_t ctx);
int tca_sqrt(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_abs(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_conj(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_exp(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_log(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_poly_mullow(tca_struct * res, const tca_struct * p1, slong len1, const tca_struct * p2, slong len2, slong n, gr_ctx_t ctx);
int tca_poly_roots(gr_vec_t roots, fmpz_vec_t mult, const gr_poly_t poly, int flags, gr_ctx_t ctx);
int tca_poly_factor(gr_poly_t c, gr_vec_t fac, fmpz_vec_t mult, const gr_poly_t poly, int flags, gr_ctx_t ctx);
int tca_mat_mul(gr_mat_t C, const gr_mat_t A, const gr_mat_t B, gr_ctx_t ctx);
int tca_mat_det(tca_t res, const gr_mat_t A, gr_ctx_t ctx);
int tca_mat_nonsingular_solve(gr_mat_t X, const gr_mat_t A, const gr_mat_t B, gr_ctx_t ctx);

int tca_get_qqbar(qqbar_t res, const tca_t x, gr_ctx_t ctx);

/* Elementary functions of the tca field, through exp, log and sqrt;
   inverse functions are checked against the principal branch
   numerically (GR_UNABLE on the branch cuts). Rounding and comparisons
   apply to real elements (GR_DOMAIN otherwise). */
int tca_sin(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_cos(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_tan(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_sinh(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_cosh(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_tanh(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_asin(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_acos(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_atan(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_asinh(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_acosh(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_atanh(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_re(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_im(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_arg(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_sgn(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_csgn(tca_t res, const tca_t x, gr_ctx_t ctx);
truth_t tca_is_real(const tca_t x, gr_ctx_t ctx);
int tca_cmp(int * res, const tca_t x, const tca_t y, gr_ctx_t ctx);
int tca_cmpabs(int * res, const tca_t x, const tca_t y, gr_ctx_t ctx);
int tca_sgn_re(int * res, const tca_t x, gr_ctx_t ctx);
int tca_sgn_im(int * res, const tca_t x, gr_ctx_t ctx);
int tca_cmp_re(int * res, const tca_t x, const tca_t y, gr_ctx_t ctx);
int tca_cmp_im(int * res, const tca_t x, const tca_t y, gr_ctx_t ctx);
int tca_cmpabs_re(int * res, const tca_t x, const tca_t y, gr_ctx_t ctx);
int tca_cmpabs_im(int * res, const tca_t x, const tca_t y, gr_ctx_t ctx);
int tca_floor(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_ceil(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_trunc(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_nint(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_get_d(double * res, const tca_t x, gr_ctx_t ctx);
int tca_root_ui(tca_t res, const tca_t x, ulong n, gr_ctx_t ctx);
int tca_get_acb(acb_t res, const tca_t x, slong prec, gr_ctx_t ctx);

/* Special functions of the tca field (see special.c): values at
   canonical arguments become generators, the functional equations and
   special values being applied first. */
int tca_gamma(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_rgamma(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_lgamma(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_dirichlet_l(tca_t res, const dirichlet_group_t G, const dirichlet_char_t chi, const tca_t s, gr_ctx_t ctx);
int tca_lerch_phi(tca_t res, const tca_t z, const tca_t s, const tca_t a, gr_ctx_t ctx);
int tca_beta(tca_t res, const tca_t x, const tca_t y, gr_ctx_t ctx);
int tca_digamma(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_polygamma(tca_t res, const tca_t s, const tca_t x, gr_ctx_t ctx);
int tca_erf(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_erfc(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_erfi(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_lambertw(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_lambertw_fmpz(tca_t res, const tca_t x, const fmpz_t k, gr_ctx_t ctx);
int tca_zeta(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_hurwitz_zeta(tca_t res, const tca_t s, const tca_t a, gr_ctx_t ctx);
int tca_polylog(tca_t res, const tca_t s, const tca_t x, gr_ctx_t ctx);
int tca_dilog(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_elliptic_k(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_modular_lambda(tca_t res, const tca_t tau, gr_ctx_t ctx);
int tca_modular_j(tca_t res, const tca_t tau, gr_ctx_t ctx);
int tca_modular_delta(tca_t res, const tca_t tau, gr_ctx_t ctx);
int tca_dedekind_eta(tca_t res, const tca_t tau, gr_ctx_t ctx);
int tca_eisenstein_e(tca_t res, ulong k, const tca_t tau, gr_ctx_t ctx);
int tca_eisenstein_g(tca_t res, ulong k, const tca_t tau, gr_ctx_t ctx);
int tca_jacobi_theta(tca_t res1, tca_t res2, tca_t res3, tca_t res4, const tca_t z, const tca_t tau, gr_ctx_t ctx);
int tca_jacobi_theta_1(tca_t res, const tca_t z, const tca_t tau, gr_ctx_t ctx);
int tca_jacobi_theta_2(tca_t res, const tca_t z, const tca_t tau, gr_ctx_t ctx);
int tca_jacobi_theta_3(tca_t res, const tca_t z, const tca_t tau, gr_ctx_t ctx);
int tca_jacobi_theta_4(tca_t res, const tca_t z, const tca_t tau, gr_ctx_t ctx);
int tca_weierstrass_p(tca_t res, const tca_t z, const tca_t tau, gr_ctx_t ctx);
int tca_weierstrass_p_prime(tca_t res, const tca_t z, const tca_t tau, gr_ctx_t ctx);
int tca_weierstrass_sigma(tca_t res, const tca_t z, const tca_t tau, gr_ctx_t ctx);
int tca_elliptic_roots(tca_t e1, tca_t e2, tca_t e3, const tca_t tau, gr_ctx_t ctx);
int tca_elliptic_invariants(tca_t g2, tca_t g3, const tca_t tau, gr_ctx_t ctx);

/* the table of hypergeometric identities (for the tests) */
slong _gr_tower_hypgeom_table_length(void);
const char * _gr_tower_hypgeom_table_entry(slong i);
int _gr_tower_hypgeom_table_shape(slong * p, slong * q, int * used, int * zfree, fmpq_t z0, slong i);
int _gr_tower_hypgeom_table_eval(gr_ptr params, int * cond, gr_ptr value, slong i, gr_srcptr * vals, gr_ctx_t ctx);
int tca_hypgeom_pfq_vec(tca_t res, const tca_struct * a, slong p, const tca_struct * b, slong q, const tca_t z, int flags, gr_ctx_t ctx);
int tca_hypgeom_pfq(tca_t res, const gr_vec_t a, const gr_vec_t b, const tca_t z, int flags, gr_ctx_t ctx);
int tca_hypgeom_0f1(tca_t res, const tca_t b, const tca_t z, int flags, gr_ctx_t ctx);
int tca_hypgeom_1f1(tca_t res, const tca_t a, const tca_t b, const tca_t z, int flags, gr_ctx_t ctx);
int tca_hypgeom_2f1(tca_t res, const tca_t a, const tca_t b, const tca_t c, const tca_t z, int flags, gr_ctx_t ctx);
int tca_elliptic_e(tca_t res, const tca_t x, gr_ctx_t ctx);
int tca_euler(tca_t res, gr_ctx_t ctx);
int tca_catalan(tca_t res, gr_ctx_t ctx);
void tca_ctx_stats(gr_ctx_t ctx);
slong tca_ctx_num_towers(gr_ctx_t ctx);
gr_tower_struct * tca_get_tower(slong * level, const tca_t x, gr_ctx_t ctx);
const fmpz_mpoly_q_struct * tca_get_data(const tca_t x, gr_ctx_t ctx);
int tca_repr(const tca_t x, gr_ctx_t ctx);
int tca_get_fmpq_poly(fmpq_poly_t res, fmpz_poly_t modulus, const tca_t x, gr_ctx_t ctx);


#ifdef __cplusplus
}
#endif

#endif
