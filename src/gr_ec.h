/*
    Copyright (C) 2026 Maël Hostettler
    Developed using Claude Opus 5 and Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#ifndef GR_EC_H
#define GR_EC_H

#ifdef GR_EC_INLINES_C
#define GR_EC_INLINE
#else
#define GR_EC_INLINE static inline
#endif

#include "fmpq.h"
#include "gr.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Curve models */

typedef enum
{
    GR_EC_LONG_WEIERSTRASS,
    GR_EC_SHORT_WEIERSTRASS
}
gr_ec_model_t;

/*
    Which group law to run. Jacobian coordinates avoid all division and
    are what one wants over a finite ring. Over a ring where inversion
    costs no more than a few multiplications, and above all where the size
    of an element grows with the arithmetic -- Q being the case to keep in
    mind -- the projective representation of a point carries a common
    factor that nothing ever removes, so the affine law, which divides it
    out at every step, is the better choice.
*/
typedef enum
{
    GR_EC_JACOBIAN,
    GR_EC_AFFINE
}
gr_ec_coords_t;

/* Context object: the curve, stored inline in a gr context */

typedef gr_ctx_struct gr_ec_ctx_struct;

typedef gr_ec_ctx_struct gr_ec_ctx_t[1];

typedef struct
{
    gr_ctx_struct * base_ring;
    gr_ptr coeffs;          /* a1, a2, a3, a4, a6, b2, b4, b6, b8, disc */
    gr_ec_model_t model;
    gr_ec_coords_t coords;
    fmpz cardinality;       /* zero if not known */
}
_gr_ec_ctx_struct;

#define GR_EC_CTX_NUM_COEFFS 10

#define GR_EC_CTX(ctx) ((_gr_ec_ctx_struct *) (ctx))
#define GR_EC_ELEM_CTX(ctx) (GR_EC_CTX(ctx)->base_ring)
#define GR_EC_SIZEOF_ELEM(ctx) (GR_EC_ELEM_CTX(ctx)->sizeof_elem)

#define GR_EC_COEFF(ctx, i) GR_ENTRY(GR_EC_CTX(ctx)->coeffs, i, GR_EC_SIZEOF_ELEM(ctx))

#define GR_EC_A1(ctx) GR_EC_COEFF(ctx, 0)
#define GR_EC_A2(ctx) GR_EC_COEFF(ctx, 1)
#define GR_EC_A3(ctx) GR_EC_COEFF(ctx, 2)
#define GR_EC_A4(ctx) GR_EC_COEFF(ctx, 3)
#define GR_EC_A6(ctx) GR_EC_COEFF(ctx, 4)
#define GR_EC_B2(ctx) GR_EC_COEFF(ctx, 5)
#define GR_EC_B4(ctx) GR_EC_COEFF(ctx, 6)
#define GR_EC_B6(ctx) GR_EC_COEFF(ctx, 7)
#define GR_EC_B8(ctx) GR_EC_COEFF(ctx, 8)
#define GR_EC_DISC(ctx) GR_EC_COEFF(ctx, 9)

/*
    A point (X : Y : Z) of weighted projective space, standing for the
    affine point (X/Z^2, Y/Z^3). Z = 0 is the point at infinity and Z = 1
    is a normalized, that is affine, point; there is no separate type for
    affine points.
*/

typedef struct
{
    gr_ptr coords;          /* X, Y, Z */
}
gr_ec_point_struct;

typedef gr_ec_point_struct gr_ec_point_t[1];

#define GR_EC_POINT_X(P, ctx) ((P)->coords)
#define GR_EC_POINT_Y(P, ctx) GR_ENTRY((P)->coords, 1, GR_EC_SIZEOF_ELEM(ctx))
#define GR_EC_POINT_Z(P, ctx) GR_ENTRY((P)->coords, 2, GR_EC_SIZEOF_ELEM(ctx))

/* Context object */

WARN_UNUSED_RESULT int gr_ec_ctx_init(gr_ec_ctx_t ctx, gr_ctx_t base_ring, gr_srcptr a1, gr_srcptr a2, gr_srcptr a3, gr_srcptr a4, gr_srcptr a6);
WARN_UNUSED_RESULT int gr_ec_ctx_init_si(gr_ec_ctx_t ctx, gr_ctx_t base_ring, slong a1, slong a2, slong a3, slong a4, slong a6);
WARN_UNUSED_RESULT int gr_ec_ctx_init_short_weierstrass(gr_ec_ctx_t ctx, gr_ctx_t base_ring, gr_srcptr a4, gr_srcptr a6);
WARN_UNUSED_RESULT int gr_ec_ctx_init_short_weierstrass_si(gr_ec_ctx_t ctx, gr_ctx_t base_ring, slong a4, slong a6);
WARN_UNUSED_RESULT int gr_ec_ctx_init_randtest(gr_ec_ctx_t ctx, flint_rand_t state, gr_ctx_t base_ring);

void gr_ec_ctx_clear(gr_ec_ctx_t ctx);

GR_EC_INLINE gr_ctx_struct * gr_ec_ctx_base_ring(gr_ec_ctx_t ctx)
{
    return GR_EC_ELEM_CTX(ctx);
}

GR_EC_INLINE gr_ec_model_t gr_ec_ctx_model(gr_ec_ctx_t ctx)
{
    return GR_EC_CTX(ctx)->model;
}

GR_EC_INLINE gr_ec_coords_t gr_ec_ctx_coords(gr_ec_ctx_t ctx)
{
    return GR_EC_CTX(ctx)->coords;
}

GR_EC_INLINE void gr_ec_ctx_set_coords(gr_ec_ctx_t ctx, gr_ec_coords_t coords)
{
    GR_EC_CTX(ctx)->coords = coords;
}

/* Curve invariants */

WARN_UNUSED_RESULT int gr_ec_a_invariants(gr_ptr a1, gr_ptr a2, gr_ptr a3, gr_ptr a4, gr_ptr a6, gr_ec_ctx_t ctx);
WARN_UNUSED_RESULT int gr_ec_b_invariants(gr_ptr b2, gr_ptr b4, gr_ptr b6, gr_ptr b8, gr_ec_ctx_t ctx);
WARN_UNUSED_RESULT int gr_ec_c_invariants(gr_ptr c4, gr_ptr c6, gr_ec_ctx_t ctx);
WARN_UNUSED_RESULT int gr_ec_discriminant(gr_ptr res, gr_ec_ctx_t ctx);
WARN_UNUSED_RESULT int gr_ec_j_invariant(gr_ptr res, gr_ec_ctx_t ctx);

truth_t gr_ec_is_smooth(gr_ec_ctx_t ctx);

/* Division polynomials */

WARN_UNUSED_RESULT int gr_ec_psi2_sqr(gr_poly_t res, gr_ec_ctx_t ctx);
WARN_UNUSED_RESULT int gr_ec_division_poly(gr_poly_t res, ulong n, gr_ec_ctx_t ctx);
WARN_UNUSED_RESULT int gr_ec_division_poly_vec(gr_poly_struct * res, slong len, gr_ec_ctx_t ctx);

/* Point counting */

WARN_UNUSED_RESULT int gr_ec_cardinality(fmpz_t res, gr_ec_ctx_t ctx);
WARN_UNUSED_RESULT int gr_ec_set_cardinality(gr_ec_ctx_t ctx, const fmpz_t N);

WARN_UNUSED_RESULT int gr_ec_cardinality_naive(fmpz_t res, gr_ec_ctx_t ctx);
WARN_UNUSED_RESULT int gr_ec_cardinality_bsgs(fmpz_t res, gr_ec_ctx_t ctx);
WARN_UNUSED_RESULT int gr_ec_cardinality_schoof(fmpz_t res, gr_ec_ctx_t ctx);
WARN_UNUSED_RESULT int gr_ec_cardinality_sea(fmpz_t res, gr_ec_ctx_t ctx);
WARN_UNUSED_RESULT int gr_ec_cardinality_cm(fmpz_t res, gr_ec_ctx_t ctx);
WARN_UNUSED_RESULT int gr_ec_cardinality_subfield(fmpz_t res, gr_ec_ctx_t ctx);
WARN_UNUSED_RESULT int gr_ec_cardinality_crt(fmpz_t res, gr_ec_ctx_t ctx);

/* Points: memory management and assignment */

void gr_ec_point_init(gr_ec_point_t P, gr_ec_ctx_t ctx);
void gr_ec_point_clear(gr_ec_point_t P, gr_ec_ctx_t ctx);

GR_EC_INLINE void
gr_ec_point_swap(gr_ec_point_t P, gr_ec_point_t Q, gr_ec_ctx_t FLINT_UNUSED(ctx))
{
    FLINT_SWAP(gr_ec_point_struct, *P, *Q);
}

WARN_UNUSED_RESULT int gr_ec_point_set(gr_ec_point_t res, const gr_ec_point_t P, gr_ec_ctx_t ctx);
WARN_UNUSED_RESULT int gr_ec_point_zero(gr_ec_point_t res, gr_ec_ctx_t ctx);

/* Points: coordinates */

WARN_UNUSED_RESULT int _gr_ec_point_set_affine(gr_ec_point_t res, gr_srcptr x, gr_srcptr y, gr_ec_ctx_t ctx);
WARN_UNUSED_RESULT int gr_ec_point_set_affine(gr_ec_point_t res, gr_srcptr x, gr_srcptr y, gr_ec_ctx_t ctx);
WARN_UNUSED_RESULT int gr_ec_point_get_affine(gr_ptr x, gr_ptr y, const gr_ec_point_t P, gr_ec_ctx_t ctx);
WARN_UNUSED_RESULT int _gr_ec_point_set_xyz(gr_ec_point_t res, gr_srcptr x, gr_srcptr y, gr_srcptr z, gr_ec_ctx_t ctx);
WARN_UNUSED_RESULT int gr_ec_point_set_xyz(gr_ec_point_t res, gr_srcptr x, gr_srcptr y, gr_srcptr z, gr_ec_ctx_t ctx);
WARN_UNUSED_RESULT int gr_ec_point_normalize(gr_ec_point_t res, const gr_ec_point_t P, gr_ec_ctx_t ctx);
WARN_UNUSED_RESULT int gr_ec_point_lift_x(gr_ec_point_t res, gr_srcptr x, gr_ec_ctx_t ctx);

/* Points: predicates and output */

truth_t gr_ec_point_is_zero(const gr_ec_point_t P, gr_ec_ctx_t ctx);
truth_t gr_ec_point_is_normalized(const gr_ec_point_t P, gr_ec_ctx_t ctx);
truth_t gr_ec_point_equal(const gr_ec_point_t P, const gr_ec_point_t Q, gr_ec_ctx_t ctx);
truth_t gr_ec_point_is_on_curve(const gr_ec_point_t P, gr_ec_ctx_t ctx);

int gr_ec_point_write(gr_stream_t out, const gr_ec_point_t P, gr_ec_ctx_t ctx);
int gr_ec_point_print(const gr_ec_point_t P, gr_ec_ctx_t ctx);

WARN_UNUSED_RESULT int gr_ec_point_randtest(gr_ec_point_t res, flint_rand_t state, gr_ec_ctx_t ctx);

/* Points: the group law */

WARN_UNUSED_RESULT int gr_ec_point_neg(gr_ec_point_t res, const gr_ec_point_t P, gr_ec_ctx_t ctx);
WARN_UNUSED_RESULT int gr_ec_point_add(gr_ec_point_t res, const gr_ec_point_t P, const gr_ec_point_t Q, gr_ec_ctx_t ctx);
WARN_UNUSED_RESULT int gr_ec_point_sub(gr_ec_point_t res, const gr_ec_point_t P, const gr_ec_point_t Q, gr_ec_ctx_t ctx);
WARN_UNUSED_RESULT int gr_ec_point_dbl(gr_ec_point_t res, const gr_ec_point_t P, gr_ec_ctx_t ctx);

WARN_UNUSED_RESULT int gr_ec_point_mul_ui(gr_ec_point_t res, const gr_ec_point_t P, ulong n, gr_ec_ctx_t ctx);
WARN_UNUSED_RESULT int gr_ec_point_mul_si(gr_ec_point_t res, const gr_ec_point_t P, slong n, gr_ec_ctx_t ctx);
WARN_UNUSED_RESULT int gr_ec_point_mul_fmpz(gr_ec_point_t res, const gr_ec_point_t P, const fmpz_t n, gr_ec_ctx_t ctx);
WARN_UNUSED_RESULT int gr_ec_point_mul_2exp_si(gr_ec_point_t res, const gr_ec_point_t P, slong k, gr_ec_ctx_t ctx);
WARN_UNUSED_RESULT int gr_ec_point_mul_2exp_fmpz(gr_ec_point_t res, const gr_ec_point_t P, const fmpz_t k, gr_ec_ctx_t ctx);

/* Points: division by an integer */

WARN_UNUSED_RESULT int gr_ec_point_div_fmpz(gr_ec_point_t res, const gr_ec_point_t P, const fmpz_t n, gr_ec_ctx_t ctx);
WARN_UNUSED_RESULT int gr_ec_point_div_fmpz_nonunique(gr_ec_point_t res, const gr_ec_point_t P, const fmpz_t n, gr_ec_ctx_t ctx);
WARN_UNUSED_RESULT int gr_ec_point_div_ui(gr_ec_point_t res, const gr_ec_point_t P, ulong n, gr_ec_ctx_t ctx);
WARN_UNUSED_RESULT int gr_ec_point_mul_fmpq(gr_ec_point_t res, const gr_ec_point_t P, const fmpq_t c, gr_ec_ctx_t ctx);
WARN_UNUSED_RESULT int gr_ec_point_mul_fmpq_nonunique(gr_ec_point_t res, const gr_ec_point_t P, const fmpq_t c, gr_ec_ctx_t ctx);

#ifdef __cplusplus
}
#endif

#endif /* GR_EC_H */
