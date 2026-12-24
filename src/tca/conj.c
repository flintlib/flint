/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/* tca fields: conversions to rational numbers, complex conjugation and transfer between contexts. */

/* (for recursive mutexes: pthread_mutexattr_settype) */
#define _GNU_SOURCE

#include "tca/impl.h"

PUSH_OPTIONS
OPTIMIZE_OSIZE

/* -------------------------------------------------------------------- */
/* conversions to rationals                                              */
/* -------------------------------------------------------------------- */

/*
    Reduced representations are canonical modulo the triangular set, so a
    rational number is represented by a constant unless a modulus is
    reducible (dynamic step which has not been refined yet): then a
    non-constant representation gives GR_UNABLE rather than GR_DOMAIN.
*/
static int _tca_get_fmpq_inner(fmpq_t res, const tca_t x_in, gr_ctx_t ctx);

int
_tca_get_fmpq(fmpq_t res, const tca_t x, gr_ctx_t ctx)
{
    int status;
    if (x->shallow)
    {
        tca_struct t;
        _tca_init(&t, ctx);
        status = _tca_set(&t, x, ctx);
        if (status == GR_SUCCESS)
            status = _tca_get_fmpq_inner(res, &t, ctx);
        _tca_clear(&t, ctx);
        return status;
    }
    return _tca_get_fmpq_inner(res, x, ctx);
}

static int
_tca_get_fmpq_inner(fmpq_t res, const tca_t x_in, gr_ctx_t ctx)
{
    tca_struct * x = (tca_struct *) x_in;
    gr_tower_struct * T;

    x = _tca_flat_view(x);
    GR_MUST_SUCCEED(gr_tower_flat_reduce(&x->elem.flat.data, x->F));

    if (fmpz_mpoly_q_get_fmpq(res, &x->elem.flat.data, x->elem.flat.mctx))
    {
        return GR_SUCCESS;
    }

    T = x->F->T;
    if (gr_tower_prove_modular(T, GR_TOWER_LIMIT(T, GR_TOWER_OPT_MODULAR_TRIES)))
        return GR_DOMAIN;

    /* (only the generators x involves matter: a conjecturally
       transcendental generator elsewhere in the tower does not) */
    {
        int * mark = flint_calloc(FLINT_MAX(T->num_gens, 1), sizeof(int));
        slong d;
        int proven = 1;

        gr_tower_flat_ensure(x->F);
        _gr_tower_flat_involved(mark, &x->elem.flat.data, x->F);
        for (d = 0; d < T->num_gens && proven; d++)
            if (mark[d] && T->gens[d].status != GR_TOWER_STATUS_PROVEN)
                proven = 0;
        flint_free(mark);

        /* (without transcendental generators, the proofs fall back to
           Trager's method within an effort limit: more effort proves the
           steps, or splits the reducible ones) */
        if (!proven && T->num_trans == 0)
            _gr_tower_hit();

        return proven ? GR_DOMAIN : GR_UNABLE;
    }
}

int
_tca_get_fmpz(fmpz_t res, const tca_t x, gr_ctx_t ctx)
{
    fmpq_t q;
    int status;

    fmpq_init(q);
    status = _tca_get_fmpq(q, x, ctx);
    if (status == GR_SUCCESS)
    {
        if (fmpz_is_one(fmpq_denref(q)))
            fmpz_set(res, fmpq_numref(q));
        else
            status = GR_DOMAIN;
    }
    fmpq_clear(q);
    return status;
}

int
_tca_get_si(slong * res, const tca_t x, gr_ctx_t ctx)
{
    fmpz_t t;
    int status;
    fmpz_init(t);
    status = _tca_get_fmpz(t, x, ctx);
    if (status == GR_SUCCESS)
    {
        if (fmpz_fits_si(t))
            *res = fmpz_get_si(t);
        else
            status = GR_DOMAIN;
    }
    fmpz_clear(t);
    return status;
}

int
_tca_get_ui(ulong * res, const tca_t x, gr_ctx_t ctx)
{
    fmpz_t t;
    int status;
    fmpz_init(t);
    status = _tca_get_fmpz(t, x, ctx);
    if (status == GR_SUCCESS)
    {
        if (fmpz_sgn(t) >= 0 && fmpz_abs_fits_ui(t))
            *res = fmpz_get_ui(t);
        else
            status = GR_DOMAIN;
    }
    fmpz_clear(t);
    return status;
}

/* -------------------------------------------------------------------- */
/* complex conjugation                                                   */
/* -------------------------------------------------------------------- */

int
_tca_i(tca_t res, gr_ctx_t ctx)
{
    return _tca_root_of_unity(res, 1, 4, ctx);
}

/*
    Whether the generator with definition order d is known to be real
    (enclosure with an exactly zero imaginary part, and a definition which
    is conjugation-invariant: pi, exp of a real, log of a positive real,
    a root of a polynomial over real generators).
*/
static int
_gen_is_real(gr_tower_struct * T, slong d)
{
    gr_tower_gen_struct * g = GR_TOWER_GEN(T, d);
    acb_t z;
    int real;

    acb_init(z);
    if (g->kind == GR_TOWER_ALGEBRAIC)
        real = (gr_tower_step_get_acb(z, T, g->index, GR_TOWER_DEFAULT_PREC) == GR_SUCCESS);
    else
        real = (gr_tower_trans_get_acb(z, T, g->index, GR_TOWER_DEFAULT_PREC) == GR_SUCCESS);
    real = real && arb_is_zero(acb_imagref(z));
    acb_clear(z);

    return real;
}

/* Whether the generator is i (root of x^2 + 1 with positive imaginary part). */
int
_tca_gen_is_i(gr_tower_struct * T, slong d)
{
    gr_tower_gen_struct * g = GR_TOWER_GEN(T, d);
    const gr_poly_struct * m;
    gr_ctx_struct * below;

    if (g->kind != GR_TOWER_ALGEBRAIC)
        return 0;
    m = gr_tower_step_minpoly(T, g->index);
    below = gr_tower_field_at(T, g->index - 1);
    return (m->length == 3 && gr_is_one(gr_poly_coeff_srcptr(m, 0, below), below) == T_TRUE
                           && gr_is_zero(gr_poly_coeff_srcptr(m, 1, below), below) == T_TRUE
                           && arb_is_positive(acb_imagref(&g->enclosure)));
}

/* Sets res to the flat element x of F (as a tca element). */
void
_tca_set_flat(tca_t res, gr_tower_flat_struct * F, const fmpz_mpoly_q_t x, const fmpz_mpoly_ctx_t x_mctx, gr_ctx_t ctx)
{
    fmpz_mpoly_q_t t;
    gr_tower_flat_ensure(F);
    fmpz_mpoly_q_init(t, F->mctx);
    gr_tower_flat_convert(t, x, x_mctx, F);
    _tca_install(res, F, t, ctx);
    res->reduced_version = 0;   /* (converted, not reduced) */
    fmpz_mpoly_q_clear(t, F->mctx);
}

/*
    Where the argument u of a generator lies with respect to the negative
    real axis (the branch cut of log and of the principal roots):
    1 = on it, -1 = away from it, 0 = undecided at the precision prec
    (*real_undecided set when the sign of the real part is undecided:
    then more precision decides).
*/
static int
_flat_on_cut(int * real_undecided, const fmpz_mpoly_q_t u, const fmpz_mpoly_ctx_t u_mctx, gr_tower_flat_struct * F, slong prec)
{
    acb_t z;
    fmpz_mpoly_q_t t;
    slong lim;
    int res = 0;

    *real_undecided = 0;
    gr_tower_flat_ensure(F);
    fmpz_mpoly_q_init(t, F->mctx);
    gr_tower_flat_convert(t, u, u_mctx, F);
    acb_init(z);
    lim = gr_tower_flat_prec_limit(t, F);
    /* (an enclosure which contains zero is evaluated again at doubling
       precisions up to the limit of the numerical separation, which
       grows with the cancellation expected in u: the argument of the
       logarithm in the conjugate of log Gamma(-3 + i exp(-267)) has
       exp(2 pi exp(-267)) - 1 in its denominator, and no finite
       enclosure below 400 bits; an
       algebraic number given by a polynomial with large coefficients in
       its generator, such as j(1/3 + i) = 260.4 - 210.0 i, of degree 12
       with coefficients of 30 digits, has no accurate digit at the
       default precision) */
    for ( ; ; prec *= 2)
    {
        res = 0;
        *real_undecided = 0;
        if (gr_tower_flat_get_acb(z, t, prec, F) != GR_SUCCESS)
            break;
        if (arb_is_zero(acb_imagref(z)) && arb_is_negative(acb_realref(z)))
            res = 1;
        else if (!arb_contains_zero(acb_imagref(z)) || arb_is_positive(acb_realref(z)))
            res = -1;
        else
            *real_undecided = arb_contains_zero(acb_realref(z));
        if (!*real_undecided || prec >= lim)
            break;
    }
    acb_clear(z);
    fmpz_mpoly_q_clear(t, F->mctx);
    return res;
}

/* Evaluates the polynomial f (in F's context) at the tca elements imgs
   (indexed by variable), accumulating into res. */
static int
_tca_eval_poly(tca_t res, const fmpz_mpoly_t f, const fmpz_mpoly_ctx_struct * fctx, slong nvars, tca_struct ** imgs, gr_ctx_t ctx)
{
    /* (f is read in its own context fctx, with nvars variables and images:
       the operations on the images may change the layout of the tower
       meanwhile, but the images are elements which follow) */
    slong i, v, n = fmpz_mpoly_length(f, fctx);
    ulong * exp;
    fmpz_t c;
    tca_struct term, t;
    int status = GR_SUCCESS;

    exp = flint_malloc(sizeof(ulong) * nvars);
    fmpz_init(c);
    _tca_init(&term, ctx);
    _tca_init(&t, ctx);

    status = _tca_zero(res, ctx);
    for (i = 0; i < n && status == GR_SUCCESS; i++)
    {
        fmpz_mpoly_get_term_coeff_fmpz(c, f, i, fctx);
        fmpz_mpoly_get_term_exp_ui(exp, f, i, fctx);
        status = _tca_set_fmpz(&term, c, ctx);
        for (v = 0; v < nvars && status == GR_SUCCESS; v++)
        {
            if (exp[v] != 0)
            {
                status = gr_pow_ui(&t, imgs[v], exp[v], ctx);
                status |= _tca_mul(&term, &term, &t, ctx);
            }
        }
        status |= _tca_add(res, res, &term, ctx);
    }

    _tca_clear(&term, ctx);
    _tca_clear(&t, ctx);
    fmpz_clear(c);
    flint_free(exp);
    return status;
}

/*
    Evaluates the polynomial f (in the context fctx of F) at the images
    imgs of the variables v with ident[v] = 0; the other variables stand
    for themselves. The terms are grouped by their exponents in the
    variables with images: f = sum_a C_a prod_v v^(a_v), with the C_a
    polynomials in the other variables, so that the number of operations
    in the field is the number of such a (a few for an element with one
    or two generators which have proper images), not the number of terms
    of f. The C_a are made elements of F before any operation, since the
    operations may change the layout of F.
*/
static int
_tca_eval_poly_ident(tca_t res, const fmpz_mpoly_t f, const fmpz_mpoly_ctx_struct * fctx, slong nvars,
    tca_struct ** imgs, const int * ident, gr_tower_flat_struct * F, gr_ctx_t ctx)
{
    slong i, v, g, n = fmpz_mpoly_length(f, fctx), ng = 0, nimg = 0, tsize;
    slong * vars, * table, * grp_first;
    ulong * exp, * allexp;
    fmpz_mpoly_struct * C;
    tca_struct * coef;
    tca_struct term, t;
    fmpz_t c;
    int status = GR_SUCCESS;

    if (n == 0)
        return _tca_zero(res, ctx);

    /* the variables with images which occur in f */
    vars = flint_malloc(sizeof(slong) * FLINT_MAX(nvars, 1));
    {
        slong * degs = flint_malloc(sizeof(slong) * FLINT_MAX(nvars, 1));
        fmpz_mpoly_degrees_si(degs, f, fctx);
        for (v = 0; v < nvars; v++)
            if (degs[v] > 0 && !ident[v])
                vars[nimg++] = v;
        flint_free(degs);
    }

    exp = flint_malloc(sizeof(ulong) * FLINT_MAX(nvars, 1));
    allexp = flint_malloc(sizeof(ulong) * FLINT_MAX(nimg, 1) * n);
    C = flint_malloc(sizeof(fmpz_mpoly_struct) * n);
    grp_first = flint_malloc(sizeof(slong) * n);
    for (tsize = 16; tsize < 2 * n; tsize *= 2)
        ;
    table = flint_malloc(sizeof(slong) * tsize);
    for (i = 0; i < tsize; i++)
        table[i] = -1;
    fmpz_init(c);

    for (i = 0; i < n; i++)
    {
        ulong h = 0;
        slong pos;

        fmpz_mpoly_get_term_exp_ui(exp, f, i, fctx);
        for (v = 0; v < nimg; v++)
        {
            allexp[i * nimg + v] = exp[vars[v]];
            h = h * UWORD(1000003) + exp[vars[v]];
            exp[vars[v]] = 0;
        }
        for (pos = (slong) (h & (ulong) (tsize - 1)); ; pos = (pos + 1) & (tsize - 1))
        {
            g = table[pos];
            if (g < 0)
            {
                g = table[pos] = ng++;
                grp_first[g] = i;
                fmpz_mpoly_init(C + g, fctx);
                break;
            }
            for (v = 0; v < nimg; v++)
                if (allexp[grp_first[g] * nimg + v] != allexp[i * nimg + v])
                    break;
            if (v == nimg)
                break;
        }
        fmpz_mpoly_get_term_coeff_fmpz(c, f, i, fctx);
        fmpz_mpoly_push_term_fmpz_ui(C + g, c, exp, fctx);
    }

    coef = flint_malloc(sizeof(tca_struct) * ng);
    {
        fmpz_mpoly_q_t q;
        fmpz_mpoly_q_init(q, fctx);
        for (g = 0; g < ng; g++)
        {
            fmpz_mpoly_sort_terms(C + g, fctx);
            fmpz_mpoly_combine_like_terms(C + g, fctx);
            fmpz_mpoly_swap(fmpz_mpoly_q_numref(q), C + g, fctx);
            fmpz_mpoly_one(fmpz_mpoly_q_denref(q), fctx);
            _tca_init(coef + g, ctx);
            _tca_set_flat(coef + g, F, q, fctx, ctx);
            fmpz_mpoly_clear(C + g, fctx);
        }
        fmpz_mpoly_q_clear(q, fctx);
    }

    _tca_init(&term, ctx);
    _tca_init(&t, ctx);
    status = _tca_zero(res, ctx);
    for (g = 0; g < ng && status == GR_SUCCESS; g++)
    {
        status = _tca_set(&term, coef + g, ctx);
        for (v = 0; v < nimg && status == GR_SUCCESS; v++)
        {
            ulong e = allexp[grp_first[g] * nimg + v];
            if (e != 0)
            {
                status = gr_pow_ui(&t, imgs[vars[v]], e, ctx);
                status |= _tca_mul(&term, &term, &t, ctx);
            }
        }
        status |= _tca_add(res, res, &term, ctx);
    }

    for (g = 0; g < ng; g++)
        _tca_clear(coef + g, ctx);
    _tca_clear(&term, ctx);
    _tca_clear(&t, ctx);
    fmpz_clear(c);
    flint_free(coef);
    flint_free(table);
    flint_free(grp_first);
    flint_free(C);
    flint_free(allexp);
    flint_free(exp);
    flint_free(vars);
    return status;
}

/*
    Complex conjugation. Real generators are fixed, i is sent to -i and
    roots of unity to their inverses; when only such generators occur,
    the conjugate is a substitution within the tower. Otherwise the
    conjugate of each generator is computed as an element of the field:
    conj(exp(u)) = exp(conj(u)), conj(log(u)) = log(conj(u)) and
    conj(root_n(u)) = root_n(conj(u)) away from the branch cut, while
    on the negative real axis log(u) - 2 pi i and root_n(u) e^{-2 pi i/n};
    the element is then evaluated at the images. Other non-real
    algebraic generators are not handled (GR_UNABLE).
*/
/* res = x with the exponent e of each variable v with ord[v] != 0
   replaced by (-e) mod ord[v] (not reduced); for the variables with
   cls[v] = GR_TOWER_CONJ_NEG the terms of odd degree are negated, and
   for those with cls[v] = GR_TOWER_CONJ_INV the exponent e is replaced
   by deg_v(x) - e: then x(..., 1/v, ...) = res / prod v^shift[v], where
   shift[v] = deg_v(x) is stored (cls and shift may be NULL) */
static void
_flat_conj_exponents(fmpz_mpoly_t res, slong * shift, const fmpz_mpoly_t x, const ulong * ord, const int * cls, const fmpz_mpoly_ctx_t mctx)
{
    slong nvars = mctx->minfo->nvars, t, v;
    ulong * exp = flint_malloc(sizeof(ulong) * FLINT_MAX(nvars, 1));
    slong * degs = NULL;
    fmpz_t c;
    fmpz_mpoly_t r;

    if (cls != NULL)
    {
        degs = flint_malloc(sizeof(slong) * FLINT_MAX(nvars, 1));
        fmpz_mpoly_degrees_si(degs, x, mctx);
        for (v = 0; v < nvars; v++)
            shift[v] = (cls[v] == GR_TOWER_CONJ_INV && degs[v] > 0) ? degs[v] : 0;
    }

    fmpz_init(c);
    fmpz_mpoly_init(r, mctx);
    for (t = 0; t < x->length; t++)
    {
        int neg = 0;
        fmpz_mpoly_get_term_exp_ui(exp, x, t, mctx);
        for (v = 0; v < nvars; v++)
        {
            if (ord[v] != 0)
                exp[v] = (ord[v] - exp[v] % ord[v]) % ord[v];
            else if (cls != NULL && cls[v] == GR_TOWER_CONJ_INV)
                exp[v] = (ulong) shift[v] - exp[v];
            else if (cls != NULL && cls[v] == GR_TOWER_CONJ_NEG)
                neg ^= (int) (exp[v] & 1);
        }
        fmpz_mpoly_get_term_coeff_fmpz(c, x, t, mctx);
        if (neg)
            fmpz_neg(c, c);
        fmpz_mpoly_push_term_fmpz_ui(r, c, exp, mctx);
    }
    fmpz_mpoly_sort_terms(r, mctx);
    fmpz_mpoly_combine_like_terms(r, mctx);
    fmpz_mpoly_swap(res, r, mctx);
    fmpz_mpoly_clear(r, mctx);
    fmpz_clear(c);
    flint_free(exp);
    if (degs != NULL)
        flint_free(degs);
}

/*
    The conjugate of the algebraic generator d of F which is not an
    absolute algebraic number (a root of a polynomial over transcendental
    generators: the roots of x^5 - pi x - 1): a root of the modulus with
    conjugated coefficients, the one whose enclosure meets the conjugate
    of the generator's enclosure. Root finding may extend the tower; the
    caller detects that and starts over.
*/
static int _tca_eval_poly(tca_t res, const fmpz_mpoly_t f, const fmpz_mpoly_ctx_struct * fctx, slong nvars, tca_struct ** imgs, gr_ctx_t ctx);

static int
_tca_conj_alg_gen(tca_t res, gr_tower_flat_struct * F, slong d, slong nvars, tca_struct ** limgs, gr_ctx_t ctx)
{
    gr_tower_struct * T = F->T;
    const gr_tower_gen_struct * g = GR_TOWER_GEN(T, d);
    slong k = g->index, v = GR_TOWER_FLAT_VAR_D(F, d), i, prec, found = -1;
    const fmpz_mpoly_ctx_struct * mctx = F->mctx;
    fmpz_mpoly_univar_t u;
    fmpz_mpoly_q_t c;
    gr_poly_t P;
    gr_vec_t roots;
    fmpz_vec_t mult;
    tca_struct a, ca, z;
    acb_t w, e;
    int status = GR_SUCCESS;
    ulong layout = F->layout_version, version = T->version;

    fmpz_mpoly_univar_init(u, mctx);
    fmpz_mpoly_q_init(c, mctx);
    gr_poly_init(P, ctx);
    gr_vec_init(roots, 0, ctx);
    fmpz_vec_init(mult, 0);
    _tca_init(&a, ctx);
    _tca_init(&ca, ctx);
    _tca_init(&z, ctx);
    acb_init(w);
    acb_init(e);

    /* the generator (as an element, before the tower can change) */
    _tca_set_gen_d(&z, F, d, ctx);

    /* (the univariate form and c stay in this context: F may move to a
       new one while the coefficients are conjugated) */
    fmpz_mpoly_to_univar(u, _gr_tower_flat_ideal_elem(F, k), v, mctx);
    for (i = 0; i < u->length && status == GR_SUCCESS; i++)
    {
        /* through the images of the generators (computed once in the
           caller: conjugating each coefficient on its own would compute
           the conjugates of the generators again, in new towers), or
           else recursively */
        int have = 1, * uv = flint_malloc(sizeof(int) * nvars);
        slong w;
        fmpz_mpoly_used_vars(uv, u->coeffs + i, mctx);
        for (w = 0; w < nvars; w++)
            if (uv[w] && (limgs == NULL || limgs[w] == NULL))
                have = 0;
        flint_free(uv);
        if (have)
            status = _tca_eval_poly(&ca, u->coeffs + i, mctx, nvars, limgs, ctx);
        else
        {
            fmpz_mpoly_set(fmpz_mpoly_q_numref(c), u->coeffs + i, mctx);
            fmpz_mpoly_one(fmpz_mpoly_q_denref(c), mctx);
            _tca_set_flat(&a, F, c, mctx, ctx);
            status = _tca_conj(&ca, &a, ctx);
        }
        if (status == GR_SUCCESS)
            status = gr_poly_set_coeff_scalar(P, fmpz_get_si(u->exps + i), &ca, ctx);
    }

    /* conjugating the coefficients extended the tower: the caller starts
       over (it detects the change after a successful image), when the
       conjugates of the coefficients are already in the tower */
    if (status == GR_SUCCESS && (F->layout_version != layout || F->mctx != mctx || T->version != version))
    {
        status = gr_zero(res, ctx);
        goto cleanup;
    }

    if (status == GR_SUCCESS)
        status = _tca_poly_roots(roots, mult, P, 0, ctx);

    /* the unique root whose enclosure meets it (the roots are distinct:
       the modulus is irreducible, hence squarefree) */
    for (prec = GR_TOWER_DEFAULT_PREC; status == GR_SUCCESS && found < 0 && GR_TOWER_WITHIN_N(prec, 16 * GR_TOWER_DEFAULT_PREC); prec *= 2)
    {
        slong hits = 0, last = -1;
        if (_tca_get_acb_impl(w, &z, prec, ctx) != GR_SUCCESS)
            break;
        acb_conj(w, w);
        for (i = 0; i < roots->length; i++)
        {
            if (_tca_get_acb_impl(e, gr_vec_entry_ptr(roots, i, ctx), prec, ctx) != GR_SUCCESS)
            {
                hits = 2;
                break;
            }
            if (acb_overlaps(e, w))
            {
                hits++;
                last = i;
            }
        }
        if (hits == 1)
            found = last;
        else if (hits == 0)
            break;
    }

    if (status == GR_SUCCESS)
    {
        if (found >= 0)
            status = gr_set(res, gr_vec_entry_ptr(roots, found, ctx), ctx);
        else
            status = GR_UNABLE;
    }

cleanup:
    fmpz_mpoly_univar_clear(u, mctx);
    fmpz_mpoly_q_clear(c, mctx);
    gr_poly_clear(P, ctx);
    gr_vec_clear(roots, ctx);
    fmpz_vec_clear(mult);
    _tca_clear(&a, ctx);
    _tca_clear(&ca, ctx);
    _tca_clear(&z, ctx);
    acb_clear(w);
    acb_clear(e);
    return status;
}

/*
    The conjugates of generators are kept by definition. The conjugate of
    a root, a logarithm or a function value is otherwise built again at
    every conjugation of an element that involves it, as a new definition
    in a tower of its own, and merged with the others: where the merge has
    to recognize that the new root is one the field already has (sqrt(A)
    and sqrt(conj(A)) both in the tower, with roots below them that are
    not independent), every conjugate, real part and imaginary part in
    that field paid for the recognition again (1.7 s each for asin(u)
    with u at the distance 10^-46 from the branch cut). An image is
    recorded when it is computed and replaced, once a conjugate has been
    assembled, by its copy in the tower of the result, so that the images
    of the generators of one element lie in one tower.
*/
static const tca_struct *
_conj_cache_find(ulong id, gr_ctx_t ctx)
{
    tca_ctx_struct * L = CA_CTX(ctx);
    slong i;

    if (id == 0)
        return NULL;
    for (i = 0; i < L->num_conj; i++)
        if (L->conj_cache[i].def_id == id)
            return &L->conj_cache[i].img;
    return NULL;
}

/*
    The definition id of the generator which the conjugate of the
    generator with definition id `id` is, when that conjugate has been
    computed and is a generator by itself: conj(log(w)) = log(conj(w))
    for w off the negative real axis. Returns 0 otherwise.
*/
ulong
_tca_conj_gen_def_id(ulong id, gr_ctx_t ctx)
{
    const tca_struct * img = _conj_cache_find(id, ctx);
    const tca_struct * e;
    const fmpz_mpoly_struct * num;
    gr_tower_flat_struct * F;
    ulong res = 0;
    slong d;

    if (img == NULL)
        return 0;
    e = _tca_flat_view((tca_struct *) img);
    F = e->F;
    if (e->repr != CA_REPR_FLAT || F == CA_CTX(ctx)->trivial)
        return 0;
    num = fmpz_mpoly_q_numref(&e->elem.flat.data);
    if (num->length != 1 || !fmpz_is_one(num->coeffs + 0) ||
        !fmpz_mpoly_is_one(fmpz_mpoly_q_denref(&e->elem.flat.data), e->elem.flat.mctx) ||
        fmpz_mpoly_total_degree_si(num, e->elem.flat.mctx) != 1)
        return 0;
    for (d = 0; d < F->T->num_gens && res == 0; d++)
        if (fmpz_mpoly_degree_si(num, GR_TOWER_FLAT_VAR_D(F, d), e->elem.flat.mctx) == 1)
            res = GR_TOWER_GEN(F->T, d)->def_id;
    return res;
}

static void
_conj_cache_store(ulong id, const tca_t img, gr_ctx_t ctx)
{
    tca_ctx_struct * L = CA_CTX(ctx);
    slong i;

    if (id == 0)
        return;
    for (i = 0; i < L->num_conj; i++)
    {
        if (L->conj_cache[i].def_id == id)
        {
            (void) _tca_set(&L->conj_cache[i].img, img, ctx);
            return;
        }
    }
    if (L->conj_cache == NULL)
        L->conj_cache = flint_malloc(TCA_CONJ_CACHE * sizeof(tca_conj_entry_struct));
    if (L->num_conj < TCA_CONJ_CACHE)
    {
        i = L->num_conj++;
        _tca_init(&L->conj_cache[i].img, ctx);
    }
    else
    {
        i = L->next_conj;
        L->next_conj = (L->next_conj + 1) % TCA_CONJ_CACHE;
    }
    L->conj_cache[i].def_id = id;
    (void) _tca_set(&L->conj_cache[i].img, img, ctx);
}

/*
    Conjugation as a map of the tower. For most generators which are not
    real, the conjugate is a monomial in the generator itself:

      conj(exp(u)) = 1/exp(u)    if conj(u) = -u (cos and sin of real
                                 numbers are written with such generators),
      conj(log(v)) = -log(v)     if conj(v) v = 1,
      conj(root_n(v)) = 1/root_n(v)  if conj(v) v = 1,
      conj(sqrt(v)) = -sqrt(v)   if v is real and negative,

    and the generator is real although its enclosures have an imaginary
    part [+/- eps], conj(g) = g, for exp(u), log(v) and root_n(v) of real
    u and positive real v written with generators which are not real,
    and for a special function at such a real point where it is real.
    (All of this for the principal branches: a number of absolute value
    one has its argument in (-pi, pi], and the argument of the conjugate
    is the opposite, also for -1, whose logarithm pi i and roots
    e^(pi i/n) follow the rule.)

    The class is a fact about the number, decided once with the
    conjugate of the argument and recorded on the generator
    (gr_tower_gen_struct.conj_kind). An element whose generators all have
    such images is conjugated by a map of exponents within its tower,
    and it is real if the result is the element itself: no generator is
    adjoined, no towers are merged and no relation is looked for. Without
    this, the image of exp(i a) was the new generator exp(-i a) in a
    tower of its own, and conj(x) = x was decided by merging that tower
    with the one of x and finding the relations exp(i a) exp(-i a) = 1
    again for each element.

    Returns GR_TOWER_CONJ_UNKNOWN when the class is not decided (then it
    is asked again), GR_TOWER_CONJ_OTHER when none of the rules holds.
*/
static int
_tca_conj_class(int kind, slong param, const tca_t u, gr_ctx_t ctx)
{
    tca_struct cu, s;
    acb_t z;
    arb_t t;
    slong prec = gr_tower_effort_scale(GR_TOWER_DEFAULT_PREC);
    int cls = GR_TOWER_CONJ_UNKNOWN;
    int is_exp = (kind == GR_TOWER_EXP), is_log = (kind == GR_TOWER_LOG), is_root = (kind == GR_TOWER_ROOT);
    int cand_fixed, cand_anti = 0;

    acb_init(z);
    if (_tca_get_acb_impl(z, u, prec, ctx) != GR_SUCCESS || !acb_is_finite(z))
    {
        acb_clear(z);
        return GR_TOWER_CONJ_UNKNOWN;
    }

    /* what the enclosure of the argument leaves possible */
    cand_fixed = arb_contains_zero(acb_imagref(z));
    if (is_exp)
        cand_anti = arb_contains_zero(acb_realref(z));
    else if (is_log || is_root)
    {
        arb_init(t);
        acb_abs(t, z, prec);
        arb_sub_ui(t, t, 1, prec);
        cand_anti = arb_contains_zero(t);
        arb_clear(t);
    }

    if (!cand_fixed && !cand_anti)
    {
        acb_clear(z);
        return GR_TOWER_CONJ_OTHER;
    }

    _tca_init(&cu, ctx);
    _tca_init(&s, ctx);

    if (_tca_conj(&cu, u, ctx) == GR_SUCCESS)
    {
        truth_t fixed = T_FALSE, anti = T_FALSE;

        if (cand_fixed)
            fixed = (_tca_sub(&s, &cu, u, ctx) == GR_SUCCESS) ? _tca_is_zero(&s, ctx) : T_UNKNOWN;
        if (fixed != T_TRUE && cand_anti)
        {
            if (is_exp)
                anti = (_tca_add(&s, &cu, u, ctx) == GR_SUCCESS) ? _tca_is_zero(&s, ctx) : T_UNKNOWN;
            else
                anti = (_tca_mul(&s, &cu, u, ctx) == GR_SUCCESS) ? _tca_is_one(&s, ctx) : T_UNKNOWN;
        }

        if (fixed == T_TRUE)
        {
            if (is_exp)
                cls = GR_TOWER_CONJ_FIXED;
            else if (is_log || is_root)
            {
                /* (u is real: its sign is that of the real part of the
                   enclosure; on the cut the image is not a monomial,
                   except for the square root) */
                if (arb_is_positive(acb_realref(z)))
                    cls = GR_TOWER_CONJ_FIXED;
                else if (arb_is_negative(acb_realref(z)))
                    cls = (is_root && param == 2) ? GR_TOWER_CONJ_NEG : GR_TOWER_CONJ_OTHER;
            }
            else
            {
                /* a special function at a real point: real where the
                   function is real (the generator is the value at the
                   real point, see gr_tower_gen_struct.arg_real) */
                arb_zero(acb_imagref(z));
                cls = _gr_tower_special_real_at(kind, param, z, prec) ? GR_TOWER_CONJ_FIXED : GR_TOWER_CONJ_OTHER;
            }
        }
        else if (anti == T_TRUE)
            cls = is_log ? GR_TOWER_CONJ_NEG : GR_TOWER_CONJ_INV;
        else if (fixed == T_FALSE && anti == T_FALSE)
            cls = GR_TOWER_CONJ_OTHER;
    }

    _tca_clear(&cu, ctx);
    _tca_clear(&s, ctx);
    acb_clear(z);
    return cls;
}

/* whether the class of the generator g can be asked for */
static int
_conj_class_eligible(const gr_tower_gen_struct * g)
{
    int k = g->def_kind;
    if (g->arg.mctx == NULL || g->num_xargs != 0)
        return 0;
    if (g->kind != GR_TOWER_ALGEBRAIC && g->kind != k)
        return 0;
    return k == GR_TOWER_EXP || k == GR_TOWER_LOG || k == GR_TOWER_ROOT ||
           (GR_TOWER_KIND_IS_SPECIAL(k) && k != GR_TOWER_CONSTANT && k != GR_TOWER_HYPGEOM &&
            k != GR_TOWER_JACOBI_THETA && k != GR_TOWER_HURWITZ_ZETA);
}

/* The image of the generator with definition order d under conjugation
   when it is a monomial in the generator: sets *ord to the order of a
   root of unity, or *cls to GR_TOWER_CONJ_INV or GR_TOWER_CONJ_NEG (as
   for i), or neither for a fixed generator, and returns 1;
   returns 0 if the image is not known to be of this form. */
static int
_conj_monomial_gen(ulong * ord, int * cls, gr_tower_struct * T, slong d)
{
    const gr_tower_gen_struct * g = GR_TOWER_GEN(T, d);

    *ord = 0;
    *cls = 0;
    if (_tca_gen_is_i(T, d))
        *cls = GR_TOWER_CONJ_NEG;
    else if (g->kind == GR_TOWER_ALGEBRAIC && g->def_kind == GR_TOWER_ROOT_OF_UNITY)
        *ord = g->def_param;
    else if (g->conj_kind == GR_TOWER_CONJ_INV || g->conj_kind == GR_TOWER_CONJ_NEG)
        *cls = g->conj_kind;
    else if (g->conj_kind == GR_TOWER_CONJ_FIXED || _gen_is_real(T, d))
        ;
    else
        return 0;
    return 1;
}

/* img (the generator, on input) = its image with the order ord or the
   class cls of _conj_monomial_gen */
static int
_conj_monomial_image(fmpz_mpoly_q_t img, ulong ord, int cls, gr_tower_flat_struct * F)
{
    int status = GR_SUCCESS;

    if (ord != 0)
    {
        /* the conjugate of a root of unity is its inverse */
        fmpz_mpoly_pow_ui(fmpz_mpoly_q_numref(img), fmpz_mpoly_q_numref(img), ord - 1, F->mctx);
        status = gr_tower_flat_reduce(img, F);
    }
    else if (cls == GR_TOWER_CONJ_INV)
        fmpz_mpoly_q_inv(img, img, F->mctx);
    else if (cls == GR_TOWER_CONJ_NEG)
        fmpz_mpoly_q_neg(img, img, F->mctx);
    return status;
}

static int
_tca_conj_attempt(tca_t res, const tca_t x_in, int * layout_changed, int monomial_only, gr_ctx_t ctx)
{
    tca_struct * x = (tca_struct *) x_in;
    gr_tower_flat_struct * F;
    gr_tower_struct * T;
    fmpz_mpoly_q_struct ** imgs;
    tca_struct ** limgs = NULL;
    ulong * ids = NULL;
    fmpz_mpoly_q_t r;
    int * used;
    slong d, nvars;
    int simple = 1;
    int status = GR_SUCCESS;

    *layout_changed = 0;
    x = _tca_flat_view(x);
    F = x->F;
    T = F->T;
    gr_tower_flat_ensure(F);

    nvars = F->cap;
    used = flint_malloc(sizeof(int) * nvars);
    fmpz_mpoly_q_used_vars(used, &x->elem.flat.data, F->mctx);

    /* The classes of the generators which have none yet (see
       _tca_conj_class). They are decided with the conjugates of the
       arguments, which may extend the tower: the attempt starts over
       in that case, with the classes recorded. */
    {
        slong npend = 0, k;
        ulong * pid = NULL;
        slong * pd = NULL, * pparam = NULL;
        int * pkind = NULL, * pcls = NULL;
        tca_struct * pu = NULL;

        for (d = 0; d < T->num_gens; d++)
        {
            const gr_tower_gen_struct * g = GR_TOWER_GEN(T, d);
            ulong o;
            int c;

            if (!used[GR_TOWER_FLAT_VAR_D(F, d)] || g->conj_kind != GR_TOWER_CONJ_UNKNOWN ||
                    !_conj_class_eligible(g) || _conj_monomial_gen(&o, &c, T, d) ||
                    _conj_cache_find(g->def_id, ctx) != NULL)
                continue;

            if (pid == NULL)
            {
                pid = flint_malloc(sizeof(ulong) * T->num_gens);
                pd = flint_malloc(sizeof(slong) * T->num_gens);
                pparam = flint_malloc(sizeof(slong) * T->num_gens);
                pkind = flint_malloc(sizeof(int) * T->num_gens);
                pcls = flint_malloc(sizeof(int) * T->num_gens);
                pu = flint_malloc(sizeof(tca_struct) * T->num_gens);
            }
            pid[npend] = g->def_id;
            pd[npend] = d;
            pkind[npend] = g->def_kind;
            pparam[npend] = g->def_param;
            _tca_init(pu + npend, ctx);
            _tca_set_flat(pu + npend, F, &g->arg.data, g->arg.mctx, ctx);
            npend++;
        }

        if (npend != 0)
        {
            ulong layout = F->layout_version;
            ulong version = T->version;
            const fmpz_mpoly_ctx_struct * mctx0 = F->mctx;
            gr_tower_flat_struct * F0 = F;
            int changed;

            /* (F, T and the generators are not read while the classes
               are computed: the conjugations may extend the tower) */
            for (k = 0; k < npend; k++)
                pcls[k] = _tca_conj_class(pkind[k], pparam[k], pu + k, ctx);

            x = _tca_flat_view(x);
            F = x->F;
            T = F->T;
            gr_tower_flat_ensure(F);
            changed = (F != F0 || F->layout_version != layout || F->mctx != mctx0 || T->version != version);

            for (k = 0; k < npend; k++)
            {
                slong dd = changed ? ((pid[k] != 0) ? gr_tower_find_def_order(T, pid[k]) : -1) : pd[k];
                if (dd >= 0 && dd < T->num_gens && GR_TOWER_GEN(T, dd)->conj_kind == GR_TOWER_CONJ_UNKNOWN &&
                        GR_TOWER_GEN(T, dd)->def_kind == pkind[k])
                    GR_TOWER_GEN(T, dd)->conj_kind = pcls[k];
                _tca_clear(pu + k, ctx);
            }

            flint_free(pid);
            flint_free(pd);
            flint_free(pparam);
            flint_free(pkind);
            flint_free(pcls);
            flint_free(pu);

            if (changed)
            {
                flint_free(used);
                *layout_changed = 1;
                return GR_UNABLE;
            }
        }
    }

    imgs = flint_calloc(nvars, sizeof(fmpz_mpoly_q_struct *));

    /* substitutions within the tower */
    for (d = 0; d < T->num_gens; d++)
    {
        slong v = GR_TOWER_FLAT_VAR_D(F, d);
        ulong o;
        int c;

        if (!used[v])
            continue;

        imgs[v] = flint_malloc(sizeof(fmpz_mpoly_q_struct));
        fmpz_mpoly_q_init(imgs[v], F->mctx);
        fmpz_mpoly_q_gen(imgs[v], v, F->mctx);

        if (!_conj_monomial_gen(&o, &c, T, d))
            simple = 0;
        else
            status |= _conj_monomial_image(imgs[v], o, c, F);
    }

    if (status == GR_SUCCESS && simple)
    {
        /* (every generator has a monomial image: the conjugate is a map
           of exponents, e -> -e mod the order for the roots of unity and
           e -> -e for the inverted generators, with signs for the
           negated ones, reduced once -- rather than a composition with
           the dense polynomials zeta^(n-1), or with fractions) */
        ulong * ord = flint_calloc(nvars, sizeof(ulong));
        int * cls = flint_calloc(nvars, sizeof(int));
        slong * sn = flint_calloc(nvars, sizeof(slong));
        slong * sd = flint_calloc(nvars, sizeof(slong));
        int inverted = 0, cyclic = 0, alg_inverted = 0;

        for (d = 0; d < T->num_gens; d++)
        {
            slong v = GR_TOWER_FLAT_VAR_D(F, d);
            if (!used[v])
                continue;
            (void) _conj_monomial_gen(ord + v, cls + v, T, d);
            if (cls[v] == GR_TOWER_CONJ_INV)
            {
                inverted = 1;
                if (GR_TOWER_GEN(T, d)->kind == GR_TOWER_ALGEBRAIC)
                    alg_inverted = 1;
            }
            if (ord[v] != 0)
                cyclic = 1;
        }
        fmpz_mpoly_q_init(r, F->mctx);
        _flat_conj_exponents(fmpz_mpoly_q_numref(r), sn, fmpz_mpoly_q_numref(&x->elem.flat.data), ord, cls, F->mctx);
        _flat_conj_exponents(fmpz_mpoly_q_denref(r), sd, fmpz_mpoly_q_denref(&x->elem.flat.data), ord, cls, F->mctx);
        if (inverted)
        {
            /* N(1/t)/D(1/t) = t^(deg D - deg N) N'/D' */
            ulong * en = flint_calloc(nvars, sizeof(ulong));
            ulong * ed = flint_calloc(nvars, sizeof(ulong));
            fmpz_mpoly_t m;
            int mn = 0, md = 0;
            slong v;
            for (v = 0; v < nvars; v++)
            {
                if (sd[v] > sn[v])
                {
                    en[v] = sd[v] - sn[v];
                    mn = 1;
                }
                else if (sn[v] > sd[v])
                {
                    ed[v] = sn[v] - sd[v];
                    md = 1;
                }
            }
            fmpz_mpoly_init(m, F->mctx);
            if (mn)
            {
                fmpz_mpoly_zero(m, F->mctx);
                fmpz_mpoly_set_coeff_ui_ui(m, 1, en, F->mctx);
                fmpz_mpoly_mul(fmpz_mpoly_q_numref(r), fmpz_mpoly_q_numref(r), m, F->mctx);
            }
            if (md)
            {
                fmpz_mpoly_zero(m, F->mctx);
                fmpz_mpoly_set_coeff_ui_ui(m, 1, ed, F->mctx);
                fmpz_mpoly_mul(fmpz_mpoly_q_denref(r), fmpz_mpoly_q_denref(r), m, F->mctx);
            }
            fmpz_mpoly_clear(m, F->mctx);
            flint_free(en);
            flint_free(ed);
        }
        /* Signs and inversions of variables are an automorphism of the
           ring of Laurent polynomials: the images of a coprime numerator
           and denominator are coprime up to monomials, which the shifts
           have removed (each image has a term without each inverted
           variable), so that the fraction is canonical up to its sign.
           The map of exponents of a root of unity is not a map of
           polynomials, and its result is canonicalised. */
        if (cyclic)
            fmpz_mpoly_q_canonicalise(r, F->mctx);
        else if (fmpz_sgn(fmpz_mpoly_q_denref(r)->coeffs) < 0)
        {
            fmpz_mpoly_neg(fmpz_mpoly_q_numref(r), fmpz_mpoly_q_numref(r), F->mctx);
            fmpz_mpoly_neg(fmpz_mpoly_q_denref(r), fmpz_mpoly_q_denref(r), F->mctx);
        }
        FLINT_ASSERT(fmpz_mpoly_q_is_canonical(r, F->mctx));
        if (alg_inverted && !fmpz_mpoly_is_fmpz(fmpz_mpoly_q_denref(r), F->mctx))
        {
            /* An inverted algebraic generator (a root of a number of
               absolute value one) may be left in the denominator: the
               quotient is formed by the division of the field, which
               gives the form that the arithmetic gives. (The division
               may extend the tower: nothing of F is read after it.) */
            tca_struct nn, dd;
            fmpz_mpoly_q_t one;
            _tca_init(&nn, ctx);
            _tca_init(&dd, ctx);
            fmpz_mpoly_q_init(one, F->mctx);
            fmpz_mpoly_q_one(one, F->mctx);
            fmpz_mpoly_swap(fmpz_mpoly_q_numref(one), fmpz_mpoly_q_denref(r), F->mctx);   /* one = D', r = N'/1 */
            fmpz_mpoly_one(fmpz_mpoly_q_denref(r), F->mctx);
            fmpz_mpoly_q_canonicalise(r, F->mctx);
            fmpz_mpoly_q_canonicalise(one, F->mctx);
            _tca_set_flat(&nn, F, r, F->mctx, ctx);
            _tca_set_flat(&dd, F, one, F->mctx, ctx);
            fmpz_mpoly_q_clear(one, F->mctx);
            status = _tca_div(res, &nn, &dd, ctx);
            _tca_clear(&nn, ctx);
            _tca_clear(&dd, ctx);
        }
        else
        {
            status = gr_tower_flat_reduce(r, F);
            if (status == GR_SUCCESS)
                _tca_install(res, F, r, ctx);
        }
        fmpz_mpoly_q_clear(r, F->mctx);
        flint_free(ord);
        flint_free(cls);
        flint_free(sn);
        flint_free(sd);
    }
    else if (status == GR_SUCCESS && monomial_only)
    {
        /* (the caller wants the map of exponents or nothing) */
        status = GR_UNABLE;
    }
    else if (status == GR_SUCCESS)
    {
        /* images as elements of the field */
        tca_struct num, den, u, cu;
        ulong layout = F->layout_version;
        ulong version = T->version;
        const fmpz_mpoly_ctx_struct * mctx0 = F->mctx;   /* (the capacity may grow without a new layout version) */

        limgs = flint_calloc(nvars, sizeof(tca_struct *));

        /* the generators in the moduli of algebraic generators over
           transcendental ones get images too (in definition order, before
           the generators whose conjugates need them) */
        {
            int * tdep = flint_calloc(T->num_gens, sizeof(int));
            slong * var2d = flint_malloc(sizeof(slong) * nvars);
            int * uv = flint_malloc(sizeof(int) * nvars);
            slong w;
            for (w = 0; w < nvars; w++)
                var2d[w] = -1;
            for (d = 0; d < T->num_gens; d++)
                var2d[GR_TOWER_FLAT_VAR_D(F, d)] = d;
            for (d = 0; d < T->num_gens; d++)
            {
                const gr_tower_gen_struct * g = GR_TOWER_GEN(T, d);
                if (g->kind != GR_TOWER_ALGEBRAIC)
                {
                    tdep[d] = 1;
                    continue;
                }
                fmpz_mpoly_used_vars(uv, _gr_tower_flat_ideal_elem(F, g->index), F->mctx);
                for (w = 0; w < nvars; w++)
                    if (uv[w] && var2d[w] >= 0 && var2d[w] != d && tdep[var2d[w]])
                        tdep[d] = 1;
            }
            for (d = T->num_gens - 1; d >= 0; d--)
            {
                const gr_tower_gen_struct * g = GR_TOWER_GEN(T, d);
                ulong o;
                int c;
                if (!used[GR_TOWER_FLAT_VAR_D(F, d)] || g->kind != GR_TOWER_ALGEBRAIC || !tdep[d] ||
                    _conj_monomial_gen(&o, &c, T, d))
                    continue;
                fmpz_mpoly_used_vars(uv, _gr_tower_flat_ideal_elem(F, g->index), F->mctx);
                for (w = 0; w < nvars; w++)
                    if (uv[w] && var2d[w] >= 0)
                        used[w] = 1;
            }
            flint_free(tdep);
            flint_free(var2d);
            flint_free(uv);

            /* (substitution images of the added generators, as above) */
            for (d = 0; d < T->num_gens; d++)
            {
                slong v = GR_TOWER_FLAT_VAR_D(F, d);
                if (!used[v] || imgs[v] != NULL)
                    continue;
                imgs[v] = flint_malloc(sizeof(fmpz_mpoly_q_struct));
                fmpz_mpoly_q_init(imgs[v], F->mctx);
                fmpz_mpoly_q_gen(imgs[v], v, F->mctx);
                {
                    ulong o;
                    int c;
                    if (_conj_monomial_gen(&o, &c, T, d))
                        status |= _conj_monomial_image(imgs[v], o, c, F);
                }
            }
        }

        _tca_init(&num, ctx);
        _tca_init(&den, ctx);
        _tca_init(&u, ctx);
        _tca_init(&cu, ctx);

        ids = flint_calloc(nvars, sizeof(ulong));

        for (d = 0; d < T->num_gens && status == GR_SUCCESS; d++)
        {
            slong v = GR_TOWER_FLAT_VAR_D(F, d);
            const gr_tower_gen_struct * g = GR_TOWER_GEN(T, d);
            const tca_struct * hit = NULL;
            ulong id = g->def_id;
            ulong mo;
            int mc;
            int trivial = 0;

            if (!used[v])
                continue;

            limgs[v] = flint_malloc(sizeof(tca_struct));
            _tca_init(limgs[v], ctx);

            if (_conj_monomial_gen(&mo, &mc, T, d))
            {
                _tca_set_flat(limgs[v], F, imgs[v], F->mctx, ctx);
                trivial = 1;
            }
            else if (g->kind == GR_TOWER_PI)
            {
                _tca_set_gen_d(limgs[v], F, d, ctx);
                trivial = 1;
            }
            else if ((hit = _conj_cache_find(g->def_id, ctx)) != NULL)
            {
                status = _tca_set(limgs[v], hit, ctx);
            }
            else if ((g->kind == GR_TOWER_EXP || (g->kind == GR_TOWER_ALGEBRAIC && g->def_kind == GR_TOWER_EXP)) && g->arg.mctx != NULL)
            {
                /* (also an exponential which became algebraic, a radical
                   over other generators: conjugated by its definition) */
                _tca_set_flat(&u, F, &g->arg.data, g->arg.mctx, ctx);
                status = _tca_conj(&cu, &u, ctx);
                if (status == GR_SUCCESS)
                    status = _tca_exp_log(limgs[v], &cu, GR_TOWER_EXP, ctx);
            }
            else if (g->kind == GR_TOWER_LOG || (g->kind == GR_TOWER_ALGEBRAIC && g->def_kind == GR_TOWER_LOG) ||
                     (g->kind == GR_TOWER_ALGEBRAIC && g->def_kind == GR_TOWER_ROOT && g->arg.mctx != NULL))
            {
                int real_undecided;
                int cut = _flat_on_cut(&real_undecided, &g->arg.data, g->arg.mctx, F, gr_tower_effort_scale(GR_TOWER_DEFAULT_PREC));
                int is_log = (g->kind == GR_TOWER_LOG || g->def_kind == GR_TOWER_LOG);

                if (cut == 1)
                {
                    /* on the negative real axis */
                    _tca_set_gen_d(limgs[v], F, d, ctx);
                    if (is_log)
                    {
                        status = _tca_pi(&u, ctx);
                        status |= _tca_i(&cu, ctx);
                        status |= _tca_mul(&u, &u, &cu, ctx);
                        status |= gr_mul_ui(&u, &u, 2, ctx);
                        status |= _tca_sub(limgs[v], limgs[v], &u, ctx);
                    }
                    else
                    {
                        status = _tca_root_of_unity(&u, -1, g->def_param, ctx);
                        status |= _tca_mul(limgs[v], limgs[v], &u, ctx);
                    }
                }
                else if (cut == -1)
                {
                    /* (g may be a dangling pointer after the recursive
                       conjugation, which may extend the tower) */
                    ulong def_param = g->def_param;
                    _tca_set_flat(&u, F, &g->arg.data, g->arg.mctx, ctx);
                    status = _tca_conj(&cu, &u, ctx);
                    if (status == GR_SUCCESS)
                    {
                        if (is_log)
                            status = _tca_exp_log(limgs[v], &cu, GR_TOWER_LOG, ctx);
                        else
                            status = _tca_root_ui(limgs[v], &cu, def_param, ctx);
                    }
                }
                else if (real_undecided)
                {
                    /* (more precision decides) */
                    _gr_tower_hit();
                    status = GR_UNABLE;
                }
                else
                {
                    /* The enclosure has a negative real part and an
                       imaginary part containing zero: the argument is
                       on the cut if it is real, which no enclosure
                       shows for a real number written with non-real
                       generators (sqrt(cos(19 pi/26)), the cosine being
                       -zeta^8 i + zeta^5 i for zeta = e^(2 pi i/13)).
                       The exact test decides. (g, F and d are not used
                       after it: it conjugates, which may extend the
                       tower.) */
                    ulong def_param = g->def_param;
                    truth_t re;

                    _tca_set_gen_d(limgs[v], F, d, ctx);
                    _tca_set_flat(&u, F, &g->arg.data, g->arg.mctx, ctx);
                    re = _tca_is_real_exact(&u, ctx);

                    if (re == T_TRUE)
                    {
                        if (is_log)
                        {
                            status = _tca_pi(&u, ctx);
                            status |= _tca_i(&cu, ctx);
                            status |= _tca_mul(&u, &u, &cu, ctx);
                            status |= gr_mul_ui(&u, &u, 2, ctx);
                            status |= _tca_sub(limgs[v], limgs[v], &u, ctx);
                        }
                        else
                        {
                            status = _tca_root_of_unity(&u, -1, def_param, ctx);
                            status |= _tca_mul(limgs[v], limgs[v], &u, ctx);
                        }
                    }
                    else if (re == T_FALSE)
                    {
                        status = _tca_conj(&cu, &u, ctx);
                        if (status == GR_SUCCESS)
                        {
                            if (is_log)
                                status = _tca_exp_log(limgs[v], &cu, GR_TOWER_LOG, ctx);
                            else
                                status = _tca_root_ui(limgs[v], &cu, def_param, ctx);
                        }
                    }
                    else
                    {
                        status = GR_UNABLE;
                    }
                }
            }
            else if ((g->kind == GR_TOWER_JACOBI_THETA || (g->kind == GR_TOWER_ALGEBRAIC && g->def_kind == GR_TOWER_JACOBI_THETA)) &&
                     g->arg.mctx != NULL && g->num_xargs == 1)
            {
                /* conj(theta_j(z, tau)) = theta_j(conj(z), -conj(tau)) */
                slong param = g->def_param;
                tca_struct cargs[2];
                _tca_init(cargs, ctx);
                _tca_init(cargs + 1, ctx);
                _tca_set_flat(cargs, F, &g->arg.data, g->arg.mctx, ctx);
                _tca_set_flat(cargs + 1, F, &g->xargs[0].data, g->xargs[0].mctx, ctx);
                status = _tca_conj(cargs, cargs, ctx);
                if (status == GR_SUCCESS)
                    status = _tca_conj(cargs + 1, cargs + 1, ctx);
                if (status == GR_SUCCESS)
                    status = _tca_neg(cargs + 1, cargs + 1, ctx);
                if (status == GR_SUCCESS)
                    status = _tca_special_multi(limgs[v], GR_TOWER_JACOBI_THETA, param, cargs, 2, ctx);
                _tca_clear(cargs, ctx);
                _tca_clear(cargs + 1, ctx);
            }
            else if ((g->kind == GR_TOWER_HURWITZ_ZETA || (g->kind == GR_TOWER_ALGEBRAIC && g->def_kind == GR_TOWER_HURWITZ_ZETA)) &&
                     g->arg.mctx != NULL && g->num_xargs == 1)
            {
                /* conj(zeta(s, a)) = zeta(conj(s), conj(a)) (Re(a) > 0) */
                tca_struct cargs[2];
                _tca_init(cargs, ctx);
                _tca_init(cargs + 1, ctx);
                _tca_set_flat(cargs, F, &g->arg.data, g->arg.mctx, ctx);
                _tca_set_flat(cargs + 1, F, &g->xargs[0].data, g->xargs[0].mctx, ctx);
                status = _tca_conj(cargs, cargs, ctx);
                if (status == GR_SUCCESS)
                    status = _tca_conj(cargs + 1, cargs + 1, ctx);
                if (status == GR_SUCCESS)
                    status = _tca_special_multi(limgs[v], GR_TOWER_HURWITZ_ZETA, 0, cargs, 2, ctx);
                _tca_clear(cargs, ctx);
                _tca_clear(cargs + 1, ctx);
            }
            else if ((g->kind == GR_TOWER_HYPGEOM || (g->kind == GR_TOWER_ALGEBRAIC && g->def_kind == GR_TOWER_HYPGEOM)) &&
                     g->arg.mctx != NULL)
            {
                /* conj(pFq(a; b; z)) = pFq(conj(a); conj(b); conj(z)) off
                   the branch cut z >= 1 (p = q + 1). On the cut the value
                   is the limit from below, and its conjugate the limit
                   from above of the function with conjugated
                   parameters; for 2F1 the two differ by

                     F(a, b; c; z + i0) - F(a, b; c; z - i0) =
                       2 pi i Gamma(c) / (Gamma(a) Gamma(b) Gamma(c-a-b+1))
                       (z - 1)^(c-a-b) F(c-a, c-b; c-a-b+1; 1 - z)

                   (DLMF 15.2.3; for K(m) = (pi/2) F(1/2, 1/2; 1; m) this
                   is 2 i K(1 - m)). */
                slong i, n = _gr_tower_gen_num_args(g);
                slong param = g->def_param;
                tca_struct * cargs;
                int ok = 1, jump = 0;

                cargs = flint_malloc(sizeof(tca_struct) * n);
                for (i = 0; i < n; i++)
                    _tca_init(cargs + i, ctx);
                /* (g may be a dangling pointer after a recursive
                   conjugation: the arguments are read first) */
                for (i = 0; i < n; i++)
                {
                    const gr_tower_flat_elem_struct * a = _gr_tower_gen_arg_ptr(g, i);
                    _tca_set_flat(cargs + i, F, &a->data, a->mctx, ctx);
                }

                if (GR_TOWER_HYPGEOM_P(param) == GR_TOWER_HYPGEOM_Q(param) + 1)
                {
                    acb_t z;
                    slong prec = gr_tower_effort_scale(GR_TOWER_DEFAULT_PREC);
                    acb_init(z);
                    if (_tca_get_acb_impl(z, cargs, prec, ctx) != GR_SUCCESS)
                        ok = 0;
                    else if (arb_contains_zero(acb_imagref(z)))
                    {
                        arb_t t;
                        truth_t re = _tca_is_real_exact(cargs, ctx);
                        arb_init(t);
                        arb_sub_ui(t, acb_realref(z), 1, prec);
                        /* (exactly not real: off the real axis, where
                           the cut lies, however close) */
                        ok = (re == T_TRUE) ? arb_is_negative(t) : (re == T_FALSE);
                        if (re == T_TRUE && arb_is_positive(t) && param == GR_TOWER_HYPGEOM_PARAM(2, 1) && n == 4)
                            ok = jump = 1;
                        /* (undecided at this precision: a real point
                           near 1 other than 1) */
                        if (re == T_TRUE && arb_contains_zero(t) &&
                                CA_UNLIMITED(ctx) && _tca_is_one(cargs, ctx) == T_FALSE)
                            _gr_tower_hit();
                        arb_clear(t);
                    }
                    acb_clear(z);
                }

                status = ok ? GR_SUCCESS : GR_UNABLE;
                for (i = 0; i < n && status == GR_SUCCESS; i++)
                    status = _tca_conj(cargs + i, cargs + i, ctx);
                if (status == GR_SUCCESS)
                    status = _tca_special_multi(limgs[v], GR_TOWER_HYPGEOM, param, cargs, n, ctx);
                if (status == GR_SUCCESS && jump)
                {
                    /* (cargs = z, a, b, c, conjugated; num and den are
                       free until the images are combined) */
                    tca_struct e, f, args2[4];
                    _tca_init(&e, ctx);
                    _tca_init(&f, ctx);
                    for (i = 0; i < 4; i++)
                        _tca_init(args2 + i, ctx);
                    status = _tca_sub(&e, cargs + 3, cargs + 1, ctx);
                    status |= _tca_sub(&e, &e, cargs + 2, ctx);                 /* e = c - a - b */
                    status |= gr_sub_ui(&f, cargs, 1, ctx);                     /* z - 1 */
                    status |= gr_neg(args2, &f, ctx);                           /* 1 - z */
                    status |= _tca_sub(args2 + 1, cargs + 3, cargs + 1, ctx);   /* c - a */
                    status |= _tca_sub(args2 + 2, cargs + 3, cargs + 2, ctx);   /* c - b */
                    status |= gr_add_ui(args2 + 3, &e, 1, ctx);                 /* c - a - b + 1 */
                    {
                        /* m = c - a - b a negative integer: the third
                           parameter 1 + m of the function on the right
                           is a pole, and the limit of the right side is
                             (-1)^m (c-a)_(-m) (c-b)_(-m) / (-m)!
                               F(a, b; 1 - m; 1 - z)
                           in place of (z - 1)^m F(...) / Gamma(m + 1) */
                        slong m = 0, k;
                        int negint = (status == GR_SUCCESS && _tca_get_si(&m, &e, ctx) == GR_SUCCESS && m < 0);

                        if (negint && m < -64)
                            status = GR_UNABLE;
                        else if (negint)
                        {
                            status = _tca_one(&num, ctx);
                            for (k = 0; k < -m && status == GR_SUCCESS; k++)
                            {
                                status = gr_add_si(&den, args2 + 1, k, ctx);
                                status |= _tca_mul(&num, &num, &den, ctx);
                                status |= gr_add_si(&den, args2 + 2, k, ctx);
                                status |= _tca_mul(&num, &num, &den, ctx);
                                status |= gr_div_si(&num, &num, k + 1, ctx);
                            }
                            if (m & 1)
                                status |= _tca_neg(&num, &num, ctx);
                            status |= _tca_set(args2 + 1, cargs + 1, ctx);
                            status |= _tca_set(args2 + 2, cargs + 2, ctx);
                            status |= gr_set_si(args2 + 3, 1 - m, ctx);
                        }
                        else if (status == GR_SUCCESS)
                            status = gr_pow(&num, &f, &e, ctx);                 /* (z - 1)^(c-a-b) */
                        if (status == GR_SUCCESS)
                            status = _tca_special_multi(&den, GR_TOWER_HYPGEOM, param, args2, 4, ctx);
                        if (status == GR_SUCCESS)
                            status = _tca_mul(&num, &num, &den, ctx);
                        if (status == GR_SUCCESS)
                            status = gr_gamma(&den, cargs + 3, ctx);
                        if (status == GR_SUCCESS)
                            status = _tca_mul(&num, &num, &den, ctx);
                        for (i = 1; i <= (negint ? 2 : 3) && status == GR_SUCCESS; i++)
                        {
                            status = gr_rgamma(&den, (i == 3) ? args2 + 3 : cargs + i, ctx);
                            if (status == GR_SUCCESS)
                                status = _tca_mul(&num, &num, &den, ctx);
                        }
                    }
                    if (status == GR_SUCCESS)
                    {
                        status = _tca_pi(&den, ctx);
                        status |= _tca_mul(&num, &num, &den, ctx);
                        status |= _tca_i(&den, ctx);
                        status |= _tca_mul(&num, &num, &den, ctx);
                        status |= gr_mul_ui(&num, &num, 2, ctx);
                        status |= _tca_add(limgs[v], limgs[v], &num, ctx);
                    }
                    if (status != GR_SUCCESS)
                        status = GR_UNABLE;
                    _tca_clear(&e, ctx);
                    _tca_clear(&f, ctx);
                    for (i = 0; i < 4; i++)
                        _tca_clear(args2 + i, ctx);
                }

                for (i = 0; i < n; i++)
                    _tca_clear(cargs + i, ctx);
                flint_free(cargs);
            }
            else if ((GR_TOWER_KIND_IS_SPECIAL(g->kind) || (g->kind == GR_TOWER_ALGEBRAIC && GR_TOWER_KIND_IS_SPECIAL(g->def_kind))) &&
                     (g->arg.mctx != NULL || g->def_kind == GR_TOWER_CONSTANT))
            {
                /* conj(F(u)) = F(conj(u)) (W_k: W_{-k}) away from the
                   branch cuts (on a cut, the value is not real while
                   F(conj(u)) = F(u)); the canonical form of F(conj(u))
                   is computed by the special function itself */
                int kind = g->def_kind;
                slong param = g->def_param;
                slong lw_param = 0;
                int ok = 1, lw = 0, ell = 0;

                if (kind != GR_TOWER_CONSTANT)
                    _tca_set_flat(&u, F, &g->arg.data, g->arg.mctx, ctx);

                if (kind == GR_TOWER_POLYLOG || kind == GR_TOWER_LAMBERTW ||
                    kind == GR_TOWER_ELLIPTIC_K || kind == GR_TOWER_ELLIPTIC_E)
                {
                    acb_t z;
                    slong prec = gr_tower_effort_scale(GR_TOWER_DEFAULT_PREC);
                    acb_init(z);
                    if (_tca_get_acb_impl(z, &u, prec, ctx) != GR_SUCCESS)
                        ok = 0;
                    else if (arb_contains_zero(acb_imagref(z)))
                    {
                        /* a real point: off the cut only if the
                           function is real there */
                        acb_t w;
                        truth_t re = _tca_is_real_exact(&u, ctx);
                        acb_init(w);
                        acb_set(w, z);
                        arb_zero(acb_imagref(w));
                        ok = (re == T_TRUE) && _gr_tower_special_real_at(kind, param, w, prec);

                        /* A real point where W_k is not real. For u > 0
                           (k != 0) it is off the cut: conj(W_k(u)) =
                           W_{-k}(u). On the negative real axis, where the
                           value is the limit from above, the limit from
                           below is that of the branch -k - 1 from above:
                           conj(W_k(u)) = W_{-k-1}(u), for u < -1/e and
                           every k, and for -1/e < u < 0 and k other than
                           0 and -1 (which are real there). */
                        if (!ok && re == T_TRUE && kind == GR_TOWER_LAMBERTW)
                        {
                            arb_t t;
                            arb_init(t);
                            arb_const_e(t, prec);
                            arb_inv(t, t, prec);
                            arb_add(t, t, acb_realref(w), prec);    /* u + 1/e */
                            if (arb_is_positive(acb_realref(w)) && param != 0)
                            {
                                lw = 1;
                                lw_param = -param;
                            }
                            else if (arb_is_negative(t) ||
                                (arb_is_negative(acb_realref(w)) && arb_is_positive(t) && param != 0 && param != -1))
                            {
                                lw = 1;
                                lw_param = -param - 1;
                            }
                            arb_clear(t);
                            ok = lw;
                        }

                        /* K(m) and E(m) for m > 1, on the cut (with the
                           values of the limit from below):
                           Re K(m) = K(1/m)/sqrt(m) and
                           Re E(m) = sqrt(m) E(1/m) - (m - 1) K(1/m)/sqrt(m),
                           and the conjugate is 2 Re - the value */
                        if (!ok && re == T_TRUE && (kind == GR_TOWER_ELLIPTIC_K || kind == GR_TOWER_ELLIPTIC_E))
                        {
                            arb_t t;
                            arb_init(t);
                            arb_sub_ui(t, acb_realref(w), 1, prec);
                            if (arb_is_positive(t))
                                ell = 1;
                            arb_clear(t);
                            ok = ell;
                        }

                        /* (not real: off the real axis, where the cuts
                           of these functions lie) */
                        if (re == T_FALSE)
                            ok = 1;
                        acb_clear(w);
                    }
                    acb_clear(z);
                }

                if (!ok)
                    status = GR_UNABLE;
                else if (lw)
                    status = _tca_special(limgs[v], kind, lw_param, &u, ctx);   /* (u is real) */
                else if (ell)
                {
                    /* (num and den are free until the images are combined;
                       the generator first: the computations may extend
                       the tower) */
                    _tca_set_gen_d(limgs[v], F, d, ctx);
                    status = _tca_inv(&cu, &u, ctx);                                    /* 1/m */
                    if (status == GR_SUCCESS)
                        status = _tca_special(&num, GR_TOWER_ELLIPTIC_K, param, &cu, ctx);   /* K(1/m) */
                    if (status == GR_SUCCESS)
                        status = _tca_root_ui(&den, &u, 2, ctx);                        /* sqrt(m) */
                    if (status == GR_SUCCESS && kind == GR_TOWER_ELLIPTIC_K)
                    {
                        status = _tca_div(&num, &num, &den, ctx);
                    }
                    else if (status == GR_SUCCESS)
                    {
                        tca_struct e;
                        _tca_init(&e, ctx);
                        status = _tca_special(&e, GR_TOWER_ELLIPTIC_E, param, &cu, ctx);    /* E(1/m) */
                        status |= _tca_mul(&e, &e, &den, ctx);
                        status |= _tca_div(&num, &num, &den, ctx);
                        status |= gr_sub_ui(&cu, &u, 1, ctx);
                        status |= _tca_mul(&num, &num, &cu, ctx);
                        status |= _tca_sub(&num, &e, &num, ctx);
                        _tca_clear(&e, ctx);
                        if (status != GR_SUCCESS)
                            status = GR_UNABLE;
                    }
                    if (status == GR_SUCCESS)
                    {
                        status = gr_mul_ui(&num, &num, 2, ctx);
                        status |= _tca_sub(limgs[v], &num, limgs[v], ctx);
                    }
                }
                else if (kind == GR_TOWER_CONSTANT)
                    status = _tca_special(limgs[v], kind, param, NULL, ctx);
                else if (kind == GR_TOWER_MODULAR_LAMBDA)
                {
                    /* conj(lambda(tau)) = lambda(-conj(tau)) */
                    status = _tca_conj(&cu, &u, ctx);
                    if (status == GR_SUCCESS)
                        status = _tca_neg(&cu, &cu, ctx);
                    if (status == GR_SUCCESS)
                        status = _tca_special(limgs[v], kind, param, &cu, ctx);
                }
                else
                {
                    status = _tca_conj(&cu, &u, ctx);
                    /* (L(s, chi): conj = L(conj(s), conj(chi)), the
                       conjugate character chi_q(k^(-1))) */
                    if (kind == GR_TOWER_DIRICHLET_L)
                        param = GR_TOWER_DIRICHLET_PARAM(GR_TOWER_DIRICHLET_Q(param),
                            n_invmod(GR_TOWER_DIRICHLET_K(param), GR_TOWER_DIRICHLET_Q(param)));
                    if (status == GR_SUCCESS)
                        status = _tca_special(limgs[v], kind, (kind == GR_TOWER_LAMBERTW) ? -param : param, &cu, ctx);
                }
            }
            else if (g->kind == GR_TOWER_ALGEBRAIC)
            {
                /* an algebraic number: conjugate as a qqbar; the conjugate
                   is a root of the same polynomial and is absorbed into F
                   next to the generator */
                qqbar_t q;
                qqbar_init(q);
                _tca_set_gen_d(&u, F, d, ctx);
                status = _tca_get_qqbar(q, &u, ctx);
                if (status == GR_SUCCESS)
                {
                    qqbar_conj(q, q);
                    status = _tca_set_qqbar(limgs[v], q, ctx);
                }
                else
                {
                    /* over transcendental generators: a root of the
                       conjugated modulus */
                    status = _tca_conj_alg_gen(limgs[v], F, d, nvars, limgs, ctx);
                }
                qqbar_clear(q);
            }
            else
                status = GR_UNABLE;

            /* the image computations may extend or refine the tower: the
               variables (and the arrays indexed by them) are then stale;
               start over */
            if (status == GR_SUCCESS && (F->layout_version != layout || F->mctx != mctx0 || T->version != version))
            {
                *layout_changed = 1;
                status = GR_UNABLE;
            }

            /* (only an image computed in an unchanged layout: the
               computation read F and g while it ran; g itself is not
               used here) */
            if (status == GR_SUCCESS && id != 0 && hit == NULL && !trivial)
            {
                _conj_cache_store(id, limgs[v], ctx);
                ids[v] = id;
            }
        }

        /* the computations above may have changed the layout of F, or
           refined its moduli (so that x, reduced, may involve generators
           it did not involve before, without images): the caller starts
           over in that case */
        if (status == GR_SUCCESS && (F->layout_version != layout || F->mctx != mctx0 || T->version != version))
        {
            *layout_changed = 1;
            status = GR_UNABLE;
        }

        if (status == GR_SUCCESS)
        {
            x = _tca_flat_view(x);
            /* every variable of x must have an image */
            fmpz_mpoly_q_used_vars(used, &x->elem.flat.data, F->mctx);
            for (d = 0; d < nvars; d++)
                if (used[d] && limgs[d] == NULL)
                    status = GR_UNABLE;
        }

        if (status == GR_SUCCESS)
        {
            /* (a copy of the data: x itself may be updated by the
               operations below, which would move it to another context) */
            /* The generators with monomial images are conjugated by the
               map of exponents, within the numerator and the
               denominator; these are then evaluated at the images of
               the other generators only, the terms grouped by their
               exponents in those. (Term by term, with an operation of
               the field for each: an element of a thousand terms in
               which one logarithm of a Gaussian prime occurs took
               seconds.) */
            fmpz_mpoly_q_t xd;
            const fmpz_mpoly_ctx_struct * xctx = x->elem.flat.mctx;
            ulong * ord = flint_calloc(nvars, sizeof(ulong));
            int * cls = flint_calloc(nvars, sizeof(int));
            int * ident = flint_calloc(nvars, sizeof(int));
            slong * sn = flint_calloc(nvars, sizeof(slong));
            slong * sd = flint_calloc(nvars, sizeof(slong));
            ulong * en = flint_calloc(nvars, sizeof(ulong));
            ulong * ed = flint_calloc(nvars, sizeof(ulong));
            int mn = 0, md = 0;
            slong w;

            for (d = 0; d < T->num_gens; d++)
            {
                slong v = GR_TOWER_FLAT_VAR_D(F, d);
                if (used[v])
                    ident[v] = _conj_monomial_gen(ord + v, cls + v, T, d);
            }

            fmpz_mpoly_q_init(xd, xctx);
            _flat_conj_exponents(fmpz_mpoly_q_numref(xd), sn, fmpz_mpoly_q_numref(&x->elem.flat.data), ord, cls, xctx);
            _flat_conj_exponents(fmpz_mpoly_q_denref(xd), sd, fmpz_mpoly_q_denref(&x->elem.flat.data), ord, cls, xctx);
            for (w = 0; w < nvars; w++)
            {
                if (sd[w] > sn[w])
                {
                    en[w] = sd[w] - sn[w];
                    mn = 1;
                }
                else if (sn[w] > sd[w])
                {
                    ed[w] = sn[w] - sd[w];
                    md = 1;
                }
            }
            if (mn || md)
            {
                fmpz_mpoly_t m;
                fmpz_mpoly_init(m, xctx);
                if (mn)
                {
                    fmpz_mpoly_set_coeff_ui_ui(m, 1, en, xctx);
                    fmpz_mpoly_mul(fmpz_mpoly_q_numref(xd), fmpz_mpoly_q_numref(xd), m, xctx);
                }
                if (md)
                {
                    fmpz_mpoly_zero(m, xctx);
                    fmpz_mpoly_set_coeff_ui_ui(m, 1, ed, xctx);
                    fmpz_mpoly_mul(fmpz_mpoly_q_denref(xd), fmpz_mpoly_q_denref(xd), m, xctx);
                }
                fmpz_mpoly_clear(m, xctx);
            }

            status = _tca_eval_poly_ident(&num, fmpz_mpoly_q_numref(xd), xctx, nvars, limgs, ident, F, ctx);
            if (status == GR_SUCCESS)
                status = _tca_eval_poly_ident(&den, fmpz_mpoly_q_denref(xd), xctx, nvars, limgs, ident, F, ctx);
            fmpz_mpoly_q_clear(xd, xctx);
            flint_free(ord);
            flint_free(cls);
            flint_free(ident);
            flint_free(sn);
            flint_free(sd);
            flint_free(en);
            flint_free(ed);
            if (status == GR_SUCCESS)
                status = _tca_div(res, &num, &den, ctx);

            /* the new images, in the tower of the result (num is free) */
            for (d = 0; d < nvars && status == GR_SUCCESS; d++)
            {
                if (ids[d] != 0 && limgs[d] != NULL &&
                    _tca_add(&num, limgs[d], res, ctx) == GR_SUCCESS &&
                    _tca_sub(&num, &num, res, ctx) == GR_SUCCESS)
                    _conj_cache_store(ids[d], &num, ctx);
            }
        }

        for (d = 0; d < nvars; d++)
        {
            if (limgs[d] != NULL)
            {
                _tca_clear(limgs[d], ctx);
                flint_free(limgs[d]);
            }
        }
        flint_free(limgs);
        flint_free(ids);
        _tca_clear(&num, ctx);
        _tca_clear(&den, ctx);
        _tca_clear(&u, ctx);
        _tca_clear(&cu, ctx);
    }

    for (d = 0; d < nvars; d++)
    {
        if (imgs[d] != NULL)
        {
            fmpz_mpoly_q_clear(imgs[d], F->mctx);
            flint_free(imgs[d]);
        }
    }
    flint_free(imgs);
    flint_free(used);

    return status;
}

int
_tca_conj(tca_t res, const tca_t x, gr_ctx_t ctx)
{
    int layout_changed, iter;
    int status = GR_UNABLE;

    /* conjugating the generators may adjoin new generators to the field
       (which changes the layout of the flat representation): retry with
       the extended field, where the images are already present */
    CA_CTX(ctx)->conj_depth++;
    for (iter = 0; GR_TOWER_WITHIN_N(iter + 1, 8); iter++)
    {
        status = _tca_conj_attempt(res, x, &layout_changed, 0, ctx);
        if (!(status == GR_UNABLE && layout_changed))
            break;
    }
    CA_CTX(ctx)->conj_depth--;

    return status;
}

/*
    Whether x is equal to its conjugate as an element of its tower, when
    conjugation is a map of exponents there (every generator of x has a
    monomial image): then x is real, and this was decided without an
    enclosure of x, at about the cost of copying it. A return value 0
    says nothing: the element may be real with a representation that is
    not the reduced one, or its conjugate may need the general
    construction.

    _tca_conj_map_sign returns 1 in that case, and -1 when the image of
    x under the map is -x (x is then purely imaginary).
*/
int
_tca_conj_map_sign(const tca_t x, gr_ctx_t ctx)
{
    tca_struct c;
    int layout_changed, iter, res = 0;
    int status = GR_UNABLE;

    _tca_init(&c, ctx);
    CA_CTX(ctx)->conj_depth++;
    for (iter = 0; GR_TOWER_WITHIN_N(iter + 1, 8); iter++)
    {
        status = _tca_conj_attempt(&c, x, &layout_changed, 1, ctx);
        if (!(status == GR_UNABLE && layout_changed))
            break;
    }
    CA_CTX(ctx)->conj_depth--;

    if (status == GR_SUCCESS)
    {
        const tca_struct * a = _tca_flat_view((tca_struct *) x);
        const tca_struct * b = _tca_flat_view(&c);
        if (a->F == b->F && a->elem.flat.mctx == b->elem.flat.mctx)
        {
            const fmpz_mpoly_ctx_struct * mctx = a->elem.flat.mctx;
            fmpz_mpoly_q_t t;
            int ok = 1;

            /* (x is not written to: a reduced copy when x is not reduced) */
            fmpz_mpoly_q_init(t, mctx);
            fmpz_mpoly_q_set(t, &a->elem.flat.data, mctx);
            if (a->reduced_version != a->F->ideal_version)
                ok = (gr_tower_flat_reduce(t, a->F) == GR_SUCCESS && a->F->mctx == mctx && b->elem.flat.mctx == mctx);
            if (ok)
            {
                if (fmpz_mpoly_q_equal(t, &b->elem.flat.data, mctx))
                    res = 1;
                else
                {
                    fmpz_mpoly_q_neg(t, t, mctx);
                    if (fmpz_mpoly_q_equal(t, &b->elem.flat.data, mctx))
                        res = -1;
                }
            }
            fmpz_mpoly_q_clear(t, mctx);
        }
    }
    _tca_clear(&c, ctx);
    return res;
}

int
_tca_fixed_by_conj_map(const tca_t x, gr_ctx_t ctx)
{
    return _tca_conj_map_sign(x, ctx) == 1;
}

/* -------------------------------------------------------------------- */
/* transfer between tca contexts                                        */
/* -------------------------------------------------------------------- */

/* the data of one generator of the source, read under the source lock */
typedef struct
{
    int kind;                   /* def_kind, or GR_TOWER_ALGEBRAIC for a root given by its modulus */
    slong param;
    int has_arg;
    fmpz_mpoly_q_struct arg;    /* in the snapshot context */
    slong num_xargs;            /* functions of several arguments: the others (in the snapshot context) */
    fmpz_mpoly_q_struct * xargs;
    int absolute;               /* an absolute algebraic number: q */
    qqbar_struct q;
    fmpz_mpoly_struct modulus;  /* a root of this polynomial (in the snapshot context, in variable var) */
    int has_modulus;
    acb_struct z;               /* its enclosure (256 bits) */
    slong var;
}

transfer_gen_struct;

/*
    res (in ctx) = x (in x_ctx, another tca context): the generators x
    involves (with their definitions, in definition order) are recreated
    in ctx from their definitions, and x is evaluated at the images.
    Every definition kind is transferred exactly (the same function of
    the image of the argument, with the same branch conventions, the same
    algebraic number); a root given only by its modulus over
    transcendental generators is identified among the roots of the mapped
    modulus by its enclosure (a unique overlap at increasing precision).
    The source is read under its lock, then released before anything is
    built in ctx (ctx's lock is held by the caller). Two threads
    transferring in opposite directions at once would be a deadlock; the
    contexts are therefore locked in address order and the caller's lock
    on ctx is taken recursively.
*/
int
_tca_transfer(tca_t res, const tca_t x_in, gr_ctx_t x_ctx, gr_ctx_t ctx)
{
    tca_struct * x = (tca_struct *) x_in;
    gr_tower_flat_struct * F;
    gr_tower_struct * T;
    fmpz_mpoly_ctx_struct * mctx;
    fmpz_mpoly_q_t data;
    transfer_gen_struct * gens = NULL;
    tca_struct ** imgs = NULL;
    slong * var_of = NULL;
    int * need = NULL, * clos = NULL, * used = NULL;
    slong G, nvars, d, e, v;
    int status = GR_SUCCESS;

    /* ---- the source, under its lock ---- */
    _tca_lock(x_ctx);
    x = _tca_flat_view(x);
    F = x->F;
    T = F->T;
    gr_tower_flat_ensure(F);
    mctx = F->mctx;
    G = T->num_gens;
    nvars = F->cap;

    fmpz_mpoly_q_init(data, mctx);
    if (x->elem.flat.mctx == mctx)
        fmpz_mpoly_q_set(data, &x->elem.flat.data, mctx);
    else
        gr_tower_flat_convert(data, &x->elem.flat.data, x->elem.flat.mctx, F);

    used = flint_calloc(nvars, sizeof(int));
    need = flint_calloc(FLINT_MAX(G, 1), sizeof(int));
    clos = flint_calloc(FLINT_MAX(G * G, 1), sizeof(int));
    var_of = flint_malloc(sizeof(slong) * FLINT_MAX(G, 1));
    fmpz_mpoly_q_used_vars(used, data, mctx);
    for (d = 0; d < G; d++)
    {
        var_of[d] = GR_TOWER_FLAT_VAR_D(F, d);
        clos[d * G + d] = 1;
        _gr_tower_involved_gens_closure(clos + d * G, T);
    }
    for (d = 0; d < G; d++)
        if (used[var_of[d]])
            for (e = 0; e < G; e++)
                if (clos[d * G + e])
                    need[e] = 1;

    gens = flint_calloc(FLINT_MAX(G, 1), sizeof(transfer_gen_struct));
    for (d = 0; d < G && status == GR_SUCCESS; d++)
    {
        const gr_tower_gen_struct * g = GR_TOWER_GEN(T, d);
        transfer_gen_struct * r = gens + d;

        if (!need[d])
            continue;
        r->kind = g->def_kind;
        r->param = g->def_param;
        r->var = var_of[d];
        if (g->arg.mctx != NULL && GR_TOWER_KIND_HAS_ARG(g->def_kind))
        {
            fmpz_mpoly_q_init(&r->arg, mctx);
            gr_tower_flat_convert(&r->arg, &g->arg.data, g->arg.mctx, F);
            r->has_arg = 1;
            if (g->num_xargs > 0)
            {
                slong i;
                r->num_xargs = g->num_xargs;
                r->xargs = flint_malloc(sizeof(fmpz_mpoly_q_struct) * g->num_xargs);
                for (i = 0; i < g->num_xargs; i++)
                {
                    fmpz_mpoly_q_init(r->xargs + i, mctx);
                    gr_tower_flat_convert(r->xargs + i, &g->xargs[i].data, g->xargs[i].mctx, F);
                }
            }
        }
        else if (g->def_kind == GR_TOWER_ROOT && g->arg.mctx != NULL)
        {
            fmpz_mpoly_q_init(&r->arg, mctx);
            gr_tower_flat_convert(&r->arg, &g->arg.data, g->arg.mctx, F);
            r->has_arg = 1;
        }
        else if (g->def_kind == GR_TOWER_ALGEBRAIC && g->kind == GR_TOWER_ALGEBRAIC)
        {
            /* a root: an absolute algebraic number, or a root of its
               modulus over transcendental generators */
            int absolute = 1;
            for (e = 0; e < G; e++)
                if (clos[d * G + e] && GR_TOWER_GEN(T, e)->kind != GR_TOWER_ALGEBRAIC)
                    absolute = 0;
            if (absolute)
            {
                tca_struct u;
                _tca_init(&u, x_ctx);
                _tca_set_gen_d(&u, F, d, x_ctx);
                qqbar_init(&r->q);
                status = _tca_get_qqbar(&r->q, &u, x_ctx);
                r->absolute = 1;
                _tca_clear(&u, x_ctx);
                /* (the tower may have moved to a new context) */
                gr_tower_flat_ensure(F);
                if (F->mctx != mctx)
                    status = GR_UNABLE;
            }
            else
            {
                fmpz_mpoly_init(&r->modulus, mctx);
                fmpz_mpoly_set(&r->modulus, _gr_tower_flat_ideal_elem(F, g->index), mctx);
                r->has_modulus = 1;
                acb_init(&r->z);
                status = gr_tower_step_get_acb(&r->z, T, g->index, gr_tower_effort_scale(256));
            }
        }
        else if (g->def_kind == GR_TOWER_FREE)
            status = GR_UNABLE;
    }
    _tca_unlock(x_ctx);

    /* ---- the images, in ctx ---- */
    if (status == GR_SUCCESS)
    {
        tca_struct u, num, den;
        _tca_init(&u, ctx);
        _tca_init(&num, ctx);
        _tca_init(&den, ctx);
        imgs = flint_calloc(nvars, sizeof(tca_struct *));
        for (d = 0; d < G && status == GR_SUCCESS; d++)
        {
            transfer_gen_struct * r = gens + d;
            tca_struct * img;

            if (!need[d])
                continue;
            img = flint_malloc(sizeof(tca_struct));
            _tca_init(img, ctx);
            imgs[r->var] = img;

            if (r->has_arg)
            {
                status = _tca_eval_poly(&num, fmpz_mpoly_q_numref(&r->arg), mctx, nvars, imgs, ctx);
                if (status == GR_SUCCESS)
                    status = _tca_eval_poly(&den, fmpz_mpoly_q_denref(&r->arg), mctx, nvars, imgs, ctx);
                if (status == GR_SUCCESS)
                    status = _tca_div(&u, &num, &den, ctx);
                if (status != GR_SUCCESS)
                    break;
            }

            switch (r->kind)
            {
                case GR_TOWER_PI:
                    status = _tca_pi(img, ctx);
                    break;
                case GR_TOWER_ROOT_OF_UNITY:
                    status = _tca_root_of_unity(img, 1, (ulong) r->param, ctx);
                    break;
                case GR_TOWER_TAN_PI:
                    {
                        qqbar_t z;
                        qqbar_init(z);
                        status = _tca_tan_pi_gen(img, (ulong) r->param, z, ctx);
                        qqbar_clear(z);
                    }
                    break;
                case GR_TOWER_ROOT:
                    status = r->has_arg ? _tca_root_ui(img, &u, (ulong) r->param, ctx) : GR_UNABLE;
                    break;
                case GR_TOWER_EXP:
                case GR_TOWER_LOG:
                    status = r->has_arg ? _tca_exp_log(img, &u, r->kind, ctx) : GR_UNABLE;
                    break;
                case GR_TOWER_TAN:
                case GR_TOWER_ATAN:
                    status = r->has_arg ? _tca_trig_locked(img, &u, r->kind, ctx) : GR_UNABLE;
                    break;
                case GR_TOWER_CONSTANT:
                    status = _tca_special(img, r->kind, r->param, NULL, ctx);
                    break;
                case GR_TOWER_ALGEBRAIC:
                    if (r->absolute)
                        status = _tca_set_qqbar(img, &r->q, ctx);
                    else if (r->has_modulus)
                    {
                        /* the roots of the mapped modulus; the one whose
                           enclosure meets z (unique: the roots are distinct
                           and their enclosures shrink) */
                        fmpz_mpoly_univar_t uni;
                        gr_poly_t P;
                        gr_vec_t roots;
                        fmpz_vec_t mult;
                        slong i, prec, found = -1;
                        fmpz_mpoly_univar_init(uni, mctx);
                        gr_poly_init(P, ctx);
                        gr_vec_init(roots, 0, ctx);
                        fmpz_vec_init(mult, 0);
                        fmpz_mpoly_to_univar(uni, &r->modulus, r->var, mctx);
                        for (i = 0; i < uni->length && status == GR_SUCCESS; i++)
                        {
                            status = _tca_eval_poly(&num, uni->coeffs + i, mctx, nvars, imgs, ctx);
                            if (status == GR_SUCCESS)
                                status = gr_poly_set_coeff_scalar(P, fmpz_get_si(uni->exps + i), &num, ctx);
                        }
                        if (status == GR_SUCCESS)
                            status = _tca_poly_roots(roots, mult, P, 0, ctx);
                        for (prec = GR_TOWER_DEFAULT_PREC; status == GR_SUCCESS && found < 0 && GR_TOWER_WITHIN_N(prec, 256); prec *= 2)
                        {
                            acb_t w;
                            slong hits = 0, last = -1;
                            acb_init(w);
                            for (i = 0; i < roots->length; i++)
                            {
                                if (_tca_get_acb_impl(w, gr_vec_entry_ptr(roots, i, ctx), prec, ctx) != GR_SUCCESS)
                                {
                                    hits = -1;
                                    break;
                                }
                                if (acb_overlaps(w, &r->z))
                                    hits++, last = i;
                            }
                            acb_clear(w);
                            if (hits == 1)
                                found = last;
                            else if (hits <= 0)
                                break;
                        }
                        if (status == GR_SUCCESS)
                            status = (found >= 0) ? gr_set(img, gr_vec_entry_ptr(roots, found, ctx), ctx) : GR_UNABLE;
                        fmpz_mpoly_univar_clear(uni, mctx);
                        gr_poly_clear(P, ctx);
                        gr_vec_clear(roots, ctx);
                        fmpz_vec_clear(mult);
                    }
                    else
                        status = GR_UNABLE;
                    break;
                default:
                    if (GR_TOWER_KIND_IS_SPECIAL(r->kind) && r->has_arg && r->num_xargs > 0)
                    {
                        /* the other arguments, evaluated at the images */
                        slong i, n = 1 + r->num_xargs;
                        tca_struct * xa = flint_malloc(sizeof(tca_struct) * n);
                        for (i = 0; i < n; i++)
                            _tca_init(xa + i, ctx);
                        status = _tca_set(xa, &u, ctx);
                        for (i = 1; i < n && status == GR_SUCCESS; i++)
                        {
                            status = _tca_eval_poly(&num, fmpz_mpoly_q_numref(r->xargs + i - 1), mctx, nvars, imgs, ctx);
                            if (status == GR_SUCCESS)
                                status = _tca_eval_poly(&den, fmpz_mpoly_q_denref(r->xargs + i - 1), mctx, nvars, imgs, ctx);
                            if (status == GR_SUCCESS)
                                status = _tca_div(xa + i, &num, &den, ctx);
                        }
                        if (status == GR_SUCCESS)
                            status = _tca_special_multi(img, r->kind, r->param, xa, n, ctx);
                        for (i = 0; i < n; i++)
                            _tca_clear(xa + i, ctx);
                        flint_free(xa);
                    }
                    else if (GR_TOWER_KIND_IS_SPECIAL(r->kind) && r->has_arg)
                        status = _tca_special(img, r->kind, r->param, &u, ctx);
                    else
                        status = GR_UNABLE;
            }
        }

        if (status == GR_SUCCESS)
        {
            status = _tca_eval_poly(&num, fmpz_mpoly_q_numref(data), mctx, nvars, imgs, ctx);
            if (status == GR_SUCCESS)
                status = _tca_eval_poly(&den, fmpz_mpoly_q_denref(data), mctx, nvars, imgs, ctx);
            if (status == GR_SUCCESS)
                status = _tca_div(res, &num, &den, ctx);
        }

        for (v = 0; v < nvars; v++)
            if (imgs[v] != NULL)
            {
                _tca_clear(imgs[v], ctx);
                flint_free(imgs[v]);
            }
        flint_free(imgs);
        _tca_clear(&u, ctx);
        _tca_clear(&num, ctx);
        _tca_clear(&den, ctx);
    }

    for (d = 0; d < G; d++)
    {
        transfer_gen_struct * r = gens + d;
        if (r->has_arg)
            fmpz_mpoly_q_clear(&r->arg, mctx);
        if (r->num_xargs > 0)
        {
            slong i;
            for (i = 0; i < r->num_xargs; i++)
                fmpz_mpoly_q_clear(r->xargs + i, mctx);
            flint_free(r->xargs);
        }
        if (r->absolute)
            qqbar_clear(&r->q);
        if (r->has_modulus)
        {
            fmpz_mpoly_clear(&r->modulus, mctx);
            acb_clear(&r->z);
        }
    }
    flint_free(gens);
    fmpz_mpoly_q_clear(data, mctx);
    flint_free(used);
    flint_free(need);
    flint_free(clos);
    flint_free(var_of);
    return status;
}

static FLINT_TLS_PREFIX int _tca_abs_content_depth = 0;

/* |x| = sqrt(x conj(x)) */
int
_tca_abs(tca_t res, const tca_t x, gr_ctx_t ctx)
{
    tca_struct t;
    int status, sign;

    /* a real number: x or -x by its sign, without the square root of
       x^2 (when the sign is not decided, the square root still is |x|) */
    if ((((tca_ctx_field_flags(ctx) & TCA_REAL) && _tca_outermost(ctx)) || tca_is_real(x, ctx) == T_TRUE) &&
            _tca_real_sign_known_locked(&sign, x, ctx) == GR_SUCCESS)
        return (sign >= 0) ? gr_set(res, x, ctx) : gr_neg(res, x, ctx);

    /* A monomial in exponential generators which divides x (x = m y,
       with m the monomial content of the numerator over that of the
       denominator, in the generators exp(u_j) with exponents e_j):
       |m| = prod exp(Re(u_j))^(e_j), exponentials with real arguments,
       and |x| = |m| |y|. |exp(z)| is then exp(Re(z)) by construction,
       rather than the square root of exp(z) exp(conj(z)), an algebraic
       generator over a field with both exponentials whose relation to
       exp(Re(z)) the zero test has to find (and did not, with another
       square root in the field: z = 9 W(2/5)/5 + i (Gamma(5/6) + 5)
       after |z| was computed). */
    {
        tca_struct * xv = _tca_flat_view((tca_struct *) x);

        /* (the depth: y has no such content when it is computed, but
           the tower may change before |y| is) */
        if (_tca_abs_content_depth < 4 &&
            xv->repr == CA_REPR_FLAT && xv->F != CA_CTX(ctx)->trivial && xv->F->T->num_gens > 0 &&
            !fmpz_mpoly_is_zero(fmpz_mpoly_q_numref(&xv->elem.flat.data), xv->elem.flat.mctx))
        {
            gr_tower_flat_struct * F = xv->F;
            gr_tower_struct * T = F->T;
            const fmpz_mpoly_ctx_struct * mctx = xv->elem.flat.mctx;
            const fmpz_mpoly_struct * num = fmpz_mpoly_q_numref(&xv->elem.flat.data);
            const fmpz_mpoly_struct * den = fmpz_mpoly_q_denref(&xv->elem.flat.data);
            slong nvars = mctx->minfo->nvars, d, i, any = 0;
            slong * e = flint_malloc(sizeof(slong) * FLINT_MAX(nvars, 1));
            ulong * te = flint_malloc(sizeof(ulong) * FLINT_MAX(nvars, 1));

            /* e[v] = (the lowest exponent of v in the numerator) - (in
               the denominator), for the variables of exponential
               generators */
            for (d = 0; d < T->num_gens; d++)
            {
                const gr_tower_gen_struct * g = GR_TOWER_GEN(T, d);
                slong v = GR_TOWER_FLAT_VAR_D(F, d);
                slong lo[2] = { WORD_MAX, WORD_MAX };
                int which;

                e[v] = 0;
                /* (also an exponential which became algebraic over
                   other generators: it still is exp(u)) */
                if (!(g->kind == GR_TOWER_EXP || (g->kind == GR_TOWER_ALGEBRAIC && g->def_kind == GR_TOWER_EXP)) || g->arg.mctx == NULL)
                    continue;
                for (which = 0; which < 2; which++)
                {
                    const fmpz_mpoly_struct * f = which ? den : num;
                    for (i = 0; i < f->length && lo[which] > 0; i++)
                    {
                        fmpz_mpoly_get_term_exp_ui(te, f, i, mctx);
                        lo[which] = FLINT_MIN(lo[which], (slong) te[v]);
                    }
                }
                e[v] = lo[0] - lo[1];
                any |= (e[v] != 0);
            }

            if (any)
            {
                tca_struct m, u, a, h;
                fmpz_mpoly_q_t mq;
                slong * gids = flint_malloc(sizeof(slong) * T->num_gens);
                slong * ge = flint_malloc(sizeof(slong) * T->num_gens);
                slong ng = 0;

                _tca_init(&m, ctx);
                _tca_init(&u, ctx);
                _tca_init(&a, ctx);
                _tca_init(&h, ctx);
                _tca_init(&t, ctx);

                /* m = prod g_j^(e_j) */
                fmpz_mpoly_q_init(mq, mctx);
                fmpz_mpoly_q_one(mq, mctx);
                for (i = 0; i < nvars; i++)
                    te[i] = 0;
                for (d = 0; d < T->num_gens; d++)
                    if (e[GR_TOWER_FLAT_VAR_D(F, d)] > 0)
                        te[GR_TOWER_FLAT_VAR_D(F, d)] = e[GR_TOWER_FLAT_VAR_D(F, d)];
                fmpz_mpoly_zero(fmpz_mpoly_q_numref(mq), mctx);
                fmpz_mpoly_push_term_ui_ui(fmpz_mpoly_q_numref(mq), 1, te, mctx);
                for (i = 0; i < nvars; i++)
                    te[i] = 0;
                for (d = 0; d < T->num_gens; d++)
                    if (e[GR_TOWER_FLAT_VAR_D(F, d)] < 0)
                        te[GR_TOWER_FLAT_VAR_D(F, d)] = -e[GR_TOWER_FLAT_VAR_D(F, d)];
                fmpz_mpoly_zero(fmpz_mpoly_q_denref(mq), mctx);
                fmpz_mpoly_push_term_ui_ui(fmpz_mpoly_q_denref(mq), 1, te, mctx);
                _tca_set_flat(&m, F, mq, mctx, ctx);
                fmpz_mpoly_q_clear(mq, mctx);

                for (d = 0; d < T->num_gens; d++)
                {
                    if (e[GR_TOWER_FLAT_VAR_D(F, d)] != 0)
                    {
                        gids[ng] = GR_TOWER_GEN(T, d)->gid;
                        ge[ng] = e[GR_TOWER_FLAT_VAR_D(F, d)];
                        ng++;
                    }
                }

                status = _tca_div(&t, x, &m, ctx);          /* y */
                if (status == GR_SUCCESS)
                    status = _tca_one(&a, ctx);

                /* |m| = prod |g_j|^(e_j), with |g_j| = g_j for a real
                   argument u_j (an exponent of either sign is then a
                   power of the generator, not a new exponential), 1 for
                   an imaginary one, and exp(Re(u_j)) otherwise. (The
                   generators are found by their identifiers: the
                   operations may restructure the tower.) */
                for (i = 0; i < ng && status == GR_SUCCESS; i++)
                {
                    tca_struct * tv = _tca_flat_view((tca_struct *) x);
                    gr_tower_flat_struct * G = tv->F;
                    slong dd = (G == CA_CTX(ctx)->trivial) ? -1 : gr_tower_gid_order(G->T, gids[i]);
                    const gr_tower_gen_struct * g;
                    int cm;

                    if (dd < 0)
                    {
                        status = GR_UNABLE;
                        break;
                    }
                    g = GR_TOWER_GEN(G->T, dd);
                    _tca_set_flat(&u, G, &g->arg.data, g->arg.mctx, ctx);
                    cm = _tca_conj_map_sign(&u, ctx);
                    if (cm == -1)
                        continue;                              /* |g| = 1 */
                    if (cm == 1 || tca_is_real(&u, ctx) == T_TRUE)
                        _tca_set_gen_d(&h, G, dd, ctx);         /* |g| = g */
                    else
                    {
                        status = tca_re(&h, &u, ctx);
                        if (status == GR_SUCCESS)
                            status = _tca_exp_log(&h, &h, GR_TOWER_EXP, ctx);
                    }
                    if (status == GR_SUCCESS)
                        status = gr_pow_si(&h, &h, ge[i], ctx);
                    if (status == GR_SUCCESS)
                        status = _tca_mul(&a, &a, &h, ctx);
                }

                if (status == GR_SUCCESS)
                {
                    _tca_abs_content_depth++;
                    status = _tca_abs(&u, &t, ctx);             /* |y| */
                    _tca_abs_content_depth--;
                }
                if (status == GR_SUCCESS)
                    status = _tca_mul(res, &u, &a, ctx);

                _tca_clear(&h, ctx);
                flint_free(gids);
                flint_free(ge);
                _tca_clear(&m, ctx);
                _tca_clear(&u, ctx);
                _tca_clear(&a, ctx);
                _tca_clear(&t, ctx);
                flint_free(e);
                flint_free(te);
                return status;
            }
            flint_free(e);
            flint_free(te);
        }
    }

    /* A fraction with a denominator that is not a rational number:
       |N/D| = |N| / |D|. The square root of x conj(x) = N conj(N) /
       (D conj(D)) is otherwise looked for, and adjoined, as that of a
       fraction of its own: |1/z| is then not 1/|z| until a zero test
       says so, and the search for a square root of the fraction in the
       field took 44 s for z = Li_2(1/4 + 5i/3), whose |z| takes 5 ms.

       When 1/x is a polynomial in the generators (x is an inverse 1/z
       with a rationalized denominator, z^s / N(z): neither |z^s| nor
       |N(z)| is 1/|z|, and |z^s| is not in the field of |z| in
       general), |x| = 1 / |1/x|, with the square root that |z| has
       or will have. */
    {
        tca_struct * xv = _tca_flat_view((tca_struct *) x);

        if (xv->repr == CA_REPR_FLAT && !fmpz_mpoly_is_fmpz(fmpz_mpoly_q_denref(&xv->elem.flat.data), xv->elem.flat.mctx))
        {
            tca_struct n, d;
            fmpz_mpoly_q_t p;
            gr_tower_flat_struct * F;
            const fmpz_mpoly_ctx_struct * mctx;

            _tca_init(&n, ctx);
            _tca_init(&d, ctx);

            F = xv->F;
            mctx = xv->elem.flat.mctx;

            /* (the inverse by the norms of the flat representation only:
               the inverse of the numerator in the nested field is not
               worth computing for this) */
            {
                int poly;
                fmpz_mpoly_q_init(p, mctx);
                fmpz_mpoly_q_inv(p, &xv->elem.flat.data, mctx);
                poly = (gr_tower_flat_rationalize(p, F) == GR_SUCCESS &&
                        gr_tower_flat_reduce(p, F) == GR_SUCCESS &&
                        fmpz_mpoly_is_fmpz(fmpz_mpoly_q_denref(p), mctx) &&
                        !fmpz_mpoly_q_is_zero(p, mctx));
                if (poly)
                    _tca_set_flat(&n, F, p, mctx, ctx);
                fmpz_mpoly_q_clear(p, mctx);

                /* (x was inverted formally: it is not zero) */
                if (poly && _tca_is_zero(x, ctx) == T_FALSE)
                {
                    status = _tca_abs(&d, &n, ctx);
                    if (status == GR_SUCCESS)
                        status = _tca_inv(res, &d, ctx);
                    _tca_clear(&n, ctx);
                    _tca_clear(&d, ctx);
                    return status;
                }
            }

            /* (the zero test may have changed the tower) */
            xv = _tca_flat_view((tca_struct *) x);
            F = xv->F;
            mctx = xv->elem.flat.mctx;
            fmpz_mpoly_q_init(p, mctx);
            fmpz_mpoly_set(fmpz_mpoly_q_numref(p), fmpz_mpoly_q_numref(&xv->elem.flat.data), mctx);
            fmpz_mpoly_one(fmpz_mpoly_q_denref(p), mctx);
            _tca_set_flat(&n, F, p, mctx, ctx);
            fmpz_mpoly_set(fmpz_mpoly_q_numref(p), fmpz_mpoly_q_denref(&xv->elem.flat.data), mctx);
            _tca_set_flat(&d, F, p, mctx, ctx);
            fmpz_mpoly_q_clear(p, mctx);

            status = _tca_abs(&n, &n, ctx);
            if (status == GR_SUCCESS)
                status = _tca_abs(&d, &d, ctx);
            if (status == GR_SUCCESS)
                status = _tca_div(res, &n, &d, ctx);
            _tca_clear(&n, ctx);
            _tca_clear(&d, ctx);
            return status;
        }
    }

    _tca_init(&t, ctx);
    status = _tca_conj(&t, x, ctx);
    if (status == GR_SUCCESS)
        status = _tca_mul(&t, &t, x, ctx);
    if (status == GR_SUCCESS)
        status = _tca_root_ui(res, &t, 2, ctx);
    _tca_clear(&t, ctx);
    return status;
}

/*
    x^y: for a rational exponent p/q, the principal q-th root raised to
    the p-th power; otherwise exp(y log(x)).
*/
int
_tca_pow(tca_t res, const tca_t x, const tca_t y_in, gr_ctx_t ctx)
{
    tca_struct * y = (tca_struct *) y_in;
    int status;

    y = _tca_flat_view(y);

    if (y->F == CA_CTX(ctx)->trivial)
    {
        fmpq_t q;
        tca_struct t;

        fmpq_init(q);
        (void) fmpz_mpoly_q_get_fmpq(q, &y->elem.flat.data, y->elem.flat.mctx);

        /* a positive rational x to a negative fractional power: (1/x)^(-q),
           the root of a rational number (rather than the inverse of a
           root, a division in the tower of the radicals, which may be
           large) */
        if (fmpq_sgn(q) < 0 && !fmpz_is_one(fmpq_denref(q)))
        {
            fmpq_t c;
            fmpq_init(c);
            if (_tca_rational_repr_locked(c, x, ctx) && fmpq_sgn(c) > 0)
            {
                fmpq_inv(c, c);
                fmpq_neg(q, q);
                _tca_init(&t, ctx);
                status = _tca_set_fmpq(&t, c, ctx);
                if (status == GR_SUCCESS)
                    status = _tca_root_ui(&t, &t, fmpz_get_ui(fmpq_denref(q)), ctx);
                if (status == GR_SUCCESS)
                    status = gr_pow_fmpz(res, &t, fmpq_numref(q), ctx);
                _tca_clear(&t, ctx);
                fmpq_clear(c);
                fmpq_clear(q);
                return status;
            }
            fmpq_clear(c);
        }

        if (fmpz_is_one(fmpq_denref(q)))
        {
            status = gr_pow_fmpz(res, x, fmpq_numref(q), ctx);
        }
        else if (fmpz_fits_si(fmpq_denref(q)))
        {
            _tca_init(&t, ctx);
            status = _tca_root_ui(&t, x, fmpz_get_ui(fmpq_denref(q)), ctx);
            if (status == GR_SUCCESS)
                status = gr_pow_fmpz(res, &t, fmpq_numref(q), ctx);
            _tca_clear(&t, ctx);
        }
        else
            status = GR_UNABLE;

        fmpq_clear(q);
        return status;
    }

    {
        tca_struct t;
        _tca_init(&t, ctx);
        status = _tca_exp_log(&t, x, GR_TOWER_LOG, ctx);
        if (status == GR_SUCCESS)
            status = _tca_mul(&t, &t, y, ctx);
        if (status == GR_SUCCESS)
            status = _tca_exp_log(res, &t, GR_TOWER_EXP, ctx);
        _tca_clear(&t, ctx);
        return status;
    }
}

int
_tca_sqrt(tca_t res, const tca_t x, gr_ctx_t ctx)
{
    return _tca_root_ui(res, x, 2, ctx);
}

POP_OPTIONS
