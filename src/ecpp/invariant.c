/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "ulong_extras.h"
#include "fmpz.h"
#include "acb.h"
#include "acb_modular.h"
#include "ecpp/impl.h"

/*
    Class invariants via Shimura's reciprocity law.

    We work with the functions b_0 = f, b_1 = f_1, b_2 = f_2 (Weber),
    b_3 = gamma_2 = j^(1/3) = E_4 / eta^8 and b_4 = gamma_3 = sqrt(j - 1728)
    = E_6 / eta^12, and with "monomials" zeta^k b_i^e where
    zeta = exp(2 pi i / 48). These are modular functions of level 48 and
    the set {zeta^k b_i} is permuted by SL_2(Z):

        f(tau + 1) = zeta^-1 f_1(tau),   f(-1/tau) = f(tau),
        f_1(tau + 1) = zeta^-1 f(tau),   f_1(-1/tau) = f_2(tau),
        f_2(tau + 1) = zeta^2 f_2(tau),  f_2(-1/tau) = f_1(tau),
        gamma_2(tau + 1) = zeta^-16 gamma_2(tau),  gamma_2(-1/tau) = gamma_2(tau),
        gamma_3(tau + 1) = -gamma_3(tau),  gamma_3(-1/tau) = -gamma_3(tau).

    Weber's relations: j = (f^24 - 16)^3 / f^24 = (f_1^24 + 16)^3 / f_1^24
    = (f_2^24 + 16)^3 / f_2^24, j = gamma_2^3 = gamma_3^2 + 1728.

    The q-expansions of f, f_1, gamma_2, gamma_3 have rational coefficients and that
    of f_2 is sqrt(2) times a rational series, so the matrix
    diag(1, d) in GL_2(Z/48), acting on coefficients through zeta -> zeta^d,
    fixes f, f_1, gamma_2 and multiplies f_2 by the Kronecker symbol (2/d).

    Let tau_0 = (-B + sqrt(D))/2 be the root of the principal form
    (1, B, C). For a unit x = s + t tau_0 of O/48O, multiplication by x
    acts on the basis (tau_0, 1) by g_x = [s - B t, -C t; t, s]. A function
    g in F_48 gives a class invariant g(tau_0) if g^(g_x) = g for all x.
    The conjugate of g(tau_0) belonging to the reduced form (a, b, c) is
    g^(u)(tau) where tau = (-b + sqrt(D))/(2a) and u is any matrix with
    u tau = tau_0 (as a Moebius transformation) and det u coprime to 48;
    locally at p | 48 we take

        [a, (b - B)/2; 0, 1]                     if p does not divide a,
        [(-b - B)/2, -c; 1, 0]                   if p | a, p does not divide c,
        [(2a + b + B)/2, (b - B)/2 + c; -1, 1]   otherwise

    (determinants a, c, a + b + c), glued by the CRT.
*/

#define NB 5

static const int _T_perm[NB] = {1, 0, 2, 3, 4};
static const int _T_mult[NB] = {47, 47, 2, 32, 24};
static const int _S_perm[NB] = {0, 2, 1, 3, 4};
static const int _S_mult[NB] = {0, 0, 0, 0, 24};

typedef struct
{
    int perm[NB];
    int mult[NB];
}
_action_t;

static slong
_floor_div(slong a, slong b)
{
    slong q = a / b;
    if ((a % b != 0) && ((a < 0) != (b < 0)))
        q--;
    return q;
}

static void
_action_T(_action_t * A, slong q)
{
    slong r, i;
    q %= 48;
    if (q < 0)
        q += 48;
    for (r = 0; r < q; r++)
        for (i = 0; i < NB; i++)
        {
            A->mult[i] = (A->mult[i] + _T_mult[A->perm[i]]) % 48;
            A->perm[i] = _T_perm[A->perm[i]];
        }
}

static void
_action_S(_action_t * A)
{
    slong i;
    for (i = 0; i < NB; i++)
    {
        A->mult[i] = (A->mult[i] + _S_mult[A->perm[i]]) % 48;
        A->perm[i] = _S_perm[A->perm[i]];
    }
}

/* b_i o M = zeta^(mult[i]) b_(perm[i]) for M = [a b; c d] in SL_2(Z) */
static void
_action_sl2z(_action_t * A, slong a, slong b, slong c, slong d)
{
    slong i, q, t;

    for (i = 0; i < NB; i++)
    {
        A->perm[i] = i;
        A->mult[i] = 0;
    }

    while (c != 0)
    {
        /* M = T^q M', M' = T^-q M */
        q = _floor_div(a, c);
        _action_T(A, q);
        a -= q * c;
        b -= q * d;
        /* M' = S M'', M'' = S^-1 M' = [c d; -a -b] */
        _action_S(A);
        t = a; a = c; c = -t;
        t = b; b = d; d = -t;
    }

    /* M = +-T^x */
    _action_T(A, a * b);
}

static slong
_mod48(slong x)
{
    x %= 48;
    return (x < 0) ? x + 48 : x;
}

/* lift [a b; c d] in SL_2(Z/48) to SL_2(Z) */
static void
_lift_sl2(slong * A, slong a, slong b, slong c, slong d)
{
    slong u, v, g, a0, b0, t, k;

    a = _mod48(a); b = _mod48(b); c = _mod48(c); d = _mod48(d);

    if (c == 0)
        c = 48;

    /* make gcd(c, d) = 1 */
    for (k = 0; ; k++)
    {
        if (n_gcd(c, d + 48 * k) == 1)
        {
            d = d + 48 * k;
            break;
        }
    }

    /* a0 d - b0 c = 1 */
    g = ecpp_xgcd_si(&u, &v, c, d);
    FLINT_ASSERT(g == 1);
    (void) g;
    /* u c + v d = 1, so a0 = v, b0 = -u */
    a0 = v;
    b0 = -u;
    /* t = (a - a0) u' + (b - b0) v' with u' c + v' d = 1 */
    t = _mod48((a - a0) * u + (b - b0) * v);
    A[0] = a0 + t * c;
    A[1] = b0 + t * d;
    A[2] = c;
    A[3] = d;
}


/*
    For gamma in GL_2(Z/48): det d and the SL_2 part M = diag(1, 1/d) gamma,
    so that gamma = diag(1, d) M and g^gamma = (sigma_d g) o M.
*/
static void
_action_gl2(_action_t * A, slong * det, slong a, slong b, slong c, slong d)
{
    slong D = _mod48(a * d - b * c), Di, L[4];

    Di = n_invmod(D, 48);
    _lift_sl2(L, a, b, c * Di, d * Di);
    _action_sl2z(A, L[0], L[1], L[2], L[3]);
    *det = D;
}

/* exponent of zeta in g^gamma for g = zeta^k b_i^e; *inew = new index */
static int
_act_monomial(int * inew, const _action_t * A, slong det, int i, int e, int k)
{
    slong m = k * det + e * A->mult[i];
    if (i == 2 && (det % 8 == 3 || det % 8 == 5))
        m += 24 * e;
    *inew = A->perm[i];
    return (int) _mod48(m);
}

/* local matrix at p (p = 2 or 3) for the form (a, b, c) */
static void
_local_matrix(slong * M, slong p, slong a, slong b, slong c, slong B)
{
    if (a % p != 0)
    {
        M[0] = a; M[1] = (b - B) / 2; M[2] = 0; M[3] = 1;
    }
    else if (c % p != 0)
    {
        M[0] = (-b - B) / 2; M[1] = -c; M[2] = 1; M[3] = 0;
    }
    else
    {
        M[0] = (2 * a + b + B) / 2; M[1] = (b - B) / 2 + c; M[2] = -1; M[3] = 1;
    }
}

static void
_form_matrix(slong * M, const ecpp_qf_struct * f, slong D)
{
    slong B = D & 1, M2[4], M3[4], i;

    _local_matrix(M2, 2, f->a, f->b, f->c, B);
    _local_matrix(M3, 3, f->a, f->b, f->c, B);
    for (i = 0; i < 4; i++)
        M[i] = _mod48(33 * _mod48(M2[i]) + 16 * _mod48(M3[i]));
}

void
ecpp_invariant_conjugate(int * fi, int * zk, const ecpp_invariant_struct * inv,
    const ecpp_qf_struct * f, slong D)
{
    slong M[4], det;
    _action_t A;

    if (inv->type == ECPP_INV_J)
    {
        *fi = -1;
        *zk = 0;
        return;
    }

    _form_matrix(M, f, D);
    _action_gl2(&A, &det, M[0], M[1], M[2], M[3]);
    *zk = _act_monomial(fi, &A, det, inv->i, inv->e, inv->k);
}

/* Numerical evaluation ******************************************************/

/* b_i(tau) */
static void
_eval_basis(acb_t r, int i, const acb_t tau, slong prec)
{
    acb_t t, u;

    if (i == 4)
    {
        /* gamma_3 = E_6 / eta^12, E_6 = G_6 / (2 zeta(6)) = 945 G_6 / (2 pi^6) */
        acb_struct G[3];
        arb_t pi6;

        acb_init(G + 0); acb_init(G + 1); acb_init(G + 2);
        arb_init(pi6);
        acb_init(t);
        acb_modular_eisenstein(G, tau, 2, prec);
        arb_const_pi(pi6, prec);
        arb_pow_ui(pi6, pi6, 6, prec);
        acb_mul_ui(r, G + 1, 945, prec);
        acb_div_arb(r, r, pi6, prec);
        acb_mul_2exp_si(r, r, -1);
        acb_modular_eta(t, tau, prec);
        acb_pow_ui(t, t, 12, prec);
        acb_div(r, r, t, prec);
        acb_clear(G + 0); acb_clear(G + 1); acb_clear(G + 2);
        arb_clear(pi6);
        acb_clear(t);
        return;
    }

    acb_init(t);
    acb_init(u);

    acb_modular_eta(u, tau, prec);

    if (i == 1)
    {
        acb_mul_2exp_si(t, tau, -1);
        acb_modular_eta(t, t, prec);
        acb_div(r, t, u, prec);
    }
    else if (i == 2)
    {
        /* f_2 = sqrt(2) eta(2 tau) / eta(tau) */
        acb_mul_2exp_si(t, tau, 1);
        acb_modular_eta(t, t, prec);
        acb_div(r, t, u, prec);
        arb_sqrt_ui(acb_realref(t), 2, prec);
        arb_zero(acb_imagref(t));
        acb_mul(r, r, t, prec);
    }
    else
    {
        /* f = zeta48^-1 eta((tau+1)/2) / eta(tau) */
        acb_add_ui(t, tau, 1, prec);
        acb_mul_2exp_si(t, t, -1);
        acb_modular_eta(t, t, prec);
        acb_div(r, t, u, prec);
        acb_unit_root(t, 48, prec);
        acb_conj(t, t);
        acb_mul(r, r, t, prec);

        if (i == 3)
        {
            /* gamma_2 = (f^24 - 16) / f^8 */
            acb_pow_ui(t, r, 8, prec);
            acb_pow_ui(u, t, 3, prec);
            acb_sub_ui(u, u, 16, prec);
            acb_div(r, u, t, prec);
        }
    }

    acb_clear(t);
    acb_clear(u);
}

void
ecpp_invariant_eval(acb_t res, const ecpp_invariant_struct * inv,
    const ecpp_qf_struct * f, slong D, slong prec)
{
    acb_t tau, z;
    int fi, zk;

    acb_init(tau);
    acb_init(z);

    /* tau = (-b + sqrt(D)) / (2a) */
    arb_set_si(acb_imagref(tau), -D);
    arb_sqrt(acb_imagref(tau), acb_imagref(tau), prec);
    arb_set_si(acb_realref(tau), -f->b);
    acb_div_si(tau, tau, 2 * f->a, prec);

    if (inv->type == ECPP_INV_J)
    {
        acb_modular_j(res, tau, prec);
    }
    else
    {
        ecpp_invariant_conjugate(&fi, &zk, inv, f, D);
        _eval_basis(z, fi, tau, prec);
        acb_pow_ui(z, z, inv->e, prec);
        if (zk != 0)
        {
            acb_unit_root(res, 48, prec);
            acb_pow_ui(res, res, zk, prec);
            acb_mul(res, res, z, prec);
        }
        else
            acb_swap(res, z);

        if (inv->sqrtD)
        {
            /* times sqrt(D) = i sqrt(|D|) */
            arb_set_si(acb_realref(z), -D);
            arb_sqrt(acb_realref(z), acb_realref(z), prec);
            acb_mul_arb(res, res, acb_realref(z), prec);
            acb_mul_onei(res, res);
        }
    }

    acb_clear(tau);
    acb_clear(z);
}

/* Choice of the invariant ***************************************************/

/* log |j| / log |u| for the principal conjugate, roughly */
double
ecpp_invariant_height_factor(const ecpp_invariant_struct * inv)
{
    if (inv->type == ECPP_INV_J)
        return 1.0;
    if (inv->i == 3)
        return 3.0 / inv->e;
    if (inv->i == 4)
        return 2.0;
    return 48.0 / inv->e;
}

static int
_is_real_at_tau0(const ecpp_invariant_struct * cand, slong D)
{
    acb_t z;
    ecpp_qf_struct f0;
    int ok = 0;

    f0.a = 1;
    f0.b = D & 1;
    f0.c = ((D & 1) - D) / 4;

    acb_init(z);
    ecpp_invariant_eval(z, cand, &f0, D, 64);
    {
        arf_t im, re;
        arf_init(im);
        arf_init(re);
        arf_abs(im, arb_midref(acb_imagref(z)));
        arf_abs(re, arb_midref(acb_realref(z)));
        arf_mul_2exp_si(re, re, -30);
        ok = (arf_cmp(im, re) < 0);
        if (!ok)
        {
            arf_mul_2exp_si(re, re, 60);
            arf_abs(im, arb_midref(acb_imagref(z)));
            arf_mul_2exp_si(im, im, -30);
            if (arf_cmp(re, im) < 0)
                ok = 2;
        }
        arf_clear(im);
        arf_clear(re);
    }
    acb_clear(z);
    return ok;
}

static int
_is_invariant(const _action_t * acts, const slong * dets, slong nx, int i, int e, int k)
{
    slong x;
    int inew, m;

    for (x = 0; x < nx; x++)
    {
        m = _act_monomial(&inew, acts + x, dets[x], i, e, k);
        if (inew != i || m != k)
            return 0;
    }
    return 1;
}

static void
_ecpp_invariant_choose(ecpp_invariant_struct * inv, slong D);

/*
    The choice depends only on D mod 192: the matrices g_x only involve
    B = D mod 2 and C = (B - D)/4 mod 48, and whether the value at tau_0 is
    real is a property of the action of complex conjugation. Cache it.
*/
FLINT_TLS_PREFIX ecpp_invariant_struct _ecpp_inv_cache[192];
FLINT_TLS_PREFIX char _ecpp_inv_cache_ok[192];

void
ecpp_invariant_choose(ecpp_invariant_struct * inv, slong D)
{
    slong r = ((D % 192) + 192) % 192;

    if (!_ecpp_inv_cache_ok[r])
    {
        _ecpp_invariant_choose(_ecpp_inv_cache + r, D);
        _ecpp_inv_cache_ok[r] = 1;
    }

    *inv = _ecpp_inv_cache[r];
}

static void
_ecpp_invariant_choose(ecpp_invariant_struct * inv, slong D)
{
    static const int es[8] = {1, 2, 3, 4, 6, 8, 12, 24};
    slong B = D & 1, C = (B * B - D) / 4;
    slong s, t, nx = 0;
    _action_t * acts;
    slong * dets;
    int ie, i, k, found = 0;
    ecpp_invariant_struct cand;

    inv->type = ECPP_INV_J;
    inv->i = 0;
    inv->e = 1;
    inv->k = 0;
    inv->sqrtD = 0;

    acts = flint_malloc(48 * 48 * sizeof(_action_t));
    dets = flint_malloc(48 * 48 * sizeof(slong));

    /*
        Invariance under (O/48O)^* follows from invariance under a set of
        generators (the action is a group action and x -> g_x is a
        homomorphism). Find generators greedily, computing the generated
        subgroup by closure; elements are s + t tau_0 with (s, t) mod 48
        and tau_0^2 = -B tau_0 - C.
    */
    {
        char * inH = flint_calloc(48 * 48, 1);
        slong * H = flint_malloc(48 * 48 * sizeof(slong));
        slong Hlen = 1, i0, hk;

        inH[1 * 48 + 0] = 1;
        H[0] = 1 * 48 + 0;

        for (s = 0; s < 48; s++)
        {
            for (t = 0; t < 48; t++)
            {
                slong nrm = _mod48(s * s - B * s * t + C * t * t);
                slong oldlen;

                if (nrm % 2 == 0 || nrm % 3 == 0 || inH[s * 48 + t])
                    continue;

                /* new generator x = s + t tau_0 */
                _action_gl2(acts + nx, dets + nx, s - B * t, -C * t, t, s);
                nx++;

                /* H = <H, x>: multiply by x until closed */
                oldlen = Hlen;
                for (i0 = 0; i0 < Hlen; i0++)
                {
                    slong hs = H[i0] / 48, ht = H[i0] % 48, ps, pt;
                    (void) oldlen;
                    ps = _mod48(hs * s - C * ht * t);
                    pt = _mod48(hs * t + ht * s - B * ht * t);
                    hk = ps * 48 + pt;
                    if (!inH[hk])
                    {
                        inH[hk] = 1;
                        H[Hlen++] = hk;
                    }
                }
            }
        }

        flint_free(inH);
        flint_free(H);
    }

    /* Weber monomials by increasing exponent (height ratio 48/e); stop
       before gamma_2 (ratio 3) would be better */
    for (ie = 0; ie < 8 && !found && es[ie] <= 16; ie++)
    {
        int e = es[ie];

        for (i = 0; i < 3 && !found; i++)
        {
            for (k = 0; k < 48 && !found; k++)
            {
                /* need zeta^(-24k/e) = +-1 for recovering f_i^24 */
                if (_mod48((24 / e) * k) % 24 != 0)
                    continue;

                if (_is_invariant(acts, dets, nx, i, e, k))
                {
                    cand.type = ECPP_INV_WEBER;
                    cand.i = i;
                    cand.e = e;
                    cand.k = k;
                    cand.sqrtD = 0;
                    if (_is_real_at_tau0(&cand, D) == 1)
                    {
                        *inv = cand;
                        found = 1;
                    }
                }
            }
        }
    }

    /* gamma_2, with zeta^(3k) = +-1 */
    for (k = 0; k < 48 && !found; k += 8)
    {
        if (_is_invariant(acts, dets, nx, 3, 1, k))
        {
            cand.type = ECPP_INV_GAMMA2;
            cand.i = 3;
            cand.e = 1;
            cand.k = k;
            cand.sqrtD = 0;
            if (_is_real_at_tau0(&cand, D) == 1)
            {
                *inv = cand;
                found = 1;
            }
        }
    }

    /* gamma_3, with zeta^(2k) = +-1; if gamma_3(tau_0) is imaginary,
       use sqrt(D) gamma_3 */
    for (k = 0; k < 48 && !found; k += 12)
    {
        if (_is_invariant(acts, dets, nx, 4, 1, k))
        {
            int r;
            cand.type = ECPP_INV_GAMMA3;
            cand.i = 4;
            cand.e = 1;
            cand.k = k;
            cand.sqrtD = 0;
            r = _is_real_at_tau0(&cand, D);
            if (r != 0)
            {
                cand.sqrtD = (r == 2);
                *inv = cand;
                found = 1;
            }
        }
    }

    /* f_i^24 (height ratio 2) */
    for (i = 0; i < 3 && !found; i++)
    {
        for (k = 0; k < 48 && !found; k += 2)
        {
            if (_is_invariant(acts, dets, nx, i, 24, k))
            {
                cand.type = ECPP_INV_WEBER;
                cand.i = i;
                cand.e = 24;
                cand.k = k;
                cand.sqrtD = 0;
                if (_is_real_at_tau0(&cand, D) == 1)
                {
                    *inv = cand;
                    found = 1;
                }
            }
        }
    }

    flint_free(acts);
    flint_free(dets);
}

/* j from a root u of the class polynomial of the invariant */
int
ecpp_invariant_to_j(fmpz_t j, const fmpz_t u, const ecpp_invariant_struct * inv, slong D, const fmpz_t N)
{
    fmpz_t x, t;
    int ok = 1, neg;

    if (inv->type == ECPP_INV_J)
    {
        fmpz_mod(j, u, N);
        return 1;
    }

    fmpz_init(x);
    fmpz_init(t);

    if (inv->i == 4)
    {
        /* j = gamma_3^2 + 1728 = zeta^(-2k) u^2 + 1728 with zeta^(2k) = +-1,
           divided by D if u = sqrt(D) gamma_3 */
        fmpz_powm_ui(j, u, 2, N);
        if (_mod48(-2 * inv->k) == 24)
            fmpz_neg(j, j);
        if (inv->sqrtD)
        {
            fmpz_t d;
            fmpz_init_set_si(d, D);
            fmpz_mod(d, d, N);
            ok = fmpz_invmod(d, d, N);
            fmpz_mul(j, j, d);
            fmpz_clear(d);
        }
        fmpz_add_ui(j, j, 1728);
        fmpz_mod(j, j, N);
    }
    else if (inv->i == 3)
    {
        /* j = gamma_2^3 = zeta^(-3k) u^3 with zeta^(3k) = +-1 */
        fmpz_powm_ui(j, u, 3, N);
        if (_mod48(-3 * inv->k) == 24)
            fmpz_neg(j, j);
        fmpz_mod(j, j, N);
    }
    else
    {
        /* x = f_i^24 = zeta^(-24k/e) u^(24/e) */
        fmpz_powm_ui(x, u, 24 / inv->e, N);
        neg = (_mod48(-(24 / inv->e) * inv->k) == 24);
        if (neg)
            fmpz_neg(x, x);
        fmpz_mod(x, x, N);

        /* j = (x - 16)^3 / x for f, (x + 16)^3 / x for f_1 and f_2 */
        if (inv->i == 0)
            fmpz_sub_ui(t, x, 16);
        else
            fmpz_add_ui(t, x, 16);
        fmpz_powm_ui(t, t, 3, N);
        ok = fmpz_invmod(x, x, N);
        if (ok)
        {
            fmpz_mul(t, t, x);
            fmpz_mod(j, t, N);
        }
    }

    fmpz_clear(x);
    fmpz_clear(t);
    return ok;
}
