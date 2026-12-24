/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include <string.h>
#include <ctype.h>
#include "fmpz.h"
#include "gr.h"
#include "ecpp/impl.h"

void
ecpp_point_init(ecpp_point_t P)
{
    fmpz_init(&P->x);
    fmpz_init(&P->y);
    P->zero = 1;
}

void
ecpp_point_clear(ecpp_point_t P)
{
    fmpz_clear(&P->x);
    fmpz_clear(&P->y);
}

void
ecpp_point_set(ecpp_point_t P, const ecpp_point_t Q)
{
    fmpz_set(&P->x, &Q->x);
    fmpz_set(&P->y, &Q->y);
    P->zero = Q->zero;
}

void
ecpp_point_set_affine(ecpp_point_t P, const fmpz_t x, const fmpz_t y)
{
    fmpz_set(&P->x, x);
    fmpz_set(&P->y, y);
    P->zero = 0;
}

void
ecpp_point_zero(ecpp_point_t P)
{
    fmpz_zero(&P->x);
    fmpz_zero(&P->y);
    P->zero = 1;
}

int
ecpp_point_is_zero(const ecpp_point_t P)
{
    return P->zero;
}

static void
_step_init(ecpp_step_struct * s)
{
    fmpz_init(s->n);
    fmpz_init(s->a);
    fmpz_init(s->b);
    fmpz_init(s->m);
    fmpz_init(s->q);
    ecpp_point_init(s->P);
    s->D = 0;
}

static void
_step_clear(ecpp_step_struct * s)
{
    fmpz_clear(s->n);
    fmpz_clear(s->a);
    fmpz_clear(s->b);
    fmpz_clear(s->m);
    fmpz_clear(s->q);
    ecpp_point_clear(s->P);
}

void
ecpp_cert_init(ecpp_cert_t cert)
{
    cert->steps = NULL;
    cert->length = 0;
    cert->alloc = 0;
}

void
ecpp_cert_clear(ecpp_cert_t cert)
{
    slong i;
    for (i = 0; i < cert->alloc; i++)
        _step_clear(cert->steps + i);
    flint_free(cert->steps);
}

void
ecpp_cert_reset(ecpp_cert_t cert)
{
    cert->length = 0;
}

ecpp_step_struct *
ecpp_cert_push(ecpp_cert_t cert)
{
    ecpp_step_struct * s;

    if (cert->length == cert->alloc)
    {
        slong i, new_alloc = FLINT_MAX(8, 2 * cert->alloc);
        cert->steps = flint_realloc(cert->steps, new_alloc * sizeof(ecpp_step_struct));
        for (i = cert->alloc; i < new_alloc; i++)
            _step_init(cert->steps + i);
        cert->alloc = new_alloc;
    }

    s = cert->steps + cert->length;
    cert->length++;
    fmpz_zero(s->n);
    fmpz_zero(s->a);
    fmpz_zero(s->b);
    fmpz_zero(s->m);
    fmpz_zero(s->q);
    ecpp_point_zero(s->P);
    s->D = 0;
    return s;
}

void
ecpp_cert_pop(ecpp_cert_t cert)
{
    if (cert->length > 0)
        cert->length--;
}

/* String conversion *********************************************************/

/*
    Two formats are written and read:

    ECPP_CERT_FORMAT_FLINT:

        ecpp certificate, <length> steps
        [0] n = ...
            D = ...
            a = ...
            b = ...
            m = ...
            q = ...
            x = ...
            y = ...
        [1] n = ...

    ECPP_CERT_FORMAT_PARI, the primecert syntax of PARI/GP, a vector of
    [N, t, s, a4, [x, y]] with m = N + 1 - t = s q:

        [[N, t, s, a4, [x, y]], ...]

    which does not record b (it is determined by the point) or D (read
    back as 0).
*/

/* writing to a string stream cannot fail */
static void
_put(gr_stream_t b, const char * t)
{
    GR_IGNORE(gr_stream_write(b, t));
}

static void
_put_fmpz(gr_stream_t b, const fmpz_t x)
{
    GR_IGNORE(gr_stream_write_fmpz(b, x));
}

static void
_put_si(gr_stream_t b, slong x)
{
    GR_IGNORE(gr_stream_write_si(b, x));
}

char *
ecpp_cert_get_str(const ecpp_cert_t cert, int format)
{
    gr_stream_t b;
    slong i;

    gr_stream_init_str(b);

    if (format == ECPP_CERT_FORMAT_PARI)
    {
        fmpz_t t, k;

        fmpz_init(t);
        fmpz_init(k);

        _put(b, "[");
        for (i = 0; i < cert->length; i++)
        {
            const ecpp_step_struct * s = cert->steps + i;

            /* t = n + 1 - m, k = m / q */
            fmpz_add_ui(t, s->n, 1);
            fmpz_sub(t, t, s->m);
            if (fmpz_is_zero(s->q))
                fmpz_zero(k);
            else
                fmpz_tdiv_q(k, s->m, s->q);

            if (i > 0)
                _put(b, ", ");
            _put(b, "[");
            _put_fmpz(b, s->n);
            _put(b, ", ");
            _put_fmpz(b, t);
            _put(b, ", ");
            _put_fmpz(b, k);
            _put(b, ", ");
            _put_fmpz(b, s->a);
            _put(b, ", [");
            _put_fmpz(b, &s->P->x);
            _put(b, ", ");
            _put_fmpz(b, &s->P->y);
            _put(b, "]]");
        }
        _put(b, "]");

        fmpz_clear(t);
        fmpz_clear(k);
    }
    else
    {
        _put(b, "ecpp certificate, ");
        _put_si(b, cert->length);
        _put(b, " steps\n");

        for (i = 0; i < cert->length; i++)
        {
            const ecpp_step_struct * s = cert->steps + i;

            _put(b, "[");
            _put_si(b, i);
            _put(b, "] n = ");
            _put_fmpz(b, s->n);
            _put(b, "\n    D = ");
            _put_si(b, s->D);
            _put(b, "\n    a = ");
            _put_fmpz(b, s->a);
            _put(b, "\n    b = ");
            _put_fmpz(b, s->b);
            _put(b, "\n    m = ");
            _put_fmpz(b, s->m);
            _put(b, "\n    q = ");
            _put_fmpz(b, s->q);
            _put(b, "\n    x = ");
            _put_fmpz(b, &s->P->x);
            _put(b, "\n    y = ");
            _put_fmpz(b, &s->P->y);
            _put(b, "\n");
        }
    }

    return b->s;
}

void
ecpp_cert_fprint(FILE * file, const ecpp_cert_t cert, int format)
{
    char * s = ecpp_cert_get_str(cert, format);
    fputs(s, file);
    flint_free(s);
}

void
ecpp_cert_print(const ecpp_cert_t cert, int format)
{
    ecpp_cert_fprint(stdout, cert, format);
}

/* Parsing: a cursor over the string */

static const char *
_skip_space(const char * s)
{
    while (*s != '\0' && isspace((unsigned char) *s))
        s++;
    return s;
}

/* expect the literal t (after optional white space) */
static const char *
_expect(const char * s, const char * t)
{
    size_t l = strlen(t);

    if (s == NULL)
        return NULL;
    s = _skip_space(s);
    if (strncmp(s, t, l) != 0)
        return NULL;
    return s + l;
}

/* an optionally signed decimal integer (after optional white space) */
static const char *
_read_fmpz(fmpz_t x, const char * s)
{
    const char * u;
    char * t;
    size_t l;
    int ok;

    if (s == NULL)
        return NULL;
    s = _skip_space(s);
    u = s;
    if (*u == '-')
        u++;
    if (!isdigit((unsigned char) *u))
        return NULL;
    while (isdigit((unsigned char) *u))
        u++;

    l = u - s;
    t = flint_malloc(l + 1);
    memcpy(t, s, l);
    t[l] = '\0';
    ok = (fmpz_set_str(x, t, 10) == 0);
    flint_free(t);

    return ok ? u : NULL;
}

static const char *
_read_flint(ecpp_cert_t cert, const char * s)
{
    fmpz_t x;
    slong len, i;

    fmpz_init(x);

    s = _expect(s, "ecpp certificate,");
    s = _read_fmpz(x, s);
    s = _expect(s, "steps");
    if (s == NULL || fmpz_sgn(x) < 0 || !fmpz_fits_si(x))
    {
        s = NULL;
        goto cleanup;
    }
    len = fmpz_get_si(x);

    for (i = 0; i < len && s != NULL; i++)
    {
        ecpp_step_struct * st = ecpp_cert_push(cert);

        s = _expect(s, "[");
        s = _read_fmpz(x, s);
        s = _expect(s, "]");
        if (s == NULL || fmpz_cmp_si(x, i) != 0)
        {
            s = NULL;
            break;
        }

        s = _read_fmpz(st->n, _expect(_expect(s, "n"), "="));
        s = _read_fmpz(x, _expect(_expect(s, "D"), "="));
        if (s == NULL || !fmpz_fits_si(x))
        {
            s = NULL;
            break;
        }
        st->D = fmpz_get_si(x);
        s = _read_fmpz(st->a, _expect(_expect(s, "a"), "="));
        s = _read_fmpz(st->b, _expect(_expect(s, "b"), "="));
        s = _read_fmpz(st->m, _expect(_expect(s, "m"), "="));
        s = _read_fmpz(st->q, _expect(_expect(s, "q"), "="));
        s = _read_fmpz(&st->P->x, _expect(_expect(s, "x"), "="));
        s = _read_fmpz(&st->P->y, _expect(_expect(s, "y"), "="));
        st->P->zero = 0;
    }

cleanup:
    fmpz_clear(x);
    return s;
}

static const char *
_read_pari(ecpp_cert_t cert, const char * s)
{
    fmpz_t t, k, u;
    int first = 1;

    fmpz_init(t);
    fmpz_init(k);
    fmpz_init(u);

    s = _expect(s, "[");

    while (s != NULL)
    {
        ecpp_step_struct * st;
        const char * r = _expect(s, "]");

        if (r != NULL)
        {
            s = r;
            break;
        }

        if (!first)
            s = _expect(s, ",");
        first = 0;

        st = ecpp_cert_push(cert);
        s = _read_fmpz(st->n, _expect(s, "["));
        s = _read_fmpz(t, _expect(s, ","));
        s = _read_fmpz(k, _expect(s, ","));
        s = _read_fmpz(st->a, _expect(s, ","));
        s = _read_fmpz(&st->P->x, _expect(_expect(s, ","), "["));
        s = _read_fmpz(&st->P->y, _expect(s, ","));
        s = _expect(_expect(s, "]"), "]");
        if (s == NULL || fmpz_sgn(k) <= 0 || fmpz_sgn(st->n) <= 0)
        {
            s = NULL;
            break;
        }

        /* m = n + 1 - t, q = m / k, b = y^2 - x^3 - a x mod n */
        fmpz_add_ui(st->m, st->n, 1);
        fmpz_sub(st->m, st->m, t);
        fmpz_fdiv_qr(st->q, u, st->m, k);
        if (!fmpz_is_zero(u))
        {
            s = NULL;
            break;
        }

        fmpz_mul(u, &st->P->x, &st->P->x);
        fmpz_add(u, u, st->a);
        fmpz_mul(u, u, &st->P->x);
        fmpz_mul(t, &st->P->y, &st->P->y);
        fmpz_sub(u, t, u);
        fmpz_mod(st->b, u, st->n);
        st->D = 0;
        st->P->zero = 0;
    }

    fmpz_clear(t);
    fmpz_clear(k);
    fmpz_clear(u);
    return s;
}

int
ecpp_cert_set_str(ecpp_cert_t cert, const char * str)
{
    const char * s;

    ecpp_cert_reset(cert);

    s = _skip_space(str);
    if (*s == '[')
        s = _read_pari(cert, s);
    else
        s = _read_flint(cert, s);

    if (s == NULL || *_skip_space(s) != '\0')
    {
        ecpp_cert_reset(cert);
        return 0;
    }

    return 1;
}
