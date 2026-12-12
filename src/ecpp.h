/*
    Copyright (C) 2026 Fredrik Johansson
    Developed using Claude Opus 5.5

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#ifndef ECPP_H
#define ECPP_H

#include <stdio.h>
#include "fmpz_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Public types **************************************************************/

/* An affine point (x, y), or the point at infinity when zero is set. */
typedef struct
{
    fmpz x;
    fmpz y;
    int zero;
}
ecpp_point_struct;

typedef ecpp_point_struct ecpp_point_t[1];

/*
    One step of an Atkin-Goldwasser-Kilian-Morain certificate: the curve
    y^2 = x^3 + a x + b over Z/nZ has order m = k q, the point P satisfies
    k P != 0, q (k P) = 0, and q > (n^(1/4) + 1)^2. If q is prime, so is n.
    D is the CM discriminant used to construct the curve (informative only).
*/
typedef struct
{
    fmpz_t n;
    fmpz_t a;
    fmpz_t b;
    fmpz_t m;
    fmpz_t q;
    ecpp_point_t P;
    slong D;
}
ecpp_step_struct;

/*
    A certificate is a chain of steps with steps[0].n the proved number,
    steps[i + 1].n = steps[i].q, and the final q below 2^64 (ecpp_prove
    continues until q fits in a ulong). A number fitting in a ulong has the
    empty certificate.
*/
typedef struct
{
    ecpp_step_struct * steps;
    slong length;
    slong alloc;
}
ecpp_cert_struct;

typedef ecpp_cert_struct ecpp_cert_t[1];

/* Points ********************************************************************/

void ecpp_point_init(ecpp_point_t P);
void ecpp_point_clear(ecpp_point_t P);
void ecpp_point_set(ecpp_point_t P, const ecpp_point_t Q);
void ecpp_point_set_affine(ecpp_point_t P, const fmpz_t x, const fmpz_t y);
void ecpp_point_zero(ecpp_point_t P);
int ecpp_point_is_zero(const ecpp_point_t P);

/* Certificates **************************************************************/

void ecpp_cert_init(ecpp_cert_t cert);
void ecpp_cert_clear(ecpp_cert_t cert);
void ecpp_cert_reset(ecpp_cert_t cert);
ecpp_step_struct * ecpp_cert_push(ecpp_cert_t cert);
void ecpp_cert_pop(ecpp_cert_t cert);

/* certificate text formats (both are read by ecpp_cert_set_str) */
#define ECPP_CERT_FORMAT_FLINT 0
#define ECPP_CERT_FORMAT_PARI 1

void ecpp_cert_print(const ecpp_cert_t cert, int format);
void ecpp_cert_fprint(FILE * file, const ecpp_cert_t cert, int format);
char * ecpp_cert_get_str(const ecpp_cert_t cert, int format);
int ecpp_cert_set_str(ecpp_cert_t cert, const char * str);

/* Main functions ************************************************************/

int ecpp_prove(ecpp_cert_t cert, const fmpz_t n);
int ecpp_is_prime(const fmpz_t n);
int ecpp_verify(const ecpp_cert_t cert, const fmpz_t n);
int ecpp_verify_step(const ecpp_step_struct * s);
void ecpp_set_verbose(int verbose);

#ifdef __cplusplus
}
#endif

#endif
