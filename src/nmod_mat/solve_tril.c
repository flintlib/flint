/*
    Copyright (C) 2010, 2011 Fredrik Johansson
    Copyright (C) 2026 Vincent Neiger

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

#include "nmod.h"
#include "nmod_vec.h"
#include "nmod_mat.h"
#include "nmod_mat/impl.h"

/* the substitution, out of line: inlined in the caller, its short dot
   products were compiled to slower code (seen on x86-64) */
FLINT_STATIC_NOINLINE void
_solve_tril_classical(nmod_mat_t X, const nmod_mat_t L, const nmod_mat_t B,
        int unit, nn_srcptr inv, nn_ptr tmp)
{
    slong i, j, n = L->r, m = B->c;
    nmod_t mod = L->mod;

    const dot_params_t params = _nmod_vec_dot_params(n, mod);

    for (i = 0; i < m; i++)
    {
        for (j = 0; j < n; j++)
            tmp[j] = nmod_mat_entry(X, j, i);

        for (j = 0; j < n; j++)
        {
            ulong s;
            s = _nmod_vec_dot(nmod_mat_entry_ptr(L, j, 0), tmp, j, mod, params);
            s = nmod_sub(nmod_mat_entry(B, j, i), s, mod);
            if (!unit)
                s = nmod_mul(s, inv[j], mod);
            tmp[j] = s;
        }

        for (j = 0; j < n; j++)
            nmod_mat_entry(X, j, i) = tmp[j];
    }
}

void
nmod_mat_solve_tril_classical(nmod_mat_t X, const nmod_mat_t L, const nmod_mat_t B, int unit)
{
    slong i, n;
    nmod_t mod;
    nn_ptr inv, tmp;
    TMP_INIT;

    /* by rows of X with delayed reductions (impl.h), unless B has few
       columns: one dot product per entry */
    if (NMOD_MAT_SOLVE_TRI_LEFT_ROWS(L->r, B->c, L->mod.n))
    {
        _nmod_mat_solve_tri_rows_delayed(X, L, B, unit, 0, 0);
        return;
    }

    n = L->r;
    mod = L->mod;

    if (n <= 0 || B->c == 0)
        return;

    TMP_START;

    /* inverses of the diagonal entries: one inversion */
    if (!unit)
    {
        inv = TMP_ALLOC(n * sizeof(ulong));
        for (i = 0; i < n; i++)
            inv[i] = nmod_mat_entry(L, i, i);
        _nmod_vec_invert(inv, inv, n, mod);
    }
    else
        inv = NULL;

    tmp = TMP_ALLOC(n * sizeof(ulong));
    _solve_tril_classical(X, L, B, unit, inv, tmp);

    TMP_END;
}

void
nmod_mat_solve_tril_recursive(nmod_mat_t X, const nmod_mat_t L, const nmod_mat_t B, int unit)
{
    nmod_mat_t LA, LC, LD, XX, XY, BX, BY;
    slong r, n, m;

    n = L->r;
    m = B->c;
    r = n / 2;

    if (n == 0 || m == 0)
        return;

    /*
    Denoting inv(M) by M^, we have:

    [A 0]^ [X]  ==  [A^          0 ] [X]  ==  [A^ X]
    [C D]  [Y]  ==  [-D^ C A^    D^] [Y]  ==  [D^ (Y - C A^ X)]
    */

    nmod_mat_window_init(LA, L, 0, 0, r, r);
    nmod_mat_window_init(LC, L, r, 0, n, r);
    nmod_mat_window_init(LD, L, r, r, n, n);
    nmod_mat_window_init(BX, B, 0, 0, r, m);
    nmod_mat_window_init(BY, B, r, 0, n, m);
    nmod_mat_window_init(XX, X, 0, 0, r, m);
    nmod_mat_window_init(XY, X, r, 0, n, m);

    nmod_mat_solve_tril(XX, LA, BX, unit);
    nmod_mat_submul(XY, BY, LC, XX);
    nmod_mat_solve_tril(XY, LD, XY, unit);

    nmod_mat_window_clear(LA);
    nmod_mat_window_clear(LC);
    nmod_mat_window_clear(LD);
    nmod_mat_window_clear(BX);
    nmod_mat_window_clear(BY);
    nmod_mat_window_clear(XX);
    nmod_mat_window_clear(XY);
}

void
nmod_mat_solve_tril(nmod_mat_t X, const nmod_mat_t L, const nmod_mat_t B, int unit)
{
    /* see impl.h */
    const int route = _nmod_mat_solve_tri_route(L->r, B->c, L->mod.n, unit,
                                                0);

    if (route == NMOD_MAT_SOLVE_TRI_TILES
            && _nmod_mat_solve_tri_tiles(X, L, B, unit, 0, 0,
                    NMOD_MAT_SOLVE_TRI_TILES_COPY(L->r, X->stride)))
        return;

    if (route == NMOD_MAT_SOLVE_TRI_RECURSIVE
            || NMOD_MAT_SOLVE_TRI_LEFT_REC(L->r, B->c, L->mod.n))
        nmod_mat_solve_tril_recursive(X, L, B, unit);
    else
        nmod_mat_solve_tril_classical(X, L, B, unit);
}
