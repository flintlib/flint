/*
    Copyright (C) 2026 Fredrik Johansson

    This file is part of FLINT.

    FLINT is free software: you can redistribute it and/or modify it under
    the terms of the GNU Lesser General Public License (LGPL) as published
    by the Free Software Foundation; either version 3 of the License, or
    (at your option) any later version.  See <https://www.gnu.org/licenses/>.
*/

/*
    tca field of algebraic numbers: each element carries a pointer to a
    tower (shared between elements) and a level in that tower, and is
    stored in one of four representations (see tca_struct below):
    a rational number, the flat representation (fmpz_mpoly_q in the
    generators of the tower), a dense form in a number field of one
    generator, or a rational function with a factored denominator in a
    tower without algebraic generators. Towers are created and extended
    on demand; arithmetic
    between elements of different towers goes through a tower containing
    the definitions of both, found by definition ids or constructed.

    Towers only grow (new steps appended) or are refined in place, so an
    element referring to (tower, level) never becomes invalid. When a
    tower grows beyond the capacity of its polynomial context, elements
    created with the old context are converted on use.

    Every operation of the tca field holds the mutex of its shared
    state (tca_ctx_struct.mutex; the dense and rational fast paths
    read elements without it, see the comments on the forms).

    This is the internal header of the implementation (the files
    in src/tca/): the structures, the macros and the functions
    shared between the files, which are

    core.c       contexts, elements, the locking layer, method table
    arith.c      arithmetic, comparisons, inverses
    factored.c   arithmetic with factored denominators
    merge.c      common towers: merging, primitive elements
    radical.c    radicals
    explog.c     exponentials, logarithms, transcendental generators
    conj.c       conversions, conjugation, transfer between contexts
    roots.c      roots of polynomials
    real.c       real forms
    dense.c      dense products and dense forms
    io.c         printing, expressions, parsing
    functions.c  elementary functions, comparisons, rounding
    special.c    special functions (Gamma, zeta, polylogarithms, ...)
    multi.c      special functions of several arguments
    hypgeom.c    hypergeometric functions
    modular.c    modular forms, theta and elliptic functions
    dirichlet.c  Dirichlet L-functions, the Lerch transcendent

    The core of the towers (gr_tower.h, src/gr_tower/) provides the
    flat representation, the zero test, the relation searches and the
    certification on which these rest.
*/

#ifndef TCA_IMPL_H
#define TCA_IMPL_H

#include <string.h>
#include <math.h>
#include "fmpz_mpoly_factor.h"
#include "fmpq.h"
#include "fmpzi.h"
#include "fmpz_factor.h"
#include "fmpz_poly.h"
#include "fmpz_poly_factor.h"
#include "fmpq_poly.h"
#include "arb_fmpz_poly.h"
#include "fmpz_mpoly.h"
#include "fmpz_mpoly_q.h"
#include "qqbar.h"
#include "gr.h"
#include "gr_special.h"
#include "fexpr.h"
#include "fexpr_builtin.h"
#include "gr_generic.h"
#include "gr_vec.h"
#include "gr_poly.h"
#include "gr_mat.h"
#include "fmpq_mat.h"
#include "fmpq_vec.h"
#include "acb_poly.h"
#include "fmpz_vec.h"
#include "ulong_extras.h"
#include "arb.h"
#include "mpoly.h"
#include "gr_tower.h"
#include "tca.h"
#include <stdlib.h>
#include "gr_tower/impl.h"
#if FLINT_USES_PTHREAD
/* The tca files define _GNU_SOURCE (for pthread_mutexattr_settype), with
   which the sys/types.h of Cygwin, included by pthread.h, defines a ulong
   type of its own; hide it as in thread_pool/init.c. */
#define ulong ulongxx
#include <pthread.h>
#undef ulong
#endif



/*
    An element of a tca field: a value of the tower F (via F->T) in one
    of four representations (repr):

    - CA_REPR_RATIONAL: a rational number q; F is the trivial tower
      (no generators), level 0.
    - CA_REPR_FLAT: the flat representation data (fmpz_mpoly_q) in the
      polynomial context mctx of F (the current one, or a superseded one
      of F: elements are brought up to date on use), with the prefix
      length level.
    - CA_REPR_DENSE: an element of a number field of one generator a
      (level 1 of F, with a a proven algebraic generator of degree d
      with a monic integral modulus, the descriptor nf of F):
      (c[0] + c[1] a + ... + c[d-1] a^(d-1)) / den with den > 0 and the
      content of c coprime to it.
    - CA_REPR_FACTORED: an element of a tower without algebraic
      generators (a field of rational functions of transcendental
      generators) as fmpz_mpoly_q_factored data, the denominator kept as
      a product of irreducible factors, in the polynomial context mctx
      of F (GR_TOWER_OPT_FACTORED_DENOMINATORS; factored.c). The
      flat view multiplies the denominator out.

    Elements in the rational and the dense representations are read
    without the lock by the fast paths of the method table, so they are
    never changed in place while they may be operands: the locked
    implementations read every operand through _tca_flat_view (a
    temporary flat copy for those two representations and the factored
    one, the element itself for a flat one, brought up to date in
    place), and write only their result (its representation is whatever
    they produce: flat by default, rational for a constant, dense for a
    result of the dense arithmetic, factored for a result of the
    factored arithmetic).
*/
/* (the element type tca_struct is public, read-only: tca.h) */
#define CA_REPR_FLAT TCA_REPR_FLAT
#define CA_REPR_RATIONAL TCA_REPR_RATIONAL
#define CA_REPR_DENSE TCA_REPR_DENSE
#define CA_REPR_FACTORED TCA_REPR_FACTORED

#ifdef CA_UNION_DEBUG
/* (debugging the representations: the fields of the representations an
   element is not in are poisoned, so that a read of them crashes) */
#define CA_POISON_FLAT(x) do { (x)->elem.flat.mctx = (fmpz_mpoly_ctx_struct *) 8; fmpz_mpoly_q_numref(&(x)->elem.flat.data)->coeffs = (fmpz *) 8; fmpz_mpoly_q_numref(&(x)->elem.flat.data)->exps = (ulong *) 8; fmpz_mpoly_q_numref(&(x)->elem.flat.data)->length = 1; fmpz_mpoly_q_denref(&(x)->elem.flat.data)->coeffs = (fmpz *) 8; fmpz_mpoly_q_denref(&(x)->elem.flat.data)->exps = (ulong *) 8; fmpz_mpoly_q_denref(&(x)->elem.flat.data)->length = 1; } while (0)
#define CA_POISON_DENSE(x) do { (x)->elem.dense.poly.coeffs = (fmpz *) 8; (x)->elem.dense.poly.alloc = 0; (x)->elem.dense.poly.length = 1; (x)->elem.dense.nf = (const _gr_tower_dense_field_struct *) 8; } while (0)
#define CA_POISON_RATIONAL(x) do { fmpq_numref(&(x)->elem.q)[0] = 0; fmpq_denref(&(x)->elem.q)[0] = 0; } while (0)
#else
#define CA_POISON_FLAT(x) do { } while (0)
#define CA_POISON_DENSE(x) do { } while (0)
#define CA_POISON_RATIONAL(x) do { } while (0)
#endif

/* (the representation of an operand may be changed by the lock-holding
   thread -- the flat representation into the dense one, see
   _tca_try_dense -- while other threads read it without the lock: the
   data is written before the representation is published) */
#if defined(__GNUC__)
#define CA_REPR(x) __atomic_load_n(&(x)->repr, __ATOMIC_ACQUIRE)
#define CA_REPR_SET(x, v) __atomic_store_n(&(x)->repr, (v), __ATOMIC_RELEASE)
#else
#define CA_REPR(x) ((x)->repr)
#define CA_REPR_SET(x, v) ((x)->repr = (v))
#endif
#define CA_HAS_DENSE(x) (CA_REPR(x) == CA_REPR_DENSE)
#define CA_IS_FLAT(x) (CA_REPR(x) == CA_REPR_FLAT)

/* the depth of the tca field operations in progress in this thread
   (dense forms are made and used only outside of them: the
   implementations read the flat data of their elements) */
extern FLINT_TLS_PREFIX slong _tca_tls_depth;

/* A definition found expressible in a tower (rather than adjoined). */
typedef struct
{
    gr_tower_flat_struct * F;
    ulong def_id;
    fmpz_mpoly_ctx_struct * mctx;
    fmpz_mpoly_q_struct data;
}
tca_alias_struct;

typedef struct
{
    qqbar_struct x;
    gr_tower_flat_struct * F;
    slong gid;
}
tca_qqbar_entry_struct;

struct tca_ctx_struct_tag;

/* A definition found to be a rational function of later definitions
   (merge.c): wherever elements involving the generator def_id and
   one of the generators trigger[0], trigger[1] (0: none) meet, the
   generator def_id becomes the value in their tower (a linear modulus),
   the generators of the value being moved before it. */
typedef struct
{
    ulong def_id;
    ulong trigger[2];
    ulong * needs;      /* a relation found in a tower (NULL otherwise): the definitions its value involves, sorted;
                           the record applies to the towers containing all of them (the triggers are not used) */
    slong num_needs;
    fmpz_mpoly_ctx_struct * vctx;   /* ... and the value, a fraction in the variables needs[0], needs[1], ... */
    fmpz_mpoly_q_struct vdata;
    tca_struct value;
    int have_value;     /* (0: computed by fn(value, data, ctx) on first use) */
    int (*fn)(gr_ptr, void *, gr_ctx_t);
    void * data;
    void (*data_clear)(void *, struct tca_ctx_struct_tag *);
    /* (adds delta to the reference counts of the towers of the elements
       the data holds, by _tca_ref_adjust: NULL if none) */
    void (*data_refs)(void *, slong delta);
}
tca_rebase_struct;

/* The canonical root of unity of order q = l^e for a prime l (p = 0),
   or the principal q-th root of the positive integer p: the generator
   of a tower of its own (avoiding the construction of the algebraic
   number for the cache of algebraic numbers at every request). */
typedef struct
{
    fmpz p;
    ulong q;
    gr_tower_flat_struct * F;
    slong gid;
}
tca_root_entry_struct;

/* A transcendental generator with a constant argument (exp(c), log(c)),
   or pi, hash-consed. */
typedef struct
{
    int kind;
    slong param;                    /* parameter of a special function (def_param) */
    fmpq x;
    fmpq y;                         /* imaginary part of the argument (log of a Gaussian rational) */
    slong nxs;                      /* functions of several arguments: the other (rational) arguments */
    fmpq * xs;
    gr_tower_flat_struct * F;
    slong gid;                      /* the generator in F */
    ulong def_id;                   /* its definition id (the same generator in other towers) */
}
tca_const_trans_entry_struct;

typedef struct tca_ctx_struct_tag
{
    gr_ctx_struct * base;
    gr_tower_flat_struct * trivial;
    tca_const_trans_entry_struct * const_trans;
    slong num_const_trans;
    slong alloc_const_trans;
    gr_tower_flat_struct ** towers;
    slong num_towers;
    slong alloc_towers;
    gr_tower_flat_struct ** gc_queue;   /* towers whose element count dropped to zero */
    slong gc_len;
    slong gc_alloc;
    slong gc_collected;                 /* statistics */
    tca_alias_struct * aliases;
    slong num_aliases;
    slong alloc_aliases;
    tca_rebase_struct * rebases;
    slong num_rebases;
    slong alloc_rebases;
    ulong rebase_serial; /* (changed whenever the records change: the key of the caches of _rebase_pending) */
    int rebasing;        /* (a rebase in progress: the merges inside it do not start another) */
    tca_qqbar_entry_struct * qqbars;
    slong num_qqbars;
    slong alloc_qqbars;
    tca_root_entry_struct * roots;
    slong num_roots;
    slong alloc_roots;
    gr_tower_flat_struct * cyclo_F;   /* GR_TOWER_GENS_COMPOSITE_ROOTS: the tower of the canonical root of unity */
    ulong next_def_id;
    slong num_alg_names;   /* global generator names a1, a2, ... */
    slong num_trans_names; /* t1, t2, ... */
    int merge_flags;
    slong refcount;      /* the contexts sharing this state (views) */
    slong options[GR_TOWER_OPT_NUM_OPTIONS];   /* GR_TOWER_OPT_*, shared by the towers of the context */
    slong depth;         /* nesting of operations in progress (the subfield restrictions apply to the outermost) */
    int conj_depth;      /* nesting of conjugations in progress */
    int hyp_anchored;    /* nesting of the linking steps (Landen, quadratic transformations) in progress */
    struct tca_theta_point_struct * theta_pts;   /* the points of the theta functions of z (modular.c) */
    slong num_theta_pts;
    slong alloc_theta_pts;
    struct tca_mod_point_struct * mod_pts;   /* the values at the reduced points tau0 (modular.c) */
    slong num_mod_pts;
    slong alloc_mod_pts;
    ulong cache_clock;
    struct tca_conj_entry_struct * conj_cache;   /* conjugates of generators, by definition (conj.c) */
    slong num_conj;
    slong next_conj;
    int arg_real_next;                /* the argument of the next special generator is known to be real */
#if FLINT_USES_PTHREAD
    pthread_mutex_t mutex;   /* recursive: every operation on the context holds it */
#endif
}
tca_ctx_struct;

/* The conjugate of the generator with the definition id, as an element
   (conj.c): a ring of the TCA_CONJ_CACHE most recent ones, each holding
   its tower. */
#define TCA_CONJ_CACHE 64

typedef struct tca_conj_entry_struct
{
    ulong def_id;
    tca_struct img;
}
tca_conj_entry_struct;

/* a point of the theta functions of z and the method of its evaluation
   (modular.c) */
typedef struct tca_theta_point_struct
{
    tca_struct tau0;
    tca_struct z0;
    int kind;
    slong i, j, l;
    slong n, dv;
    int s, s2;
    int have_vals;
    tca_struct vals[4];
    ulong stamp;
    int pinned;     /* the values are in use: not evicted */
}
tca_theta_point_struct;

/* the values at a reduced point tau0 (modular.c): for the ratios
   (0, 1) theta_2, theta_3, theta_4, lambda, E_2 */
typedef struct tca_mod_point_struct
{
    tca_struct tau0;
    int have[2][5];
    tca_struct v[2][5];
    int anchor;                         /* 0: not chosen, 1: the anchor tau1, gam; 2: a new generator to be linked to it, 3: linked; -1: none */
    ulong root;                         /* the definition of the generator lambda the values come from (0: none, or not known) */
    ulong stamp;                        /* the last use (the values of the least recently used points are dropped) */
    tca_struct tau1;
    fmpz gam[4];
}
tca_mod_point_struct;

/*
    The context data: the shared state (towers, registry, names, lock)
    and the field restriction of this context. Several contexts may share
    one state (gr_ctx_init_tca_view): the real and algebraic
    fields are views of a complex field, whose elements they share.
*/
typedef struct
{
    tca_ctx_struct * L;
    int field_flags;     /* TCA_REAL, TCA_ALGEBRAIC */
}
tca_view_struct;

#define VIEW(ctx) ((tca_view_struct *) ((ctx)->data))
#define CA_CTX(ctx) (VIEW(ctx)->L)

/* towers continuing with at least this many generators beyond the
   prefix an element lives in are not extended for that element: new
   transcendental generators defined from it go into a copy of the
   prefix (see _tca_trans_gen and _tca_prefix_copy; a tower of only
   the generators the element involves was tried and is slower, since
   the relations with the skipped generators are then rediscovered) */
#define CA_FORK_SUFFIX 4

/* the same for the roots of an element (_tca_root_ui), with a
   longer suffix: roots are found among the later generators of the
   tower, which a copy of the prefix would have to rediscover */
#define CA_ROOT_FORK_SUFFIX 12

#define TOWER(x) ((x)->F->T)

/* values of tca_struct.shallow */
#define CA_SHALLOW_NONE 0         /* the element owns its data */
#define CA_SHALLOW_COPY 1         /* a bitwise copy (gr set_shallow): the data may be another element's */
#define CA_SHALLOW_STALE 2        /* the data is owned by the tower (F->stale): the converted data of a
                                       shallow copy, never freed through the element */


/*
    Garbage collection of towers: every (non-shallow) element counts as a
    reference to its tower; a tower whose count drops to zero is queued,
    and the queue is processed at the end of the outermost operation on
    the context, when no internal pointers to towers are live. Towers
    referenced by the registries of roots of unity, radicals of integers
    and constant transcendentals (canonical definitions) are pinned; the
    entries of the algebraic number cache and the aliases of a collected
    tower are moved to another tower containing the definition, or
    dropped.
*/
#define CA_GC_BATCH 32






/* ---- types shared between the files ---- */

/* an operand of a dense operation as a polynomial in the generator:
   p points to the dense element's poly, or to tmp (a shallow view of a
   rational number) */
typedef struct
{
    const fmpq_poly_struct * p;
    fmpq_poly_struct tmp;
    fmpz c0;
}
tca_dense_view_struct;

/* ---- macros shared between the files ---- */

/*
    Rational elements: those of the trivial tower (no generators), in the
    rational representation. Arithmetic between them needs neither the
    towers nor the lock (the trivial tower is pinned and never changes,
    and a rational element is never changed in place while it may be an
    operand), see the fast paths in core.c.
*/
#define CA_IS_RATIONAL(x, L) (CA_REPR(x) == CA_REPR_RATIONAL && !(x)->shallow)
/* (CA_RETRY_BEGIN, CA_RETRY_END, LOCKED: impl.h) */
/* effort limits of the context's options (see GR_TOWER_LIMIT, GR_TOWER_WITHIN in gr_tower.h) */
#define CA_UNLIMITED(ctx) (CA_CTX(ctx)->options[GR_TOWER_OPT_UNLIMITED] != 0)
#define CA_LIMIT(ctx, k) gr_tower_effort_scale(CA_CTX(ctx)->options[k])
#define CA_WITHIN(ctx, v, k) ((v) <= CA_LIMIT(ctx, k) || _gr_tower_hit())
#define LOCKED_TRUTH(call) truth_t status; _tca_lock(ctx); CA_RETRY_BEGIN status = call; CA_RETRY_END(status == T_UNKNOWN) _tca_unlock(ctx); return status;
#define LOCKED_T(T, call) T status; _tca_lock(ctx); status = call; _tca_unlock(ctx); return status;
#define LOCKED_V(call) _tca_lock(ctx); call; _tca_unlock(ctx);
#define DENSE_ADD 0
#define DENSE_SUB 1
#define DENSE_MUL 2
#define DENSE_DIV 3
/* the operation under the lock; then the dense forms of the result and
   the operands where they apply */
#define LOCKED_DENSE(call, a, b, c) \
    { \
        int status; \
        _tca_lock(ctx); \
        CA_RETRY_BEGIN status = call; CA_RETRY_END(status == GR_UNABLE) \
        if (status == GR_SUCCESS && _tca_tls_depth == 1) \
            _tca_dense_after((tca_struct *) (a), (const tca_struct *) (b), (const tca_struct *) (c), ctx); \
        _tca_unlock(ctx); \
        return status; \
    }

/* ---- variables shared between the files ---- */


/* ---- functions shared between the files ---- */

/* core.c */
gr_tower_flat_struct *
_tca_new_tower(gr_ctx_t ctx);
void
_tca_ref(gr_tower_flat_struct * F);
void
_tca_unref(tca_ctx_struct * L, gr_tower_flat_struct * F);
void
_tca_ref_adjust(gr_tower_flat_struct * F, slong delta);
void
_tca_new_def(gr_tower_gen_struct * g, gr_tower_t T, gr_ctx_t ctx);
ulong
_tca_find_def(char ** name, int kind, slong param, const tca_struct * args, slong n,
    const gr_tower_struct * skip, gr_ctx_t ctx);
void
_tca_set_def(gr_tower_gen_struct * g, gr_tower_t T, ulong def_id, const char * name, gr_ctx_t ctx);
void
_tca_init(tca_t x, gr_ctx_t ctx);
void
_tca_clear_data(tca_t x);
void
_tca_clear(tca_t x, gr_ctx_t ctx);
void
_tca_swap(tca_t x, tca_t y, gr_ctx_t ctx);
void
_tca_fresh(tca_t res, gr_tower_flat_struct * F, slong level, gr_ctx_t ctx);
void
_tca_update(tca_t x);
tca_struct *
_tca_flat_view(const tca_t x_in);
tca_struct *
_tca_flat_view_copy(const tca_t x);
void
_tca_shrink(tca_t x);
slong
_tca_alg_level(const tca_t x);
int
_tca_set(tca_t res, const tca_t x, gr_ctx_t ctx);
int _tca_zero(tca_t res, gr_ctx_t ctx);
void
_tca_normalize_rational(tca_t res, gr_ctx_t ctx);
int _tca_one(tca_t res, gr_ctx_t ctx);
int _tca_set_si(tca_t res, slong c, gr_ctx_t ctx);
int _tca_set_fmpz(tca_t res, const fmpz_t c, gr_ctx_t ctx);
int _tca_set_fmpq(tca_t res, const fmpq_t c, gr_ctx_t ctx);

/* factored denominators (factored.c) */
#define CA_FACTORED_ADD 0
#define CA_FACTORED_SUB 1
#define CA_FACTORED_MUL 2
#define CA_FACTORED_DIV 3
int _tca_factored_tower_ok(gr_tower_flat_struct * F, gr_ctx_t ctx);
void _tca_factored_get_flat(fmpz_mpoly_q_t res, const tca_t x, gr_tower_flat_struct * F);
int _tca_factored_binary(tca_t res, const tca_t x, const tca_t y, int op, gr_ctx_t ctx);
int _tca_factored_inv(tca_t res, const tca_t x, gr_ctx_t ctx);
void
_tca_set_gen(tca_t res, gr_tower_flat_struct * F, slong k, gr_ctx_t ctx);
void
_tca_set_gen_d(tca_t res, gr_tower_flat_struct * F, slong d, gr_ctx_t ctx);
void
_tca_fmpq_frac_part(fmpq_t r);
int
_tca_qqbar_tower(gr_tower_flat_struct ** F_out, slong * gid, const qqbar_t x, int kind, ulong n, const fmpz_t p, gr_ctx_t ctx);
int
_tca_set_qqbar(tca_t res, const qqbar_t x, gr_ctx_t ctx);
int
_tca_set_qqbar_structured(tca_t res, const qqbar_t x, gr_ctx_t ctx);
int
_tca_prime_power_root(tca_t res, const fmpz_t p, ulong l, ulong e, gr_ctx_t ctx);
int
_tca_const_root(tca_t res, const fmpz_t p, ulong n, gr_ctx_t ctx);
int
_tca_root_of_unity(tca_t res, slong p, ulong q, gr_ctx_t ctx);
int
_tca_get_nested(gr_ptr res, tca_t x);
int
_tca_get_qqbar(qqbar_t res, tca_t x, gr_ctx_t ctx);
slong *
_tca_marked_by_creation(slong * count, const int * mark, gr_tower_t T);
int
_tca_gen_is_constant_symbol(const gr_tower_gen_struct * g);
void
_tca_mark_used_gens(int * mark, const fmpz_mpoly_q_t x, const fmpz_mpoly_ctx_struct * mctx, gr_tower_t T);
void
_tca_involved_gens(int * mark, const tca_t x, gr_tower_t T);
truth_t
_tca_is_algebraic_repr(tca_t x);
int
_tca_check_member(tca_t res, gr_ctx_t ctx);
int
_tca_get_qqbar_impl(qqbar_t res, const tca_t x, gr_ctx_t ctx);
int
_tca_get_acb_impl(acb_t res, const tca_t x, slong prec, gr_ctx_t ctx);
gr_tower_struct *
_tca_get_tower_impl(slong * level, const tca_t x, gr_ctx_t ctx);
const fmpz_mpoly_q_struct *
_tca_get_data_impl(const tca_t x, gr_ctx_t ctx);
void
_tca_ctx_stats_impl(gr_ctx_t ctx);

/* io.c */
int
_tca_write(gr_stream_t out, const tca_t x, gr_ctx_t ctx);
int
_tca_gens(gr_vec_t vec, gr_ctx_t ctx);

/* merge.c */
int
_tca_map_element(fmpz_mpoly_q_t res, const fmpz_mpoly_q_t x, const fmpz_mpoly_ctx_t x_mctx, gr_tower_flat_struct * S, slong p, gr_tower_flat_struct * U, gr_ctx_t ctx);
void
_tca_assign_def_ids(gr_tower_flat_struct * F, gr_ctx_t ctx);
gr_tower_flat_struct *
_tca_common_tower(gr_tower_flat_struct * Fx, slong lx, gr_tower_flat_struct * Fy, slong ly, gr_ctx_t ctx);
int
_tca_prim_coords(fmpq * v, const fmpz_mpoly_q_t x, const slong * var, const slong * C, slong m, slong D, const fmpz_mpoly_ctx_t mctx);
int
_tca_common(gr_tower_flat_struct ** U, fmpz_mpoly_q_t xx, fmpz_mpoly_q_t yy,
    tca_t x, tca_t y, gr_ctx_t ctx);

/* arith.c */
void
_tca_install(tca_t res, gr_tower_flat_struct * U, fmpz_mpoly_q_t r, gr_ctx_t ctx);
void
_tca_prefix_copy(tca_t res, tca_t x, gr_ctx_t ctx);

/* rebasing (merge.c): records that the generator of definition
   def_id equals value (a rational function of generators defined later),
   to be applied in the towers containing it and the generator trigger
   or trigger2 (0: none), when elements of a tower involving the
   definition and a trigger meet (_tca_rebase_check) */
void _tca_rebase_add(ulong def_id, ulong trigger, ulong trigger2, const tca_t value, gr_ctx_t ctx);
/* (the same with the value computed by fn(res, data, ctx) when first
   needed: a tower contains the definition and a trigger; data is
   cleared by data_clear(data, L), and the record ignored if fn fails) */
void _tca_rebase_add_lazy(ulong def_id, ulong trigger, int (*fn)(gr_ptr, void *, gr_ctx_t), void * data, void (*data_clear)(void *, struct tca_ctx_struct_tag *), void (*data_refs)(void *, slong), gr_ctx_t ctx);
void _tca_rebase_clear(tca_rebase_struct * r, gr_ctx_t ctx);
void _tca_rebase_tower(gr_tower_flat_struct * F, gr_ctx_t ctx);
void _tca_rebase_export(gr_tower_flat_struct * F, gr_ctx_t ctx);
void _tca_rebase_clear_relation(tca_rebase_struct * r);
int _tca_rebase_check(gr_tower_flat_struct * F, const fmpz_mpoly_q_struct * x, slong n, gr_ctx_t ctx);
ulong _tca_gen_def_of(const tca_t x, gr_ctx_t ctx);
int
_tca_mul(tca_t res, const tca_t x, const tca_t y, gr_ctx_t ctx);
int
_tca_neg(tca_t res, const tca_t x, gr_ctx_t ctx);
truth_t
_tca_is_zero(const tca_t x, gr_ctx_t ctx);
truth_t
_tca_equal(const tca_t x, const tca_t y, gr_ctx_t ctx);
truth_t
_tca_is_one(const tca_t x, gr_ctx_t ctx);
int
_tca_inv(tca_t res, const tca_t x, gr_ctx_t ctx);
int
_tca_div(tca_t res, const tca_t x, const tca_t y, gr_ctx_t ctx);

/* radical.c */
int
_tca_root_fmpq(tca_t res, const fmpq_t c, ulong n, gr_ctx_t ctx);
int
_tca_root_ui(tca_t res, const tca_t x_in, ulong n, gr_ctx_t ctx);

/* explog.c */
int
_tca_pi(tca_t res, gr_ctx_t ctx);
int
_tca_log_root_of_unity(tca_t res, tca_t x, int * status, gr_ctx_t ctx);
int
_tca_trans_gen(tca_t res, tca_t x, int kind, gr_ctx_t ctx);
int
_tca_exp_log(tca_t res, const tca_t x_in, int kind, gr_ctx_t ctx);
int
_tca_exp(tca_t res, const tca_t x, gr_ctx_t ctx);
int
_tca_log(tca_t res, const tca_t x, gr_ctx_t ctx);

/* conj.c */
int
_tca_get_fmpq(fmpq_t res, const tca_t x, gr_ctx_t ctx);
int
_tca_get_fmpz(fmpz_t res, const tca_t x, gr_ctx_t ctx);
int
_tca_get_si(slong * res, const tca_t x, gr_ctx_t ctx);
int
_tca_get_ui(ulong * res, const tca_t x, gr_ctx_t ctx);
int
_tca_i(tca_t res, gr_ctx_t ctx);
int
_tca_gen_is_i(gr_tower_struct * T, slong d);
void
_tca_set_flat(tca_t res, gr_tower_flat_struct * F, const fmpz_mpoly_q_t x, const fmpz_mpoly_ctx_t x_mctx, gr_ctx_t ctx);
int
_tca_conj(tca_t res, const tca_t x, gr_ctx_t ctx);
int
_tca_fixed_by_conj_map(const tca_t x, gr_ctx_t ctx);
int
_tca_conj_map_sign(const tca_t x, gr_ctx_t ctx);
slong
_tca_prec_limit(const tca_t x, gr_ctx_t ctx);
int
_tca_special_real_arg(int * arg_real, const tca_t x, int kind, gr_ctx_t ctx);
int
_tca_transfer(tca_t res, const tca_t x_in, gr_ctx_t x_ctx, gr_ctx_t ctx);
int
_tca_abs(tca_t res, const tca_t x, gr_ctx_t ctx);
ulong
_tca_conj_gen_def_id(ulong id, gr_ctx_t ctx);
int
_tca_pow(tca_t res, const tca_t x, const tca_t y_in, gr_ctx_t ctx);
int
_tca_sqrt(tca_t res, const tca_t x, gr_ctx_t ctx);

/* roots.c */
int
_tca_poly_roots(gr_vec_t roots, fmpz_vec_t mult, const gr_poly_t poly, int flags, gr_ctx_t ctx);
/* (flag of _tca_poly_roots: the real roots suffice, as for the
   real fields; other roots may still be returned, the caller filters) */
#define CA_ROOTS_REAL_ONLY (1 << 30)
int
_tca_poly_root_near(tca_t res, const gr_poly_t f, const acb_t ref, int pm, gr_ctx_t ctx);

/* dense.c */
int
_tca_poly_mullow(tca_struct * res, const tca_struct * poly1, slong len1,
    const tca_struct * poly2, slong len2, slong n, gr_ctx_t ctx);
int
_tca_mat_mul(gr_mat_t C, const gr_mat_t A, const gr_mat_t B, gr_ctx_t ctx);
int
_tca_mat_det(tca_t res, const gr_mat_t A, gr_ctx_t ctx);
int
_tca_mat_nonsingular_solve(gr_mat_t X, const gr_mat_t A, const gr_mat_t B, gr_ctx_t ctx);
void
_tca_try_dense(tca_t x, gr_ctx_t ctx);
void
_tca_dense_get_flat(fmpz_mpoly_q_t res, const tca_t x, gr_tower_flat_struct * F);
void
_tca_dense_view_dense(tca_dense_view_struct * V, const tca_t x);
void _tca_dense_view_fmpq(tca_dense_view_struct * V, const fmpq_t q);
int _tca_get_fmpq_poly_impl(fmpq_poly_t res, fmpz_poly_t modulus, tca_t x, gr_ctx_t ctx);
void _tca_dense_after(tca_t res, const tca_t x, const tca_t y, gr_ctx_t ctx);
int
_tca_dense_view(tca_dense_view_struct * V, const tca_t x, const _gr_tower_dense_field_struct * D, const gr_tower_flat_struct * F, gr_ctx_t ctx);
int
_tca_dense_op(tca_t res, const tca_dense_view_struct * X, const tca_dense_view_struct * Y, int op, const _gr_tower_dense_field_struct * D);
int
_tca_dense_binary(tca_t res, const tca_t x, const tca_t y, int op, gr_ctx_t ctx);
int
_tca_dense_scalar(tca_t res, const tca_t x, const fmpq_t c, int op, gr_ctx_t ctx);
int
_tca_dense_candidate(const tca_t x);

/* real.c */
int
_tca_tan_pi_gen(tca_t res, ulong M, qqbar_t z, gr_ctx_t ctx);
int
_tca_realify(tca_t x, gr_ctx_t ctx);

/* arith.c (defined by macros) */
int _tca_add(tca_t res, const tca_t x, const tca_t y, gr_ctx_t ctx);
int _tca_sub(tca_t res, const tca_t x, const tca_t y, gr_ctx_t ctx);
int _tca_add_fmpq(tca_t res, const tca_t x, const fmpq_t c, gr_ctx_t ctx);
int _tca_add_fmpz(tca_t res, const tca_t x, const fmpz_t c, gr_ctx_t ctx);
int _tca_add_si(tca_t res, const tca_t x, slong c, gr_ctx_t ctx);
int _tca_add_ui(tca_t res, const tca_t x, ulong c, gr_ctx_t ctx);
int _tca_sub_fmpq(tca_t res, const tca_t x, const fmpq_t c, gr_ctx_t ctx);
int _tca_sub_fmpz(tca_t res, const tca_t x, const fmpz_t c, gr_ctx_t ctx);
int _tca_sub_si(tca_t res, const tca_t x, slong c, gr_ctx_t ctx);
int _tca_sub_ui(tca_t res, const tca_t x, ulong c, gr_ctx_t ctx);
int _tca_mul_fmpq(tca_t res, const tca_t x, const fmpq_t c, gr_ctx_t ctx);
int _tca_mul_fmpz(tca_t res, const tca_t x, const fmpz_t c, gr_ctx_t ctx);
int _tca_mul_si(tca_t res, const tca_t x, slong c, gr_ctx_t ctx);
int _tca_mul_ui(tca_t res, const tca_t x, ulong c, gr_ctx_t ctx);
int _tca_div_fmpq(tca_t res, const tca_t x, const fmpq_t c, gr_ctx_t ctx);
int _tca_div_fmpz(tca_t res, const tca_t x, const fmpz_t c, gr_ctx_t ctx);
int _tca_div_si(tca_t res, const tca_t x, slong c, gr_ctx_t ctx);
int _tca_div_ui(tca_t res, const tca_t x, ulong c, gr_ctx_t ctx);

#endif
