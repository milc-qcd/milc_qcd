/********** update_fg.c ******************************************************/
/* MIMD version 7 */

/* Force-gradient (FG) molecular-dynamics integrator, with optional
   two-level nesting: gauge force on a fine (inner) level, fermion
   force on a coarse (outer) level.

   References
     I.P. Omelyan, I.M. Mryglod, R. Folk, Comput. Phys. Commun. 151
       (2003) 272.
     A.D. Kennedy, M.A. Clark, P.J. Silva, arXiv:0910.2950.
     H. Yin, R.D. Mawhinney, arXiv:1111.5059.

   One FG step of size h, with T = kinetic (U update) and
   S = potential (P update), is the fourth-order scheme

     exp(h/6 S) exp(h/2 T) exp(2h/3 S + h^3/72 C) exp(h/2 T) exp(h/6 S)

   where C = [S,[T,S]] is the force-gradient term.  The local error is
   O(h^5), so for a fixed trajectory length the energy violation
   Delta H scales as h^4.

   The middle momentum update exp(2h/3 S + h^3/72 C) needs the
   gradient of the force.  Following Hantao Yin we do not compute it
   analytically.  Instead we evaluate the ordinary force at a gauge
   field displaced along the force:

     U' = exp( h^2/24 F(U) ) U           (F = dP/dt, i.e. the momentum
     P <- P + (2h/3) F(U')                increment per unit MD time)

   which reproduces the C term up to O(h^5), the same order as the
   integrator's own error.  Because the auxiliary force F(U) enters
   multiplied by h^2/24, the CG used for it can be considerably
   sloppier than the main MD solve.  For fermion levels this is
   controlled by the input parameter fg_resid_factor: the auxiliary
   solve uses residual  fg_resid_factor * cgresid_md.

   Nesting.  The outer level integrates the fermion action with step
   h = epsilon.  Each of its two "T" half-steps is replaced by
   fg_inner_steps FG steps of the gauge action of size
   h/(2*fg_inner_steps).  Since [S_f,[S_g,S_f]] = 0 (both depend only on
   U), the outer force-gradient term involves only the fermion force,
   so the outer FG update uses the fermion force alone.

   fg_inner_steps = 0 puts gauge and fermion forces together on a
   single FG level.  With n_pseudo = 0 (pure gauge) the outer level
   is empty and the gauge field is integrated with
   2*steps*fg_inner_steps FG steps (or `steps' steps if
   fg_inner_steps = 0).

   Momentum updates are applied lazily: consecutive P updates at the
   same gauge field are accumulated per level and applied just before
   the next U update.  This fuses the h/6 kicks at the boundaries of
   adjacent steps on every level, so the cost per step is the textbook
   two force evaluations plus one auxiliary force (the outer level's
   boundary kick lands at the same U as an inner boundary kick, and
   they are also evaluated together).

   epsilon = outer step size; trajectory length = steps * epsilon.
*/

#include "ks_imp_includes.h"	/* definitions files and prototypes */
#include "../include/openmp_defs.h"
#include <string.h>

/* QUDA residency.  With the gauge and fermion forces both on the GPU
   the momentum lives on the device for the whole trajectory (see
   ranmom.c) and the host copy is stale; with the full gauge pipeline
   (see update_u.c) the gauge field is also kept resident.  The
   force-gradient update must then save and restore the device copies;
   this needs QUDA's FG residency hooks.

   This file is compiled into every ks_imp_rhmc binary, so a QUDA
   without the hooks is a compile-time error only for the
   force-gradient targets (which define FORCE_GRADIENT); other builds
   get a stub that stops at run time if update_fg is ever called. */
#if defined(HAVE_QUDA) && defined(USE_GF_GPU) && defined(USE_FF_GPU)
#include "../include/generic_quda.h"
#if defined(QUDA_MILC_HAVE_FG_RESIDENT)
#define FG_QUDA_MOM 1
#if defined(USE_FL_GPU) && defined(USE_CG_GPU)
#define FG_QUDA_GAUGE 1
#endif
#elif defined(FORCE_GRADIENT)
#error "The force-gradient integrator with GPU gauge and fermion forces needs a QUDA with QUDA_MILC_HAVE_FG_RESIDENT"
#else
#define FG_QUDA_UNSUPPORTED 1
#endif
#endif

#define FG_LAMBDA (1.0/6.0)
#define FG_XI     (1.0/72.0)

/* Which forces a momentum update involves */
#define FG_GAUGE  1
#define FG_FERM   2

/* Accumulated, not-yet-applied momentum updates (MD time units) */
static Real pend_gauge, pend_ferm;
static int fg_iters;
static su3_vector **fg_multi_x;

/* Scratch space for the force-gradient update */
#ifndef FG_QUDA_MOM
static anti_hermitmat *mom_save = NULL;
#endif
static su3_matrix *link_save = NULL;

/* ------------------------------------------------------------------ */
/* Set the momentum aside and continue with a zero momentum field */
static void save_zero_mom(void){
#ifdef FG_QUDA_MOM
  qudaMomResidentSave(1);
#else
  int i, dir; site *s;
  FORALLSITES_OMP(i,s,private(dir)){
    for(dir=XUP;dir<=TUP;dir++) mom_save[4*i+dir] = s->mom[dir];
    memset(s->mom, 0, 4*sizeof(anti_hermitmat));
  } END_LOOP_OMP
#endif
}

static void restore_mom(void){
#ifdef FG_QUDA_MOM
  qudaMomResidentRestore();
#else
  int i, dir; site *s;
  FORALLSITES_OMP(i,s,private(dir)){
    for(dir=XUP;dir<=TUP;dir++) s->mom[dir] = mom_save[4*i+dir];
  } END_LOOP_OMP
#endif
}

/* The host links are always kept current (also in the QUDA gauge
   pipeline, which returns the updated field), since the fat and long
   links are built from them. */
static void save_links(void){
  int i, dir; site *s;
  FORALLSITES_OMP(i,s,private(dir)){
    for(dir=XUP;dir<=TUP;dir++) link_save[4*i+dir] = s->link[dir];
  } END_LOOP_OMP
#ifdef FG_QUDA_GAUGE
  qudaGaugeResidentSave();
#endif
}

static void restore_links(void){
  int i, dir; site *s;
  FORALLSITES_OMP(i,s,private(dir)){
    for(dir=XUP;dir<=TUP;dir++) s->link[dir] = link_save[4*i+dir];
  } END_LOOP_OMP
#ifdef FG_QUDA_GAUGE
  qudaGaugeResidentRestore();
#endif
#ifdef FN
  invalidate_fermion_links(fn_links);
#endif
}

/* ------------------------------------------------------------------ */
/* Apply all accumulated momentum updates at the current gauge field */
static void fg_flush(void){
  if(pend_gauge != 0.0){
    update_h_gauge(pend_gauge);
    pend_gauge = 0.0;
  }
  if(pend_ferm != 0.0){
    fg_iters += update_h_fermion(pend_ferm, fg_multi_x);
    pend_ferm = 0.0;
  }
}

/* Queue a plain momentum update */
static void fg_kick(int which, Real eps){
  if(which & FG_GAUGE) pend_gauge += eps;
  if(which & FG_FERM && n_pseudo > 0) pend_ferm += eps;
}

/* Gauge field update (flushes queued momentum updates first) */
static void fg_drift(Real eps){
  fg_flush();
  update_u(eps);
}

/* Force-gradient momentum update for the forces in `which':
     U' = exp(disp * F(U)) U,  P <- P + eps * F(U'),  U restored.
   Queued updates of other levels commute with this one and are left
   pending. */
static void fg_kick_fg(int which, Real eps, Real disp){

  if(n_pseudo == 0) which &= ~FG_FERM;
  if(which == 0) return;

  /* Save U first: with QUDA the device copy is still resident here,
     and the fermion force below drops it */
  save_links();

  /* Auxiliary force F(U) into an empty momentum field */
  save_zero_mom();
  if(which & FG_GAUGE) update_h_gauge(1.0);
  if(which & FG_FERM)
    fg_iters += update_h_fermion_rsq(1.0, fg_multi_x,
				     fg_resid_factor*fg_resid_factor);

  /* Displace the gauge field along it */
  update_u(disp);
  restore_mom();

  /* Real momentum update with the force at the displaced field */
  if(which & FG_GAUGE) update_h_gauge(eps);
  if(which & FG_FERM)  fg_iters += update_h_fermion(eps, fg_multi_x);

  restore_links();
}

/* One FG step of size h on a level whose forces are `which'.
   The "T" half-steps are either U updates (innermost level) or
   n_inner FG steps of the next level (forces `inner'). */
static void fg_step(int which, Real h, int n_inner, int inner);

static void fg_half_drift(Real t, int n_inner, int inner){
  int k;
  if(n_inner == 0){
    fg_drift(t);
  } else {
    for(k = 0; k < n_inner; k++)
      fg_step(inner, t/n_inner, 0, 0);
  }
}

static void fg_step(int which, Real h, int n_inner, int inner){
  fg_kick(which, FG_LAMBDA*h);
  fg_half_drift(0.5*h, n_inner, inner);
  fg_kick_fg(which, (1.0 - 2.0*FG_LAMBDA)*h,
	     2.0*FG_XI*h*h/(1.0 - 2.0*FG_LAMBDA)); /* = h^2/24 */
  fg_half_drift(0.5*h, n_inner, inner);
  fg_kick(which, FG_LAMBDA*h);
}

/* ------------------------------------------------------------------ */
/* Integrate a trajectory of nsteps outer steps of size eps.
   Returns the total number of CG iterations. */
int update_fg( int nsteps, Real eps, int n_inner, su3_vector **multi_x ){
  int step;
  int outer, inner;

#ifdef FG_QUDA_UNSUPPORTED
  node0_printf("update_fg: this QUDA lacks the force-gradient residency hooks "
	       "(QUDA_MILC_HAVE_FG_RESIDENT); rebuild with a newer QUDA\n");
  terminate(1);
#endif

  if(n_inner < 0){
    node0_printf("update_fg: fg_inner_steps must be >= 0\n");
    terminate(1);
  }

  /* Scratch fields for the force-gradient update, held for the
     duration of the trajectory only */
#ifndef FG_QUDA_MOM
  mom_save  = (anti_hermitmat *)malloc(4*sites_on_node*sizeof(anti_hermitmat));
  if(mom_save == NULL){
    printf("update_fg(%d): no room for scratch fields\n", this_node);
    terminate(1);
  }
#endif
  link_save = (su3_matrix *)malloc(4*sites_on_node*sizeof(su3_matrix));
  if(link_save == NULL){
    printf("update_fg(%d): no room for scratch fields\n", this_node);
    terminate(1);
  }

  fg_multi_x = multi_x;
  fg_iters = 0;
  pend_gauge = pend_ferm = 0.0;

  if(n_inner == 0){
    /* single level, all forces together */
    outer = FG_GAUGE | FG_FERM;  inner = 0;
  } else {
    /* fermions outer, gauge inner */
    outer = FG_FERM;  inner = FG_GAUGE;
  }

  for(step = 1; step <= nsteps; step++){
    fg_step(outer, eps, n_inner, inner);
    /* The trailing kicks stay queued and fuse with the leading kicks
       of the next step.  Reunitarization only removes round-off from
       the truncated exponential in update_u */
    reunitarize_ks();
  }
  fg_flush();

#ifndef FG_QUDA_MOM
  free(mom_save);  mom_save = NULL;
#endif
  free(link_save); link_save = NULL;

  return fg_iters;
}
