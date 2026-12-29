#ifndef OMPTBX_STUBS_H
#define OMPTBX_STUBS_H

#if !defined(_OPENMP)

/* The stubs have names of their own. With the names of OpenMP, a library
   that is loaded later and uses OpenMP would call the stubs instead of its
   OpenMP runtime, where the symbols of cctbx are global (on Linux). */
#define omp_set_num_threads omptbx_stub_omp_set_num_threads
#define omp_get_num_threads omptbx_stub_omp_get_num_threads
#define omp_get_max_threads omptbx_stub_omp_get_max_threads
#define omp_get_thread_num omptbx_stub_omp_get_thread_num
#define omp_get_num_procs omptbx_stub_omp_get_num_procs
#define omp_set_dynamic omptbx_stub_omp_set_dynamic
#define omp_get_dynamic omptbx_stub_omp_get_dynamic
#define omp_in_parallel omptbx_stub_omp_in_parallel
#define omp_set_nested omptbx_stub_omp_set_nested
#define omp_get_nested omptbx_stub_omp_get_nested
#define omp_init_lock omptbx_stub_omp_init_lock
#define omp_destroy_lock omptbx_stub_omp_destroy_lock
#define omp_set_lock omptbx_stub_omp_set_lock
#define omp_unset_lock omptbx_stub_omp_unset_lock
#define omp_test_lock omptbx_stub_omp_test_lock
#define omp_init_nest_lock omptbx_stub_omp_init_nest_lock
#define omp_destroy_nest_lock omptbx_stub_omp_destroy_nest_lock
#define omp_set_nest_lock omptbx_stub_omp_set_nest_lock
#define omp_unset_nest_lock omptbx_stub_omp_unset_nest_lock
#define omp_test_nest_lock omptbx_stub_omp_test_nest_lock
#define omp_get_wtime omptbx_stub_omp_get_wtime
#define omp_get_wtick omptbx_stub_omp_get_wtick

#ifdef __cplusplus
extern "C"
{
#endif

typedef int omp_lock_t;

typedef struct
{
  int owner;
  int count;
} omp_nest_lock_t;

void
omp_set_num_threads(int num_threads);

int
omp_get_num_threads(void);

int
omp_get_max_threads(void);

int
omp_get_thread_num(void);

int
omp_get_num_procs(void);

void
omp_set_dynamic(int dynamic_threads);

int
omp_get_dynamic(void);

int
omp_in_parallel(void);

void
omp_set_nested(int nested);

int
omp_get_nested(void);

void
omp_init_lock(omp_lock_t* lock);

void
omp_destroy_lock(omp_lock_t* lock);

void
omp_set_lock(omp_lock_t* lock);

void
omp_unset_lock(omp_lock_t* lock);

int
omp_test_lock(omp_lock_t* lock);

void
omp_init_nest_lock(omp_nest_lock_t* nlock);

void
omp_destroy_nest_lock(omp_nest_lock_t* nlock);

void
omp_set_nest_lock(omp_nest_lock_t* nlock);

void
omp_unset_nest_lock(omp_nest_lock_t* nlock);

int
omp_test_nest_lock(omp_nest_lock_t* nlock);

double
omp_get_wtime(void);

double
omp_get_wtick(void);

#ifdef __cplusplus
}
#endif

#endif /* !defined(_OPENMP) */

#endif /* OMPTBX_STUBS_H */
