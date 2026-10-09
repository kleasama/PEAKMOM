/* Runtime of the Fortran kernel: the one-time table initialization, the per-thread last
   error message, the per-thread floating-point environment and the thread pool of the
   batched entry. */
#define _GNU_SOURCE
#include <stdatomic.h>
#include <stdlib.h>
#ifdef _WIN32
#include <process.h>
#include <windows.h>
#define LOCK AcquireSRWLockExclusive
#define UNLOCK ReleaseSRWLockExclusive
#define TRYLOCK TryAcquireSRWLockExclusive
#define WAIT(c, m) SleepConditionVariableSRW(c, m, INFINITE, 0)
#define SIGNAL WakeConditionVariable
static SRWLOCK lock = SRWLOCK_INIT, pool_lock = SRWLOCK_INIT;
static CONDITION_VARIABLE wake = CONDITION_VARIABLE_INIT, done = CONDITION_VARIABLE_INIT;
#else
#include <pthread.h>
#include <sched.h>
#include <unistd.h>
#define LOCK pthread_mutex_lock
#define UNLOCK pthread_mutex_unlock
#define TRYLOCK(m) (pthread_mutex_trylock(m) == 0)
#define WAIT pthread_cond_wait
#define SIGNAL pthread_cond_signal
static pthread_mutex_t lock = PTHREAD_MUTEX_INITIALIZER;
static pthread_mutex_t pool_lock = PTHREAD_MUTEX_INITIALIZER;
static pthread_cond_t wake = PTHREAD_COND_INITIALIZER, done = PTHREAD_COND_INITIALIZER;
#endif

#define LASTERR_LEN 256

/* Fills the quadrature tables once, before the first evaluation on any thread. */
void pm_gauss_tables(void);
void pm_far_tables(void);

/* 1 when this library needs at most that instruction set and the CPU has it, so that a
   caller loads the widest library whose own question answers yes; baseline code, so that a
   baseline CPU can ask.  0 off x86. */
#if (defined(__i386__) || defined(__x86_64__)) && defined(__GNUC__)
__attribute__((target("arch=x86-64"))) int peakmom_cpu_v3(void) {
#if defined(__AVX2__) && defined(__FMA__) && !defined(__AVX512F__)
  __builtin_cpu_init();
  return __builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma");
#else
  return 0;
#endif
}

__attribute__((target("arch=x86-64"))) int peakmom_cpu_v4(void) {
#if defined(__AVX512F__) && defined(__AVX512DQ__) && defined(__AVX512BW__) && defined(__AVX512VL__)
  __builtin_cpu_init();
  return __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512dq") &&
         __builtin_cpu_supports("avx512bw") && __builtin_cpu_supports("avx512vl") &&
         __builtin_cpu_supports("avx512cd");
#else
  return 0;
#endif
}
#else
int peakmom_cpu_v3(void) { return 0; }
int peakmom_cpu_v4(void) { return 0; }
#endif

void pm_init(void) {
  static atomic_int ready;
  if (atomic_load_explicit(&ready, memory_order_acquire)) return;
  LOCK(&lock);
  if (!atomic_load_explicit(&ready, memory_order_relaxed)) {
    pm_gauss_tables();
    pm_far_tables();
    atomic_store_explicit(&ready, 1, memory_order_release);
  }
  UNLOCK(&lock);
}

static _Thread_local char last_error[LASTERR_LEN + 1];

void pm_lasterr_set(const char *msg, int n) {
  int i;
  if (n > LASTERR_LEN) n = LASTERR_LEN;
  for (i = 0; i < n; i++) last_error[i] = msg[i];
  last_error[n < 0 ? 0 : n] = '\0';
}

int pm_lasterr_get(char *buf, int buflen) {
  int len = 0, i;
  while (len < LASTERR_LEN && last_error[len]) len++;
  if (buf && buflen > 0) {
    for (i = 0; i < len && i < buflen - 1; i++) buf[i] = last_error[i];
    buf[i] = '\0';
  }
  return len;
}

/* 53-bit x87 precision and SSE round-to-nearest without FTZ/DAZ; returns the old state. */
#if (defined(__i386__) || defined(__x86_64__)) && defined(__GNUC__)
int pm_fpenv_enter(void) {
  unsigned short cw, ncw = 0x027F;
  unsigned int mx, nmx = 0x1F80;
  __asm__ __volatile__("fnstcw %0" : "=m"(cw));
  __asm__ __volatile__("stmxcsr %0" : "=m"(mx));
  __asm__ __volatile__("fldcw %0" : : "m"(ncw));
  __asm__ __volatile__("ldmxcsr %0" : : "m"(nmx));
  return (int)(((unsigned)cw << 16) | (mx & 0xFFFF));
}

void pm_fpenv_leave(int saved) {
  unsigned short cw = (unsigned short)((unsigned)saved >> 16);
  unsigned int mx = (unsigned)saved & 0xFFFF;
  __asm__ __volatile__("fldcw %0" : : "m"(cw));
  __asm__ __volatile__("ldmxcsr %0" : : "m"(mx));
}
#else
int pm_fpenv_enter(void) { return 0; }
void pm_fpenv_leave(int saved) { (void)saved; }
#endif

/* body(ctx, i) runs once for every i = 1..n on the caller and up to nt - 1 pool threads.
   Pool threads start on demand, park holding no lock and need no cleanup, so process exit
   cannot deadlock; the module is pinned against unloading.  A call that finds the pool busy
   runs on its own thread.  nt <= 0: OMP_NUM_THREADS if set, else the available CPUs. */
typedef void (*pm_body)(void *ctx, int i);
struct loop { pm_body body; void *ctx; int n; atomic_llong next; };

static struct loop *job;
static int seats, busy, pool;

static void run(struct loop *l) {
  int fp = pm_fpenv_enter();
  long long i;
  while ((i = atomic_fetch_add(&l->next, 1) + 1) <= l->n) l->body(l->ctx, (int)i);
  pm_fpenv_leave(fp);
}

#ifdef _WIN32
static unsigned __stdcall worker(void *unused)
#else
static void *worker(void *unused)
#endif
{
  struct loop *l;
  (void)unused;
  LOCK(&lock);
  for (;;) {
    while (seats == 0) WAIT(&wake, &lock);
    seats--;
    busy++;
    l = job;
    UNLOCK(&lock);
    run(l);
    LOCK(&lock);
    if (--busy == 0) SIGNAL(&done);
  }
  return 0;
}

static int spawn(void) {
#ifdef _WIN32
  HMODULE self;
  HANDLE h;
  if (pool == 0)
    GetModuleHandleExW(GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS | GET_MODULE_HANDLE_EX_FLAG_PIN,
                       (LPCWSTR)&job, &self);
  h = (HANDLE)_beginthreadex(NULL, 8 << 20, worker, NULL, STACK_SIZE_PARAM_IS_A_RESERVATION,
                             NULL);
  if (h) CloseHandle(h);
  return h != NULL;
#else
  pthread_t t;
  pthread_attr_t a;
  int ok;
  pthread_attr_init(&a);
  pthread_attr_setstacksize(&a, 8 << 20);
  pthread_attr_setdetachstate(&a, PTHREAD_CREATE_DETACHED);
  ok = pthread_create(&t, &a, worker, NULL) == 0;
  pthread_attr_destroy(&a);
  return ok;
#endif
}

static int cpus(void) {
  const char *s = getenv("OMP_NUM_THREADS");
  int n = 0;
  if (s && atoi(s) > 0) return atoi(s);
#ifdef _WIN32
  DWORD_PTR proc, sys;
  if (GetProcessAffinityMask(GetCurrentProcess(), &proc, &sys))
    for (; proc; proc &= proc - 1) n++;
  return n > 0 ? n : (int)GetActiveProcessorCount(ALL_PROCESSOR_GROUPS);
#else
#ifdef __linux__
  cpu_set_t set;
  if (sched_getaffinity(0, sizeof set, &set) == 0) n = CPU_COUNT(&set);
#endif
  return n > 0 ? n : (int)sysconf(_SC_NPROCESSORS_ONLN);
#endif
}

void pm_parallel_for(int n, int nt, pm_body body, void *ctx) {
  static atomic_int ncpu;
  struct loop l = {body, ctx, n, 0};
  int t;
  if (nt <= 0 && n > 1) {
    if (!ncpu) ncpu = cpus();
    nt = ncpu;
  }
  if (nt > n) nt = n;
  if (nt < 2 || !TRYLOCK(&pool_lock)) {
    run(&l);
    return;
  }
  LOCK(&lock);
  while (pool < nt - 1 && spawn()) pool++;
  job = &l;
  seats = nt - 1 < pool ? nt - 1 : pool;
  for (t = 0; t < seats; t++) SIGNAL(&wake);
  UNLOCK(&lock);
  run(&l);
  LOCK(&lock);
  seats = 0;
  while (busy) WAIT(&done, &lock);
  UNLOCK(&lock);
  UNLOCK(&pool_lock);
}
