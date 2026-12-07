/* Kernel runtime: one-time table set-up, CPU level queries. */
#include <stdatomic.h>
#ifdef _WIN32
#include <windows.h>
#define LOCK AcquireSRWLockExclusive
#define UNLOCK ReleaseSRWLockExclusive
static SRWLOCK lock = SRWLOCK_INIT;
#else
#include <pthread.h>
#define LOCK pthread_mutex_lock
#define UNLOCK pthread_mutex_unlock
static pthread_mutex_t lock = PTHREAD_MUTEX_INITIALIZER;
#endif

/* Quadrature tables; filled once before first evaluation. */
void pm_gauss_tables(void);
void pm_far_tables(void);

/* 1 if this library's ISA is at most that level and the CPU has it; caller loads the
   widest library that answers 1.  Baseline code so any CPU can ask.  0 off x86. */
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
