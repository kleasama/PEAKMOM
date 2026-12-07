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
