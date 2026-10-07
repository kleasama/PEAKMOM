/* Program-counter sampler linked into profile_peakmom, because -pg emits nothing on
   MinGW.  A thread reads the main thread's program counter every millisecond and writes
   the samples, after the load address of the image, to pm_samples.txt at exit;
   validation/profile.py rebases them and maps them to lines.  Only the calling thread is
   sampled, which is where pm_parallel_for runs the work of a single-threaded call. */

#ifdef _WIN32
#include <windows.h>
#include <stdio.h>
#include <stdlib.h>

#define PM_MAX (1 << 22)

static HANDLE pm_thread;
static unsigned long long *pm_pc;
static volatile int pm_n, pm_stop;

static DWORD WINAPI pm_sample(LPVOID unused) {
  CONTEXT c;
  (void)unused;
  while (!pm_stop) {
    c.ContextFlags = CONTEXT_CONTROL;
    if (SuspendThread(pm_thread) != (DWORD)-1) {
      if (GetThreadContext(pm_thread, &c) && pm_n < PM_MAX)
        pm_pc[pm_n++] = (unsigned long long)c.Rip;
      ResumeThread(pm_thread);
    }
    Sleep(1);
  }
  return 0;
}

__attribute__((constructor)) static void pm_profile_start(void) {
  HANDLE h;
  pm_pc = (unsigned long long *)malloc(PM_MAX*sizeof *pm_pc);
  if (!pm_pc || !DuplicateHandle(GetCurrentProcess(), GetCurrentThread(),
                                 GetCurrentProcess(), &pm_thread, 0, FALSE,
                                 DUPLICATE_SAME_ACCESS))
    return;
  timeBeginPeriod(1);
  h = CreateThread(NULL, 0, pm_sample, NULL, 0, NULL);
  if (h) CloseHandle(h);
}

__attribute__((destructor)) static void pm_profile_stop(void) {
  FILE *f;
  int i;
  pm_stop = 1;
  Sleep(30);
  timeEndPeriod(1);
  f = fopen("pm_samples.txt", "w");
  if (!f) return;
  fprintf(f, "# load %llx\n", (unsigned long long)GetModuleHandleW(NULL));
  for (i = 0; i < pm_n; i++) fprintf(f, "%llx\n", pm_pc[i]);
  fclose(f);
}
#endif
