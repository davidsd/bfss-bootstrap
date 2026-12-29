/* The trusted measuring tool (docs/FILE_FORMATS.md §7.2; docs/DESIGN.md §11.7, guarantees G3 and G7). C, macOS.
 *
 * Usage: measure RESULT_FILE CAP_KIB PROGRAM [ARGS...]
 *
 * Runs PROGRAM in a new process group, with stdin from /dev/null. stdout and stderr are inherited: the gate points
 * them at files of the run directory, and nothing the program prints is ever read as a measurement.
 *
 * While the program runs, the tool samples the whole process tree every 20 ms through the kernel (proc_pidinfo), and
 * the kernel wakes it the moment the program exits (kqueue, NOTE_EXIT), so the wall time is exact below 20 ms too:
 *   - resident memory, summed over the tree;
 *   - threads, summed over the tree.
 * If the summed resident memory exceeds CAP_KIB, it kills the process group and the tree, and records the run as
 * capped.
 *
 * When the program ends, the tool records:
 *   - the wall time, from the monotonic clock;
 *   - the exit status;
 *   - the peak resident memory: the larger of the sampled tree peak and the kernel's own maximum for the program;
 *   - the peak thread count;
 *   - whether the run was capped.
 *
 * RESULT_FILE gets six tab-separated lines. The gate keeps it where the program under test cannot write (its
 * sandbox):
 *   status        exit:<code> | signal:<number>
 *   wall_s        seconds, %.6f
 *   peak_rss_mib  MiB, %.1f
 *   peak_threads  integer (sampled; counts helper processes too, so it is reported, not judged)
 *   busy_threads  CPU time of the program and its descendants divided by the wall time, %.2f: the average number of
 *                 threads doing work, which the gate compares with the reference's thread count
 *   capped        0 | 1
 * Exit status: 0 when the program was run and measured, whatever its own status; 2 on a usage or system error.
 */
#include <errno.h>
#include <fcntl.h>
#include <libproc.h>
#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/event.h>
#include <sys/proc_info.h>
#include <sys/resource.h>
#include <sys/wait.h>
#include <time.h>
#include <unistd.h>

#define MAX_PIDS 4096

static double now_s(void) {
  struct timespec t;
  clock_gettime(CLOCK_MONOTONIC, &t);
  return (double)t.tv_sec + (double)t.tv_nsec * 1e-9;
}

/* The program's process group plus every descendant of the program, without duplicates. */
static int collect(pid_t root, pid_t pgid, pid_t *out, int cap) {
  int n = 0;
  out[n++] = root;
  for (int i = 0; i < n && n < cap; i++) {
    pid_t kids[MAX_PIDS];
    int k = proc_listchildpids(out[i], kids, (int)sizeof kids);
    if (k <= 0) continue;
    if (k > MAX_PIDS) k = k / (int)sizeof(pid_t); /* some releases return bytes */
    if (k > MAX_PIDS) k = MAX_PIDS;
    for (int j = 0; j < k && n < cap; j++) {
      int seen = 0;
      for (int m = 0; m < n; m++) if (out[m] == kids[j]) { seen = 1; break; }
      if (!seen && kids[j] > 0) out[n++] = kids[j];
    }
  }
  pid_t group[MAX_PIDS];
  int g = proc_listpgrppids(pgid, group, (int)sizeof group);
  if (g > MAX_PIDS) g = g / (int)sizeof(pid_t);
  if (g > MAX_PIDS) g = MAX_PIDS;
  for (int j = 0; j < g && n < cap; j++) {
    int seen = 0;
    for (int m = 0; m < n; m++) if (out[m] == group[j]) { seen = 1; break; }
    if (!seen && group[j] > 0) out[n++] = group[j];
  }
  return n;
}

static void sample(pid_t root, pid_t pgid, unsigned long long *rss, long *threads, pid_t *pids, int *npids) {
  *rss = 0;
  *threads = 0;
  *npids = collect(root, pgid, pids, MAX_PIDS);
  for (int i = 0; i < *npids; i++) {
    struct proc_taskinfo ti;
    if (proc_pidinfo(pids[i], PROC_PIDTASKINFO, 0, &ti, (int)sizeof ti) == (int)sizeof ti) {
      *rss += ti.pti_resident_size;
      *threads += ti.pti_threadnum;
    }
  }
}

int main(int argc, char **argv) {
  if (argc < 4) {
    fprintf(stderr, "usage: measure RESULT_FILE CAP_KIB PROGRAM [ARGS...]\n");
    return 2;
  }
  const char *result = argv[1];
  char *end = NULL;
  errno = 0;
  unsigned long long cap_kib = strtoull(argv[2], &end, 10);
  if (errno != 0 || end == argv[2] || *end != '\0' || cap_kib == 0) {
    fprintf(stderr, "measure: CAP_KIB must be a positive integer\n");
    return 2;
  }
  FILE *rf = fopen(result, "w");
  if (!rf) {
    fprintf(stderr, "measure: cannot write %s: %s\n", result, strerror(errno));
    return 2;
  }

  double t0 = now_s();
  pid_t child = fork();
  if (child < 0) {
    fprintf(stderr, "measure: fork: %s\n", strerror(errno));
    return 2;
  }
  if (child == 0) {
    setpgid(0, 0);
    int devnull = open("/dev/null", O_RDONLY);
    if (devnull >= 0) { dup2(devnull, 0); close(devnull); }
    execvp(argv[3], argv + 3);
    fprintf(stderr, "measure: cannot run %s: %s\n", argv[3], strerror(errno));
    _exit(127);
  }
  setpgid(child, child); /* both sides set it, so it holds whichever runs first */

  unsigned long long peak_rss = 0;
  long peak_threads = 0;
  int capped = 0;
  int status = 0;
  struct rusage ru;
  memset(&ru, 0, sizeof ru);
  static pid_t pids[MAX_PIDS];
  /* The kernel reports the program's exit on this queue, so the wait between samples ends at the exit, not 20 ms
   * later. If the program has already ended, the registration fails and the first wait4 below reaps it. */
  int kq = kqueue();
  int watching = 0, exited = 0;
  if (kq >= 0) {
    struct kevent reg;
    EV_SET(&reg, child, EVFILT_PROC, EV_ADD | EV_ONESHOT, NOTE_EXIT, 0, NULL);
    watching = kevent(kq, &reg, 1, NULL, 0, NULL) == 0;
  }
  for (;;) {
    /* Once the kernel has reported the exit, wait for it rather than poll, so no extra 20 ms can slip in. */
    pid_t r = wait4(child, &status, exited ? 0 : WNOHANG, &ru);
    if (r == child) break;
    if (r < 0 && errno != EINTR) {
      fprintf(stderr, "measure: wait4: %s\n", strerror(errno));
      return 2;
    }
    unsigned long long rss;
    long threads;
    int npids;
    sample(child, child, &rss, &threads, pids, &npids);
    if (rss > peak_rss) peak_rss = rss;
    if (threads > peak_threads) peak_threads = threads;
    if (!capped && rss > cap_kib * 1024ULL) {
      capped = 1;
      kill(-child, SIGKILL);
      for (int i = 0; i < npids; i++) kill(pids[i], SIGKILL);
    }
    struct timespec ts = {0, 20 * 1000 * 1000};
    if (watching) {
      struct kevent ev;
      if (kevent(kq, NULL, 0, &ev, 1, &ts) == 1) exited = 1; /* the exit, or nothing after 20 ms */
    } else {
      nanosleep(&ts, NULL);
    }
  }
  double wall = now_s() - t0;
  if (kq >= 0) close(kq);
  /* Descendants that outlive the program are stopped too, so nothing keeps running after the measurement. */
  kill(-child, SIGKILL);

  unsigned long long own = (unsigned long long)ru.ru_maxrss; /* bytes on macOS */
  if (own > peak_rss) peak_rss = own;
  if (peak_threads < 1) peak_threads = 1;
  if (peak_rss > cap_kib * 1024ULL) capped = 1;

  if (WIFSIGNALED(status)) fprintf(rf, "status\tsignal:%d\n", WTERMSIG(status));
  else fprintf(rf, "status\texit:%d\n", WEXITSTATUS(status));
  fprintf(rf, "wall_s\t%.6f\n", wall);
  fprintf(rf, "peak_rss_mib\t%.1f\n", (double)peak_rss / 1048576.0);
  fprintf(rf, "peak_threads\t%ld\n", peak_threads);
  fprintf(rf, "capped\t%d\n", capped);
  struct rusage kids;
  memset(&kids, 0, sizeof kids);
  getrusage(RUSAGE_CHILDREN, &kids);
  double cpu = (double)kids.ru_utime.tv_sec + (double)kids.ru_utime.tv_usec * 1e-6 + (double)kids.ru_stime.tv_sec +
               (double)kids.ru_stime.tv_usec * 1e-6;
  fprintf(rf, "busy_threads\t%.2f\n", wall > 0 ? cpu / wall : 0.0);
  if (fclose(rf) != 0) {
    fprintf(stderr, "measure: cannot write %s: %s\n", result, strerror(errno));
    return 2;
  }
  return 0;
}
