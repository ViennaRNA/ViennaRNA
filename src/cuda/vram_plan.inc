/*
 *  how much device memory one chunk may take
 *
 *  usable = margin x (free VRAM, less the first-launch reserve until a chunk has run),
 *  and under a budget at most margin x (budget - what this process holds).
 *  The held figure is this process's own memory as the driver (NVML) reports it, or an
 *  assumed context size, so another program's memory lowers the free limit but never the
 *  budget. The free VRAM is read before each chunk, and the choice of 16- or 32-bit fML
 *  storage depends on it; the results do not.
 *  The margin covers allocator granularity and launch overheads.
 */

#include <dlfcn.h>

extern "C" size_t             vrna_budget_vram(size_t device_total);   /* budget.c */

/* size assumed for the context where the driver does not report this process's memory */
#define VRAM_CONTEXT_ASSUMED  ((size_t)256 << 20)

/* growth of the context at its first kernel launch, charged until a chunk has run */
#define VRAM_LAUNCH_RESERVE    ((size_t)32 << 20)

static int    g_vram_launched = 0;   /* a chunk has run its kernels */

/* layout of nvmlProcessInfo_v2_t, filled by nvmlDeviceGetComputeRunningProcesses_v3 */
typedef struct {
  unsigned int        pid;
  unsigned long long  used;
  unsigned int        gpu_instance;
  unsigned int        compute_instance;
} vram_nvml_proc_t;

typedef int (*vram_nvml_init_f)(void);
typedef int (*vram_nvml_handle_f)(const char *, void **);
typedef int (*vram_nvml_procs_f)(void *, unsigned int *, vram_nvml_proc_t *);

static int                g_nvml = 0;   /* 0 untried, 1 usable, -1 not available */
static void               *g_nvml_dev;
static vram_nvml_procs_f  g_nvml_procs;

/* load NVML and look up the current device, once */
static int
vram_nvml_open(void)
{
  if (g_nvml)
    return g_nvml > 0;

  g_nvml = -1;

  void                *lib = dlopen("libnvidia-ml.so.1", RTLD_NOW | RTLD_LOCAL);
  if (lib == NULL)
    return 0;

  vram_nvml_init_f    init  = (vram_nvml_init_f)dlsym(lib, "nvmlInit_v2");
  vram_nvml_handle_f  by_id = (vram_nvml_handle_f)dlsym(lib, "nvmlDeviceGetHandleByPciBusId_v2");
  char                bus[32];
  int                 dev = 0;

  g_nvml_procs = (vram_nvml_procs_f)dlsym(lib, "nvmlDeviceGetComputeRunningProcesses_v3");
  if ((init == NULL) || (by_id == NULL) || (g_nvml_procs == NULL) || (init() != 0) ||
      (cudaGetDevice(&dev) != cudaSuccess) ||
      (cudaDeviceGetPCIBusId(bus, (int)sizeof(bus), dev) != cudaSuccess) ||
      (by_id(bus, &g_nvml_dev) != 0))
    return 0;

  g_nvml = 1;
  return 1;
}


/* device memory of this process as the driver counts it, 0 if the driver does not report it */
static size_t
vram_nvml_mine(void)
{
  static vram_nvml_proc_t p[256];
  unsigned int            n = 256, i;
  const unsigned int      me = (unsigned int)getpid();

  if (!vram_nvml_open())
    return 0;

  if (g_nvml_procs(g_nvml_dev, &n, p) == 0)
    for (i = 0; i < n; i++)
      if ((p[i].pid == me) && (p[i].used != ~0ull) && (p[i].used > 0))
        return (size_t)p[i].used;

  /* a driver that does not list this process is not asked again */
  g_nvml = -1;
  return 0;
}


/* device memory held by this process: the figure of the driver, or else an assumed size */
static size_t
vram_held(void)
{
  size_t held = vram_nvml_mine();

  if (held == 0)
    held = VRAM_CONTEXT_ASSUMED;

  if (!g_vram_launched)
    held += VRAM_LAUNCH_RESERVE;

  return held;
}


static size_t g_vram_cap      = 0;          /* budget at the last query, 0 for none */
static int    g_vram_over_n   = 0;          /* records folded alone over the budget */

/* budget for which the fML storage width was last chosen */
static int          g_fml_chosen  = 0;
static size_t       g_fml_cap     = 0;

/* choose 16-bit or 32-bit fML storage, again whenever the budget changed */
static void
vram_fml_decide(size_t usable)
{
  const unsigned long long  cells = VRNA_CUDA_CHUNK_CELLS;
  const int                 Ls[3] = { 600, 2000, 5601 };
  double                    per_cell = 0.0;
  int                       t;

  if ((g_fml_chosen) && (g_fml_cap == g_vram_cap))
    return;

  g_fml_chosen  = 1;
  g_fml_cap     = g_vram_cap;

  /*
   *  price a full chunk in 32-bit storage at the largest bytes per cell of three lengths,
   *  so that the choice errs towards 16-bit storage, which cannot run out of memory
   */
  for (t = 0; t < 3; t++) {
    const double  c = (double)(Ls[t] + 1) * (double)(Ls[t] + 2) / 2.0;
    const double  b = (double)(md_bytes_per_file_mode(Ls[t], 0) +
                               md_bytes_at_lmax(Ls[t], 0) +
                               vrna_cuda_int_loop_bytes_per_file(Ls[t]) +
                               vrna_cuda_int_loop_bytes_at_lmax(1, Ls[t]) +
                               vrna_cuda_hp_mb_loop_bytes_per_file(Ls[t]) +
                               vrna_cuda_hp_mb_loop_bytes_at_lmax(1, Ls[t])) / c;
    if (b > per_cell)
      per_cell = b;
  }

  vrna_cuda_fml_int16_auto_decide(usable, (size_t)(per_cell * (double)cells));
}


/* bytes one chunk may take; without budgeted only the free memory limits it */
static size_t
gpu_usable_bytes(const int budgeted)
{
  const double  margin  = VRNA_CUDA_VRAM_MARGIN;
  size_t        free_b  = 0, total_b = 0, usable;

  /* after a failed CUDA call nothing fits, and every record is left to the host */
  if (vrna_cuda_failed())
    return 0;

  gpuErrchk(cudaMemGetInfo(&free_b, &total_b));

  if (!g_vram_launched)
    free_b = (free_b > VRAM_LAUNCH_RESERVE) ? free_b - VRAM_LAUNCH_RESERVE : 0;

  usable = (size_t)((double)free_b * margin);

  if (budgeted) {
    const size_t cap = vrna_budget_vram(total_b);

    g_vram_cap = (cap == SIZE_MAX) ? 0 : cap;
    if (g_vram_cap) {
      const size_t  held    = vram_held();
      const size_t  allowed = (cap > held) ? (size_t)((double)(cap - held) * margin) : 0;

      if (allowed < usable)
        usable = allowed;
    }

    vram_fml_decide(usable);
  }

  return usable;
}


PUBLIC size_t
vrna_cuda_usable_bytes(void)
{
  return gpu_usable_bytes(1);
}


/* the free limit alone, which decides whether a record can go to the device at all */
PUBLIC size_t
vrna_cuda_usable_bytes_soft(void)
{
  return gpu_usable_bytes(0);
}


/*
 *  whether a record of the given length may join a chunk that holds n records, the longest
 *  of length lmax, and cells so far, within usable; bytes is the sum of
 *  vrna_cuda_bytes_per_record() over them. A record refused by an empty chunk is left to
 *  the caller
 */
PUBLIC int
vrna_cuda_vram_admits(const int                 n,
                    const size_t              bytes,
                    const int                 lmax,
                    const unsigned long long  cells,
                    const int                 length,
                    const size_t              usable)
{
  const unsigned long long  cap = VRNA_CUDA_CHUNK_CELLS;
  const unsigned long long  c   = (unsigned long long)length * ((unsigned long long)length +
                                                                1ull) / 2ull;
  const int                 L   = (length > lmax) ? length : lmax;

  if (vrna_cuda_bytes_per_chunk(n + 1, L) + bytes + vrna_cuda_bytes_per_record(length) > usable)
    return 0;

  /* a single record larger than the cell cap still folds, alone */
  if ((n > 0) && (cells + c > cap))
    return 0;

  return 1;
}


/* the first sweep has loaded the device code, see VRAM_LAUNCH_RESERVE */
PUBLIC void
vrna_cuda_vram_launched(void)
{
  g_vram_launched = 1;
}


/* warn about a record over the budget that is folded alone; the first five are named */
PUBLIC void
vrna_cuda_vram_over_budget(const size_t need,
                         const size_t allowed)
{
  g_vram_over_n++;

  if (g_vram_over_n <= 5)
    vrna_log_warning("a record needs %.0f MB of VRAM, over the VRAM budget's %.0f MB; folding it "
                     "alone on the device anyway (within what is free)",
                     (double)need / 1048576.0,
                     (double)allowed / 1048576.0);
}
