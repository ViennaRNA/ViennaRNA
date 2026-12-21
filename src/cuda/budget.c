/*
 *  Resource budgets: upper limits for the host memory and the device memory
 *  the backend uses
 *
 *  A budget only lowers a limit: each consumer keeps its own limit derived
 *  from what is free.
 */

#ifdef HAVE_CONFIG_H
#include "config.h"
#endif

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>
#include <stdint.h>
#include <unistd.h>
#include <time.h>

#include "ViennaRNA/utils/log.h"
#include "mfe_cuda.h"

typedef struct {
  int     kind;    /* 1 fraction of the device, 2 MB */
  double  value;
} budget_spec_t;

/* the device memory budget, "full" until vrna_budget_vram_set() is called */
static const budget_spec_t  g_vram_default  = { 1, 1.0 };
static budget_spec_t        g_vram          = { 1, 1.0 };


/* parse "quarter", "half", "threequarter", "full" or a positive number */
static int
budget_parse(const char     *s,
             budget_spec_t  *out)
{
  char    *end;
  double  v;

  if (!strcasecmp(s, "quarter"))
    *out = (budget_spec_t){ 1, 0.25 };
  else if (!strcasecmp(s, "half"))
    *out = (budget_spec_t){ 1, 0.5 };
  else if (!strcasecmp(s, "threequarter"))
    *out = (budget_spec_t){ 1, 0.75 };
  else if (!strcasecmp(s, "full"))
    *out = (budget_spec_t){ 1, 1.0 };
  else {
    v = strtod(s, &end);
    if ((end == s) || (*end != '\0') || !(v > 0.0))
      return 0;

    *out = (budget_spec_t){ 2, v };
  }

  return 1;
}


int
vrna_budget_vram_set(const char *spec)
{
  if ((spec == NULL) || (spec[0] == '\0')) {
    g_vram = g_vram_default;
    return 1;
  }

  return budget_parse(spec, &g_vram);
}


/* read a value from /proc/meminfo, in bytes; 0 if unavailable */
static size_t
budget_meminfo(const char *key)
{
  FILE          *f;
  char          line[256];
  unsigned long v;
  size_t        kb  = 0;
  size_t        len = strlen(key);

  if ((f = fopen("/proc/meminfo", "r")) == NULL)
    return 0;

  while (fgets(line, sizeof(line), f))
    if ((!strncmp(line, key, len)) && (line[len] == ':') &&
        (sscanf(line + len + 1, "%lu", &v) == 1)) {
      kb = (size_t)v;
      break;
    }

  fclose(f);
  return kb * (size_t)1024;
}


static size_t
budget_host_available(void)
{
  return budget_meminfo("MemAvailable");
}


/* share of the available host memory that is left free */
#define BUDGET_HOST_HEADROOM  0.15


size_t
vrna_budget_ram_room(void)
{
  static struct timespec  at;
  static size_t           room = SIZE_MAX;
  static int              have = 0;
  struct timespec         now;
  size_t                  avail;

  /* limit the rate at which /proc/meminfo is read */
  clock_gettime(CLOCK_MONOTONIC, &now);
  if (have && ((now.tv_sec - at.tv_sec) * 1000 + (now.tv_nsec - at.tv_nsec) / 1000000 < 20))
    return room;

  at    = now;
  have  = 1;
  avail = budget_host_available();
  /* no limit if the available memory is unknown */
  room  = (avail == 0) ? SIZE_MAX : (size_t)((1.0 - BUDGET_HOST_HEADROOM) * (double)avail);
  return room;
}


int
vrna_budget_ram_over(size_t extra)
{
  return extra > vrna_budget_ram_room();
}


size_t
vrna_budget_ram_limit(void)
{
  const size_t room = vrna_budget_ram_room();

  return (room == SIZE_MAX) ? SIZE_MAX : vrna_budget_rss() + room;
}


/* limit in bytes; SIZE_MAX (none) for "full", and for a fraction of an unknown total */
static size_t
budget_bytes(budget_spec_t  s,
             size_t         total)
{
  if (s.kind == 2)
    return (size_t)(s.value * 1048576.0);

  if (s.value >= 1.0)
    return SIZE_MAX;

  if (total == 0)
    return SIZE_MAX;

  return (size_t)(s.value * (double)total);
}


size_t
vrna_budget_vram(size_t device_total)
{
  return budget_bytes(g_vram, device_total);
}



/*
 *  Host memory model. Each function is an upper bound: the model must never
 *  predict less than a process uses.
 */
#define BUDGET_MIB ((size_t)1048576)

size_t
vrna_budget_compound_bytes(size_t length)
{
  const size_t L = length + 1;

  return (3 * L * L) / 2 + 192 * L + BUDGET_MIB / 2;
}


size_t
vrna_budget_worker_bytes(size_t length)
{
  const size_t L = length + 1;

  /* c and fML for the longest sequence, the backtracking stack, thread stack and arena */
  return 8 * BUDGET_MIB + 5 * L * L;
}




/* host memory the caller holds besides the chunk being backtracked */
static size_t g_held;

void
vrna_budget_held(size_t bytes)
{
  g_held = bytes;
}


size_t
vrna_budget_held_total(void)
{
  return g_held;
}


/* measured instead of estimated, since it includes memory the allocator keeps after a free */
size_t
vrna_budget_rss(void)
{
  FILE          *f;
  unsigned long pages = 0, rss = 0;

  if ((f = fopen("/proc/self/statm", "r")) == NULL)
    return 0;

  if (fscanf(f, "%lu %lu", &pages, &rss) != 2)
    rss = 0;

  fclose(f);
  return (size_t)rss * (size_t)sysconf(_SC_PAGESIZE);
}


int
vrna_budget_workers(int     want,
                    size_t  need_now,
                    size_t  max_length)
{
  const size_t  cap  = vrna_budget_ram_limit();
  size_t        need, room, per;
  int           got;

  if ((cap == SIZE_MAX) || (want <= 1))
    return want;

  per   = vrna_budget_worker_bytes(max_length);
  need  = need_now;
  /* keep a tenth of the room for allocations that come with the threads besides their scratch */
  room  = (cap > need) ? (size_t)((double)(cap - need) * 0.9) : 0;
  got   = (int)(room / per);
  if (got < 1)
    got = 1;

  if (got >= want)
    return want;

  return got;
}
