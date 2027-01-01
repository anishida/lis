/* Memory that the process can still use. */
#ifndef __LIS_AVAILABLE_MEMORY_H__
#define __LIS_AVAILABLE_MEMORY_H__

#include <stdint.h>
#include "lis.h"

#ifdef __cplusplus
extern "C"
{
#endif

/*
 * Estimate the memory in bytes that is available now, to choose between solvers that need
 * more or less of it.
 *
 * Linux: MemAvailable of /proc/meminfo, limited by the memory cgroups of the process and
 * their parents (version 1 and 2 at the usual mount points under /sys/fs/cgroup).
 * Windows: available physical memory. 0: unknown, as on other systems; an exhausted limit
 * gives 1. Swap space is not counted.
 *
 * This is a snapshot, not a reservation; other processes may take the memory. LIS itself
 * does not use it.
 */
extern LIS_INT lis_get_available_memory(uint64_t *bytes);

#ifdef __cplusplus
}
#endif

#endif
