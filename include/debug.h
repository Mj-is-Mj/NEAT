#ifndef _DEBUG_H_
#define _DEBUG_H_

// Level 0: Major errors and notices (always on)
// Level 1: Results, aggregated information, status
// Level 2: Minor/frequent notices (e.g. per-species events)
// Level 3: Extremely frequent and insignificant info (e.g. per-organism events)
#ifndef DEBUG_LEVEL
  #define DEBUG_LEVEL 1
#endif

// Disables all `gen_*` files from being created
// Useful when you only care about aggregate results
// or don't want mass file creation for experiments
// with many runs
#define DISABLE_GEN_FILEOUT

// Disables per-run statout files
#define DISABLE_RUN_STATOUT


/// END USER CONFIGURABLE MACROS ///

#define __DEBUG_ON__(...) __VA_ARGS__
#define __DEBUG_OFF__(...)

#define DEBUG0 __DEBUG_ON__

#if DEBUG_LEVEL == 0
  #define DEBUG1 __DEBUG_OFF__
  #define DEBUG2 __DEBUG_OFF__
  #define DEBUG3 __DEBUG_OFF__
#elif DEBUG_LEVEL == 1
  #define DEBUG1 __DEBUG_ON__
  #define DEBUG2 __DEBUG_OFF__
  #define DEBUG3 __DEBUG_OFF__
#elif DEBUG_LEVEL == 2
  #define DEBUG1 __DEBUG_ON__
  #define DEBUG2 __DEBUG_ON__
  #define DEBUG3 __DEBUG_OFF__
#else
  #define DEBUG1 __DEBUG_ON__
  #define DEBUG2 __DEBUG_ON__
  #define DEBUG3 __DEBUG_ON__
#endif

#endif