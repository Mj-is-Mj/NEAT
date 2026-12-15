#ifndef _CPU_H_
#define _CPU_H_

#ifndef THREAD_COUNT
    #warning No thread count specified, using 12...
    #define THREAD_COUNT 12
#endif

#ifndef BUSYWAIT_MS
    #define BUSYWAIT_MS 100
#endif

#endif