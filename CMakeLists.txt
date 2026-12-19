cmake_minimum_required(VERSION 3.10)

PROJECT( neat )

FILE(GLOB neat_sources src/*.cpp)

ADD_EXECUTABLE( neat ${neat_sources} )
target_include_directories(neat PRIVATE include)

# Get processor count and use twice that many threads
include(ProcessorCount)
ProcessorCount(proc)
math(EXPR swthreads "2 * ${proc}" OUTPUT_FORMAT DECIMAL)

set(CPP_FLAGS
    -Wall -Wpedantic 
    # -g -fsanitize=address
    -DTHREAD_COUNT=${swthreads}
)

target_compile_options(neat PRIVATE ${CPP_FLAGS})
target_link_options(neat PRIVATE ${CPP_FLAGS})