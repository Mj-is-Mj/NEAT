#ifndef _STATE_PROBLEMS_H_
#define _STATE_PROBLEMS_H_

#include "neat.h"
#include "organism.h"

namespace Timer {
    extern double step_size; // The time in seconds of each step
    extern double center; // The average length of the timer in seconds
    extern double range; // The range of random deviation (0 --> no randomness)
    extern int tries; // The number of attempts given to each organism


    // Get a list of timer lengths (array of doubles)
    void* get_timer_lengths(void* data);

    // Evaluate an organism on the timer problem
    bool evaluate_timer(NEAT::Organism* org, void* data);
}

#endif