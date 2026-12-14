#include "stateproblems.h"

#include "debug.h"
#include "neat.h"
#include "network.h"
#include "organism.h"

#include <cassert>
#include <iostream>

namespace Timer {
    double step_size = 0.2;
    double center = 15.0;
    double range = 5.0;
    int tries = 4;

    double output_threshhold = 0.5;
    double success_thresh = 0.95;
    double success_weight = 0.0;


    // Get a list of timer lengths (array of doubles)
    void* get_timer_lengths(void* data) {
        // Delete data if any
        if (data) {
            delete (double*)data;
            return nullptr;
        }
        // Return nullptr if range is 0
        // (we're just going to use `center` every time)
        if (range <= 0) {
            return nullptr;
        }

        // Otherwise, create and return a list of timer values
        double* times = new double[tries];
        for (int i = 0; i < tries; ++i) {
            times[i] = center + range*(NEAT::randfloat()-0.5);
        }

        return (void*)times;
    }

    double eval_timer_single(const double timer, const double actual) {
        return std::pow(1.0 - (
            std::abs(timer - actual) / timer
        ), 0.5);
    }

    // Evaluate an organism on the timer problem
    bool evaluate_timer(NEAT::Organism* org, void* data) {
        double* timers = (double*)data;

        // Input values
        double in[2] = {1.0, 0.0};

        // Load `center` into inputs if not using randomness
        if (range <= 0)
            in[1] = center;

        double fitness_sum = 0.0;
        int successes = 0;
        double last_out;
        double timer_val = center;

        // For each try
        for (int i = 0; i < tries; ++i) {
            // Load random timer amount (if using randomness)
            if (range > 0)
                timer_val = timers[i];

            // Initially, load with timer value
            in[1] = timer_val;
            org->net->load_sensors(in);
            // After, load with 0
            in[1] = 0;

            // Stop if exceeded timer by 2x
            int max_steps = (2.0 / step_size) * timer_val; 

            // Step network until max steps or output
            for (int s = 0; s < max_steps; ++s) {

                // If loops, 0 fitness, move to next try
                if (!org->net->activate()) {
                    // DEBUG0(std::cout << "NETWORK LOOPED" << std::endl);
                    // fitness_sum += 0.0;
                    break;
                }

                // Grab output
                last_out = (*(org->net->outputs.begin()))->activation;

                // Evaluate and break if signal is provided
                if (last_out > output_threshhold) {
                    double fit = eval_timer_single(timer_val, ((double)(s) * step_size));
                    fitness_sum += fit;

                    if (fit > success_thresh) {
                        ++successes;
                    }
                    break;
                }

                // Load input values
                org->net->load_sensors(in);
            }
        }

        // Set fitness
        org->fitness = (fitness_sum / (double)tries) + 1e-5;
        org->fitness += ((double)successes / (double)tries) * success_weight;

        // Success only if above threshold on all tries
        org->winner = successes >= tries;
        return org->winner;
    }
}