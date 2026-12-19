#include "stateproblems.h"

#include "debug.h"
#include "neat.h"
#include "network.h"
#include "organism.h"

#include <cassert>
#include <cmath>
#include <cstring>
#include <iostream>

namespace Timer {
    double step_size = 0.1;
    double center = 15.0;
    double range = 10.0;
    int tries = 8;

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
            std::max(std::abs(timer - actual) - 0.5*step_size, 0.0) / timer
        ), 0.5);
    }

    // Evaluate an organism on the timer problem
    bool evaluate_timer(NEAT::Organism* org, void* data) {
        const double* timers = (double*)data;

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

namespace SequentialOps {
    double operand_value_center = 5.0;
    double operand_value_range  = 15.0;
    int operand_string_len_min  = 3;
    int operand_string_len_step = 1;
    int tries = 12;
    OperatorFlags operator_flags = (OperatorFlags)(0
        | OperatorFlags::USE_ADD
        | OperatorFlags::USE_SUB
        // | OperatorFlags::USE_MTPY
    );

    double fitness_req = 0.99;
    double recent_pred_weight = 0.5;

    // Non-externs
    int operator_type_count;
    int operation_count;
    Operator available_ops[Operator::OPERATOR_COUNT] = {Operator::ADD};
    int sensor_map[Operator::OPERATOR_COUNT] = {0};
    bool is_init = false;

    // Compute all non-externs
    void init() {
        // Clear maps and whatnot
        memset(available_ops, 0, sizeof(available_ops)); 
        memset(sensor_map, 0, sizeof(sensor_map));

        // Fill operator array and sensor map
        operator_type_count = 0;
        for (int i = 0; i < (int)Operator::OPERATOR_COUNT; ++i) {
            // If the operator is to be used, add to operator array and sensor map
            if ((1<<i) & operator_flags) {
                available_ops[operator_type_count] = (Operator)i;
                ++operator_type_count;
                sensor_map[i] = operator_type_count;
            }
        }


        // Get operation count
        operation_count = tries*operand_string_len_min
            + operand_string_len_step*((tries-1)*tries/2);

        assert(operation_count > 0);
        assert(operator_type_count > 0);
        
        is_init = true;
    }

    void* create_operations(void* data) {
        if (data) {
            delete (Operation*)data;
            return nullptr;
        }

        if (!is_init) init();
        
        // Allocate new operation array
        Operation* operations_arr = new Operation[operation_count];

        // Fill with new operations
        for (int i = 0; i < operation_count; ++i) {\
            operations_arr[i].val = operand_value_center + operand_value_range*(0.5-NEAT::randfloat());
            operations_arr[i].op  = available_ops[rand() % operator_type_count];
        }

        return operations_arr;
    }

    // Modified MSE that outputs a value [0,1]
    inline double MSE_normd(const double y, const double pred) {
        const double err = y - pred;
        const double norm = y*y + pred*pred;
        return std::sqrt((err*err) / (2*norm));
    }

    bool evaluate_seq_ops(NEAT::Organism* org, void* data) {
        const Operation* operators = (const Operation*)data;

        // Initialize input data
        double in[Operator::OPERATOR_COUNT+1] = {0}; 
        in[0] = 1.0;

        if (!is_init) init();

        // Loop variables
        org->fitness = 1e-5;
        int i = 0;

        for (int t = 0; t < tries; ++t) {
            // Flush network, clearing any activations
            org->net->flush();

            double correct_val = 0; // Correct value across entire string
            double correct_pred = 0; // Correct prediction based on last predicted value
            double predval = 0; // Current prediction

            // Being an operator string
            for (int o = 0; o < operand_string_len_min + t*operand_string_len_step; ++o) {
                assert(i < operation_count); // ** Temporary

                // Get next operator (could just use pointer incrementation but whatever)
                const Operation* op = &operators[i++];

                // Get actual value
                switch (op->op) {
                    case Operator::ADD:
                        correct_val += op->val;
                        correct_pred = predval + op->val;
                        break;
                    case Operator::SUB:
                        correct_val -= op->val;
                        correct_pred = predval - op->val;
                        break;
                    case Operator::MTPY:
                        correct_val *= op->val;
                        correct_pred = predval * op->val;
                        break;
                    case Operator::DIVIDE:
                        correct_val /= op->val;
                        correct_pred = predval / op->val;
                        break;
                    default:
                        DEBUG0(std::cerr << "ERROR: Unknown operator " << op->op << std::endl);
                        exit(-1);
                }

                // Load sensor
                in[sensor_map[op->op]] = op->val;
                org->net->load_sensors(in);
                in[sensor_map[op->op]] = 0;

                // Run
                if (!org->net->activate()) {
                    DEBUG2(std::cout << "Network looped in evaluate_seq_ops"  << std::endl);
                    continue;
                }

                // Get output from network
                predval = (*(org->net->outputs.begin()))->activation;

                // Fitness takes both the most recent prediction and the string of predictions into account
                org->fitness += (1.0
                    - recent_pred_weight * MSE_normd(correct_pred, predval)
                    - (1.0-recent_pred_weight) * MSE_normd(correct_val, predval)
                );
            }
        }

        org->fitness /= (double)i;

        org->winner = org->fitness > fitness_req;

        return org->winner;
    }
}