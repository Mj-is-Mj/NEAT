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

namespace SequentialOps {
    enum Operator {
        ADD,
        SUB,
        MTPY,
        DIVIDE,
        OPERATOR_COUNT,
    };

    enum OperatorFlags {
        USE_ADD = 1<<0,
        USE_SUB = 1<<1,
        USE_MTPY = 1<<2,
        USE_DIVIDE = 1<<3,
    };

    struct Operation {
        double val;
        Operator op;
    };

    extern double operand_value_center;
    extern double operand_value_range;
    extern int operand_string_len_min;
    extern int operand_string_len_step;
    extern int tries;
    extern OperatorFlags operators;

    extern double fitness_req;
    extern double recent_pred_weight; // How heavily the the most recent operation prediction is weighted [0,1]


    // Create a list of operations
    void* create_operations(void* data);

    // Evaluate an organism on the sequential operations problem
    bool evaluate_seq_ops(NEAT::Organism* org, void* data);
};

#endif