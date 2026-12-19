/*
    Mj
*/

#ifndef _EXPUTIL_H_
#define _EXPUTIL_H_

#include "organism.h"
#include "population.h"
#include "cpu.h"

#include <atomic>

// Evaluation function
typedef bool(evaluatefunc)(NEAT::Organism* org, void* data);
// Function to create data if nullptr is passed, or delete data that is passed
typedef void*(evaldatainit)(void* data);

// Data collected about champions
struct ChampData {
    int id, evals, genes, nodes;
    double fitness;

    ChampData() : id(0),evals(0),genes(0),nodes(0),fitness(0) {}
};

struct RunData {
    ChampData champ;
    double avg_spec_count;
    int num;
    bool success;

    RunData() : champ(), avg_spec_count(0), num(0), success(false) {}
};

int epoch(
    NEAT::Population* pop, 
    int generation,
    char* const filename,
    ChampData* champ_data,
    evaluatefunc prim_eval,
    evaluatefunc secn_eval,
    void* eval_data
);

void do_run(
    char* const exp_path, 
    int run,
    int max_gens, 
    const NEAT::Genome* start_genome, 
    RunData* const run_data,
    evaluatefunc prim_eval,
    evaluatefunc secn_eval,
    evaldatainit init_eval_data,
    std::atomic<bool>* is_done,
    NEAT::Population** ppop
);

NEAT::Population* do_experiment(
    int max_gens,
    const char* const output_dir,
    const char* const startgenes_file,
    evaluatefunc prim_eval,
    evaluatefunc secn_eval,
    evaldatainit init_eval_data,
    int thread_count = THREAD_COUNT
);

#endif