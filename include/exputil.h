/*
    Mj
*/

#ifndef _EXPUTIL_H_
#define _EXPUTIL_H_

#include "organism.h"
#include "population.h"
#include "cpu.h"

// Evaluation function
typedef bool(evaluatefunc)(NEAT::Organism* org, void* data);
// Function to create data if nullptr is passed, or delete data that is passed
typedef void*(evaldatainit)(void* data);

// Data collected about champions
struct ChampData {
    int id, evals, genes, nodes;

    ChampData() : id(0),evals(0),genes(0),nodes(0) {}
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