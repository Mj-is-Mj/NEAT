/*
    Mj
*/

#ifndef _EXPUTIL_H_
#define _EXPUTIL_H_

#include "organism.h"
#include "population.h"

typedef bool(evaluatefunc)(NEAT::Organism* org, void* data);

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
    evaluatefunc secn_eval = nullptr,
    void* eval_data = nullptr
);

#endif