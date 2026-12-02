/*
    Mj
*/

#include "exputil.h"

#include "genome.h"
#include "neat.h"
#include "organism.h"
#include "path.h"
#include "population.h"
#include "species.h"
#include "debug.h"

#include <cstdio>
#include <iostream>
#include <iomanip>
#include <cstring>

#define DEFAULT_PATH "exp_unnamed"

typedef bool(evaluatefunc)(NEAT::Organism* org, void* data);

int epoch(
    NEAT::Population* pop, 
    int generation,
    char* const filename,
    ChampData* champ_data,
    evaluatefunc prim_eval,
    evaluatefunc secn_eval,
    void* eval_data
) {
    std::vector<NEAT::Organism*>::iterator curorg;
    std::vector<NEAT::Species*>::iterator curspecies;

    // Evaluate each organism with the primary evaluation function
    for (curorg=pop->organisms.begin(); curorg != pop->organisms.end(); ++curorg) {
        prim_eval(*curorg, eval_data);
    }

    // Aggregate fitness stats
    for (curspecies = pop->species.begin(); curspecies != pop->species.end(); ++curspecies) {
        (*curspecies)->compute_average_fitness();
        (*curspecies)->compute_max_fitness();
    }

    // If a secondary evaluation function is provided, select a champion to evaluate
    if (secn_eval != nullptr) {
        // Create sorted species list
        std::vector<NEAT::Species*> sorted_species(pop->species.begin(), pop->species.end());
        std::sort(sorted_species.begin(), sorted_species.end(), NEAT::order_new_species);

        // Update checked/unchecked
        std::vector<NEAT::Species*>::iterator curspecies;
        for (curspecies = sorted_species.begin(); curspecies != sorted_species.end(); ++curspecies) {
            if ((*curspecies)->compute_max_fitness() > (*curspecies)->max_fitness_ever)
                (*curspecies)->checked = false;
        }

        // Find next unchecked
        curspecies = sorted_species.begin();
        while (curspecies != sorted_species.end() && (*curspecies)->checked) {
            ++curspecies;
        }

        // If no unchecked found, default to first species
        if (curspecies == sorted_species.end()) curspecies = sorted_species.begin();
        (*curspecies)->checked = true;

        // Extract champion
        NEAT::Organism* champ = (*curspecies)->get_champ();
        champ->net->flush();

        // Re-evaluate
        secn_eval(champ, eval_data);
    }

    // Tally winners, record info about first winner
    int winner_count = 0;
    for (curorg=pop->organisms.begin(); curorg != pop->organisms.end(); ++curorg) {
        if ((*curorg)->winner) {
            // Get first winner
            if (winner_count == 0 && champ_data) {
                champ_data->id = (*curorg)->gnome->genome_id;
                champ_data->evals = NEAT::pop_size*(generation-1) + champ_data->id;
                champ_data->genes = (*curorg)->gnome->extrons();
                champ_data->nodes = (*curorg)->gnome->nodes.size();
            }
            // Increment winner count
            ++winner_count;
        }
    }
    const bool anywin = winner_count > 0;

    // Print to file if provided
    const bool print = generation % NEAT::print_every == 0;
    if ((anywin || print) && filename != nullptr) {
        pop->print_to_file_by_species(filename);
    }

    // Find and display/output winner
    if (anywin) {
        if (pop->winnergen == 0) pop->winnergen = generation;

        for (curorg=pop->organisms.begin(); curorg != pop->organisms.end(); ++curorg) {
            // Skip non-winners
            if (!(*curorg)->winner) continue; 

            // Print winner
            DEBUG1(std::cout << "WINNER IS #" << (*curorg)->gnome->genome_id << std::endl);
            NEAT::print_Genome_tofile((*curorg)->gnome, "champion");
        }
    }

    pop->epoch(generation);

    return winner_count;
}

NEAT::Population* do_experiment(
    int max_gens,
    const char* const output_dir,
    const char* const startgenes_file,
    evaluatefunc prim_eval,
    evaluatefunc secn_eval,
    void* eval_data
) {
    char op_path[PATHLEN];
    char* run_path = nullptr;

    // Copy parent path, or use default
    if (output_dir != nullptr) {
        strcpy(op_path, output_dir);
    }
    else {
        strcpy(op_path, DEFAULT_PATH);
    }

    // Remove trailing slash if needed
    int op_pathlen = strlen(op_path);
    if (op_path[op_pathlen-1] == '/') {
        --op_pathlen;
        op_path[op_pathlen] = '0';
    }

    // If non-empty path
    if (op_pathlen > 0) {
        // Find available directory
        makeNextAvailDir(op_path);
        op_pathlen = strlen(op_path);

        // Update run_path pointer
        run_path = op_path + op_pathlen;
    }
    // If empty path
    else {
        *op_path = '0';
        run_path = op_path;
    }

    // Add trailing slash
    *run_path = '/';
    ++run_path;
    ++op_pathlen;


    // Read initial genome
    NEAT::Genome* start_genome = nullptr;
    {
        DEBUG1(std::cout << "Reading initial genome" << std::endl);

        std::ifstream iFile(startgenes_file, std::ios::in);
        char curword[20];
        int id;

        iFile >> curword;
        iFile >> id;

        start_genome = new NEAT::Genome(id, iFile);
    }

    // Open main statout file
    strcpy(run_path, "statout");
    std::ofstream main_statout(op_path, std::ios::out);

    // Main data
    NEAT::Population* pop = nullptr;
    char* gen_path = nullptr;
    bool found_winner = false;
    // ** replace with malloc perchance?
    ChampData champs[NEAT::num_runs]; memset(champs, 0, NEAT::num_runs * sizeof(ChampData));
    ChampData aggregate_champs;
    int successes = 0;
    int spec_count = 0;
    int gen = 1;
    
    // Main loop
    for (int run = 1; run <= NEAT::num_runs; ++run) {
        std::cout << "RUN #" << run << std::endl;
        
        // Create directory for run output
        if (NEAT::num_runs > 1) {
            #ifndef DISABLE_GEN_FILEOUT
                sprintf(run_path, "run_%d/", run);
                gen_path = run_path + strlen(run_path);
                makeDir(op_path);
            #else
                sprintf(run_path, "run_%d_", run);
                gen_path = run_path + strlen(run_path);
            #endif
        }
        else {
            gen_path = run_path;
        }

        #ifndef DISABLE_RUN_STATOUT
            // Open per-run statout file
            strcpy(gen_path, "statout");
            std::ofstream run_statout(op_path, std::ios::out);
        #endif

        DEBUG1(std::cout << "Spawning population off of inital genome" << std::endl);
        pop = new NEAT::Population(start_genome, NEAT::pop_size);
        pop->verify();

        found_winner = false;
        spec_count = 0;
        for (gen = 1; gen <= max_gens; ++gen) {
            // Create directory for generation output
            sprintf(gen_path, "gen_%d", gen);

            // Record and break if a winner is found
            if (0 < epoch(pop, gen, op_path, &(champs[run]), prim_eval, secn_eval, eval_data)) {
                found_winner = true;
            }

            #ifndef DISABLE_RUN_STATOUT
                // Write stats to statout
                if (run_statout) {
                    // Generation number, species count
                    run_statout 
                        << "Gen " << gen << std::endl
                        << "\tSpecies Count = " << pop->species.size() << std::endl;
                    
                    // ID SIZE AVGFIT MAXFIT
                    for (auto curspecies = pop->species.begin(); curspecies != pop->species.end(); ++curspecies) {
                        run_statout << "\t"
                            << std::setw( 5) << (*curspecies)->id << " "
                            << std::setw( 5) << (*curspecies)->size() << " "
                            << std::setw(10) << (*curspecies)->ave_fitness << " "
                            << std::setw(10) << (*curspecies)->max_fitness << std::endl;
                    }
            }
            #endif

            // Add to spec count (for getting average number of species throughout run)
            spec_count += pop->species.size();

            // End run if a winner was found
            if (found_winner) break;
        }

        // Aggregate stats
        if (found_winner) {
            aggregate_champs.evals += champs[run].evals;
            aggregate_champs.genes += champs[run].genes;
            aggregate_champs.nodes += champs[run].nodes;
            ++successes;
        }

        #ifndef DISABLE_RUN_STATOUT
            // Write run result to run statout file
            if (run_statout) {
                run_statout << std::endl;
                if (found_winner) {
                    run_statout << "CHAMP NODES: " << champs[run].nodes << std::endl;
                    run_statout << "CHAMP GENES: " << champs[run].genes << std::endl;
                    run_statout << "CHAMP EVALS: " << champs[run].evals << std::endl;
                }
                else {
                    run_statout << "FAILURE" << std::endl;
                }
                run_statout << "AVG SPECIES COUNT: " << (double)spec_count / (double)gen << std::endl;
            }

            // Close run statout
            run_statout.close();
        #endif

        // Write run result to main statout file
        if (main_statout) {
            main_statout << "RUN #" << run << std::endl;
            if (found_winner) {
                main_statout << "\tCHAMP NODES: " << champs[run].nodes << std::endl;
                main_statout << "\tCHAMP GENES: " << champs[run].genes << std::endl;
                main_statout << "\tCHAMP EVALS: " << champs[run].evals << std::endl;
            }
            else {
                main_statout << "\tFAILURE" << std::endl; 
            }
            main_statout << "\tAVG SPECIES COUNT: " << (double)spec_count / (double)gen << std::endl;
        }

        // Display run winner stats
        if (found_winner)
            std::cout
                << "\tWinner Nodes: " << champs[run].nodes << std::endl
                << "\tWinner Genes: " << champs[run].genes << std::endl
                << "\tWinner Evals: " << champs[run].evals << std::endl;
        else
            std::cout << "\tFAILED" << std::endl;

        if (run < NEAT::num_runs) delete pop;
    }

    // Write aggregate stats to main statout file
    main_statout << std::endl
        << "Failures: " << (NEAT::num_runs - successes) << " out of " << NEAT::num_runs
            << " (failrate = " << (double)(NEAT::num_runs-successes) / (double)NEAT::num_runs << ")"<< std::endl
        << "Average Nodes: " << (successes > 0 ? (double)aggregate_champs.nodes / (double)successes : 0) << std::endl
        << "Average Genes: " << (successes > 0 ? (double)aggregate_champs.genes / (double)successes : 0) << std::endl
        << "Average Evals: " << (successes > 0 ? (double)aggregate_champs.evals / (double)successes : 0) << std::endl;
    
    // Close main statout file
    main_statout.close();

    // Display aggregate stats
    std::cout
        << "Failures: " << (NEAT::num_runs - successes) << " out of " << NEAT::num_runs << std::endl
        << "Average Nodes: " << (successes > 0 ? (double)aggregate_champs.nodes / (double)successes : 0) << std::endl
        << "Average Genes: " << (successes > 0 ? (double)aggregate_champs.genes / (double)successes : 0) << std::endl
        << "Average Evals: " << (successes > 0 ? (double)aggregate_champs.evals / (double)successes : 0) << std::endl;

    return pop;
}