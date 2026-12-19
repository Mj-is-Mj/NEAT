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

#include <iomanip>
#include <chrono>
#include <cstdio>
#include <iostream>
#include <cstring>
#include <atomic>
#include <thread>

#define DEFAULT_PATH "exp_unnamed"

void printRun(std::ostream& out, const RunData* run_data) {
    out << "RUN #" << run_data->num << " : "
        << (run_data->success ? "SUCCESS" : "FAILURE") << std::endl;

    out << "\tChamp ID:    " << run_data->champ.id << std::endl
        << "\tChamp Nodes: " << run_data->champ.nodes << std::endl
        << "\tChamp Genes: " << run_data->champ.genes << std::endl
        << "\tChamp Evals: " << run_data->champ.evals << std::endl
        << "\tChamp Fit:   " << run_data->champ.fitness << std::endl
        << "\tAvg. Species Count: " << run_data->avg_spec_count << std::endl;
}

void printAverage(std::ostream& out, const RunData* average, double count, const char* const pref = "") {
    out << pref << "Average Nodes: " << (count > 0 ? (double)average->champ.nodes / count : 0) << std::endl
        << pref << "Average Genes: " << (count > 0 ? (double)average->champ.genes / count : 0) << std::endl
        << pref << "Average Evals: " << (count > 0 ? (double)average->champ.evals / count : 0) << std::endl
        << pref << "Average Champ Fit: " << (count > 0 ? (double)average->champ.fitness / count : 0) << std::endl
        << pref << "Average Species Count: " << (count > 0 ? (double)average->avg_spec_count / count : 0) << std::endl;
}

void printExperiment(std::ostream& out, const RunData* success_avg, const RunData* failure_avg, double successes) {
    out << std::endl
        << "Failures: " << (NEAT::num_runs - successes) << " out of " << NEAT::num_runs
        << " (failrate = " << (double)(NEAT::num_runs-successes) / (double)NEAT::num_runs << ")"<< std::endl;
    
    // If all successful
    if (successes == NEAT::num_runs)
        printAverage(out, success_avg, successes);
    // If all failures
    else if (successes == 0)
        printAverage(out, failure_avg, NEAT::num_runs - successes);
    // If mixed failures and successes
    else {
        out << "Success averages:" << std::endl;
        printAverage(out, success_avg, successes, "\t");
        out << "Failure averages:" << std::endl;
        printAverage(out, failure_avg, NEAT::num_runs - successes, "\t");
    }
}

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
            // Increment winner count
            ++winner_count;
        }
    }
    const bool anywin = winner_count > 0;

    // Get champion stats
    {
        const NEAT::Organism* champ = pop->get_champ();

        // Overwrite champion if a winner was found or the fitness is higher
        if (anywin || champ->fitness >= champ_data->fitness) {
            champ_data->id = champ->gnome->genome_id;
            champ_data->evals = NEAT::pop_size*(generation-1) + champ_data->id;
            champ_data->genes = champ->gnome->extrons();
            champ_data->nodes = champ->gnome->nodes.size();
            champ_data->fitness = champ->fitness;
        }
    }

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

    if (!anywin)
        pop->epoch(generation);

    return winner_count;
}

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
) {
    char full_path[PATHLEN] = {0}; strcpy(full_path, exp_path);
    char* run_dir = full_path + strlen(full_path);
    char* gen_filen = run_dir;

    // Create directory for run output
    if (NEAT::num_runs > 1) {
        #ifndef DISABLE_GEN_FILEOUT
            sprintf(run_dir, "run_%d/", run);
            gen_filen = run_dir + strlen(run_dir);
            makeDir(full_path);
        #else
            sprintf(run_dir, "run_%d_", run);
            gen_filen = run_dir + strlen(run_dir);
        #endif
    }
    // else: leave `gen_filen = run_dir`

    #ifndef DISABLE_RUN_STATOUT
        // Open per-run statout file
        strcpy(gen_filen, "statout");
        std::ofstream run_statout(full_path, std::ios::out);
    #endif

    DEBUG1(std::cout << "Spawning population off of inital genome" << std::endl);
    NEAT::Population* pop = new NEAT::Population(start_genome, NEAT::pop_size);
    pop->verify();

    // Run data
    void* eval_data = init_eval_data ? init_eval_data(nullptr) : nullptr;
    bool found_winner = false;
    int spec_count = 0;
    int gen;
    ChampData* champ_data = (run_data ? &(run_data->champ) : nullptr);

    std::cout << "RUN #" << run << " Started..." << std::endl;
    for (gen = 1; gen <= max_gens; ++gen) {
        // Create directory for generation output
        sprintf(gen_filen, "gen_%d", gen);

        // Record and break if a winner is found
        if (0 < epoch(pop, gen, full_path, champ_data, prim_eval, secn_eval, eval_data)) {
            found_winner = true;
            if (run_data)
                run_data->success = true;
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

    if (run_data) {
        run_data->avg_spec_count = (double)spec_count / (double)gen;

        #ifndef DISABLE_RUN_STATOUT
            run_statout << std::endl;
            // Write champion genome
            pop->get_champ()->write_to_file(run_statout);
            // Write run result to run statout file
            printRun(run_statout, run_data);
            // Close run statout
            run_statout.close();
        #endif
    }

    if (init_eval_data) init_eval_data(eval_data);
    if (ppop)
        *ppop = pop;
    else
        delete pop;

    if (is_done != nullptr) *is_done = true;
}

NEAT::Population* do_experiment(
    int max_gens,
    const char* const output_dir,
    const char* const startgenes_file,
    evaluatefunc prim_eval,
    evaluatefunc secn_eval,
    evaldatainit init_eval_data,
    int thread_count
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
    strcpy(run_path, "\0");

    // Main data
    NEAT::Population* pop = nullptr;
    // ** replace with malloc perchance?
    RunData runs[NEAT::num_runs]; memset(runs, 0, NEAT::num_runs * sizeof(RunData));
    int successes = 0;
    int completed = 0;


    std::cout << "\nBEGINNING EXPERIMENT\n" << std::endl;

    // Multi-threaded
    thread_count = std::min(thread_count, NEAT::num_runs);
    if (thread_count > 1) {
        struct ThreadData {
            std::thread t;
            int run;
            std::atomic<bool> done;
            NEAT::Genome* start_genome;
            NEAT::Population* pop;
        };
        ThreadData threads[thread_count];
        for (int i = 0; i < thread_count; ++i) {
            threads[i].run = -1;
            threads[i].done = true;
            threads[i].start_genome = start_genome->duplicate(1);
            threads[i].pop = nullptr;
        }

        // Start up a thread for each run, with up to `num_threads` threads
        int run = 1;
        while (run <= NEAT::num_runs) {
            for (int i = 0; i < thread_count; ++i) {
                if (threads[i].done) {
                    // Delete population if applicable
                    if (threads[i].pop != nullptr) {
                        // Display run winner stats
                        printRun(std::cout, &(runs[threads[i].run-1]));

                        // Display experiment progress
                        ++completed;
                        std::cout << "[" << completed << " / " << NEAT::num_runs << " runs complete]" << std::endl;

                        // Delete population
                        delete threads[i].pop;
                        threads[i].pop = nullptr;
                    }

                    // Reinit thread data
                    threads[i].run = run;
                    threads[i].done = false;
                    // threads[i].start_genome = start_genome->duplicate(1);
                    threads[i].pop = nullptr;

                    // Init run data
                    RunData* run_data = &runs[run-1];
                    run_data->num = run;
                    
                    // Spin up a new thread
                    threads[i].t = std::thread(do_run,
                        op_path, 
                        run, 
                        max_gens, 
                        threads[i].start_genome, 
                        run_data, 
                        prim_eval, 
                        secn_eval, 
                        init_eval_data,
                        &threads[i].done,
                        &threads[i].pop
                    );
                    threads[i].t.detach();

                    if (++run > NEAT::num_runs)
                        break;
                }
            }

            // Tiny tiny sleep to keep this from being a complete busywait
            std::this_thread::sleep_for(std::chrono::milliseconds(BUSYWAIT_MS));
        }

        // Wait for all threads to stop running
        bool any_threads_running = true;
        while (any_threads_running) {
            any_threads_running = false;
            for (int i = 0; i < thread_count; ++i) {
                // If the thread is still running
                if (!threads[i].done) {
                    any_threads_running = true;
                }
                // If the thread just finished
                else if (threads[i].run != -1) {
                    // End run
                    if (threads[i].pop != nullptr) {
                        // Display run winner stats
                        printRun(std::cout, &(runs[threads[i].run-1]));

                        // Display experiment progress
                        ++completed;
                        std::cout << "[" << completed << " / " << NEAT::num_runs << " runs complete]" << std::endl;

                        // Delete population (except for last)
                        if (run != NEAT::num_runs) {
                            delete threads[i].pop;
                            threads[i].pop = nullptr;
                        }
                    }

                    threads[i].run = -1;
                }
            }

            // Tiny tiny sleep to keep this from being a complete busywait
            std::this_thread::sleep_for(std::chrono::milliseconds(BUSYWAIT_MS));
        }

        // Delete start genomes
        for (int i = 0; i < thread_count; ++i) {
            if (threads[i].start_genome != nullptr) {
                delete threads[i].start_genome;
                threads[i].start_genome = nullptr;
            }
        }

        // Assign last population to `pop`
        pop = threads[thread_count-1].pop;
        threads[thread_count-1].pop = nullptr;
    }
    // Single-threaded
    else {
        for (int run = 1; run <= NEAT::num_runs; ++run) {
            runs[run-1].num = run;

            do_run(
                op_path, 
                run, 
                max_gens, 
                start_genome, 
                &runs[run-1], 
                prim_eval, 
                secn_eval, 
                init_eval_data,
                nullptr,
                &pop
            );

            printRun(std::cout, &runs[run-1]);
        }
    }

    // Per-run stats
    RunData aggregate_success, aggregate_failure;
    for (int run = 0; run < NEAT::num_runs; ++run) {
        printRun(main_statout, &runs[run]);

        RunData& aggregate = (runs[run].success ? aggregate_success : aggregate_failure);

        aggregate.champ.evals += runs[run].champ.evals;
        aggregate.champ.genes += runs[run].champ.genes;
        aggregate.champ.nodes += runs[run].champ.nodes;
        aggregate.champ.fitness += runs[run].champ.fitness;
        aggregate.avg_spec_count += runs[run].avg_spec_count;

        if (runs[run].success)
            ++successes;
    }

    // Close main statout file
    printExperiment(main_statout, &aggregate_success, &aggregate_failure, successes);
    main_statout.close();
    // Display aggregate stats
    printExperiment(std::cout, &aggregate_success, &aggregate_failure, successes);
    
    // Cleanup
    delete start_genome;
    if (pop != nullptr) {
        delete pop;
        pop = nullptr;
    }

    return pop;
}