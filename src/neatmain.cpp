/*
 Copyright 2001 The University of Texas at Austin

   Licensed under the Apache License, Version 2.0 (the "License");
   you may not use this file except in compliance with the License.
   You may obtain a copy of the License at

       http://www.apache.org/licenses/LICENSE-2.0

   Unless required by applicable law or agreed to in writing, software
   distributed under the License is distributed on an "AS IS" BASIS,
   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
   See the License for the specific language governing permissions and
   limitations under the License.
*/
//#include <stdlib.h>
//#include <stdio.h>
//#include <iostream>
//#include <iomanip>
//#include <sstream>
//#include <list>
//#include <vector>
//#include <algorithm>
//#include <cmath>
//#include <iostream.h>
//#include "networks.h"
//#include "neat.h"
//#include "genetics.h"
//#include "experiments.h"
//#include "neatmain.h"
#include <iostream>
#include <string>
#include <vector>
#include "neat.h"
#include "population.h"
#include "exputil.h"
#include "cartpole.h"
#include "xor.h"
#include "stateproblems.h"
using namespace std;


//  double testdoubval() {
//    return *testdoub;
//  }

//  double testdoubset(double val) {
//    *testdoub=val;
//  }

int main(int argc, char *argv[]) {

  //list<NNode*> nodelist;

  char* exp_dir = nullptr;

  NEAT::Population *p = nullptr;

  /* GTKMM */
//    myapp=new Gtk::Main(argc, argv);

//    testdoub=&val;

  //***********RANDOM SETUP***************//
  /* Seed the random-number generator with current time so that
      the numbers will be different every time we run.    */
  srand( (unsigned)time( NULL ) );

  if (argc < 2 || argc > 4) {
    cerr << "Usage: ./neat [required: NEAT paramters (.ne) file] [optional: number of runs (overrides .ne specification)] [optional: experiment directory]" << endl;
    // cerr << "A NEAT parameters file (.ne file) is required to run the experiments!" << endl;
    return -1;
  }
  
  if (argc == 4) {
    exp_dir = argv[3];
  }

  //Load in the params
  NEAT::load_neat_params(argv[1],true);

  // Override number of runs from parameter file
  if (argc >= 3) {
    NEAT::num_runs = stoi(argv[2]);
    if (NEAT::num_runs < 1) {
      cerr << "Number of runs must be at least 1" << endl;
      return -2;
    }
  }

  cout<<"loaded"<<endl;
  
  /*
  //Test a genome file on pole balancing
  Genome *g;
  Network *n;
  CartPole *thecart;
  thecart=new CartPole(true,0);
  g=Genome::new_Genome_load("tested");
  n=g->genesis(1);
  Organism *org= new Organism(0, g, 1);
  thecart->nmarkov_long=true;
  thecart->generalization_test=false;
  pole2_evaluate(org,0,thecart);
  cout<<"made score "<<org->fitness<<endl;
  cin>>pause;
  */

  int choice;
  CartPole* thecart = nullptr;

  cout<<"Please choose an experiment: "<<endl;
  cout<<"1 - 1-pole balancing"<<endl;
  cout<<"2 - 2-pole balancing, velocity info provided"<<endl;
  cout<<"3 - 2-pole balancing, no velocity info provided (non-markov)"<<endl;
  cout<<"4 - XOR"<<endl;
  cout<<"5 - Timer"<<endl;
  cout<<"6 - Sequential Operators"<<endl;
  cout<<"Number: ";

  cin>>choice;

  switch ( choice )
    {
    case 1:
      p = do_experiment(100, (exp_dir ? exp_dir : "exp_pole1"), "pole1startgenes", pole1_evaluate, nullptr, nullptr);
      // p = pole1_test(100, exp_dir);
      break;
    case 2:
      thecart = new CartPole(true, 1);
      p = do_experiment(100, (exp_dir ? exp_dir : "exp_pole2v"), "pole2startgenes1", pole2_primary_evaluate, nullptr, create_cartpole2_v);
      // p = pole2_test(100,1, exp_dir);
      break;
    case 3:
      thecart = new CartPole(true, 0);
      p = do_experiment(100, (exp_dir ? exp_dir : "exp_pole2"), "pole2startgenes2", pole2_primary_evaluate, pole2_secondary_evaluate, create_cartpole2_nv);
      // p = pole2_test(100,0, exp_dir);
      break;
    case 4:
      p = do_experiment(100, (exp_dir ? exp_dir : "exp_xor"), "xorstartgenes",  xor_evaluate, nullptr, nullptr);
      // p=xor_test(100);
      break;
    case 5:
      p = do_experiment(250, (exp_dir ? exp_dir : "exp_timer"), "timerstartgenes",  Timer::evaluate_timer, nullptr, Timer::get_timer_lengths);
      break;
    case 6:
      p = do_experiment(250, (exp_dir ? exp_dir : "exp_seq"), "sequential2startgenes",  SequentialOps::evaluate_seq_ops, nullptr, SequentialOps::create_operations);
      break;
    default:
      cout<<"Not an available option."<<endl;
    }


  if (p)
    delete p;
  if (thecart)
    delete thecart;

  return(0);
 
}

