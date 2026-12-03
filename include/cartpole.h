/*
    Mj
    Taken from experiments.[cpp/h]
*/

#ifndef _CARTPOLE_H_
#define _CARTPOLE_H_

#include "network.h"
#include "organism.h"


class CartPole;

class CartPole {
public:
  CartPole(bool randomize,bool velocity);
  virtual void simplifyTask();  
  virtual void nextTask();
  virtual double evalNet(NEAT::Network *net);
  double maxFitness;
  bool MARKOV;

  bool last_hundred;
  bool nmarkov_long;  //Flag that we are looking at the champ
  bool generalization_test;  //Flag we are testing champ's generalization

  double state[6];

  double jigglestep[1000];

protected:
    virtual void init(bool randomize);

private:

    void performAction(double output,int stepnum);
    void step(double action, double *state, double *derivs);
    void rk4(double f, double y[], double dydx[], double yout[]);
    bool outsideBounds(); 

    static constexpr int NUM_INPUTS=7;
    static constexpr double MUP = 0.000002;
    static constexpr double MUC = 0.0005;
    static constexpr double GRAVITY= -9.8;
    static constexpr double MASSCART= 1.0;
    static constexpr double MASSPOLE_1= 0.1;

    static constexpr double LENGTH_1= 0.5; // actually half the pole's length */

    static constexpr double FORCE_MAG= 10.0;
    static constexpr double TAU= 0.01; // seconds between state updates 

    static constexpr double one_degree= 0.0174532; // 2pi/360
    static constexpr double six_degrees= 0.1047192;
    static constexpr double twelve_degrees= 0.2094384;
    static constexpr double fifteen_degrees= 0.2617993;
    static constexpr double thirty_six_degrees= 0.628329;
    static constexpr double fifty_degrees= 0.87266;

    double LENGTH_2;
    double MASSPOLE_2;
    double MIN_INC;
    double POLE_INC;
    double MASS_INC;

    //Queues used for Gruau's fitness which damps oscillations
    int balanced_sum;
    double cartpos_sum;
    double cartv_sum;
    double polepos_sum;
    double polev_sum;
};

//     cart_and_pole() was take directly from the pole simulator written
//     by Richard Sutton and Charles Anderson.
int go_cart(NEAT::Network *net,int max_steps,int thresh);


//     cart_and_pole() was take directly from the pole simulator written
//     by Richard Sutton and Charles Anderson.
//     This simulator uses normalized, continous inputs instead of 
//    discretizing the input space.
/*----------------------------------------------------------------------
   cart_pole:  Takes an action (0 or 1) and the current values of the
 four state variables and updates their values by estimating the state
 TAU seconds later.
----------------------------------------------------------------------*/
void cart_pole(int action, float *x,float *x_dot, float *theta, float *theta_dot);


// Evaluation function that defines the single pole balancing problem
bool pole1_evaluate(NEAT::Organism *org, void* _);

// Evaluation function that defines the double pole balancing problem
bool pole2_evaluate(NEAT::Organism *org, void* _thecart);
bool pole2_primary_evaluate(NEAT::Organism *org, void* _thecart);
bool pole2_secondary_evaluate(NEAT::Organism *org, void* _thecart);

// Create cartpole data with velocities
void* create_cartpole2_v(void* data);
// Create cartpole data without velocities
void* create_cartpole2_nv(void* data);

#endif