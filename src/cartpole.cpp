#include "cartpole.h"
#include "debug.h"

#include <cassert>
#include <cmath>
#include <iostream>


//       cart_and_pole() was take directly from the pole simulator written
//     by Richard Sutton and Charles Anderson.
int go_cart(NEAT::Network *net,int max_steps)
{
   float x,            /* cart position, meters */
         x_dot,            /* cart velocity */
         theta,            /* pole angle, radians */
         theta_dot;        /* pole angular velocity */
   int steps=0,y;

   int random_start=1;

   double in[5];  //Input loading array

   double out1;
   double out2;

    // double one_degree= 0.0174532;    /* 2pi/360 */
    // double six_degrees=0.1047192;
   double twelve_degrees=0.2094384;
    // double thirty_six_degrees= 0.628329;
    // double fifty_degrees=0.87266;

   std::vector<NEAT::NNode*>::iterator out_iter;

   if (random_start) {
     /*set up random start state*/
     x = (lrand48()%4800)/1000.0 - 2.4;
     x_dot = (lrand48()%2000)/1000.0 - 1;
     theta = (lrand48()%400)/1000.0 - .2;
     theta_dot = (lrand48()%3000)/1000.0 - 1.5;
    }
   else 
     x = x_dot = theta = theta_dot = 0.0;
   
   /*--- Iterate through the action-learn loop. ---*/
   while (steps++ < max_steps)
     {
       
       /*-- setup the input layer based on the four iputs --*/
       //setup_input(net,x,x_dot,theta,theta_dot);
       in[0]=1.0;  //Bias
       in[1]=(x + 2.4) / 4.8;;
       in[2]=(x_dot + .75) / 1.5;
       in[3]=(theta + twelve_degrees) / .41;
       in[4]=(theta_dot + 1.0) / 2.0;
       net->load_sensors(in);

       //activate_net(net);   /*-- activate the network based on the input --*/
       //Activate the net
       //If it loops, exit returning only fitness of 1 step
       if (!(net->activate())) return 1;

      /*-- decide which way to push via which output unit is greater --*/
       out_iter=net->outputs.begin();
       out1=(*out_iter)->activation;
       ++out_iter;
       out2=(*out_iter)->activation;
       if (out1 > out2)
     y = 0;
       else
     y = 1;
       
       /*--- Apply action to the simulated cart-pole ---*/
       cart_pole(y, &x, &x_dot, &theta, &theta_dot);
       
       /*--- Check for failure.  If so, return steps ---*/
       if (x < -2.4 || x > 2.4  || theta < -twelve_degrees ||
       theta > twelve_degrees) 
         return steps;             
     }
   
   return steps;
} 


//     cart_and_pole() was take directly from the pole simulator written
//     by Richard Sutton and Charles Anderson.
//     This simulator uses normalized, continous inputs instead of 
//    discretizing the input space.
/*----------------------------------------------------------------------
   cart_pole:  Takes an action (0 or 1) and the current values of the
 four state variables and updates their values by estimating the state
 TAU seconds later.
----------------------------------------------------------------------*/
void cart_pole(int action, float *x,float *x_dot, float *theta, float *theta_dot) {
  float xacc,thetaacc,force,costheta,sintheta,temp;
  
  const float GRAVITY=9.8;
  const float MASSCART=1.0;
  const float MASSPOLE=0.1;
  const float TOTAL_MASS=(MASSPOLE + MASSCART);
  const float LENGTH=0.5;      /* actually half the pole's length */
  const float POLEMASS_LENGTH=(MASSPOLE * LENGTH);
  const float FORCE_MAG=10.0;
  const float TAU=0.02;      /* seconds between state updates */
  const float FOURTHIRDS=1.3333333333333;

  force = (action>0)? FORCE_MAG : -FORCE_MAG;
  costheta = std::cos(*theta);
  sintheta = std::sin(*theta);
  
  temp = (force + POLEMASS_LENGTH * *theta_dot * *theta_dot * sintheta)
    / TOTAL_MASS;
  
  thetaacc = (GRAVITY * sintheta - costheta* temp)
    / (LENGTH * (FOURTHIRDS - MASSPOLE * costheta * costheta
         / TOTAL_MASS));
  
  xacc  = temp - POLEMASS_LENGTH * thetaacc* costheta / TOTAL_MASS;
  
  /*** Update the four state variables, using Euler's method. ***/
  
  *x  += TAU * *x_dot;
  *x_dot += TAU * xacc;
  *theta += TAU * *theta_dot;
  *theta_dot += TAU * thetaacc;
}



// Evalation function that defines the single pole balancing problem
bool pole1_evaluate(NEAT::Organism *org, void* _) {
    NEAT::Network *net;

    // OBSOLETE : int numnodes; // Used to figure out how many nodes should be visited during activation
    // OBSOLETE : int thresh; // How many visits will be allowed before giving up (for loop detection)

    // int MAX_STEPS=120000;
    int MAX_STEPS=100000;
    
    net=org->net;
    // OBSOLETE : numnodes=((org->gnome)->nodes).size();
    // OBSOLETE : thresh=numnodes*2;    //Max number of visits allowed per activation
    
    // Try to balance a pole now
    org->fitness = go_cart(net,MAX_STEPS /*,thresh*/);

    DEBUG3(std::cout << "Org " << (org->gnome)->genome_id << " fitness: " << org->fitness << std::endl);

    // Decide if its a winner
    if (org->fitness>=MAX_STEPS) { 
        org->winner=true;
        return true;
    }
    else {
        org->winner=false;
        return false;
    }
}

bool pole2_evaluate(NEAT::Organism *org, void* _thecart) {
    CartPole* thecart = (CartPole*)_thecart;
    NEAT::Network *net;

    // OBSOLUTE : int thresh=100; // How many visits will be allowed before giving up (for loop detection)

    int pause;

    net=org->net;
    

    //DEBUG :    Check flushedness of org
    //org->net->flush_check();

    //Try to balance a pole now
    org->fitness = thecart->evalNet(net);
    assert(!std::isnan(org->fitness));

    if (org->pop_champ_child)
        DEBUG3(std::cout << " <<DUPLICATE OF CHAMPION>> ");

    //Output to screen
    DEBUG3(std::cout << "Org " << (org->gnome)->genome_id << " fitness: " << org->fitness);
    DEBUG3(std::cout << " (" << (org->gnome)->genes.size());
    DEBUG3(std::cout << " / " << (org->gnome)->nodes.size() << ")");
    DEBUG3(std::cout << "     ");
    if (org->mut_struct_baby) DEBUG3(std::cout << " [struct]");
    if (org->mate_baby) DEBUG3(std::cout << " [mate]");
    DEBUG3(std::cout << std::endl);

    if ((!(thecart->generalization_test))&&(!(thecart->nmarkov_long)))
        if (org->pop_champ_child) {
            DEBUG3(std::cout << org->gnome << std::endl);
            //DEBUG CHECK
            if (org->high_fit>org->fitness) {
                DEBUG0(std::cerr << "ALERT: ORGANISM DAMAGED" << std::endl);
                print_Genome_tofile(org->gnome,"failure_champ_genome");
                std::cin >> pause;
            }
        }

    // Decide if its a winner, in Markov Case
    if (thecart->MARKOV) {
        if (org->fitness>=(thecart->maxFitness-1)) { 
            org->winner=true;
            return true;
        }
        else {
            org->winner=false;
            return false;
        }
    }
    // if doing the long test non-markov 
    else if (thecart->nmarkov_long) {
        if (org->fitness>=99999) { 
            // if (org->fitness>=9000) { 
            org->winner=true;
            return true;
        }
        else {
            org->winner=false;
            return false;
        }
    }
    else if (thecart->generalization_test) {
        if (org->fitness>=999) {
            org->winner=true;
            return true;
        }
        else {
            org->winner=false;
            return false;
        }
    }
    else {
        org->winner=false;
        return false;    // Winners not decided here in non-Markov
    }
}

bool pole2_primary_evaluate(NEAT::Organism *org, void* _thecart) {
  CartPole* thecart = (CartPole*)_thecart;

  thecart->nmarkov_long = false;
  thecart->generalization_test = false;

  return pole2_evaluate(org, _thecart);
}

bool pole2_secondary_evaluate(NEAT::Organism *org, void* _thecart) {
  CartPole* thecart = (CartPole*)_thecart;

  // Save fitness from primary evaluation
  double old_fitness = org->fitness;

  // Now check to make sure the champ can do 100,000
  thecart->nmarkov_long = true;
  thecart->generalization_test = false;

  // Evaluate for 100k steps
  if (!pole2_evaluate(org, thecart)) {
    DEBUG1(std::cout << "The champ failed the 100,000 test :(" << std::endl);
    DEBUG1(std::cout << "made score " << org->fitness << std::endl);
    org->fitness = old_fitness;
    return false;
  }
  DEBUG1(std::cout << "The champ passed the 100,000 test!" << std::endl);


  // If passed, use generalization test
  thecart->nmarkov_long = false;
  thecart->generalization_test = true;
  int score = 0;

  for (int s0c = 0; s0c <= 4; ++s0c)
  for (int s1c = 0; s1c <= 4; ++s1c)
  for (int s2c = 0; s2c <= 4; ++s2c)
  for (int s3c = 0; s3c <= 4; ++s3c) {
    static const double statevals[5]={0.05, 0.25, 0.5, 0.75, 0.95};

    // Configure initial state
    thecart->state[0] = statevals[s0c] * 4.32 - 2.16; // Magic numbers hooray
    thecart->state[1] = statevals[s1c] * 2.70 - 1.35;
    thecart->state[2] = statevals[s2c] * 0.12566304 - 0.06283152;
    /* 0.06283152 =  3.6 degrees */
    thecart->state[3] = statevals[s3c] * 0.30019504 - 0.15009752;
    /* 00.15009752 =  8.6 degrees */
    thecart->state[4] = 0.0;
    thecart->state[5] = 0.0;

    // Display initial state
    DEBUG3(std::cout << "On combo "
      << thecart->state[0] << " "
      << thecart->state[1] << " "
      << thecart->state[2] << " "
      << thecart->state[3] << std::endl);

    org->net->flush();

    if (pole2_evaluate(org, thecart)) {
      ++score;
    }
  }

  // Check if passed generalization test
  if (score < 200) {
    DEBUG2(std::cout << "The champ couldn't generalize (score = " << score << " / 256, 200 needed)" << std::endl);
    org->fitness = old_fitness;
    return false;
  }

  // Passed, so set as winner and return true
  DEBUG1(std::cout << "The champ passed! (score = " << score << " / 625, 200 needed)" << std::endl);
  org->winner = true;
  org->fitness = old_fitness;
  return true;
}

// Create cartpole data with velocities
void* create_cartpole2_v(void* data) {
    if (data != nullptr) {
      delete (CartPole*)data;
      return nullptr;
    }
    return (void*)(new CartPole(true, 1));
}

// Create cartpole data without velocities
void* create_cartpole2_nv(void* data) {
    if (data != nullptr) {
      delete (CartPole*)data;
      return nullptr;
    }
    return (void*)(new CartPole(true, 0));
}

CartPole::CartPole(bool randomize,bool velocity)
{
  maxFitness = 100000;

  MARKOV=velocity;

  MIN_INC = 0.001;
  POLE_INC = 0.05;
  MASS_INC = 0.01;

  LENGTH_2 = 0.05;
  MASSPOLE_2 = 0.01;

  // CartPole::reset() which is called here
}

//Faustino Gomez wrote this physics code using the differential equations from 
//Alexis Weiland's paper and added the Runge-Kutta himself.
double CartPole::evalNet(NEAT::Network *net)
{
    int steps=0;
    double input[NUM_INPUTS];
    double output;

    int nmarkovmax;    

    double nmarkov_fitness;

    double jiggletotal; //total jiggle in last 100
    int count; //step counter

    // init(randomize); // restart at some point
    
    if (nmarkov_long) nmarkovmax=100000;
    else if (generalization_test) nmarkovmax=1000;
    else nmarkovmax=1000;


    init(0);

    if (MARKOV) {
        while (steps++ < maxFitness) {
            
                 
            input[0] = state[0] / 4.8;
            input[1] = state[1] / 2;
            input[2] = state[2] / 0.52;
            input[3] = state[3] / 2;
            input[4] = state[4] / 0.52;
            input[5] = state[5] / 2;
            input[6] = .5;
            
            net->load_sensors(input);
            
            // Activate the net
            // If it loops, exit returning only fitness of 1 step
            if (!(net->activate())) return 1.0;
            output=(*(net->outputs.begin()))->activation;
            
            performAction(output,steps);
            
            if (outsideBounds())        // if failure
        break;                        // stop it now
        }
        return (double) steps;
    }
    else {    //NON MARKOV CASE

        while (steps++ < nmarkovmax) {
            

            //Do special parameter summing on last hundred
            //if ((steps==900)&&(!nmarkov_long)) last_hundred=true;

            /*
            input[0] = state[0] / 4.8;
            input[1] = 0.0;
            input[2] = state[2] / 0.52;
            input[3] = 0.0;
            input[4] = state[4] / 0.52;
            input[5] = 0.0;
            input[6] = .5;
            */

            //cout<<"nmarkov_long: "<<nmarkov_long<<endl;

            //if (nmarkov_long)
            //cout<<"step: "<<steps<<endl;

            input[0] = state[0] / 4.8;
            input[1] = state[2]    / 0.52;
            input[2] = state[4] / 0.52;
            input[3] = .5;
            
            net->load_sensors(input);

            //cout<<"inputs: "<<input[0]<<" "<<input[1]<<" "<<input[2]<<" "<<input[3]<<endl;

            //Activate the net
            //If it loops, exit returning only fitness of 1 step
            if (!(net->activate())) return 0.0001;
            
            output=(*(net->outputs.begin()))->activation;

            //cout<<"output: "<<output<<endl;

            performAction(output,steps);

            if (outsideBounds())        // if failure
        break;                        // stop it now

            if (nmarkov_long&&(outsideBounds()))        // if failure
        break;                        // stop it now
        }

     //If we are generalizing we just need to balance it a while
     if (generalization_test)
         return (double) balanced_sum;
 
     //Sum last 100
     if ((steps>100)&&(!nmarkov_long)) {

        jiggletotal=0;
        DEBUG3(std::cout << "step " << steps-99-2 << " to step " << steps-2 << std::endl);
        // Adjust for array bounds and count
        for (count=steps-99-2;count<=steps-2;count++)
            jiggletotal+=jigglestep[count];
     }

     if (!nmarkov_long) {
        if (balanced_sum>100) 
            nmarkov_fitness=((0.1*(((double) balanced_sum)/1000.0))+
                (0.9*(0.75/(jiggletotal))));
        else 
            nmarkov_fitness=(0.1*(((double) balanced_sum)/1000.0));

        DEBUG3(std::cout << "Balanced:    " << balanced_sum << " jiggle: " << jiggletotal << " ***" << std::endl);

         return nmarkov_fitness;
     }
     else return (double) steps;

    }

}

void CartPole::init(bool randomize)
{
  static int first_time = 1;

  if (!MARKOV) {
    //Clear all fitness records
    cartpos_sum=0.0;
    cartv_sum=0.0;
    polepos_sum=0.0;
    polev_sum=0.0;
  }

  balanced_sum=0; //Always count # balanced

  last_hundred=false;

  /*if (randomize) {
    state[0] = (lrand48()%4800)/1000.0 - 2.4;
    state[1] = (lrand48()%2000)/1000.0 - 1;
    state[2] = (lrand48()%400)/1000.0 - 0.2;
    state[3] = (lrand48()%400)/1000.0 - 0.2;
    state[4] = (lrand48()%3000)/1000.0 - 1.5;
    state[5] = (lrand48()%3000)/1000.0 - 1.5;
  }
  else {*/


  if (!generalization_test) {
    state[0] = state[1] = state[3] = state[4] = state[5] = 0;
    state[2] = 0.07; // one_degree;
  }
  else {
    state[4] = state[5] = 0;
  }

    //}
  if(first_time){
    DEBUG3(std::cout << "Initial Long pole angle = %f\n" << state[2] << std::endl);
    DEBUG3(std::cout << "Initial Short pole length = %f\n" << LENGTH_2 << std::endl);
    first_time = 0;
  }
}

void CartPole::performAction(double output, int stepnum)
{ 
  
  int i;
  double  dydx[6];

  const bool RK4=true; //Set to Runge-Kutta 4th order integration method
  const double EULER_TAU= TAU/4;
 
  /*random start state for long pole*/
  /*state[2]= drand48();   */
     
  /*--- Apply action to the simulated cart-pole ---*/

  if(RK4){
    for(i=0;i<2;++i){
      dydx[0] = state[1];
      dydx[2] = state[3];
      dydx[4] = state[5];
      step(output,state,dydx);
      rk4(output,state,dydx,state);
    }
  }
  else{
    for(i=0;i<8;++i){
      step(output,state,dydx);
      state[0] += EULER_TAU * dydx[0];
      state[1] += EULER_TAU * dydx[1];
      state[2] += EULER_TAU * dydx[2];
      state[3] += EULER_TAU * dydx[3];
      state[4] += EULER_TAU * dydx[4];
      state[5] += EULER_TAU * dydx[5];
    }
  }

  //Record this state
  cartpos_sum+=fabs(state[0]);
  cartv_sum+=fabs(state[1]);
  polepos_sum+=fabs(state[2]);
  polev_sum+=fabs(state[3]);
  if (stepnum<=1000) {
    jigglestep[stepnum-1]=fabs(state[0])+fabs(state[1])+fabs(state[2])+fabs(state[3]);
  }

  if (false) {
    //cout<<"[ x: "<<state[0]<<" xv: "<<state[1]<<" t1: "<<state[2]<<" t1v: "<<state[3]<<" t2:"<<state[4]<<" t2v: "<<state[5]<<" ] "<<
    //cartpos_sum+cartv_sum+polepos_sum+polepos_sum+polev_sum<<endl;
    if (!(outsideBounds())) {
      if (balanced_sum<1000) {
        DEBUG3(std::cout<<".");
        ++balanced_sum;
      }
    }
    else {
      if (balanced_sum==1000)
    balanced_sum=1000;
      else balanced_sum=0;
    }
  }
  else if (!(outsideBounds()))
    ++balanced_sum;

}

void CartPole::step(double action, double *st, double *derivs)
{
    double force,costheta_1,costheta_2,sintheta_1,sintheta_2,
          gsintheta_1,gsintheta_2,temp_1,temp_2,ml_1,ml_2,fi_1,fi_2,mi_1,mi_2;

    force =  (action - 0.5) * FORCE_MAG * 2;
    costheta_1 = cos(st[2]);
    sintheta_1 = sin(st[2]);
    gsintheta_1 = GRAVITY * sintheta_1;
    costheta_2 = cos(st[4]);
    sintheta_2 = sin(st[4]);
    gsintheta_2 = GRAVITY * sintheta_2;
    
    ml_1 = LENGTH_1 * MASSPOLE_1;
    ml_2 = LENGTH_2 * MASSPOLE_2;
    temp_1 = MUP * st[3] / ml_1;
    temp_2 = MUP * st[5] / ml_2;
    fi_1 = (ml_1 * st[3] * st[3] * sintheta_1) +
           (0.75 * MASSPOLE_1 * costheta_1 * (temp_1 + gsintheta_1));
    fi_2 = (ml_2 * st[5] * st[5] * sintheta_2) +
           (0.75 * MASSPOLE_2 * costheta_2 * (temp_2 + gsintheta_2));
    mi_1 = MASSPOLE_1 * (1 - (0.75 * costheta_1 * costheta_1));
    mi_2 = MASSPOLE_2 * (1 - (0.75 * costheta_2 * costheta_2));
    
    derivs[1] = (force + fi_1 + fi_2)
                 / (mi_1 + mi_2 + MASSCART);
    
    derivs[3] = -0.75 * (derivs[1] * costheta_1 + gsintheta_1 + temp_1)
                 / LENGTH_1;
    derivs[5] = -0.75 * (derivs[1] * costheta_2 + gsintheta_2 + temp_2)
                  / LENGTH_2;

}

void CartPole::rk4(double f, double y[], double dydx[], double yout[])
{

    int i;

    double hh,h6,dym[6],dyt[6],yt[6];


    hh=TAU*0.5;
    h6=TAU/6.0;
    for (i=0;i<=5;i++) yt[i]=y[i]+hh*dydx[i];
    step(f,yt,dyt);
    dyt[0] = yt[1];
    dyt[2] = yt[3];
    dyt[4] = yt[5];
    for (i=0;i<=5;i++) yt[i]=y[i]+hh*dyt[i];
    step(f,yt,dym);
    dym[0] = yt[1];
    dym[2] = yt[3];
    dym[4] = yt[5];
    for (i=0;i<=5;i++) {
        yt[i]=y[i]+TAU*dym[i];
        dym[i] += dyt[i];
    }
    step(f,yt,dyt);
    dyt[0] = yt[1];
    dyt[2] = yt[3];
    dyt[4] = yt[5];
    for (i=0;i<=5;i++)
        yout[i]=y[i]+h6*(dydx[i]+dyt[i]+2.0*dym[i]);
}

bool CartPole::outsideBounds()
{
  const double failureAngle = thirty_six_degrees; 

  return 
    state[0] < -2.4              || 
    state[0] > 2.4               || 
    state[2] < -failureAngle     ||
    state[2] > failureAngle      ||
    state[4] < -failureAngle     ||
    state[4] > failureAngle;  
}

void CartPole::nextTask()
{

   LENGTH_2 += POLE_INC;   /* LENGTH_2 * INCREASE;   */
   MASSPOLE_2 += MASS_INC; /* MASSPOLE_2 * INCREASE; */
   //  ++new_task;
   DEBUG3(std::cout << "#Pole Length %2.4f\n" << LENGTH_2 << std::endl);
}

void CartPole::simplifyTask()
{
  if(POLE_INC > MIN_INC) {
    POLE_INC = POLE_INC/2;
    MASS_INC = MASS_INC/2;
    LENGTH_2 -= POLE_INC;
    MASSPOLE_2 -= MASS_INC;
    DEBUG2(std::cout << "#SIMPLIFY\n" << std::endl);
    DEBUG2(std::cout << "#Pole Length %2.4f\n" << LENGTH_2);
  }
  else
    {
      DEBUG2(std::cout << "#NO TASK CHANGE\n" << std::endl);
    }
}
