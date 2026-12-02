#include "xor.h"

#include "network.h"

#include <iostream>

bool xor_evaluate(NEAT::Organism* org, void* _) {
    NEAT::Network *net;
    double out[4]; //The four outputs
    double this_out; //The current output
    int count;
    double errorsum;

    bool success;    //Check for successful activation
    int numnodes;    /* Used to figure out how many nodes
		        should be visited during activation */

    int net_depth; //The max depth of the network to be activated
    int relax; //Activates until relaxation

    //The four possible input combinations to xor
    //The first number is for biasing
    double in[4][3]={{1.0,0.0,0.0},
		     {1.0,0.0,1.0},
		     {1.0,1.0,0.0},
		     {1.0,1.0,1.0}};
    
    net=org->net;
    numnodes=((org->gnome)->nodes).size();

    net_depth=net->max_depth();

    //TEST CODE: REMOVE
    //std::cout<<"ACTIVATING: "<<org->gnome<<std::endl;
    //std::cout<<"DEPTH: "<<net_depth<<std::endl;

    //Load and activate the network on each input
    for(count=0;count<=3;count++) {
        net->load_sensors(in[count]);

        //Relax net and get output
        success=net->activate();

        //use depth to ensure relaxation
        for (relax=0;relax<=net_depth;relax++) {
            success=net->activate();
            this_out=(*(net->outputs.begin()))->activation;
        }

        out[count]=(*(net->outputs.begin()))->activation;

        net->flush();

    }
    
    if (success) {
        errorsum=(fabs(out[0])+fabs(1.0-out[1])+fabs(1.0-out[2])+fabs(out[3]));
        org->fitness=pow((4.0-errorsum),2);
        org->error=errorsum;
    }
    else {
        //The network is flawed (shouldnt happen)
        errorsum=999.0;
        org->fitness=0.001;
    }

    #ifndef NO_EVAL_SCREEN_OUT
    std::cout << "Org " << (org->gnome)->genome_id << " error:   " 
        << errorsum << " [" 
            << out[0] << " " 
            << out[1] << " " 
            << out[2] << " " 
            << out[3] << "]" 
        << std::endl;
    std::cout << "Org " << (org->gnome)->genome_id << " fitness: " << org->fitness << std::endl;
    #endif

    //    if (errorsum<0.05) { 
    //if (errorsum<0.2) {
    if ((out[0]<0.5)&&(out[1]>=0.5)&&(out[2]>=0.5)&&(out[3]<0.5)) {
        org->winner=true;
        return true;
    }
    else {
        org->winner=false;
        return false;
    }

}