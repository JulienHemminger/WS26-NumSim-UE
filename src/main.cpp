#include <cstdlib>
#include <iostream>
#include <typeinfo>

#include "Computation/ComputationParallel.h"
#include "Settings.h"

int main(int argc, char* argv[]) {
    // if the number of given command line arguments is only 1 (= the program name), print out usage
    // information and exit
    if (argc == 1) {
        std::cout << "usage: " << argv[0] << " <filename>" << std::endl;

        return EXIT_FAILURE;
    }

    std::cout << std::endl;
    std::cout << "-------------------------------------------------" << std::endl;
    std::cout << "Running simulation for generating training data ..." << std::endl;

    int re = std::stoi(argv[1]);
    std::cout << "Reynolds number: " << re << std::endl;

    Computation computation = Computation();
    computation.initializeTrainingRun(re);
    computation.runSimulation();

    return EXIT_SUCCESS;
}