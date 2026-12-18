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
    } else if (argc == 2) {
        std::cout << std::endl;
        std::cout << "-------------------------------------------------" << std::endl;
        std::cout << "Running simulation for generating training data ..." << std::endl;
        generateTrainingData(argc, argv);
    }
    std::cout << std::endl;
    std::cout << "-------------------------------------------------" << std::endl;
    std::cout << "Parsing paramter file..." << std::endl;
    std::cout << std::endl;

    // start MPI
    MPI_Init(&argc, &argv);

    // construct computation obj: parses parameter file and prints settings
    ComputationParallel computation = ComputationParallel();
    std::cout << typeid(computation).name() << std::endl;

    computation.initialize(argc, argv);

    std::cout << std::endl;
    std::cout << "-------------------------------------------------" << std::endl;
    std::cout << "Starting parallel simulation ..." << std::endl;
    std::cout << std::endl;

    // start simulating
    computation.runSimulation();

    // or test the communications, boundaries ect.
    // computation.communicationTest();

    std::cout << "Back to main" << std::endl;
    MPI_Finalize();
    std::cout << "-----------------------------" << std::endl;
    std::cout << "Finalized MPI" << std::endl;

    std::cout << "-------------------------------------------------" << std::endl;

    return EXIT_SUCCESS;
}

void generateTrainingData(int argc, char* argv[]) {
    int re = std::stoi(argv[1]);
    std::cout << "Reynolds number: " << re << std::endl;

    Computation computation = Computation();
    computation.initializeTrainingRun(re);
    computation.runSimulation();
}