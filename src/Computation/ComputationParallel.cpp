#include "Computation/ComputationParallel.h"

void ComputationParallel::initialize(int argc, char* argv[]) {
    // parse the parameters
    settings_.loadFromFile(argv[1]);
    settings_.pressureSolver = "ParallelCG";
    settings_.printSettings();

    // get own partion depending on where in the domain the process lies
    partitioning_ = std::make_shared<Partitioning>();
    partitioning_->initialize(settings_.nCells);

    // calculate mesh width
    for (int i = 0; i < 2; i++) {
        meshWidth_[i] = settings_.physicalSize[i] / settings_.nCells[i];
    }

    // initialize discretization and solver
    if (settings_.useDonorCell) {
        discretization_ =
            std::make_shared<DonorCell>(partitioning_->nCellsLocal(), meshWidth_,
                                        partitioning_->ownPartitionNeighbours(), settings_.alpha);
    } else {
        discretization_ = std::make_shared<CentralDifferences>(
            partitioning_->nCellsLocal(), meshWidth_, partitioning_->ownPartitionNeighbours());
    }

    pressureSolver_ = std::make_unique<ParallelCG>(
        discretization_, settings_.epsilon, settings_.maximumNumberOfIterations, partitioning_);

    // Prepare buffers for communication. This is faster than creating them new in every iteration
    const int communicationBufferSize =
        std::max({discretization_->uJEnd() - discretization_->uJBegin(),
                  discretization_->vJEnd() - discretization_->vJBegin(),
                  discretization_->uIEnd() - discretization_->uIBegin(),
                  discretization_->vIEnd() - discretization_->vIBegin()});
    communicationSendBuffer_.resize(communicationBufferSize);
    communicationReceiveBuffer_.resize(communicationBufferSize);

    // misc
    dt_ = 0.;

    // initialize output writer
    outputWriterParaviewParallel_ =
        std::make_unique<OutputWriterParaviewParallel>(discretization_, partitioning_);
}

void ComputationParallel::runSimulation() {
    double currentTime = 0;

    while (currentTime < settings_.endTime) {
        // step 1: set the boundary values / exchange the final velocities at the borders
        applyBoundaryValues();

        // step 2: compute time step width
        computeTimeStepWidthParallel(currentTime);

        currentTime += dt_;

        // step 4: calculate F, G with first setting the boundary conditions of F, G (step 1)
        computePreliminaryVelocities();
        exchangePreliminaryVelocityHalosHorizontal();
        exchangePreliminaryVelocityHalosVertical();

        // step 5: compute the right hand side of the pressure equation
        computeRightHandSide();

        // step 6: solve the pressure equation
        solvePressure();

        // step 7: calculate the final velocities
        computeVelocities();
        exchangeVelocityHalosHorizontal();
        exchangeVelocityHalosVertical();

        // step 8: write output
        if (std::floor(currentTime) == currentTime || currentTime == settings_.endTime) {
            outputWriterParaviewParallel_->writeFile(currentTime);
        }
    }

    return;
}

void ComputationParallel::computeTimeStepWidthParallel(double currentTime) {
    // compute timestep for each subdomain
    computeTimeStepWidth();

    // use the minimum as global timestep
    double dt_global;
    double dt_local = dt_;

    MPI_Allreduce(&dt_local, &dt_global, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);

    // if necessary adapt so that every full second is reached
    if (std::floor(currentTime + dt_global * 1.25) ==
        std::floor(currentTime) +
            1)  // increase dt_global to avoid numerically instable small time steps
    {
        dt_global = (double)(std::floor(currentTime) + 1) -
                    currentTime;  // currentTime hits exactly next second
    }

    // or if necessary set currentTime + dt_ to endTime
    if (currentTime + dt_global > settings_.endTime) {
        dt_global = settings_.endTime - currentTime;

        std::cout << std::endl;
        std::cout << "Final time step!" << std::endl;
    }

    dt_ = dt_global;
}

void ComputationParallel::applyBoundaryValues() {
    uvExchangeHorizontal();
    uvExchangeVertical();
}

// Exchanges velocities between halo-cells in different processes in horizontal direction
void ComputationParallel::exchangeVelocityHalosHorizontal() {
    const int uCount = discretization_->uJEnd() - discretization_->uJBegin();
    const int vCount = discretization_->vJEnd() - discretization_->vJBegin();
    auto& send = communicationSendBuffer_;
    auto& receive = communicationReceiveBuffer_;

    // collect values of u to send to the right and receive from the left
    send.resize(uCount);
    receive.resize(uCount);
    int index = 0;
    for (int j = discretization_->uJBegin(); j < discretization_->uJEnd(); j++) {
        send[index++] = discretization_->u(discretization_->nCells()[0] - 1, j);
    }

    MPI_Sendrecv(send.data(), uCount, MPI_DOUBLE, partitioning_->ownRightNeighbour(), 10,
                 receive.data(), uCount, MPI_DOUBLE, partitioning_->ownLeftNeighbour(), 10,
                 MPI_COMM_WORLD, MPI_STATUS_IGNORE);

    if (!partitioning_->ownPartitionContainsLeftBoundary()) {
        index = 0;
        for (int j = discretization_->uJBegin(); j < discretization_->uJEnd(); j++) {
            discretization_->u(discretization_->uIBegin(), j) = receive[index++];
        }
    }

    // collect values of u to send to the left and receive from the right
    index = 0;
    for (int j = discretization_->uJBegin(); j < discretization_->uJEnd(); j++) {
        send[index++] = discretization_->u(0, j);
    }

    MPI_Sendrecv(send.data(), uCount, MPI_DOUBLE, partitioning_->ownLeftNeighbour(), 11,
                 receive.data(), uCount, MPI_DOUBLE, partitioning_->ownRightNeighbour(), 11,
                 MPI_COMM_WORLD, MPI_STATUS_IGNORE);

    if (!partitioning_->ownPartitionContainsRightBoundary()) {
        index = 0;
        for (int j = discretization_->uJBegin(); j < discretization_->uJEnd(); j++) {
            discretization_->u(discretization_->nCells()[0], j) = receive[index++];
        }
    }

    // collect values of v to send to the right and receive from the left
    send.resize(vCount);
    receive.resize(vCount);
    index = 0;
    for (int j = discretization_->vJBegin(); j < discretization_->vJEnd(); j++) {
        send[index++] = discretization_->v(discretization_->nCells()[0] - 1, j);
    }

    MPI_Sendrecv(send.data(), vCount, MPI_DOUBLE, partitioning_->ownRightNeighbour(), 12,
                 receive.data(), vCount, MPI_DOUBLE, partitioning_->ownLeftNeighbour(), 12,
                 MPI_COMM_WORLD, MPI_STATUS_IGNORE);

    if (!partitioning_->ownPartitionContainsLeftBoundary()) {
        index = 0;
        for (int j = discretization_->vJBegin(); j < discretization_->vJEnd(); j++) {
            discretization_->v(discretization_->vIBegin(), j) = receive[index++];
        }
    }

    // collect values of v to send to the left and receive from the right
    index = 0;
    for (int j = discretization_->vJBegin(); j < discretization_->vJEnd(); j++) {
        send[index++] = discretization_->v(0, j);
    }

    MPI_Sendrecv(send.data(), vCount, MPI_DOUBLE, partitioning_->ownLeftNeighbour(), 13,
                 receive.data(), vCount, MPI_DOUBLE, partitioning_->ownRightNeighbour(), 13,
                 MPI_COMM_WORLD, MPI_STATUS_IGNORE);

    if (!partitioning_->ownPartitionContainsRightBoundary()) {
        index = 0;
        for (int j = discretization_->vJBegin(); j < discretization_->vJEnd(); j++) {
            discretization_->v(discretization_->nCells()[0], j) = receive[index++];
        }
    }
}

// Exchanges velocities between halo-cells in different processes in horizontal direction
void ComputationParallel::exchangeVelocityHalosVertical() {
    const int uCount = discretization_->uIEnd() - discretization_->uIBegin();
    const int vCount = discretization_->vIEnd() - discretization_->vIBegin();
    auto& send = communicationSendBuffer_;
    auto& receive = communicationReceiveBuffer_;

    // collect values of u to send to the top and receive from the bottom
    send.resize(uCount);
    receive.resize(uCount);
    int index = 0;
    for (int i = discretization_->uIBegin(); i < discretization_->uIEnd(); i++) {
        send[index++] = discretization_->u(i, discretization_->nCells()[1] - 1);
    }

    MPI_Sendrecv(send.data(), uCount, MPI_DOUBLE, partitioning_->ownTopNeighbour(), 20,
                 receive.data(), uCount, MPI_DOUBLE, partitioning_->ownBottomNeighbour(), 20,
                 MPI_COMM_WORLD, MPI_STATUS_IGNORE);

    if (!partitioning_->ownPartitionContainsBottomBoundary()) {
        index = 0;
        for (int i = discretization_->uIBegin(); i < discretization_->uIEnd(); i++) {
            discretization_->u(i, discretization_->uJBegin()) = receive[index++];
        }
    }

    // collect values of u to send to the bottom and receive from the top
    index = 0;
    for (int i = discretization_->uIBegin(); i < discretization_->uIEnd(); i++) {
        send[index++] = discretization_->u(i, 0);
    }

    MPI_Sendrecv(send.data(), uCount, MPI_DOUBLE, partitioning_->ownBottomNeighbour(), 21,
                 receive.data(), uCount, MPI_DOUBLE, partitioning_->ownTopNeighbour(), 21,
                 MPI_COMM_WORLD, MPI_STATUS_IGNORE);

    if (!partitioning_->ownPartitionContainsTopBoundary()) {
        index = 0;
        for (int i = discretization_->uIBegin(); i < discretization_->uIEnd(); i++) {
            discretization_->u(i, discretization_->nCells()[1]) = receive[index++];
        }
    }

    // collect values of v to send to the top and receive from the bottom
    send.resize(vCount);
    receive.resize(vCount);
    index = 0;
    for (int i = discretization_->vIBegin(); i < discretization_->vIEnd(); i++) {
        send[index++] = discretization_->v(i, discretization_->nCells()[1] - 1);
    }

    MPI_Sendrecv(send.data(), vCount, MPI_DOUBLE, partitioning_->ownTopNeighbour(), 22,
                 receive.data(), vCount, MPI_DOUBLE, partitioning_->ownBottomNeighbour(), 22,
                 MPI_COMM_WORLD, MPI_STATUS_IGNORE);

    if (!partitioning_->ownPartitionContainsBottomBoundary()) {
        index = 0;
        for (int i = discretization_->vIBegin(); i < discretization_->vIEnd(); i++) {
            discretization_->v(i, discretization_->vJBegin()) = receive[index++];
        }
    }

    // collect values of v to send to the bottom and receive from the top
    index = 0;
    for (int i = discretization_->vIBegin(); i < discretization_->vIEnd(); i++) {
        send[index++] = discretization_->v(i, 0);
    }

    MPI_Sendrecv(send.data(), vCount, MPI_DOUBLE, partitioning_->ownBottomNeighbour(), 23,
                 receive.data(), vCount, MPI_DOUBLE, partitioning_->ownTopNeighbour(), 23,
                 MPI_COMM_WORLD, MPI_STATUS_IGNORE);

    if (!partitioning_->ownPartitionContainsTopBoundary()) {
        index = 0;
        for (int i = discretization_->vIBegin(); i < discretization_->vIEnd(); i++) {
            discretization_->v(i, discretization_->nCells()[1]) = receive[index++];
        }
    }
}

// Exchanges preliminary velocities between halo-cells in different processes in horizontal
// direction. This is only needed for f in horizontal direction
void ComputationParallel::exchangePreliminaryVelocityHalosHorizontal() {
    const int jBegin = discretization_->uJBegin() + 1;
    const int jEnd = discretization_->uJEnd() - 1;
    const int count = jEnd - jBegin;
    auto& send = communicationSendBuffer_;
    auto& receive = communicationReceiveBuffer_;
    send.resize(count);
    receive.resize(count);

    int index = 0;
    for (int j = jBegin; j < jEnd; j++) {
        send[index++] = discretization_->f(discretization_->nCells()[0] - 1, j);
    }

    MPI_Sendrecv(send.data(), count, MPI_DOUBLE, partitioning_->ownRightNeighbour(), 12,
                 receive.data(), count, MPI_DOUBLE, partitioning_->ownLeftNeighbour(), 12,
                 MPI_COMM_WORLD, MPI_STATUS_IGNORE);

    if (partitioning_->ownPartitionContainsLeftBoundary()) {
        return;
    }

    index = 0;
    for (int j = jBegin; j < jEnd; j++) {
        discretization_->f(discretization_->uIBegin(), j) = receive[index++];
    }
}

// Exchanges preliminary velocities between halo-cells in different processes in vertical
// direction. This is only needed for g in vertical direction
void ComputationParallel::exchangePreliminaryVelocityHalosVertical() {
    const int iBegin = discretization_->vIBegin() + 1;
    const int iEnd = discretization_->vIEnd() - 1;
    const int count = iEnd - iBegin;
    auto& send = communicationSendBuffer_;
    auto& receive = communicationReceiveBuffer_;
    send.resize(count);
    receive.resize(count);

    int index = 0;
    for (int i = iBegin; i < iEnd; i++) {
        send[index++] = discretization_->g(i, discretization_->nCells()[1] - 1);
    }

    MPI_Sendrecv(send.data(), count, MPI_DOUBLE, partitioning_->ownTopNeighbour(), 13,
                 receive.data(), count, MPI_DOUBLE, partitioning_->ownBottomNeighbour(), 13,
                 MPI_COMM_WORLD, MPI_STATUS_IGNORE);

    if (partitioning_->ownPartitionContainsBottomBoundary()) {
        return;
    }

    index = 0;
    for (int i = iBegin; i < iEnd; i++) {
        discretization_->g(i, discretization_->vJBegin()) = receive[index++];
    }
}

// Sets dirichlet boundary conditions on the left side
void ComputationParallel::applyBoundaryValuesLeft() {
    for (int j = discretization_->uJBegin(); j < discretization_->uJEnd(); j++) {
        //  u
        discretization_->u(discretization_->uIBegin(), j) = settings_.dirichletBcLeft[0];
        //  f
        discretization_->f(discretization_->uIBegin(), j) =
            discretization_->u(discretization_->uIBegin(), j);
    }
    for (int j = discretization_->vJBegin(); j < discretization_->vJEnd(); j++) {
        //  v
        discretization_->v(discretization_->vIBegin(), j) =
            2. * settings_.dirichletBcLeft[1] -
            discretization_->v(discretization_->vIBegin() + 1, j);
        //  g
        discretization_->g(discretization_->vIBegin(), j) =
            discretization_->v(discretization_->vIBegin(), j);
    }
}

// Sets dirichlet boundary conditions on the right side
void ComputationParallel::applyBoundaryValuesRight() {
    for (int j = discretization_->uJBegin(); j < discretization_->uJEnd(); j++) {
        //  u
        discretization_->u(discretization_->uIEnd() - 1, j) = settings_.dirichletBcRight[0];
        //  f
        discretization_->f(discretization_->uIEnd() - 1, j) =
            discretization_->u(discretization_->uIEnd() - 1, j);
    }
    for (int j = discretization_->vJBegin(); j < discretization_->vJEnd(); j++) {
        //  v
        discretization_->v(discretization_->vIEnd() - 1, j) =
            2. * settings_.dirichletBcRight[1] -
            discretization_->v(discretization_->vIEnd() - 2, j);
        //  g
        discretization_->g(discretization_->vIEnd() - 1, j) =
            discretization_->v(discretization_->vIEnd() - 1, j);
    }
}

// Sets dirichlet boundary conditions on the bottom side
void ComputationParallel::applyBoundaryValuesBottom() {
    const int iBegin = partitioning_->ownPartitionContainsLeftBoundary()
                           ? discretization_->uIBegin() + 1
                           : discretization_->uIBegin();
    for (int i = iBegin; i < discretization_->uIEnd() - 1; i++) {
        // u
        discretization_->u(i, discretization_->uJBegin()) =
            2. * settings_.dirichletBcBottom[0] -
            discretization_->u(i, discretization_->uJBegin() + 1);
        // f
        discretization_->f(i, discretization_->uJBegin()) =
            discretization_->u(i, discretization_->uJBegin());
    }
    for (int i = discretization_->vIBegin() + 1; i < discretization_->vIEnd() - 1; i++) {
        // v
        discretization_->v(i, discretization_->vJBegin()) = settings_.dirichletBcBottom[1];
        // g
        discretization_->g(i, discretization_->vJBegin()) =
            discretization_->v(i, discretization_->vJBegin());
    }
}

// Sets dirichlet boundary conditions on the top side
void ComputationParallel::applyBoundaryValuesTop() {
    const int iBegin = partitioning_->ownPartitionContainsLeftBoundary()
                           ? discretization_->uIBegin() + 1
                           : discretization_->uIBegin();
    for (int i = iBegin; i < discretization_->uIEnd() - 1; i++) {
        // u
        discretization_->u(i, discretization_->uJEnd() - 1) =
            2. * settings_.dirichletBcTop[0] - discretization_->u(i, discretization_->uJEnd() - 2);
        // f
        discretization_->f(i, discretization_->uJEnd() - 1) =
            discretization_->u(i, discretization_->uJEnd() - 1);
    }
    for (int i = discretization_->vIBegin() + 1; i < discretization_->vIEnd() - 1; i++) {
        // v
        discretization_->v(i, discretization_->vJEnd() - 1) = settings_.dirichletBcTop[1];
        // g
        discretization_->g(i, discretization_->vJEnd() - 1) =
            discretization_->v(i, discretization_->vJEnd() - 1);
    }
}

void ComputationParallel::uvExchangeHorizontal() {
    if (partitioning_->ownPartitionContainsLeftBoundary()) applyBoundaryValuesLeft();
    if (partitioning_->ownPartitionContainsRightBoundary()) applyBoundaryValuesRight();
    exchangeVelocityHalosHorizontal();
}

void ComputationParallel::uvExchangeVertical() {
    if (partitioning_->ownPartitionContainsBottomBoundary()) applyBoundaryValuesBottom();
    if (partitioning_->ownPartitionContainsTopBoundary()) applyBoundaryValuesTop();
    exchangeVelocityHalosVertical();
}
