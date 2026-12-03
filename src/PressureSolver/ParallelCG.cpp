#include "ParallelCG.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

ParallelCG::ParallelCG(std::shared_ptr<Discretization> discretization, double epsilon,
                       int maximumNumberOfIterations,
                       std::shared_ptr<Partitioning> partitioning)
    : PressureSolver(discretization, epsilon, maximumNumberOfIterations),
      partitioning_(partitioning),
      rowStride_(discretization->nCells()[0] + 2) {}

int ParallelCG::index(int i, int j) const {
    return (j + 1) * rowStride_ + i + 1;
}

void ParallelCG::exchangeHalos(std::vector<double>& field) {
    const auto nCells = discretization_->nCells();
    const int nx = nCells[0];
    const int ny = nCells[1];
    std::vector<double> send(std::max(nx, ny));
    std::vector<double> receive(std::max(nx, ny));

    for (int j = 0; j < ny; ++j) {
        send[j] = field[index(nx - 1, j)];
    }
    double startTime = MPI_Wtime();
    MPI_Sendrecv(send.data(), ny, MPI_DOUBLE, partitioning_->ownRightNeighbour(), 31,
                 receive.data(), ny, MPI_DOUBLE, partitioning_->ownLeftNeighbour(), 31,
                 MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    partitioning_->DURATION_COMMUNICATION_EXCHANGE += MPI_Wtime() - startTime;
    if (partitioning_->ownPartitionContainsLeftBoundary()) {
        for (int j = 0; j < ny; ++j) field[index(-1, j)] = field[index(0, j)];
    } else {
        for (int j = 0; j < ny; ++j) field[index(-1, j)] = receive[j];
    }

    for (int j = 0; j < ny; ++j) {
        send[j] = field[index(0, j)];
    }
    startTime = MPI_Wtime();
    MPI_Sendrecv(send.data(), ny, MPI_DOUBLE, partitioning_->ownLeftNeighbour(), 32,
                 receive.data(), ny, MPI_DOUBLE, partitioning_->ownRightNeighbour(), 32,
                 MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    partitioning_->DURATION_COMMUNICATION_EXCHANGE += MPI_Wtime() - startTime;
    if (partitioning_->ownPartitionContainsRightBoundary()) {
        for (int j = 0; j < ny; ++j) field[index(nx, j)] = field[index(nx - 1, j)];
    } else {
        for (int j = 0; j < ny; ++j) field[index(nx, j)] = receive[j];
    }

    for (int i = 0; i < nx; ++i) {
        send[i] = field[index(i, ny - 1)];
    }
    startTime = MPI_Wtime();
    MPI_Sendrecv(send.data(), nx, MPI_DOUBLE, partitioning_->ownTopNeighbour(), 33,
                 receive.data(), nx, MPI_DOUBLE, partitioning_->ownBottomNeighbour(), 33,
                 MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    partitioning_->DURATION_COMMUNICATION_EXCHANGE += MPI_Wtime() - startTime;
    if (partitioning_->ownPartitionContainsBottomBoundary()) {
        for (int i = 0; i < nx; ++i) field[index(i, -1)] = field[index(i, 0)];
    } else {
        for (int i = 0; i < nx; ++i) field[index(i, -1)] = receive[i];
    }

    for (int i = 0; i < nx; ++i) {
        send[i] = field[index(i, 0)];
    }
    startTime = MPI_Wtime();
    MPI_Sendrecv(send.data(), nx, MPI_DOUBLE, partitioning_->ownBottomNeighbour(), 34,
                 receive.data(), nx, MPI_DOUBLE, partitioning_->ownTopNeighbour(), 34,
                 MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    partitioning_->DURATION_COMMUNICATION_EXCHANGE += MPI_Wtime() - startTime;
    if (partitioning_->ownPartitionContainsTopBoundary()) {
        for (int i = 0; i < nx; ++i) field[index(i, ny)] = field[index(i, ny - 1)];
    } else {
        for (int i = 0; i < nx; ++i) field[index(i, ny)] = receive[i];
    }
}

void ParallelCG::applyOperator(const std::vector<double>& field,
                               std::vector<double>& result) const {
    const auto nCells = discretization_->nCells();
    const double invDx2 = 1.0 / (discretization_->dx() * discretization_->dx());
    const double invDy2 = 1.0 / (discretization_->dy() * discretization_->dy());

    for (int j = 0; j < nCells[1]; ++j) {
        for (int i = 0; i < nCells[0]; ++i) {
            const int center = index(i, j);
            result[center] =
                (2.0 * field[center] - field[index(i - 1, j)] - field[index(i + 1, j)]) *
                    invDx2 +
                (2.0 * field[center] - field[index(i, j - 1)] - field[index(i, j + 1)]) *
                    invDy2;
        }
    }
}

double ParallelCG::globalSum(double localValue) {
    double globalValue = 0.0;
    const double startTime = MPI_Wtime();
    MPI_Allreduce(&localValue, &globalValue, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    partitioning_->DURATION_COMMUNICATION_REDUCE += MPI_Wtime() - startTime;
    return globalValue;
}

void ParallelCG::solve() {
    const auto nCells = discretization_->nCells();
    const int nx = nCells[0];
    const int ny = nCells[1];
    const int fieldSize = rowStride_ * (ny + 2);
    std::vector<double> solution(fieldSize, 0.0);
    std::vector<double> residual(fieldSize, 0.0);
    std::vector<double> direction(fieldSize, 0.0);
    std::vector<double> matrixDirection(fieldSize, 0.0);

    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            solution[index(i, j)] = discretization_->p(i, j);
        }
    }
    exchangeHalos(solution);
    applyOperator(solution, matrixDirection);

    double localResidualSquared = 0.0;
    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            const int cell = index(i, j);
            residual[cell] = -discretization_->rhs(i, j) - matrixDirection[cell];
            direction[cell] = residual[cell];
            localResidualSquared += residual[cell] * residual[cell];
        }
    }

    double residualSquared = globalSum(localResidualSquared);
    const auto globalCells = partitioning_->nCellsGlobal();
    const double targetResidualSquared =
        epsilon_ * epsilon_ * globalCells[0] * globalCells[1];
    int iteration = 0;

    while (iteration < maximumNumberOfIterations_ &&
           residualSquared > targetResidualSquared) {
        exchangeHalos(direction);
        applyOperator(direction, matrixDirection);

        double localDirectionProduct = 0.0;
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                const int cell = index(i, j);
                localDirectionProduct += direction[cell] * matrixDirection[cell];
            }
        }
        const double directionProduct = globalSum(localDirectionProduct);
        if (!(directionProduct > 0.0) || !std::isfinite(directionProduct)) {
            throw std::runtime_error("Parallel CG encountered a non-positive search direction.");
        }

        const double alpha = residualSquared / directionProduct;
        double localUpdatedResidualSquared = 0.0;
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                const int cell = index(i, j);
                solution[cell] += alpha * direction[cell];
                residual[cell] -= alpha * matrixDirection[cell];
                localUpdatedResidualSquared += residual[cell] * residual[cell];
            }
        }

        const double updatedResidualSquared = globalSum(localUpdatedResidualSquared);
        ++iteration;
        if (updatedResidualSquared <= targetResidualSquared) {
            residualSquared = updatedResidualSquared;
            break;
        }

        const double beta = updatedResidualSquared / residualSquared;
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                const int cell = index(i, j);
                direction[cell] = residual[cell] + beta * direction[cell];
            }
        }
        residualSquared = updatedResidualSquared;
    }

    exchangeHalos(solution);
    for (int j = -1; j <= ny; ++j) {
        for (int i = -1; i <= nx; ++i) {
            discretization_->p(i, j) = solution[index(i, j)];
        }
    }
}
