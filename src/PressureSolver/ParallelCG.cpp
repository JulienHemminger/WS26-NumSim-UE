#include "ParallelCG.h"

#include <cmath>
#include <stdexcept>

ParallelCG::ParallelCG(std::shared_ptr<Discretization> discretization, double epsilon,
                       int maximumNumberOfIterations, std::shared_ptr<Partitioning> partitioning)
    : PressureSolver(discretization, epsilon, maximumNumberOfIterations),
      partitioning_(partitioning),
      // Local fields include one halo cell on each side.
      rowStride_(discretization->nCells()[0] + 2),
      sendLeft_(discretization->nCells()[1]),
      sendRight_(discretization->nCells()[1]),
      sendBottom_(discretization->nCells()[0]),
      sendTop_(discretization->nCells()[0]),
      receiveLeft_(discretization->nCells()[1]),
      receiveRight_(discretization->nCells()[1]),
      receiveBottom_(discretization->nCells()[0]),
      receiveTop_(discretization->nCells()[0]) {}

// Convert local cell coordinates to the index of the padded pressure field.
int ParallelCG::index(int i, int j) const { return (j + 1) * rowStride_ + i + 1; }

void ParallelCG::beginHaloExchange(const std::vector<double>& field) {
    const auto nCells = discretization_->nCells();
    const int nx = nCells[0];
    const int ny = nCells[1];

    // Copy the boundary columns and rows into dedicated send buffers.
    for (int j = 0; j < ny; ++j) {
        sendRight_[j] = field[index(nx - 1, j)];
        sendLeft_[j] = field[index(0, j)];
    }
    for (int i = 0; i < nx; ++i) {
        sendTop_[i] = field[index(i, ny - 1)];
        sendBottom_[i] = field[index(i, 0)];
    }

    // Start receiving the halo values from all neighbouring partitions.
    MPI_Irecv(receiveLeft_.data(), ny, MPI_DOUBLE, partitioning_->ownLeftNeighbour(), 31,
              MPI_COMM_WORLD, &haloRequests_[0]);
    MPI_Irecv(receiveRight_.data(), ny, MPI_DOUBLE, partitioning_->ownRightNeighbour(), 32,
              MPI_COMM_WORLD, &haloRequests_[1]);
    MPI_Irecv(receiveBottom_.data(), nx, MPI_DOUBLE, partitioning_->ownBottomNeighbour(), 33,
              MPI_COMM_WORLD, &haloRequests_[2]);
    MPI_Irecv(receiveTop_.data(), nx, MPI_DOUBLE, partitioning_->ownTopNeighbour(), 34,
              MPI_COMM_WORLD, &haloRequests_[3]);

    // Send the local boundary values to the neighbouring partitions.
    MPI_Isend(sendRight_.data(), ny, MPI_DOUBLE, partitioning_->ownRightNeighbour(), 31,
              MPI_COMM_WORLD, &haloRequests_[4]);
    MPI_Isend(sendLeft_.data(), ny, MPI_DOUBLE, partitioning_->ownLeftNeighbour(), 32,
              MPI_COMM_WORLD, &haloRequests_[5]);
    MPI_Isend(sendTop_.data(), nx, MPI_DOUBLE, partitioning_->ownTopNeighbour(), 33, MPI_COMM_WORLD,
              &haloRequests_[6]);
    MPI_Isend(sendBottom_.data(), nx, MPI_DOUBLE, partitioning_->ownBottomNeighbour(), 34,
              MPI_COMM_WORLD, &haloRequests_[7]);
}

void ParallelCG::finishHaloExchange(std::vector<double>& field) {
    const auto nCells = discretization_->nCells();
    const int nx = nCells[0];
    const int ny = nCells[1];
    MPI_Waitall(static_cast<int>(haloRequests_.size()), haloRequests_.data(), MPI_STATUSES_IGNORE);

    // Fill horizontal halo cells, or mirror the boundary value on global domain boundaries.
    for (int j = 0; j < ny; ++j) {
        field[index(-1, j)] = partitioning_->ownPartitionContainsLeftBoundary() ? field[index(0, j)]
                                                                                : receiveLeft_[j];
        field[index(nx, j)] = partitioning_->ownPartitionContainsRightBoundary()
                                  ? field[index(nx - 1, j)]
                                  : receiveRight_[j];
    }

    // Fill vertical halo cells, or mirror the boundary value on global domain boundaries.
    for (int i = 0; i < nx; ++i) {
        field[index(i, -1)] = partitioning_->ownPartitionContainsBottomBoundary()
                                  ? field[index(i, 0)]
                                  : receiveBottom_[i];
        field[index(i, ny)] = partitioning_->ownPartitionContainsTopBoundary()
                                  ? field[index(i, ny - 1)]
                                  : receiveTop_[i];
    }
}

void ParallelCG::applyOperatorCell(const std::vector<double>& field, std::vector<double>& result,
                                   int i, int j, double invDx2, double invDy2) const {
    const int center = index(i, j);
    // Apply the negative Laplacian stencil to one pressure field cell.
    result[center] =
        (2.0 * field[center] - field[index(i - 1, j)] - field[index(i + 1, j)]) * invDx2 +
        (2.0 * field[center] - field[index(i, j - 1)] - field[index(i, j + 1)]) * invDy2;
}

void ParallelCG::applyOperatorInterior(const std::vector<double>& field,
                                       std::vector<double>& result) const {
    const auto nCells = discretization_->nCells();
    const double invDx2 = 1.0 / (discretization_->dx() * discretization_->dx());
    const double invDy2 = 1.0 / (discretization_->dy() * discretization_->dy());

    // Interior cells only require values already received in the halo exchange.
    for (int j = 1; j < nCells[1] - 1; ++j) {
        for (int i = 1; i < nCells[0] - 1; ++i) {
            applyOperatorCell(field, result, i, j, invDx2, invDy2);
        }
    }
}

void ParallelCG::applyOperatorBoundary(const std::vector<double>& field,
                                       std::vector<double>& result) const {
    const auto nCells = discretization_->nCells();
    const double invDx2 = 1.0 / (discretization_->dx() * discretization_->dx());
    const double invDy2 = 1.0 / (discretization_->dy() * discretization_->dy());

    // Bottom and top rows are applied first, followed by left and right edge cells.
    for (int j = 0; j < nCells[1]; ++j) {
        if (j == 0 || j == nCells[1] - 1) {
            for (int i = 0; i < nCells[0]; ++i) {
                applyOperatorCell(field, result, i, j, invDx2, invDy2);
            }
        } else {
            applyOperatorCell(field, result, 0, j, invDx2, invDy2);
            if (nCells[0] > 1) {
                applyOperatorCell(field, result, nCells[0] - 1, j, invDx2, invDy2);
            }
        }
    }
}

double ParallelCG::globalSum(double localValue) {
    double globalValue = 0.0;
    // Sum the local value over all MPI processes.
    MPI_Allreduce(&localValue, &globalValue, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    return globalValue;
}

void ParallelCG::solve() {
    const auto nCells = discretization_->nCells();
    const int nx = nCells[0];
    const int ny = nCells[1];
    // Allocate padded local fields for the pressure, residual, and CG vectors.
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

    // Start with A * p to construct the initial residual r = b - A * p.
    beginHaloExchange(solution);
    applyOperatorInterior(solution, matrixDirection);
    finishHaloExchange(solution);
    applyOperatorBoundary(solution, matrixDirection);

    double localResidualSquared = 0.0;
    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            const int cell = index(i, j);
            residual[cell] = -discretization_->rhs(i, j) - matrixDirection[cell];
            direction[cell] = residual[cell];
            localResidualSquared += residual[cell] * residual[cell];
        }
    }

    // Residual sums and convergence thresholds must include all partitions.
    double residualSquared = globalSum(localResidualSquared);
    const auto globalCells = partitioning_->nCellsGlobal();
    const double targetResidualSquared = epsilon_ * epsilon_ * globalCells[0] * globalCells[1];
    int iteration = 0;

    while (iteration < maximumNumberOfIterations_ && residualSquared > targetResidualSquared) {
        // Exchange direction-vector halos and apply the pressure operator.
        beginHaloExchange(direction);
        applyOperatorInterior(direction, matrixDirection);
        finishHaloExchange(direction);
        applyOperatorBoundary(direction, matrixDirection);

        double localDirectionProduct = 0.0;
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                const int cell = index(i, j);
                localDirectionProduct += direction[cell] * matrixDirection[cell];
            }
        }
        const double directionProduct = globalSum(localDirectionProduct);
        // A valid CG step requires a finite, positive denominator p^T A p.
        if (!(directionProduct > 0.0) || !std::isfinite(directionProduct)) {
            throw std::runtime_error("Parallel CG encountered a non-positive search direction.");
        }

        // Update the pressure and residual using the current CG step length.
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
        // Stop as soon as the global residual satisfies the convergence criterion.
        if (updatedResidualSquared <= targetResidualSquared) {
            residualSquared = updatedResidualSquared;
            break;
        }

        // Construct a new conjugate search direction: p = r + beta * p.
        const double beta = updatedResidualSquared / residualSquared;
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                const int cell = index(i, j);
                direction[cell] = residual[cell] + beta * direction[cell];
            }
        }
        residualSquared = updatedResidualSquared;
    }

    // Exchange the final solution so every halo is filled before copying back.
    beginHaloExchange(solution);
    finishHaloExchange(solution);
    for (int j = -1; j <= ny; ++j) {
        for (int i = -1; i <= nx; ++i) {
            discretization_->p(i, j) = solution[index(i, j)];
        }
    }
}
