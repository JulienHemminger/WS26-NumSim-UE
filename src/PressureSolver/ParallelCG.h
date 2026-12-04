#pragma once

#include <mpi.h>

#include <array>
#include <memory>
#include <vector>

#include "Partitioning/Partitioning.h"
#include "PressureSolver/PressureSolver.h"

class ParallelCG : public PressureSolver {
   public:
    ParallelCG(std::shared_ptr<Discretization> discretization, double epsilon,
               int maximumNumberOfIterations, std::shared_ptr<Partitioning> partitioning);

    void solve() override;

   private:
    int index(int i, int j) const;
    void beginHaloExchange(const std::vector<double>& field);
    void finishHaloExchange(std::vector<double>& field);
    void applyOperatorInterior(const std::vector<double>& field,
                               std::vector<double>& result) const;
    void applyOperatorBoundary(const std::vector<double>& field,
                               std::vector<double>& result) const;
    void applyOperatorCell(const std::vector<double>& field, std::vector<double>& result, int i,
                          int j, double invDx2, double invDy2) const;
    double globalSum(double localValue);

    std::shared_ptr<Partitioning> partitioning_;
    int rowStride_;
    std::array<MPI_Request, 8> haloRequests_;
    std::vector<double> sendLeft_;
    std::vector<double> sendRight_;
    std::vector<double> sendBottom_;
    std::vector<double> sendTop_;
    std::vector<double> receiveLeft_;
    std::vector<double> receiveRight_;
    std::vector<double> receiveBottom_;
    std::vector<double> receiveTop_;
};
