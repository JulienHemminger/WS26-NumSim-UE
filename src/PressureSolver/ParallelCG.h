#pragma once

#include <mpi.h>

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
    void exchangeHalos(std::vector<double>& field);
    void applyOperator(const std::vector<double>& field, std::vector<double>& result) const;
    double globalSum(double localValue);

    std::shared_ptr<Partitioning> partitioning_;
    int rowStride_;
};
