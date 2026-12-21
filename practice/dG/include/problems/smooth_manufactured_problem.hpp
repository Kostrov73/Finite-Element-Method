#pragma once

#include "problems/problem.hpp"

namespace dG_FEM
{
    // Manufactured smooth solution for the diffusion-reaction equation:
    //     u_t - D u_xx + c u = f,
    // with homogeneous Dirichlet boundary conditions.
    // Exact solution:
    //     u(x,t) = exp(-decay_rate*t) * sin(pi*(x-x_min)/(x_max-x_min)).
    class SmoothManufacturedProblem : public Problem
    {
    private:
        double x_min_;
        double x_max_;
        double diffusion_;
        double reaction_;
        double decay_rate_;

        double wave_number() const;

    public:
        explicit SmoothManufacturedProblem(
            double x_min = 0.0,
            double x_max = 1.0,
            double diffusion = 0.1,
            double reaction = 0.25,
            double decay_rate = 1.0);

        double exact_solution(double x, double t) const override;
        double source(double x, double t) const override;
        double diffusion(int area, double x) const override;
        double drift(double x) const override;
        double reaction(int area, double x) const override;
        double g(int idx, double x, double t) const override;
        std::vector<double> initial_condition(const Grid &grid, double t0) const override;
    };
}
