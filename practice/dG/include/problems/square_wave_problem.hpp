#pragma once
#include "problems/problem.hpp"

#include <cmath>

namespace dG_FEM
{
    class SquareWaveProblem : public Problem
    {
        // Параметры прямоугольного импульса
        static constexpr double PULSE_LEFT = 0.25;
        static constexpr double PULSE_RIGHT = 0.50;
        static constexpr double PULSE_HEIGHT = 1.0;
        static constexpr double V_CONVECTION = 1.0; // Скорость переноса вправо
    public:
        double exact_solution(double x, double t) const override;

        double source(double x, double t) const override;

        double diffusion(int idx, double S) const override;

        double drift(double x) const override;

        double reaction(int idx, double S) const override;

        double g(int idx, double x, double t) const override;

        std::vector<double> initial_condition(const dG_FEM::Grid &grid, double t0) const override;
    };
} // namespace dG_FEM
