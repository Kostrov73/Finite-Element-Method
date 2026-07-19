#pragma once
#include "problems/problem.hpp"

#include <cmath>

namespace dG_FEM
{
    class SquareWaveProblem : public Problem
    {
    private:
        // Теперь это обычные поля класса, а не жесткие константы
        double pulse_left_;
        double pulse_right_;
        double pulse_height_;
        double v_convection_;

    public:
        // Конструктор с параметрами (значения по умолчанию оставлены для безопасности)
        SquareWaveProblem(double left = 0.25, double right = 0.35,
                          double height = 1.0, double v_conv = 1.0);
        double exact_solution(double x, double t) const override;

        double source(double x, double t) const override;

        double diffusion(int idx, double S) const override;

        double drift(double x) const override;

        double reaction(int idx, double S) const override;

        double g(int idx, double x, double t) const override;

        std::vector<double> initial_condition(const dG_FEM::Grid &grid, double t0) const override;
    };
} // namespace dG_FEM
