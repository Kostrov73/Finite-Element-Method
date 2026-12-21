#pragma once
#include "problems/problem.hpp"
#include <cmath>

namespace dG_FEM
{
class FokkerPlanckProblem : public Problem
{
private:
    // Параметры модели из Монте-Карло
    double r_;        // безрисковая ставка
    double sigma_;    // волатильность
    double S0_;       // начальная цена
    double eps_;      // ширина регуляризации дельта-функции

    // Коэффициенты уравнения
    double diffusion_coeff_;  // sigma^2 / 2
    double drift_coeff_;      // r - sigma^2
    double reaction_coeff_;   // r - sigma^2

public:
    FokkerPlanckProblem(double r = 0.05, double sigma = 0.2,
                        double S0 = 950.0, double eps = 15.0)
        : r_(r), sigma_(sigma), S0_(S0), eps_(eps),
          diffusion_coeff_(0.5 * sigma * sigma),
          drift_coeff_(r - sigma * sigma),
          reaction_coeff_(r - sigma * sigma) {}

    double exact_solution(double S, double t) const override;
    double source(double S, double t) const override;
    double diffusion(int area, double S) const override;
    double drift(double S) const override;
    double reaction(int area, double S) const override;
    double g(int idx, double S, double t) const override;
    std::vector<double> initial_condition(const Grid &grid, double t0) const override;
};
} // namespace dG_FEM