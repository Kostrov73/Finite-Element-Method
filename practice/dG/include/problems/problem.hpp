#pragma once

#include <iostream>
#include <vector>

namespace dG_FEM
{
    class Grid; // forward declaration

    class Problem
    {
    public:
        virtual ~Problem() = default;

        // Точное решение: логнормальная плотность вероятности
        virtual double exact_solution(double S, double t) const = 0;

        virtual double source(double S, double t) const = 0;

        // Коэффициент диффузии: λ(S) = 0.5 * σ² * S²
        virtual double diffusion(int area, double S) const = 0;

        // Скорость конвекции: drift(S) = (r - σ²) * S
        virtual double drift(double S) const = 0;

        // Коэффициент реакции (источник/сток плотности)
        virtual double reaction(int area, double S) const = 0;

        // Граничные условия: p(0,t)=0, p(S_max,t)=0
        // При S_max=2000 и T=1 вероятность на границах пренебрежимо мала
        virtual double g(int idx, double S, double t) const = 0;

        // Начальное условие: p(S,0) = δ(S - S0) → аппроксимация гауссианом
        virtual std::vector<double> initial_condition(const Grid &grid, double t0) const = 0;
    };
} // namespace dG_FEM
