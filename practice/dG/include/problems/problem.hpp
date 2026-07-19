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

        // Точное решение
        virtual double exact_solution(double S, double t) const = 0;

        virtual double source(double S, double t) const = 0;

        // Коэффициент диффузии
        virtual double diffusion(int area, double S) const = 0;

        // Скорость конвекции
        virtual double drift(double S) const = 0;

        // Коэффициент реакции (источник/сток плотности)
        virtual double reaction(int area, double S) const = 0;

        // Граничные условия
        virtual double g(int idx, double S, double t) const = 0;

        // Начальное условие
        virtual std::vector<double> initial_condition(const Grid &grid, double t0) const = 0;
    };
} // namespace dG_FEM
