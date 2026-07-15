#pragma once

#include <vector>
#include <utility>   // для std::pair
#include <stdexcept> // для исключений
#include <string>
#include <cmath>

namespace dG_FEM
{
    // double teta(int idx, double x, double t);

    // double alpha(int idx, double x, double t);

    // Точное решение: логнормальная плотность вероятности
    double exact_solution(double S, double t);

    double source(double S, double t);

    // Коэффициент диффузии: λ(S) = 0.5 * σ² * S²
    double diffusion(int area, double S);

    // Скорость конвекции: drift(S) = (r - σ²) * S
    double drift(double S);

    // Коэффициент реакции (источник/сток плотности)
    double reaction(int area, double S);

    // Граничные условия: p(0,t)=0, p(S_max,t)=0
    // При S_max=2000 и T=1 вероятность на границах пренебрежимо мала
    double g(int idx, double S, double t);

    class Grid; // forward declaration

    // Начальное условие: p(S,0) = δ(S - S0) → аппроксимация гауссианом
    std::vector<double> initial_condition(const dG_FEM::Grid &grid, double t0);

    // Возвращает точки и веса квадратуры Гаусса-Лежандра на отрезке [0, 1]
    std::pair<std::vector<double>, std::vector<double>> getGaussLegendrePoints(int n);

} // namespase dG_FEM