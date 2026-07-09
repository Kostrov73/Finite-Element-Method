#pragma once
#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <cmath>

using namespace std;

double true_function(double x, double t)
{
    return x * (1 - x) * t * t;
    // return x * x * t;
    // return sin(x * t * M_PI);
}

double right_part(double x, double t)
{
    // return 2.0 + x * (1 - x) + 1.0 - 2.0 * x;
    // return -6.0 * x + 3.0 * x * x + x * x * x;
    return ((3.0 - 4.0 * x) + (1.0 - 2.0 * x) * x) * t * t + 2.0 * t * x * (1 - x);
    // return t * t * M_PI * M_PI * sin(x * t * M_PI) + t * M_PI * cos(x * t * M_PI) + x * M_PI * cos(x * t * M_PI);
}

double lambda(int i, double x)
{
    return 1.0 - x;

    // switch (i)
    // {
    // case 1:
    //     return 1.0;
    // default:
    //     return 7.0;
    // }
}

double v(double x)
{
    return x;
}

double sigma(int i, double t)
{
    return 0.0;
}

double g(int idx, double x, double t)
{
    switch (idx)
    {
    case 1:
        return 0.0;
    case 2:
        return 0.0;
    default:
        return 0;
    }
}

// double gamma(int i, double t)
// {
//     return 7;
// }

double teta(int idx, double x, double t)
{
    switch (idx)
    {
    case 1:
        return 0;
    case 2:
        return 0;
    case 3:
        return -1;
    case 4:
        return 1;
    case 5:
        return -1;
    case 6:
        return 1;
    default:
        return 7;
    }
}
// К матрице
double alpha(int idx, double x, double t)
{
    return 1e20;
}

// К вектору
double beta(int idx, double x, double t)
{
    switch (idx)
    {
    case 1:
        return -lambda(idx, x) * x;
    case 2:
        return lambda(idx, x) * 0 + alpha(idx, x, t) * x;
    case 3:
        return -1;
    case 4:
        return 1;
    case 5:
        return 0;
    case 6:
        return 0;
    default:
        return 7;
    }
}

vector<double> u_0(const Grid &grid, double t0)
{
    // 1. Вычисляем общую размерность матрицы (суммарное количество DOF)
    int total_dof = 0;
    for (const auto &elem : grid.elements)
        total_dof += elem.get_order() + 1; // p+1 степеней свободы на элемент

    vector<double> u0(total_dof, 0.0);

    // 2. Заполняем вектор, вычисляя координаты каждой степени свободы
    int current_dof = 0;
    for (const auto &elem : grid.elements)
    {
        int p = elem.get_order();
        auto node_indices = elem.get_node_indices();

        // Физические координаты левой и правой границ элемента
        double x_left = grid.nodes[node_indices.front()].get_coordinate();
        double x_right = grid.nodes[node_indices.back()].get_coordinate();
        double h = x_right - x_left; // длина элемента

        // Перебираем все локальные DOF текущего элемента
        for (int i = 0; i <= p; ++i)
        {
            // Локальная координата i-го узла базиса Лагранжа (от 0 до 1)
            double xi = static_cast<double>(i) / p;

            // Отображение в физическую координату
            double x_phys = x_left + xi * h;

            // Вычисляем точное решение в этой точке
            u0[current_dof] = true_function(x_phys, t0);
            current_dof++;
        }
    }

    return u0;
}