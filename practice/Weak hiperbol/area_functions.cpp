#pragma once
#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <cmath>

using namespace std;

double true_function(double x, double t)
{
    return 1 + 2.0 * x + 3.0 * t;
}

double true_derivative(double x, double t)
{
    return 3.0;
}

vector<double> u_0(const Grid &grid, double t0)
{
    vector<double> u0(grid.n);
    for (int i = 0; i < grid.n; ++i)
    {
        u0[i] = true_function(grid.nodes[i].get_coordinate(), t0);
    }
    return u0;
}

vector<double> v_0(const Grid &grid, double t0)
{
    vector<double> u0(grid.n);
    for (int i = 0; i < grid.n; ++i)
    {
        u0[i] = true_derivative(grid.nodes[i].get_coordinate(), t0);
    }
    return u0;
}

double lambda(int i, double t)
{
    return 1.0;
}

double chi(int i, double t)
{
    return 1.0;
}

double sigma(int i, double t)
{
    return 1.0;
}

double right_part(double x, double t)
{
    // u = x*t^2 => u_tt = 2x, u_x = t^2, u_xx = 0
    // chi*u_tt - d/dx(lambda*u_x) + sigma*u_t = f
    // 1*2x - 0 + 1*2xt = 2x + 2xt
    return 3.0;
}

double g(int idx, double x, double t)
{
    switch (idx)
    {
    case 1:
        return true_function(x, t);
    case 2:
        return true_function(x, t);
    default:
        return 0;
    }
}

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
        return -lambda(idx, t) * x;
    case 2:
        return lambda(idx, t) * 0 + alpha(idx, x, t) * x;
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
