#pragma once
#include <iostream>
#include <vector>
#include <cmath>

using namespace std;

double true_function(vector<double> point, double t)
{
    double x = point[0];
    double y = point[1];
    double z = point[2];
    // f Formula:
    return z * t;
    // return sin(M_PI * t);
}

double right_part(vector<double> point, double t)
{
    double x = point[0];
    double y = point[1];
    double z = point[2];
    // f Formula:
    return z;
    // return M_PI * cos(M_PI * t);
}

vector<double> u_0(const Grid &grid, double t0)
{
    vector<double> u0(grid.get_num_nodes());
    for (int i = 0; i < grid.get_num_nodes(); ++i)
    {
        u0[i] = true_function(grid.nodes[i].get_coordinate(), t0);
    }
    return u0;
}

double lambda(int i, double t = 0)
{
    switch (i)
    {
    case 1:
        return 1.0;
    default:
        return 1.0;
    }
}

double sigma(int i, double t = 0)
{
    return 1.0;
}

double g(int idx, vector<double> point, double t)
{
    double x, y, z;
    x = point[0];
    y = point[1];
    z = point[2];
    switch (idx)
    {
    case 1:
        return true_function(point, t);
    case 2:
        return true_function(point, t);
    case 3:
        return true_function(point, t);
    case 4:
        return true_function(point, t);
    case 5:
        return true_function(point, t);
    case 6:
        return true_function(point, t);
    default:
        return 0;
    }
}

double teta(int idx, vector<double> point, double t)
{
    double x, y, z;
    x = point[0];
    y = point[1];
    z = point[2];
    switch (idx)
    {
    case 1:
        return -x * t;
    case 2:
        return 0;
    case 3:
        return -z * t;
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
double beta(int idx, vector<double> point, double t)
{
    double x, y, z;
    x = point[0];
    y = point[1];
    z = point[2];

    return 1.0e15;
}

// К вектору
double u_beta(int idx, vector<double> point, double t)
{
    double x, y, z;
    x = point[0];
    y = point[1];
    z = point[2];
    switch (idx)
    {
    case 1:
        return -lambda(idx) * t;
    case 2:
        return t + lambda(idx) * t / beta(idx, point, t);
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
