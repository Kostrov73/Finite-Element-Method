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
    // return x * x * y * y * z * z * t;
    return sin(M_PI * x * t) + sin(M_PI * y * t) + sin(M_PI * z * t);
}

double right_part(vector<double> point, double t)
{
    double x = point[0];
    double y = point[1];
    double z = point[2];
    // f Formula:
    // return x * x * y * y * z * z - 2 * t * (x * x * y * y + x * x * z * z + y * y * z * z);
    return M_PI * M_PI * t * t * true_function(point, t) + M_PI * (x * cos(M_PI * x * t) + y * cos(M_PI * y * t) + z * cos(M_PI * z * t));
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

double teta(int idx, vector<double> point, double t)
{
    double x, y, z;
    x = point[0];
    y = point[1];
    z = point[2];
    switch (idx)
    {
    case 1:
        return -x * y * t * t * lambda(idx);
    case 2:
        return x * y * t * lambda(idx);
    case 3:
        return -y * z * t * lambda(idx);
    case 4:
        return y * z * t * lambda(idx);
    case 5:
        return -x * z * t * lambda(idx);
    case 6:
        return x * z * t * lambda(idx);
    default:
        cout << "Wrong side number in teta" << endl;
        return 7;
    }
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

    return lambda(idx) * teta(idx, point, t) + beta(idx, point, t) * true_function(point, t);
}
