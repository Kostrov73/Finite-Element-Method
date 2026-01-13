#pragma once
#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <cmath>

using namespace std;

double true_function(vector<double> point, double t = 0)
{
    double x = point[0];
    double y = point[1];
    double z = point[2];
    // f Formula:
    return x + z + pow(t, 2.0);
}

double u_0(vector<double> point)
{
    double x = point[0];
    double y = point[1];
    double z = point[2];
    // f Formula:
    return x + z;
}

double right_part(vector<double> point, double t = 0)
{
    double x = point[0];
    double y = point[1];
    double z = point[2];
    // f Formula:
    return 2.0 * t;
}

double lambda(int i, double t = 0)
{
    switch (i)
    {
    case 1:
        return 1.0;
    default:
        return 7.0;
    }
}

double sigma(int i, double t = 0)
{
    return 1.0;
}

double gamma(int i, double t = 0)
{
    return 0.0;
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
        return x + pow(t, 2.0);
    case 2:
        return x + 1 + pow(t, 2.0);
    case 3:
        return z + pow(t, 2.0);
    case 4:
        return 1 + z + pow(t, 2.0);
    case 5:
        return x + z + pow(t, 2.0);
    case 6:
        return x + z + pow(t, 2.0);
    default:
        return 0;
    }
}

double teta(int idx, vector<double> point, double t = 0)
{
    double x, y, z;
    x = point[0];
    y = point[1];
    z = point[2];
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
double alpha(int idx, vector<double> point, double t = 0)
{
    double x, y, z;
    x = point[0];
    y = point[1];
    z = point[2];

    return 1e20;
}

// К вектору
double beta(int idx, vector<double> point, double t = 0)
{
    double x, y, z;
    x = point[0];
    y = point[1];
    z = point[2];
    switch (idx)
    {
    case 1:
        return -lambda(idx) * x * y;
    case 2:
        return lambda(idx) * 0 + alpha(idx, point) * x;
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
