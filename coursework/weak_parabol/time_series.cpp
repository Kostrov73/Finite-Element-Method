#pragma once
#include <iostream>
#include <vector>

#include "system.cpp"
#include "area_functions.cpp"

using namespace std;
class TimeSeries
{
    vector<double> times;
    vector<vector<double>> solutions; // решения на каждом временном слое

public:
    TimeSeries(const vector<double> &t) : times(t) {}

    void solve(const Grid &gr, double tol = 1e-14, int max_iter = 1000)
    {
        System system(gr);

        // Начальное условие – задаётся отдельно (например, аналитически)
        vector<double> u0 = u_0(gr, times[0]);
        solutions.push_back(u0);

        for (size_t i = 1; i < times.size(); ++i)
        {
            vector<double> u = system.solveStep(gr, times[i - 1], times[i],
                                                solutions.back(), tol, max_iter);
            solutions.push_back(u);
        }
    }

    const vector<vector<double>> &getSolutions() const { return solutions; }

    void print_solution()
    {
        for (vector<double> i : solutions)
        {
            for (double j : i)
                cout << j << " ";
            cout << endl;
        }
    }
};