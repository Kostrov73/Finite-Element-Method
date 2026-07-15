#pragma once
#include <iostream>
#include <vector>
#include <string>

#include "system.hpp"
#include "problems/problem_factory.hpp"

namespace dG_FEM
{
    class TimeSeries
    {
        std::vector<double> times;
        std::vector<std::vector<double>> solutions; // решения на каждом временном слое

    public:
        TimeSeries(const std::vector<double> &t);

        TimeSeries(std::initializer_list<double> t);

        TimeSeries(double start, double end, int n, double q = 1.0);

        void solve(const Grid &gr, const Problem& problem, double tol = 1e-14, int max_iter = 1000);

        const std::vector<std::vector<double>> &getSolutions() const;

        void printSolution();

        void printSolutionInFile(const std::string &filename);
    };
} // namespace dG_FEM
