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

        int getTimeSize();

        void solve(const Grid &gr, const Problem &problem, double tol = 1e-14, int max_iter = 1000);

        const std::vector<std::vector<double>> &getSolutions() const;

        void printSolution();

        void printSolutionInFile(const std::string &filename);

        void exportSolutionToVTK(const Grid &grid, int i, const std::string &filename) const;

        void exportAllToVTK(const Grid &grid, const std::string &base_filename = "../output/vtk_files/solution") const;
    };
} // namespace dG_FEM
