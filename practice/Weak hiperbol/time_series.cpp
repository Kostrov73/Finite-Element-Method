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

    TimeSeries(initializer_list<double> t) : times(t) {}

    void solve(const Grid &gr, double tol = 1e-14, int max_iter = 1000)
    {
        System system(gr);
        system.generateAllConditions({{1, 2}, {}, {}});

        solutions.clear();

        // Начальное условие – задаётся отдельно (например, аналитически)
        vector<double> u0 = u_0(gr, times[0]);
        solutions.push_back(u0);

        // Первый шаг по времени (j=1): используем упрощённую схему
        vector<double> u1 = system.solveStepFirst(gr, times[0], times[1], u0, tol, max_iter);
        solutions.push_back(u1);

        for (size_t i = 2; i < times.size(); ++i)
        {
            vector<double> u = system.solveStep(gr, times[i], times[i - 1], times[i - 2],
                                                solutions.back(),
                                                solutions[solutions.size() - 2], tol, max_iter);
            solutions.push_back(u);
            cout << fixed;

            cout << "L2 ошибка на слое t= " << times[i] << " : " << setprecision(14) << system.computeL2Error(gr, times[i]);
            cout << setprecision(4) << endl;
            cout << endl;
        }
    }

    TimeSeries(double start, double end, int n, double q = 1.0)
    {
        times.clear();

        if (n <= 0)
            return;

        if (n == 1)
        {
            times.push_back(start);
            return;
        }

        if (fabs(q - 1.0) < 1e-10)
        {
            // Равномерная сетка
            double h = (end - start) / (n - 1);
            for (int k = 0; k < n; k++)
            {
                double t = start + k * h;
                times.push_back(t);
            }
        }
        else
        {
            // Неравномерная сетка с геометрическим сгущением
            int intervals = n - 1;
            double sum = (pow(q, intervals) - 1) / (q - 1);
            double h1 = (end - start) / sum;

            double current = start;
            times.push_back(current);
            for (int k = 1; k < n; k++)
            {
                current += h1 * pow(q, k - 1);
                times.push_back(current);
            }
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

    void printSolutionWithError(const Grid &grid)
    {
        for (size_t layer = 0; layer < solutions.size(); ++layer)
        {
            cout << fixed << setprecision(2);
            cout << "t=" << times[layer] << endl;
            cout << "Node"
                 << setw(18) << "Numerical"
                 << setw(18) << "Analytical"
                 << setw(15) << "Error" << endl;
            // cout << string(65, '-') << endl;

            const vector<double> &solution = solutions[layer];

            for (size_t i = 0; i < solution.size(); ++i)
            {
                const Node &n = grid.nodes[i];
                double coord = n.get_coordinate();
                double AS = true_function(coord, times[layer]);
                double error = fabs(solution[i] - AS);

                if (error <= 1e-14)
                    error = 0;

                cout << fixed << i << "  "
                     << setw(16) << setprecision(6) << solution[i] << "  "
                     << setw(16) << AS << "  ";

                if (error == 0)
                    cout << COLOR_GREEN << setw(14) << scientific << setprecision(2) << error << COLOR_RESET << endl;
                else
                    cout << COLOR_RED << setw(14) << scientific << setprecision(15) << error << COLOR_RESET << endl;
            }
            cout << endl;
        }
    }
};