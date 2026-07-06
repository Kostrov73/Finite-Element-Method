#pragma once
#include <iostream>
#include <vector>

#include "system_solver.cpp"
#include "area_functions.cpp"

using namespace std;
class TimeSeries
{
    vector<double> times;
    vector<vector<double>> solutions; // решения на каждом временном слое

public:
    TimeSeries(vector<double> &t) : times(t) {}

    TimeSeries(initializer_list<double> t) : times(t) {}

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
            system.printSolutionWithError(gr, times[i]);
            cout << setprecision(5) << scientific << system.computeL2Error(gr, times[i]) << fixed << endl;
            solutions.push_back(u);
        }
    }

    const vector<vector<double>> &getSolutions() const { return solutions; }

    void printSolution()
    {
        cout << setprecision(8);
        for (vector<double> i : solutions)
        {
            for (double j : i)
            {
                if (j <= 1e-14)
                    cout << 0.0 << " ";
                else
                    cout << j << " ";
            }
            cout << endl;
        }
    }

    void printSolutionInFile(const string &filename)
    {
        ofstream out(filename);
        if (!out.is_open())
        {
            throw runtime_error("Не удалось создать файл: " + filename);
        }
        int n = solutions[0].size();
        for (int i = 0; i < times.size(); i++)
        {
            for (int j = 0; j < n; j++)
                out << setprecision(15) << solutions[i][j] << " ";
            out << endl;
        }
    }
};