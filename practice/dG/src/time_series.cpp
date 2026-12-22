#include "time_series.hpp"

#include "logger.hpp"

#include <iomanip>
#include <cmath>
#include <fstream>
#include <stdexcept>
#include <filesystem>
#include <spdlog/spdlog.h>

namespace dG_FEM
{
    TimeSeries::TimeSeries(const std::vector<double> &t) : times(t) {}

    TimeSeries::TimeSeries(std::initializer_list<double> t) : times(t) {}

    TimeSeries::TimeSeries(double start, double end, int n, double q)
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

    int TimeSeries::getTimeSize()
    {
        return times.size();
    }

    void TimeSeries::solve(const Grid &gr, const Problem &problem, double tol, int max_iter)
    {
        dG_FEM::System system(gr);

        // Начальное условие – задаётся отдельно (например, аналитически)
        std::vector<double> u0 = problem.initial_condition(gr, times[0]);
        solutions.push_back(u0);

        for (size_t i = 1; i < times.size(); ++i)
        {
            std::vector<double> u = system.solveCNStep(gr, times[i - 1], times[i],
                                                       solutions.back(), problem, tol, max_iter);
            // std::vector<double> u = system.solveGStep(gr, times[i - 1], times[i],
            //                                            solutions.back(), problem, tol, max_iter);

            // system.printSolutionWithError(gr, times[i]);
            Logger::logStep(i, times[i], system.computeL1Error(gr, times[i], problem));
            double mass = system.computeTotalMass(gr, u);
            double initial_mass = system.computeTotalMass(gr, u0);

            spdlog::info(
                "Step {:3d} | t = {:.4f} | L1 = {:.4e}",
                i, times[i], system.computeL2Error(gr, times[i], problem));
            spdlog::info(
                "Step {:3d} | t = {:.4f} | Mass = {:.10f} | Delta M = {:.3e}",
                i, times[i], mass, mass - initial_mass);
            solutions.push_back(u);
        }
    }

    const std::vector<std::vector<double>> &TimeSeries::getSolutions() const { return solutions; }

    void TimeSeries::printSolution()
    {
        std::cout << std::setprecision(8);
        for (std::vector<double> i : solutions)
        {
            for (double j : i)
            {
                if (j <= 1e-14)
                    std::cout << 0.0 << " ";
                else
                    std::cout << j << " ";
            }
            std::cout << std::endl;
        }
    }

    void TimeSeries::printSolutionInFile(const std::string &filename)
    {
        if (solutions.empty())
            return;

        // PROGECT_ROOT - переменная из макроса из CMake
        std::string output_dir = std::string(PROJECT_ROOT) + "/output";
        std::filesystem::create_directories(output_dir);
        std::string full_path = output_dir + "/" + filename;

        std::ofstream out(full_path);
        if (!out.is_open())
        {
            throw std::runtime_error("Не удалось создать файл: " + full_path);
        }
        int n = solutions[0].size();
        for (int i = 0; i < times.size(); i++)
        {
            for (int j = 0; j < n; j++)
                out << std::setprecision(15) << solutions[i][j] << " ";
            out << std::endl;
        }
    }
} // namespace dG_FEM
