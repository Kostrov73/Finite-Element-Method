#include "problems/square_wave_problem.hpp"
#include "grid.hpp"

#include <cmath>

namespace dG_FEM
{
    double SquareWaveProblem::exact_solution(double x, double t) const
    {
        double x_shift = x - V_CONVECTION * t;
        if (x_shift >= PULSE_LEFT - 1e-12 && x_shift <= PULSE_RIGHT + 1e-12)
            return PULSE_HEIGHT;
        return 0.0;
    }

    // Правая часть (источники отсутствуют)
    double SquareWaveProblem::source(double x, double t) const { return 0.0; }

    // Коэффициент диффузии (строго 0, иначе разрыв мгновенно начнет размываться)
    double SquareWaveProblem::diffusion(int idx, double x) const { return 0.0; }

    // Скорость конвекции (постоянная, перенос вправо)
    double SquareWaveProblem::drift(double x) const { return V_CONVECTION; }

    // Коэффициент реакции (отсутствует)
    double SquareWaveProblem::reaction(int idx, double x) const { return 0.0; }

    // Граничные условия
    double SquareWaveProblem::g(int idx, double x, double t) const
    {
        if (idx == 1)
            return 0.0; // Левая граница (входящий поток, но импульс стартует от 0.25, поэтому там 0)
        if (idx == 2)
            return 0.0; // Правая граница (исходящий поток, в DG формально не требуется, но ставим 0)
        return 0.0;
    }

    class Grid;

    std::vector<double> SquareWaveProblem::initial_condition(const dG_FEM::Grid &grid, double t0) const
    {
        int total_dof = 0;
        for (const auto &elem : grid.elements)
            total_dof += elem.get_order() + 1;

        std::vector<double> u0(total_dof, 0.0);
        int current_dof = 0;

        for (const auto &elem : grid.elements)
        {
            int p = elem.get_order();
            auto node_indices = elem.get_node_indices();
            double x_left = grid.nodes[node_indices.front()].get_coordinate();
            double x_right = grid.nodes[node_indices.back()].get_coordinate();
            double h = x_right - x_left;

            for (int i = 0; i <= p; ++i)
            {
                double xi = static_cast<double>(i) / p;
                double x_phys = x_left + xi * h;

                // Задаем значения в узлах.
                // DG метод позволяет DOF на границе элемента иметь разные значения слева и справа.
                if (x_phys >= PULSE_LEFT - 1e-12 && x_phys <= PULSE_RIGHT + 1e-12)
                    u0[current_dof] = PULSE_HEIGHT;
                else
                    u0[current_dof] = 0.0;

                current_dof++;
            }
        }
        return u0;
    }
} // namespace dG_FEM
