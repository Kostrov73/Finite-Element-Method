#include "problems/square_wave_problem.hpp"
#include "grid.hpp"

#include <cmath>

namespace dG_FEM
{

    // Реализация конструктора
    SquareWaveProblem::SquareWaveProblem(double left, double right, double height, double v_conv)
        : pulse_left_(left), pulse_right_(right), pulse_height_(height), v_convection_(v_conv) {}

    double SquareWaveProblem::exact_solution(double x, double t) const
    {
        double x_shift = x - v_convection_ * t;
        if (x_shift >= pulse_left_ - 1e-12 && x_shift <= pulse_right_ + 1e-12)
            return pulse_height_;
        return 0.0;
    }

    // Правая часть (источники отсутствуют)
    double SquareWaveProblem::source(double x, double t) const { return 0.0; }

    // Коэффициент диффузии (строго 0, иначе разрыв мгновенно начнет размываться)
    double SquareWaveProblem::diffusion(int idx, double x) const { return 0.0; }

    // Скорость конвекции (постоянная, перенос вправо)
    double SquareWaveProblem::drift(double x) const { return v_convection_; }

    // Коэффициент реакции (отсутствует)
    double SquareWaveProblem::reaction(int idx, double x) const { return 0.0; }

    // Граничные условия
    double SquareWaveProblem::g(int idx, double x, double t) const
    {
        if (idx == 1)
            return exact_solution(x, t); // Левая граница (входящий поток, но импульс стартует от 0.25, поэтому там 0)
        if (idx == 2)
            return exact_solution(x, t); // Правая граница (исходящий поток, в DG формально не требуется, но ставим 0)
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

            double x_left =
                grid.nodes[node_indices.front()].get_coordinate();

            double x_right =
                grid.nodes[node_indices.back()].get_coordinate();

            double x_center = 0.5 * (x_left + x_right);

            double left = pulse_left_ + v_convection_ * t0;
            double right = pulse_right_ + v_convection_ * t0;

            double value = 0.0;

            if (x_center >= left && x_center <= right)
                value = pulse_height_;

            for (int i = 0; i <= p; ++i)
                u0[current_dof++] = value;
        }
        return u0;
    }
} // namespace dG_FEM
