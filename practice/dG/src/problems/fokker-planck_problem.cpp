#include "problems/fokker_planck_problem.hpp"
#include "grid.hpp"
#include <cmath>

namespace dG_FEM
{

    // Точное решение: логнормальная плотность вероятности
    double FokkerPlanckProblem::exact_solution(double S, double t) const
    {
        if (t <= 1e-10 || S <= 0.0)
            return 0.0;

        double mu = (r_ - 0.5 * sigma_ * sigma_) * t;
        double s2 = sigma_ * sigma_ * t;
        double d = std::log(S / S0_) - mu;

        return std::exp(-0.5 * d * d / s2) / (S * std::sqrt(2.0 * M_PI * s2));
    }

    // Правая часть отсутствует
    double FokkerPlanckProblem::source(double S, double t) const { return 0.0; }

    // λ(S) = σ²S²/2
    double FokkerPlanckProblem::diffusion(int area, double S) const
    {
        return diffusion_coeff_ * S * S;
    }

    // v(S) = (r - σ²)S
    double FokkerPlanckProblem::drift(double S) const
    {
        return drift_coeff_ * S;
    }

    // γ(S) = r - σ²
    double FokkerPlanckProblem::reaction(int area, double S) const
    {
        return reaction_coeff_;
    }

    // Граничные условия: p(0,t) = 0, p(S_max,t) = 0
    double FokkerPlanckProblem::g(int idx, double S, double t) const
    {
        return 0.0;
    }

    std::vector<double> FokkerPlanckProblem::initial_condition(
        const Grid &grid, double t0) const
    {
        // Определяем средний размер элемента
        double h_avg = 0.0;
        for (const auto &elem : grid.elements)
        {
            auto idx = elem.get_node_indices();
            h_avg += grid.nodes[idx.back()].get_coordinate() - grid.nodes[idx.front()].get_coordinate();
        }
        h_avg /= grid.elements.size();

        // Ширина = 2 элемента (уменьшается вместе с сеткой)
        double eps = 2.0 * h_avg;

        int total_dof = 0;
        for (const auto &elem : grid.elements)
            total_dof += elem.get_order() + 1;

        std::vector<double> u0(total_dof, 0.0);
        int current_dof = 0;

        for (const auto &elem : grid.elements)
        {
            int p = elem.get_order();
            auto idx = elem.get_node_indices();
            double x_left = grid.nodes[idx.front()].get_coordinate();
            double h = elem.computeJacobi(grid.nodes);

            for (int i = 0; i <= p; ++i)
            {
                double xi = static_cast<double>(i) / p;
                double S = x_left + xi * h;
                double d = (S - S0_) / eps;
                u0[current_dof] = std::exp(-0.5 * d * d) / (eps * std::sqrt(2.0 * M_PI));
                current_dof++;
            }
        }
        std::cout << "eps =" << eps << ", h_avg = " << h_avg << ", eps/h = " << eps / h_avg << std::endl;
        return u0;
    }

} // namespace dG_FEM