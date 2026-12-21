#include "problems/smooth_manufactured_problem.hpp"
#include "grid.hpp"

#include <cmath>
#include <stdexcept>

namespace dG_FEM
{
    namespace
    {
        constexpr double PI = 3.141592653589793238462643383279502884;
    }

    SmoothManufacturedProblem::SmoothManufacturedProblem(
        double x_min,
        double x_max,
        double diffusion,
        double reaction,
        double decay_rate)
        : x_min_(x_min),
          x_max_(x_max),
          diffusion_(diffusion),
          reaction_(reaction),
          decay_rate_(decay_rate)
    {
        if (!(x_max_ > x_min_))
            throw std::invalid_argument("SmoothManufacturedProblem: x_max must be greater than x_min");
        if (diffusion_ < 0.0)
            throw std::invalid_argument("SmoothManufacturedProblem: diffusion must be non-negative");
    }

    double SmoothManufacturedProblem::wave_number() const
    {
        return PI / (x_max_ - x_min_);
    }

    double SmoothManufacturedProblem::exact_solution(double x, double t) const
    {
        const double k = wave_number();
        return std::exp(-decay_rate_ * t) * std::sin(k * (x - x_min_));
    }

    // Manufactured right-hand side for:
    //     u_t - D*u_xx + c*u = f.
    // Since u_t = -alpha*u and u_xx = -k^2*u,
    //     f = (D*k^2 + c - alpha)*u.
    double SmoothManufacturedProblem::source(double x, double t) const
    {
        const double k = wave_number();
        const double factor = diffusion_ * k * k + reaction_ - decay_rate_;
        return factor * exact_solution(x, t);
    }

    double SmoothManufacturedProblem::diffusion(int /*area*/, double /*x*/) const
    {
        return diffusion_;
    }

    // No convection in this verification problem.
    double SmoothManufacturedProblem::drift(double /*x*/) const
    {
        return 0.0;
    }

    double SmoothManufacturedProblem::reaction(int /*area*/, double /*x*/) const
    {
        return reaction_;
    }

    // Exact solution is zero at both endpoints.
    double SmoothManufacturedProblem::g(int /*idx*/, double x, double t) const
    {
        return exact_solution(x, t);
    }

    std::vector<double> SmoothManufacturedProblem::initial_condition(
        const Grid &grid, double t0) const
    {
        int total_dof = 0;
        for (const auto &elem : grid.elements)
            total_dof += elem.get_order() + 1;

        std::vector<double> u0(total_dof, 0.0);
        int current_dof = 0;

        // The global DOF ordering is element-by-element, as in the other
        // Problem implementations. Nodal interpolation is used consistently
        // with the Lagrange basis employed by the DG elements.
        for (const auto &elem : grid.elements)
        {
            const int p = elem.get_order();
            const auto node_indices = elem.get_node_indices();
            const double x_left = grid.nodes[node_indices.front()].get_coordinate();
            const double x_right = grid.nodes[node_indices.back()].get_coordinate();
            const double h = x_right - x_left;

            for (int i = 0; i <= p; ++i)
            {
                // p=0 is handled at the element midpoint. For p>=1,
                // use the equidistant Lagrange interpolation nodes.
                const double xi = (p == 0) ? 0.5 : static_cast<double>(i) / p;
                const double x = x_left + xi * h;
                u0[current_dof++] = exact_solution(x, t0);
            }
        }

        return u0;
    }
}
