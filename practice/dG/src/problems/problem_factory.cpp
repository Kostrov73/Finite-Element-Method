#include "problems/problem_factory.hpp"
#include "problems/square_wave_problem.hpp"
#include "problems/fokker_planck_problem.hpp"
#include "problems/smooth_manufactured_problem.hpp"

#include <stdexcept>

namespace dG_FEM
{
    std::unique_ptr<Problem> create_problem(const std::string &name)
    {
        if (name == "square_wave")
            return std::make_unique<SquareWaveProblem>();
        if (name == "smooth_manufactured")
            return std::make_unique<SmoothManufacturedProblem>();
        // Добавьте новые задачи сюда
        throw std::invalid_argument("Unknown problem: " + name);
    }

    std::unique_ptr<Problem> create_problem(const std::string &name, const nlohmann::json &config)
    {
        if (name == "square_wave")
        {
            // Если ключа нет в файле, возьмется значение по умолчанию (второй аргумент .value())
            double left = config.value("pulse_left", 0.25);
            double right = config.value("pulse_right", 0.35);
            double height = config.value("pulse_height", 1.0);
            double v_conv = config.value("v_convection", 1.0);

            return std::make_unique<SquareWaveProblem>(left, right, height, v_conv);
        }
        if (name == "fokker_planck")
        {
            double r = config.value("r", 0.05);
            double sigma = config.value("sigma", 0.2);
            double S0 = config.value("S0", 950.0);
            double eps = config.value("eps", 15.0);
            return std::make_unique<FokkerPlanckProblem>(r, sigma, S0, eps);
        }
        if (name == "smooth_manufactured")
        {
            const double x_min = config.value("x_min", 0.0);
            const double x_max = config.value("x_max", 1.0);
            const double diffusion = config.value("diffusion", 0.1);
            const double reaction = config.value("reaction", 0.25);
            const double decay_rate = config.value("decay_rate", 1.0);
            return std::make_unique<SmoothManufacturedProblem>(
                x_min, x_max, diffusion, reaction, decay_rate);
        }

        throw std::invalid_argument("Unknown problem: " + name);
    }
} // namespace dG_FEM