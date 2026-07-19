#include "problems/problem_factory.hpp"
#include "problems/square_wave_problem.hpp"

#include <stdexcept>

namespace dG_FEM
{
    std::unique_ptr<Problem> create_problem(const std::string &name)
    {
        if (name == "square_wave")
            return std::make_unique<SquareWaveProblem>();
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
        // else
        // {
        //     continue;
        // }

        // Сюда можно будет добавить другие задачи:
        // if (name == "diffusion_wave") { ... }

        throw std::invalid_argument("Unknown problem: " + name);
    }
} // namespace dG_FEM