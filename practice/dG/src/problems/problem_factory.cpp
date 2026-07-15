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

} // namespace dG_FEM