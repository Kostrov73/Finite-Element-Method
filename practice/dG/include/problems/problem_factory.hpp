#pragma once
#include "problems/problem.hpp"

#include <memory>
#include <string>

namespace dG_FEM
{

    std::unique_ptr<Problem> create_problem(const std::string &name);

} // namespace dG_FEM