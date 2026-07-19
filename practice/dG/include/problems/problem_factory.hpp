#pragma once
#include "problems/problem.hpp"

#include <memory>
#include <string>
#include <nlohmann/json.hpp> // Подключаем JSON


namespace dG_FEM
{

    std::unique_ptr<Problem> create_problem(const std::string &name);

    std::unique_ptr<Problem> create_problem(const std::string &name, const nlohmann::json &consfig);

} // namespace dG_FEM