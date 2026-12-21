#include <iostream>

#include "grid.hpp"
#include "time_series.hpp"
#include "logger.hpp"

#include "problems/problem_factory.hpp"
#include <nlohmann/json.hpp>

int main(int argc, char *argv[])
{
    // 1. Инициализация логгера
    dG_FEM::Logger::init();

    // 2. Определяем путь к конфигу (из аргумента командной строки или по умолчанию)
    std::string config_path = "../config/test_smooth_manufactured.json";
    bool quiet_mode = false;

    for (int i = 1; i < argc; ++i)
    {
        std::string arg = argv[i];
        if (arg == "--quiet" || arg == "-q")
        {
            quiet_mode = true;
        }
        else
        {
            // Если это не флаг, считаем его путем к JSON
            config_path = arg;
        }
    }

    dG_FEM::Logger::init("solver.log", spdlog::level::info, !quiet_mode);

    if (quiet_mode) {
        // В консоль это не выведется, но запишется в solver.log
        spdlog::info("Quiet mode enabled. Console output disabled.");
    }

    spdlog::info("Loading configuration from: {}", config_path);

    // 3. Читаем JSON файл
    std::ifstream file(config_path);
    if (!file.is_open())
    {
        spdlog::error("Failed to open config file: {}", config_path);
        return 1;
    }

    nlohmann::json j;
    try
    {
        file >> j;
    }
    catch (const nlohmann::json::parse_error &e)
    {
        spdlog::error("JSON parse error: {}", e.what());
        return 1;
    }

    double x_start = j["mesh"].value("start", 0.0);
    double x_end = j["mesh"].value("end", 1.0);
    int num_nodes = j["mesh"].value("num_nodes", 11);
    int poly_order = j["mesh"].value("polynomial_order", 2);

    double t_start = j["time"].value("start", 0.0);
    double t_end = j["time"].value("end", 1.0);
    int num_time_points = j["time"].value("num_time_points", 11);

    std::string sol_file = j["output"].value("solution_file", "../output/solution.txt");
    std::string vtk_base = j["output"].value("vtk_base", "../output/solution");

    double tolerance = j["solver"].value("tolerance", 1e-14);
    int max_iterations = j["solver"].value("max_iterations", 100);

    std::string problem_name = j["problem"].value("name", "smooth_manufactured");

    auto problem = dG_FEM::create_problem(problem_name, j["problem"]);

    // Логируем стартовые параметры
    dG_FEM::Logger::logMesh(num_nodes - 1, poly_order); // num_nodes - 1 = количество элементов
    spdlog::info("Time: {} -> {}, Steps: {}", t_start, t_end, num_time_points);

    // Создаем сетку и временной ряд из извлеченных параметров
    dG_FEM::Grid gr;
    gr.refill(x_start, x_end, num_nodes, poly_order);

    dG_FEM::TimeSeries ts(t_start, t_end, num_time_points);

    // Запускаем расчет
    ts.solve(gr, *problem, tolerance, max_iterations);

    // Экспортируем результаты
    ts.printSolutionInFile(sol_file);
    spdlog::info("Solution saved to text file: {}", sol_file);

    ts.exportAllToVTK(gr, vtk_base);
    spdlog::info("VTK files saved with base name: {}", vtk_base);

    spdlog::info("=== Calculation finished successfully ===");
    return 0;
}