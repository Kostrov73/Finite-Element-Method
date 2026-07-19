#pragma once

#include <string>
#include <spdlog/spdlog.h>
#include <spdlog/sinks/stdout_color_sinks.h>
#include <spdlog/sinks/basic_file_sink.h>

#include <vector>
#include <memory>

namespace dG_FEM
{
    class Logger
    {
    public:
        static void init(const std::string &log_file = "solver.log",
                         spdlog::level::level_enum level = spdlog::level::info,
                         bool enable_console = true);

        static void setLevel(spdlog::level::level_enum level);

        // Удобные шорткаты для научных расчётов
        static void logStep(int step, double t, double l2_error, int gmres_iters = -1);

        static void logMesh(int num_elements, int order);

        static void logConvergence(int iters);
    };

} // namespace dG_FEM