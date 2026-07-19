#include "logger.hpp"

namespace dG_FEM
{
    void Logger::init(const std::string &log_file,
                      spdlog::level::level_enum level,
                      bool enable_console)
    {
        std::vector<spdlog::sink_ptr> sinks;

        if (enable_console)
        {
            auto console_sink = std::make_shared<spdlog::sinks::stdout_color_sink_mt>();
            sinks.push_back(console_sink);
        }
        auto file_sink = std::make_shared<spdlog::sinks::basic_file_sink_mt>(log_file, true);
        sinks.push_back(file_sink);
        
        auto logger = std::make_shared<spdlog::logger>("dG_FEM", sinks.begin(), sinks.end());

        spdlog::set_default_logger(logger);
        spdlog::set_level(level);
        spdlog::set_pattern("[%Y-%m-%d %H:%M:%S.%e] [%^%l%$] %v");
        spdlog::flush_on(spdlog::level::warn);
    }

    void Logger::setLevel(spdlog::level::level_enum level)
    {
        spdlog::set_level(level);
    }

    // Удобные шорткаты для научных расчётов
    void Logger::logStep(int step, double t, double l2_error, int gmres_iters)
    {
        if (gmres_iters >= 0)
        {
            spdlog::info("Step {:3d} | t = {:.4f} | L2 = {:.4e} | GMRES iters = {:3d}",
                         step, t, l2_error, gmres_iters);
        }
        else
        {
            spdlog::info("Step {:3d} | t = {:.4f} | L2 = {:.4e}",
                         step, t, l2_error);
        }
    }

    void Logger::logMesh(int num_elements, int order)
    {
        spdlog::info("Mesh: {} elements, Order P{}", num_elements, order);
    }

    void Logger::logConvergence(int iters)
    {
        spdlog::debug("GMRES converged in {} iterations",
                      iters);
    }

} // namespace dG_FEM