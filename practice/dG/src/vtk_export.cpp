#include "time_series.hpp"
#include "grid.hpp"
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <spdlog/spdlog.h>

namespace dG_FEM
{

    // Экспорт одного временного слоя в VTK-файл
    void TimeSeries::exportSolutionToVTK(const Grid &grid, int i, const std::string &filename) const
    {
        // Проверка границ
        if (i < 0 || i >= static_cast<int>(times.size()))
        {
            throw std::out_of_range("Time step index " + std::to_string(i) +
                                    " is out of range [0, " + std::to_string(times.size() - 1) + "]");
        }

        std::ofstream out(filename);
        if (!out.is_open())
        {
            throw std::runtime_error("Cannot create VTK file: " + filename);
        }

        double t = times[i];
        const std::vector<double> &solution = solutions[i];

        int num_nodes = grid.nodes.size();
        int num_cells = grid.elements.size();

        // 1. ЗАГОЛОВОК VTK
        out << "# vtk DataFile Version 3.0\n";
        out << "DG FEM Solution at t = " << std::fixed << std::setprecision(4) << t << "\n";
        out << "ASCII\n";
        out << "DATASET POLYDATA\n";

        // 2. ТОЧКИ (узлы сетки). VTK всегда требует 3 координаты (x, y, z).
        out << "POINTS " << num_nodes << " double\n";
        for (const auto &node : grid.nodes)
        {
            out << std::fixed << std::setprecision(6)
                << node.get_coordinate() << " 0.0 0.0\n";
        }

        // 3. ЛИНИИ (элементы). Формат: [кол-во точек] [индекс1] [индекс2]
        out << "LINES " << num_cells << " " << (num_cells * 3) << "\n";
        for (const auto &elem : grid.elements)
        {
            auto node_indices = elem.get_node_indices();
            out << "2 " << node_indices.front() << " " << node_indices.back() << "\n";
        }

        // 4. ДАННЫЕ ЭЛЕМЕНТОВ (CELL_DATA).
        // Для DG-метода безопасно писать значение в центре элемента,
        // чтобы избежать неоднозначности на разрывах границ.
        out << "CELL_DATA " << num_cells << "\n";
        out << "SCALARS u_solution double 1\n";
        out << "LOOKUP_TABLE default\n";

        for (const auto &elem : grid.elements)
        {
            int p = elem.get_order();
            auto dof = elem.get_global_dof();

            // Вычисляем значение полинома в центре элемента (xi = 0.5)
            double u_center = 0.0;
            for (int k = 0; k <= p; ++k) // ← k, а не i (чтобы не затенять параметр)
            {
                u_center += solution[dof[k]] * elem.value_of_i_func(k, 0.5);
            }

            out << std::scientific << std::setprecision(6) << u_center << "\n";
        }

        out.close();
    }

    // Экспорт всех временных слоев в набор VTK-файлов
    void TimeSeries::exportAllToVTK(const Grid &grid, const std::string &base_filename) const
    {
        if (solutions.empty())
        {
            spdlog::warn("No solutions to export. Call solve() first.");
            return;
        }

        spdlog::info("Exporting {} time steps to VTK files (base: '{}')...",
                     solutions.size(), base_filename);

        // Определяем ширину номера шага для красивого именования файлов
        // Например, при 100 шагах: solution_t000.vtk, solution_t099.vtk
        int num_digits = 0;
        {
            int tmp = static_cast<int>(solutions.size() - 1);
            do
            {
                ++num_digits;
                tmp /= 10;
            } while (tmp > 0);
        }
        // Минимум 3 цифры для единообразия
        if (num_digits < 3)
            num_digits = 3;

        for (size_t step = 0; step < solutions.size(); ++step)
        {
            // Формируем имя файла: base_filename_t000.vtk, base_filename_t001.vtk, ...
            std::ostringstream oss;
            oss << base_filename
                << "_t" << std::setfill('0') << std::setw(num_digits) << step
                << ".vtk";

            std::string filename = oss.str();

            // Экспортируем текущий слой
            exportSolutionToVTK(grid, static_cast<int>(step), filename);

            // Логируем прогресс (каждый 10-й шаг или последний)
            if (step % 10 == 0 || step == solutions.size() - 1)
            {
                spdlog::debug("  [{}/{}] t = {:.4f} -> {}",
                              step + 1, solutions.size(), times[step], filename);
            }
        }

        spdlog::info("VTK export completed. Open the files in ParaView as a sequence.");
        spdlog::info("Tip: In ParaView, open '{}_t000.vtk' and check 'File Series' option.",
                     base_filename);
    }

} // namespace dG_FEM