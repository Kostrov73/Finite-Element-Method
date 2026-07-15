#pragma once
#include <iostream>
#include <cmath>
#include <vector>
#include <set>

#include "grid.hpp"
#include "area_functions.hpp"

#define SIPG_PENALTY 2.0
namespace dG_FEM
{

    class LocalMatrix : public Matrix
    {
        int index;

    public:
        // Конструктор для локальной матрицы фиксированного размера
        LocalMatrix(int index, int p);

        // Заполнение матрицы диффузии
        void fillDiffusionVolume(const dG_FEM::Grid &grid, double t);

        // Заполнение матрицы конвекции для dG
        void fillConvectionVolume(const dG_FEM::Grid &grid, const std::function<double(double)> &drift);

        void fillMassMatrix(const dG_FEM::Grid &grid);

        void fillPureMassMatrix(const dG_FEM::Grid &grid);
    };

    class GlobalMatrix : public SparseMatrix
    {
    public:
        GlobalMatrix(const dG_FEM::Grid &grid);

        GlobalMatrix(const SparseMatrix &other);

        GlobalMatrix(int size);

        GlobalMatrix &operator=(const GlobalMatrix &other);

        GlobalMatrix &operator=(const SparseMatrix &other);

        // Addition assignment operator for GlobalMatrix
        GlobalMatrix &operator+=(const GlobalMatrix &other);

        // Subtraction assignment operator for GlobalMatrix
        GlobalMatrix &operator-=(const GlobalMatrix &other);

        int get_n() const;

        void build_matrix_portrait(const dG_FEM::Grid &grid);

        void add_block(const Matrix &block,
                       const std::vector<int> &row_dofs,
                       const std::vector<int> &col_dofs,
                       double scalar = 1.0);

        // Метод для добавления локальной матрицы в глобальную
        void add_local_matrix(const LocalMatrix &local_mat, const std::vector<int> &global_indices, double scalar = 1.0);

        // Матрица конвекции (первая производная) + upwind потоки
        void assembleConvectionMatrix(const dG_FEM::Grid &grid, double t, double scalar = 1.0);

        // Матрица жёсткости (вторая производная) + SIPG
        void assembleDeffusionMatrix(const dG_FEM::Grid &grid, double t, double scalar = 1.0);

        void assembleReactionMass(const dG_FEM::Grid &grid, double t, double scalar = 1.0);

        void assemblePureMass(const dG_FEM::Grid &grid, double t, double scalar = 1.0);
    };

} // namespace dG_FEM