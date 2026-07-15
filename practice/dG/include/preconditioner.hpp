#pragma once
#include <iostream>
#include <vector>
#include <unordered_map>
#include <cmath>
#include <stdexcept>

#include "special_matrix.hpp"

namespace dG_FEM
{
    class ILU0Preconditioner
    {
    public:
        // Конструктор принимает любую матрицу, наследующую SparseMatrix
        ILU0Preconditioner(const SparseMatrix &A);

        // Решение системы M * z = r, где M = L * U
        void solve(const std::vector<double> &r, std::vector<double> &z) const;

    private:
        int n;
        const std::vector<int> &row_ptr;
        const std::vector<int> &col_ind;
        const std::vector<double> &orig_values;
        std::vector<double> L_val;                         // значения L (строго нижний треугольник)
        std::vector<double> U_val;                         // значения U (верхний треугольник с диагональю)
        std::vector<std::unordered_map<int, int>> pos_map; // быстрый доступ по (строка, столбец)

        void buildPositionMap();

        void decompose();
    };
} // namespace dG_FEM