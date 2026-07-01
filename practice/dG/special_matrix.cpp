#pragma once
#include <iostream>
#include <cmath>
#include <vector>
#include <set>
#include <stdexcept>

#include "grid.cpp"
#include "area_functions.cpp"

using namespace std;

class LocalMatrix : public Matrix
{
    int index;

public:
    // Конструктор для локальной матрицы фиксированного размера
    LocalMatrix(int index) : index(index), Matrix(2, 2) {}
    LocalMatrix() : index(-1), Matrix(2, 2) {}

    // Заполнение матрицы диффузии
    void fillDiffusionVolume(const Grid &grid,
                             double lambda)
    {
        // Получаем элемент по индексу
        const Element &element = grid.elements[index];

        // Численное интегрирование (квадратура Гаусса 2)
        vector<double> gauss_points = {0.211324865405187, 0.7886751345948128}; // точки для [0,1]
        vector<double> weights = {0.5, 0.5};
        int p = element.get_order();

        for (double xi : gauss_points)
        {
            // Точки и веса для численного интегрирования по Гауссу
            // double xi = gauss_points[i];
            double weight = 0.5; // Для другого метода поменять вес

            // Вычисляем градиенты базисных функций
            vector<double> dN_dxi(p + 1);
            for (int ii = 0; ii < p + 1; ii++)
                dN_dxi[ii] = element.grad_of_i_func(ii, xi);

            double detJ = element.computeJacobi(grid.nodes);

            double invJ = 1.0 / detJ;

            // Умножаем на коэффициент и добавляем к data
            double factor = lambda * invJ * weight;
            for (int ii = 0; ii < p + 1; ii++)
                for (int jj = 0; jj < p + 1; jj++)
                    data[ii][jj] += dN_dxi[ii] * dN_dxi[jj] * factor;
        }
    }

    // Заполнение матрицы диффузии для dG
    void fillConvectionVolume(const Grid &grid, const function<double(double)> &v)
    {
        const Element &elem = grid.elements[index];

        auto node_indices = elem.get_node_indeces();
        const auto &nodes = grid.nodes;
        double x0 = nodes[node_indices[0]].get_coordinate();

        double detJ = elem.computeJacobi(grid.nodes);
        vector<double> gauss_points = {0.211324865405187, 0.7886751345948128};
        vector<double> weights = {0.5, 0.5};
        int p = elem.get_order();

        for (int q = 0; q < gauss_points.size(); ++q)
        {
            double xi = gauss_points[q];
            double weight = weights[q];
            double x_phys = x0 + xi * detJ;

            for (int i = 0; i < p + 1; ++i)
            {
                double phi_i = elem.value_of_i_func(i, xi);
                for (int j = 0; j < p + 1; ++j)
                {
                    double dphi_j = elem.grad_of_i_func(j, xi) / detJ; // физическая производная
                    data[i][j] += v(x_phys) * dphi_j * phi_i * detJ * weight;
                }
            }
        }
    }

    void fillMassMatrix(const Grid &grid,
                        double sigma)
    {
        // Получаем элемент по индексу
        const Element &element = grid.elements[index];

        // Численное интегрирование (квадратура Гаусса 2)
        vector<double> gauss_points = {0.211324865405187, 0.7886751345948128}; // точки для [0,1]
        vector<double> weights = {0.5, 0.5};
        int p = element.get_order();

        for (double xi : gauss_points)
        {
            // Точки и веса для численного интегрирования по Гауссу
            // double xi = gauss_points[i];
            double weight = 0.5; // Для другого метода поменять вес

            vector<double> N(p + 1);
            for (int ii = 0; ii < p + 1; ii++)
                N[ii] = element.value_of_i_func(ii, xi);

            double detJ = element.computeJacobi(grid.nodes);

            double factor = sigma * detJ * weight;
            for (int ii = 0; ii < p + 1; ii++)
                for (int jj = 0; jj < p + 1; jj++)
                    data[ii][jj] += N[ii] * N[jj] * factor;
        }
    }
};

class GlobalMatrix : public SparseMatrix
{
public:
    GlobalMatrix(const Grid &grid)
    {
        n = grid.nodes.size();
        build_matrix_portrait(grid);
    }

    GlobalMatrix(const SparseMatrix &other) : SparseMatrix(other) {}

    GlobalMatrix(int size)
    {
        n = size;
        row_ptr.resize(n + 1, 0);
    }

    GlobalMatrix &operator=(const GlobalMatrix &other)
    {
        if (this != &other)
        {
            // Call parent class assignment operator
            SparseMatrix::operator=(other);
        }
        return *this;
    }

    GlobalMatrix &operator=(const SparseMatrix &other)
    {
        if (static_cast<SparseMatrix *>(this) != &other)
        {
            SparseMatrix::operator=(other);
        }
        return *this;
    }

    // Addition assignment operator for GlobalMatrix
    GlobalMatrix &operator+=(const GlobalMatrix &other)
    {
        if (n != other.n)
            throw invalid_argument("Matrix dimensions do not match for addition assignment");

        // Call parent class addition operator and assign result
        SparseMatrix result_sparse = static_cast<const SparseMatrix &>(*this) +
                                     static_cast<const SparseMatrix &>(other);

        // Assign the result back to this object
        static_cast<SparseMatrix &>(*this) = result_sparse;

        return *this;
    }

    // Subtraction assignment operator for GlobalMatrix
    GlobalMatrix &operator-=(const GlobalMatrix &other)
    {
        if (n != other.n)
            throw invalid_argument("Matrix dimensions do not match for subtraction assignment");

        // Call parent class subtraction operator and assign result
        SparseMatrix result_sparse = static_cast<const SparseMatrix &>(*this) -
                                     static_cast<const SparseMatrix &>(other);

        // Assign the result back to this object
        static_cast<SparseMatrix &>(*this) = result_sparse;

        return *this;
    }

    int get_n() const { return n; }

    void build_matrix_portrait(const Grid &grid)
    {
        // Временная структура для хранения связей
        vector<set<int>> connections(n);

        // Для каждого элемента добавляем связи между его узлами
        for (Element element : grid.elements)
        {
            auto nodes = element.get_node_indeces();
            for (int i = 0; i < 2; i++)
            {
                for (int j = 0; j < 2; j++)
                {
                    connections[nodes[i]].insert(nodes[j]);
                }
            }
        }

        // Преобразуем в CSR структуру
        row_ptr.resize(n + 1);
        row_ptr[0] = 0;
        for (int i = 0; i < n; ++i)
        {
            row_ptr[i + 1] = row_ptr[i] + connections[i].size();
        }

        col_indices.resize(row_ptr[n]);
        values.resize(row_ptr[n], 0.0);

        // Заполняем col_indices
        int idx = 0;
        for (int i = 0; i < n; ++i)
        {
            for (int col : connections[i])
                col_indices[idx++] = col;
        }
    }
    void add_block(const Matrix &block,
                   const std::vector<int> &row_indices,
                   const std::vector<int> &col_indices,
                   double scalar = 1.0)
    {
        int nr = block.rows();
        int nc = block.cols();
        if (row_indices.size() < nr || col_indices.size() < nc)
            throw std::invalid_argument("Index vectors too small");
        for (int i = 0; i < nr; ++i)
        {
            int row = row_indices[i];
            for (int j = 0; j < nc; ++j)
            {
                int col = col_indices[j];
                double val = block[i][j] * scalar;
                // Поиск позиции
                bool found = false;
                for (int k = row_ptr[row]; k < row_ptr[row + 1]; ++k)
                {
                    if (col_indices[k] == col)
                    {
                        values[k] += val;
                        found = true;
                        break;
                    }
                }
                if (!found)
                {
                    // Для отладки можно выбросить исключение
                    throw std::runtime_error("Sparse matrix entry not found");
                }
            }
        }
    }

    // Метод для добавления локальной матрицы в глобальную
    void add_local_matrix(const LocalMatrix &local_mat, const vector<int> &global_indices, double scalar = 1.0)
    {
        int n = local_mat.rows();
        for (int i = 0; i < n; ++i)
        {
            int row = global_indices[i];
            for (int j = 0; j < n; ++j)
            {
                int col = global_indices[j];
                double value = local_mat[i][j] * scalar;

                // Находим позицию в глобальной матрице
                for (int k = row_ptr[row]; k < row_ptr[row + 1]; ++k)
                    if (col_indices[k] == col)
                    {
                        values[k] += value;
                        break;
                    }
            }
        }
    }

    void assembleGlobalStiffness(const Grid &grid, double t, double scalar = 1.0)
    {
        Element element;
        double lambda_value;
        for (int i = 0; i < grid.get_num_elements(); i++)
        {
            element = grid.elements[i];
            lambda_value = lambda(element.get_area(), t);

            if (lambda_value == 0.0)
                continue;

            LocalMatrix lm(i);
            int nbf = element.get_order() + 1;
            lm.resize(nbf, nbf);
            lm.zero();

            lm.fillDiffusionVolume(grid, lambda_value);
            lm.fillConvectionVolume(grid, v);

            this->add_local_matrix(lm, element.get_global_dof(), scalar);
        }
        for (int i = 0; i < grid.elements.size() - 1; ++i)
        {
            const Element &L = grid.elements[i];
            const Element &R = grid.elements[i + 1];

            auto node_indices = L.get_node_indeces();
            double x_face = grid.nodes[node_indices[1]].get_coordinate();

            double v_face = v(x_face);
            if (std::abs(v_face) < 1e-15)
                continue;

            int pL = L.get_order(), pR = R.get_order();
            // Создаём матрицы блоков (заполняем значениями на грани)

            if (v_face > 0)
            {
                Matrix block_LL(pL + 1, pL + 1), block_RL(pR + 1, pL + 1);
                for (int i = 0; i <= pL; ++i)
                {
                    double phi_iL = L.value_of_i_func(i, 1.0);
                    for (int j = 0; j <= pL; ++j)
                    {
                        double phi_jL = L.value_of_i_func(j, 1.0);
                        block_LL[i][j] = phi_jL * phi_iL;
                    }
                    for (int j = 0; j <= pR; ++j)
                    {
                        double phi_jL = L.value_of_i_func(j, 1.0); // обратите внимание: j-я функция L
                        double phi_iR = R.value_of_i_func(i, 0.0);
                        block_RL[i][j] = phi_jL * phi_iR;
                    }
                }
                add_block(block_LL, L.get_global_dof(), L.get_global_dof(), -v_face);
                add_block(block_RL, R.get_global_dof(), L.get_global_dof(), +v_face);
            }
            else
            {
                // v_face < 0
                // блок R-R
                Matrix block_RR(pR + 1, pR + 1);
                for (int i = 0; i <= pR; ++i)
                {
                    double phi_iR = R.value_of_i_func(i, 0.0);
                    for (int j = 0; j <= pR; ++j)
                    {
                        double phi_jR = R.value_of_i_func(j, 0.0);
                        block_RR[i][j] = phi_jR * phi_iR;
                    }
                }
                // блок L-R
                Matrix block_LR(pL + 1, pR + 1);
                for (int i = 0; i <= pL; ++i)
                {
                    double phi_iL = L.value_of_i_func(i, 1.0);
                    for (int j = 0; j <= pR; ++j)
                    {
                        double phi_jR = R.value_of_i_func(j, 0.0);
                        block_LR[i][j] = phi_jR * phi_iL;
                    }
                }
                add_block(block_RR, R.get_global_dof(), R.get_global_dof(), +v_face);
                add_block(block_LR, L.get_global_dof(), R.get_global_dof(), -v_face);
            }
        }
    }

    void assembleGlobalMass(const Grid &grid, double t, double scalar = 1.0)
    {
        Element element;
        double sigma_value;
        for (int i = 0; i < grid.get_num_elements(); i++)
        {
            element = grid.elements[i];
            sigma_value = sigma(element.get_area(), t);
            if (sigma_value == 0.0)
                continue;

            LocalMatrix lm(i);
            lm.fillMassMatrix(grid, sigma_value);
            this->add_local_matrix(lm, element.get_node_indeces(), scalar);
        }
    }
};