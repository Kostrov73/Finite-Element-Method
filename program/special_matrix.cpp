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
    LocalMatrix(int index) : index(index), Matrix(8, 8) {}
    LocalMatrix() : index(-1), Matrix(8, 8) {}

    // Заполнение матрицы жёсткости для четырехугольной прямой призмы
    void fillStiffnessMatrix(const Grid &grid,
                             double lambda)
    {
        // Численное интегрирование (квадратура Гаусса 2×2×2)
        vector<double> gauss_points = {0.211324865405187, 0.7886751345948128}; // точки для [0,1]
        vector<double> weights = {0.5, 0.5};

        // Получаем элемент по индексу
        const Element &element = grid.elements[index];
        for (double xi : gauss_points)
        {
            for (double eta : gauss_points)
            {
                for (double zeta : gauss_points)
                {
                    // Точки и веса для численного интегрирования по Гауссу
                    // double xi = gauss_points[i];
                    // double eta = gauss_points[j];
                    // double zeta = gauss_points[k];
                    double weight = 0.125; // Для другого метода поменять вес

                    // Вычисляем градиенты базисных функций
                    Matrix grad_psi_ref(8, 3);
                    for (int ii = 0; ii < 8; ii++)
                        grad_psi_ref[ii] = element.grad_of_i_func(ii, xi, eta, zeta);

                    Matrix J_matrix = element.computeJacobi(grid.nodes, {xi, eta, zeta});

                    // J_matrix.print();

                    double detJ = J_matrix.determinant();

                    Matrix invJ = J_matrix.inverse();

                    Matrix G = invJ * invJ.transpose();

                    // Matrix grad_psi_xyz = grad_psi_ref * invJ.transpose();

                    // Вычисляем матрицу скалярных произведений (8x8)
                    // Matrix dot_products = grad_psi_xyz * grad_psi_xyz.transpose();
                    Matrix dot_products = grad_psi_ref * G * grad_psi_ref.transpose();

                    // Умножаем на коэффициент и добавляем к data
                    double factor = lambda * detJ * weight;
                    for (int ii = 0; ii < 8; ii++)
                        for (int jj = 0; jj < 8; jj++)
                            data[ii][jj] += dot_products[ii][jj] * factor;
                }
            }
        }
    }

    // Заполнение матрицы массы
    void fillMassMatrix(const Grid &grid,
                        double gamma)
    {
        // Аналогично fillStiffnessMatrix, но с ψ_iψ_j вместо ∇ψ_i·∇ψ_j
        const Element &element = grid.elements[index];
        // 3-точечная квадратура для [0,1]
        const vector<double> gauss_points = {
            0.1127016653792583,
            0.5,
            0.8872983346207417};
        const vector<double> w = {
            5.0 / 18.0,
            8.0 / 18.0,
            5.0 / 18.0};

        for (int i = 0; i < 3; i++)
        {
            for (int j = 0; j < 3; j++)
            {
                for (int k = 0; k < 3; k++)
                {
                    // Точки и веса для численного интегрирования по Гауссу
                    double xi = gauss_points[i];
                    double eta = gauss_points[j];
                    double zeta = gauss_points[k];
                    double weight = w[i] * w[j] * w[k];

                    Matrix J_matrix = element.computeJacobi(grid.nodes, {xi, eta, zeta});

                    // J_matrix.print();

                    double detJ = J_matrix.determinant();

                    // Значения базисных функций в точке Гаусса
                    vector<double> psi_values(8);
                    for (int ii = 0; ii < 8; ii++)
                    {
                        psi_values[ii] = element.value_of_i_func(ii, xi, eta, zeta);
                    }

                    for (int ii = 0; ii < 8; ++ii)
                        for (int jj = 0; jj < 8; ++jj)
                            data[ii][jj] += gamma * psi_values[ii] * psi_values[jj] * weight * detJ;
                }
            }
        }
        // print();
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

    GlobalMatrix(const SparseMatrix& other) : SparseMatrix(other) {}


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
            auto nodes = element.get_node_indexes();
            for (int i = 0; i < 8; i++)
            {
                for (int j = 0; j < 8; j++)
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
    // Метод для добавления локальной матрицы в глобальную
    void add_local_matrix(const LocalMatrix &local_mat, const vector<int> &global_indices, double scalar = 1.0)
    {
        for (int i = 0; i < 8; ++i)
        {
            int row = global_indices[i];
            for (int j = 0; j < 8; ++j)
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

    // Для div(grad u)
    void assembleGlobalStiffness(const Grid &grid, double current_time)
    {
        Element element;
        double lambda_value;
        for (int i = 0; i < grid.get_num_elements(); i++)
        {
            element = grid.elements[i];
            lambda_value = lambda(element.get_area(), current_time);
            if (lambda_value == 0.0)
                continue;

            LocalMatrix lm(i);
            lm.fillStiffnessMatrix(grid, lambda_value);
            this->add_local_matrix(lm, element.get_node_indexes());
        }
    }

    // Для проиводной по времени
    void assembleGlobalMass(const Grid &grid, double current_time)
    {
        Element element;
        double sigma_value;
        for (int i = 0; i < grid.get_num_elements(); i++)
        {
            element = grid.elements[i];
            sigma_value = sigma(element.get_area(), current_time);
            if (sigma_value == 0.0)
                continue;

            LocalMatrix lm(i);
            lm.fillMassMatrix(grid, sigma_value);
            this->add_local_matrix(lm, element.get_node_indexes());
        }
    }

    // // Для реактивного члена
    // void assembleGlobalReaction(const Grid &grid, double current_time)
    // {
    //     Element element;
    //     double gamma_value;
    //     for (int i = 0; i < grid.get_num_elements(); i++)
    //     {
    //         element = grid.elements[i];
    //         gamma_value = gamma(element.get_area(), current_time);
    //         if (gamma_value == 0.0)
    //             continue;

    //         LocalMatrix lm(i);
    //         lm.fillMassMatrix(grid, gamma_value);
    //         this->add_local_matrix(lm, element.get_node_indexes());
    //     }
    // }
};