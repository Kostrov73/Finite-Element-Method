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
            // Точки и веса для численного интегрирования по Гауссу
            // double xi = gauss_points[i];
            double weight = 0.5; // Для другого метода поменять вес

            // Вычисляем градиенты базисных функций
            vector<double> dN_dxi(2);
            for (int ii = 0; ii < 2; ii++)
                dN_dxi[ii] = element.grad_of_i_func(ii, xi);

            double detJ = element.computeJacobi(grid.nodes);

            double invJ = 1.0 / detJ;

            // Умножаем на коэффициент и добавляем к data
            double factor = lambda * invJ * weight;
            for (int ii = 0; ii < 2; ii++)
                for (int jj = 0; jj < 2; jj++)
                    data[ii][jj] += dN_dxi[ii] * dN_dxi[jj] * factor;
        }
    }
    void fillMassMatrix(const Grid &grid,
                        double sigma)
    {
        // Численное интегрирование (квадратура Гаусса 2)
        vector<double> gauss_points = {0.211324865405187, 0.7886751345948128}; // точки для [0,1]
        vector<double> weights = {0.5, 0.5};

        // Получаем элемент по индексу
        const Element &element = grid.elements[index];
        for (double xi : gauss_points)
        {
            // Точки и веса для численного интегрирования по Гауссу
            // double xi = gauss_points[i];
            double weight = 0.5; // Для другого метода поменять вес

            // Вычисляем градиенты базисных функций
            vector<double> N(2);
            for (int ii = 0; ii < 2; ii++)
                N[ii] = element.value_of_i_func(ii, xi); // например, (1-ξ) и ξ

            double detJ = element.computeJacobi(grid.nodes);

            double factor = sigma * detJ * weight; // ρ – плотность или коэффициент при ∂u/∂t
            for (int ii = 0; ii < 2; ii++)
                for (int jj = 0; jj < 2; jj++)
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

    // Scalar multiplication
    GlobalMatrix operator*(double scalar) const
    {
        GlobalMatrix result(*this);
        SparseMatrix scaled = static_cast<const SparseMatrix &>(*this) * scalar;
        static_cast<SparseMatrix &>(result) = scaled;
        return result;
    }

    friend GlobalMatrix operator*(double scalar, const GlobalMatrix &matrix)
    {
        return matrix * scalar;
    }

    // Matrix-vector multiplication
    vector<double> operator*(const vector<double> &x) const
    {
        return static_cast<const SparseMatrix &>(*this) * x;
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
    // Метод для добавления локальной матрицы в глобальную
    void add_local_matrix(const LocalMatrix &local_mat, const vector<int> &global_indices, double scalar = 1.0)
    {
        for (int i = 0; i < 2; ++i)
        {
            int row = global_indices[i];
            for (int j = 0; j < 2; ++j)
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
            lm.fillStiffnessMatrix(grid, lambda_value);
            this->add_local_matrix(lm, element.get_node_indexes(), scalar);
        }
    }

    void assembleGlobalMass(const Grid &grid, double t, double (*variable)(int, double), double scalar = 1.0)
    {
        Element element;
        double variable_value;
        for (int i = 0; i < grid.get_num_elements(); i++)
        {
            element = grid.elements[i];
            variable_value = variable(element.get_area(), t);
            if (variable_value == 0.0)
                continue;

            LocalMatrix lm(i);
            lm.fillMassMatrix(grid, variable_value);
            this->add_local_matrix(lm, element.get_node_indexes(), scalar);
        }
    }
};