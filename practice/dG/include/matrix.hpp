#pragma once
#include <iostream>
#include <cmath>
#include <vector>
#include <set>
#include <fstream>

namespace dG_FEM
{

    class Matrix
    {
    public:
        std::vector<std::vector<double>> data;

        Matrix(int rows, int cols);
        Matrix(const std::vector<std::vector<double>> &input);

        // Операторы доступа
        std::vector<double> &operator[](int i);
        const std::vector<double> &operator[](int i) const;

        int rows() const;
        int cols() const;
        bool isSquare() const;

        // Базовые операции
        Matrix operator+(const Matrix &other) const;

        Matrix operator-(const Matrix &other) const;

        Matrix operator*(const Matrix &other) const;

        Matrix operator*(double scalar) const;

        friend Matrix operator*(double scalar, const Matrix &m);

        // Транспонирование
        Matrix transpose() const;

        // Определитель (рекурсивно)
        double determinant() const;

        // Обратная матрица
        Matrix inverse() const;

        // Вспомогательные методы
        std::vector<double> getRow(int i) const;
        std::vector<double> getCol(int j) const;

        void print() const;

        // Добавление вектора к строке матрицы
        Matrix &add_vector_to_row(int row, const std::vector<double> &vec, double factor);

        Matrix &zero();

        Matrix &resize(int newRows, int newCols);
    };

    class SparseMatrix
    {
    protected:
        int n;
        std::vector<double> values;   // ненулевые значения
        std::vector<int> col_indices; // индексы столбцов
        std::vector<int> row_ptr;     // указатели на строки

    public:
        // Default constructor
        SparseMatrix();

        // Constructor with size
        SparseMatrix(int size);

        // Copy constructor
        SparseMatrix(const SparseMatrix &other);

        SparseMatrix &operator=(const SparseMatrix &other);

        std::vector<double> operator*(const std::vector<double> &x) const;

        // Умножение матрицы на вектор
        void fast_multiply(const std::vector<double> &x, std::vector<double> &result) const;

        double get(int i, int j) const;

        // Метод для вывода матрицы
        void print() const;

        void set_to(int i, int j, double value);

        void add_to(int i, int j, double value);

        void zeroRow(int row);

        SparseMatrix operator+(const SparseMatrix &other) const;

        // Subtraction operator for SparseMatrix
        SparseMatrix operator-(const SparseMatrix &other) const;

        // Scalar multiplication
        SparseMatrix operator*(double scalar) const;

        // Friend function for scalar multiplication (scalar * matrix)
        friend SparseMatrix operator*(double scalar, const SparseMatrix &matrix);

        // Доступ к данным в формате CSR
        const std::vector<double> &getValues() const;
        const std::vector<int> &getRowPtr() const;
        const std::vector<int> &getColInd() const;
    };
} // namespace dG_FEM