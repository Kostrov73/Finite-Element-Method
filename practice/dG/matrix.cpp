#pragma once
#include <iostream>
#include <cmath>
#include <vector>
#include <set>
#include <fstream>

using namespace std;

class Matrix
{
public:
    vector<vector<double>> data;

    Matrix(int rows, int cols) : data(rows, vector<double>(cols, 0)) {}
    Matrix(const vector<vector<double>> &input) : data(input) {}

    // Операторы доступа
    vector<double> &operator[](int i) { return data[i]; }
    const vector<double> &operator[](int i) const { return data[i]; }

    int rows() const { return data.size(); }
    int cols() const { return data.empty() ? 0 : data[0].size(); }
    bool isSquare() const { return rows() == cols(); }

    // Базовые операции
    Matrix operator+(const Matrix &other) const
    {
        Matrix result(rows(), cols());
        for (int i = 0; i < rows(); i++)
            for (int j = 0; j < cols(); j++)
                result[i][j] = data[i][j] + other[i][j];
        return result;
    }

    Matrix operator-(const Matrix &other) const
    {
        Matrix result(rows(), cols());
        for (int i = 0; i < rows(); i++)
            for (int j = 0; j < cols(); j++)
                result[i][j] = data[i][j] - other[i][j];
        return result;
    }

    Matrix operator*(const Matrix &other) const
    {
        Matrix result(rows(), other.cols());
        for (int i = 0; i < rows(); i++)
            for (int j = 0; j < other.cols(); j++)
                for (int k = 0; k < cols(); k++)
                    result[i][j] += data[i][k] * other[k][j];
        return result;
    }

    Matrix operator*(double scalar) const
    {
        Matrix result(rows(), cols());
        for (int i = 0; i < rows(); i++)
            for (int j = 0; j < cols(); j++)
                result[i][j] = data[i][j] * scalar;
        return result;
    }

    friend Matrix operator*(double scalar, const Matrix &m)
    {
        return m * scalar;
    }

    // Транспонирование
    Matrix transpose() const
    {
        Matrix result(cols(), rows());
        for (int i = 0; i < rows(); i++)
            for (int j = 0; j < cols(); j++)
                result[j][i] = data[i][j];
        return result;
    }

    // Определитель (рекурсивно)
    double determinant() const
    {
        int n = rows();
        if (n == 1)
            return data[0][0];
        if (n == 2)
            return data[0][0] * data[1][1] - data[0][1] * data[1][0];

        double det = 0;
        for (int j = 0; j < n; j++)
        {
            Matrix minor(n - 1, n - 1);
            for (int i = 1; i < n; i++)
            {
                int col = 0;
                for (int k = 0; k < n; k++)
                {
                    if (k != j)
                        minor[i - 1][col++] = data[i][k];
                }
            }
            det += (j % 2 ? -1 : 1) * data[0][j] * minor.determinant();
        }
        return det;
    }

    // Обратная матрица
    Matrix inverse() const
    {
        int n = rows();
        double det = determinant();
        if (abs(det) < 1e-15)
            throw runtime_error("Matrix is singular");

        Matrix inv(n, n);
        for (int i = 0; i < n; i++)
        {
            for (int j = 0; j < n; j++)
            {
                Matrix minor(n - 1, n - 1);
                for (int k = 0; k < n; k++)
                {
                    if (k == i)
                        continue;
                    for (int l = 0; l < n; l++)
                    {
                        if (l == j)
                            continue;
                        minor[k > i ? k - 1 : k][l > j ? l - 1 : l] = data[k][l];
                    }
                }
                inv[j][i] = ((i + j) % 2 ? -1 : 1) * minor.determinant() / det;
            }
        }
        return inv;
    }

    // Вспомогательные методы
    vector<double> getRow(int i) const { return data[i]; }
    vector<double> getCol(int j) const
    {
        vector<double> col(rows());
        for (int i = 0; i < rows(); i++)
            col[i] = data[i][j];
        return col;
    }

    void print() const
    {
        for (const auto &row : data)
        {
            for (double val : row)
                cout << val << " ";
            cout << endl;
        }
    }

    // Добавление вектора к строке матрицы
    Matrix &add_vector_to_row(int row, const vector<double> &vec, double factor = 1.0)
    {
        for (int j = 0; j < cols() && j < vec.size(); j++)
        {
            data[row][j] += vec[j] * factor;
        }
        return *this;
    }

    Matrix &zero()
    {
        for (auto &row : data)
        {
            std::fill(row.begin(), row.end(), 0.0);
        }
        return *this;
    }
    Matrix &resize(int newRows, int newCols)
    {
        // Изменяем количество строк
        data.resize(newRows);
        // Для каждой строки изменяем количество столбцов, новые элементы заполняем 0.0
        for (auto &row : data)
        {
            row.resize(newCols, 0.0);
        }
        return *this;
    }
};

class SparseMatrix
{
protected:
    int n;
    vector<double> values;   // ненулевые значения
    vector<int> col_indices; // индексы столбцов
    vector<int> row_ptr;     // указатели на строки

public:
    // Default constructor
    SparseMatrix() : n(0) {}

    // Constructor with size
    SparseMatrix(int size) : n(size)
    {
        row_ptr.resize(n + 1, 0);
    }

    // Copy constructor
    SparseMatrix(const SparseMatrix &other)
        : n(other.n), values(other.values), col_indices(other.col_indices), row_ptr(other.row_ptr) {}

    SparseMatrix &operator=(const SparseMatrix &other)
    {
        if (this != &other)
        {
            n = other.n;
            values = other.values;
            col_indices = other.col_indices;
            row_ptr = other.row_ptr;
        }
        return *this;
    }

    vector<double> operator*(const vector<double> &x) const
    {
        if (x.size() != n)
            throw out_of_range("Vector size doe's not fit matrix indeces");
        vector<double> result(n, 0.0);

        for (int i = 0; i < n; ++i)
        {
            double sum = 0.0;
            for (int j = row_ptr[i]; j < row_ptr[i + 1]; ++j)
            {
                sum += values[j] * x[col_indices[j]];
            }
            result[i] = sum;
        }
        return result;
    }

    // Умножение матрицы на вектор
    void fast_multiply(const vector<double> &x, vector<double> &result) const
    {
        for (int i = 0; i < n; ++i)
        {
            result[i] = 0.0;
            for (int j = row_ptr[i]; j < row_ptr[i + 1]; ++j)
            {
                result[i] += values[j] * x[col_indices[j]];
            }
        }
    }

    double get(int i, int j) const
    {
        for (int k = row_ptr[i]; k < row_ptr[i + 1]; ++k)
        {
            if (col_indices[k] == j)
            {
                return values[k];
            }
        }
        return 0.0;
    }

    // Метод для вывода матрицы
    void print() const
    {
        cout << "Sparse Matrix " << n << "x" << n << ":" << endl;
        cout << "Values: ";
        for (double val : values)
            cout << val << " ";
        cout << endl;

        cout << "Column indices: ";
        for (int col : col_indices)
            cout << col << " ";
        cout << endl;

        cout << "Row pointers: ";
        for (int ptr : row_ptr)
            cout << ptr << " ";
        cout << endl;
        // ofstream out("out.txt");

        // Вывод в виде плотной матрицы для наглядности
        cout << "Dense representation:" << endl;
        for (int i = 0; i < n; ++i)
        {
            for (int j = 0; j < n; ++j)
            {
                cout << get(i, j) << " ";
            }
            cout << endl;
        }
    }

    void set_to(int i, int j, double value)
    {
        if (i < 0 || i >= n || j < 0 || j >= n)
            throw out_of_range("Matrix indices out of range");

        int pos = row_ptr[i];
        while (pos < row_ptr[i + 1] && col_indices[pos] < j)
            ++pos;
        bool found = (pos < row_ptr[i + 1] && col_indices[pos] == j);

        if (found && value != 0.0)
        {
            values[pos] = value;
        }
        else if (found)
        {
            values.erase(values.begin() + pos);
            col_indices.erase(col_indices.begin() + pos);
            for (int k = i + 1; k <= n; ++k)
                --row_ptr[k];
        }
        else if (value != 0.0)
        {
            values.insert(values.begin() + pos, value);
            col_indices.insert(col_indices.begin() + pos, j);
            for (int k = i + 1; k <= n; ++k)
                ++row_ptr[k];
        }
    }

    void add_to(int i, int j, double value)
    {
        if (i < 0 || i >= n || j < 0 || j >= n)
            throw out_of_range("Matrix indices out of range");

        if (value == 0.0)
            return; // Ничего не делаем, если добавляем ноль

        int pos = row_ptr[i];
        while (pos < row_ptr[i + 1] && col_indices[pos] < j)
            ++pos;

        if (pos < row_ptr[i + 1] && col_indices[pos] == j)
        {
            // Элемент уже существует, добавляем к нему новое значение
            values[pos] += value;
            // Если результат - ноль, можно удалить элемент (по желанию)
            if (values[pos] == 0.0)
            {
                values.erase(values.begin() + pos);
                col_indices.erase(col_indices.begin() + pos);
                for (int k = i + 1; k <= n; ++k)
                    --row_ptr[k];
            }
        }
        else
        {
            // Элемент не существует, вставляем новый
            values.insert(values.begin() + pos, value);
            col_indices.insert(col_indices.begin() + pos, j);
            for (int k = i + 1; k <= n; ++k)
                ++row_ptr[k];
        }
    }

    void zeroRow(int row)
    {
        if (row < 0 || row >= n)
            return;

        int count = row_ptr[row + 1] - row_ptr[row];
        if (count <= 0)
            return;

        values.erase(values.begin() + row_ptr[row], values.begin() + row_ptr[row + 1]);
        col_indices.erase(col_indices.begin() + row_ptr[row], col_indices.begin() + row_ptr[row + 1]);

        for (int i = row + 1; i <= n; ++i)
            row_ptr[i] -= count;
    }

    SparseMatrix operator+(const SparseMatrix &other) const
    {
        if (n != other.n)
            throw invalid_argument("Matrix dimensions do not match for addition");

        SparseMatrix result(*this); // Start with a copy of this matrix

        // Add all elements from the other matrix
        for (int i = 0; i < n; ++i)
        {
            for (int j = other.row_ptr[i]; j < other.row_ptr[i + 1]; ++j)
            {
                int col = other.col_indices[j];
                result.add_to(i, col, other.values[j]);
            }
        }

        return result;
    }

    // Subtraction operator for SparseMatrix
    SparseMatrix operator-(const SparseMatrix &other) const
    {
        if (n != other.n)
            throw invalid_argument("Matrix dimensions do not match for subtraction");

        SparseMatrix result(*this); // Start with a copy of this matrix

        // Subtract all elements from the other matrix
        for (int i = 0; i < n; ++i)
        {
            for (int j = other.row_ptr[i]; j < other.row_ptr[i + 1]; ++j)
            {
                int col = other.col_indices[j];
                result.add_to(i, col, -other.values[j]); // Subtract by adding negative value
            }
        }

        return result;
    }

    // Scalar multiplication
    SparseMatrix operator*(double scalar) const
    {
        SparseMatrix result(*this); // Start with a copy of this matrix

        // Multiply all values by the scalar
        for (size_t i = 0; i < result.values.size(); ++i)
        {
            result.values[i] *= scalar;
        }

        return result;
    }

    // Friend function for scalar multiplication (scalar * matrix)
    friend SparseMatrix operator*(double scalar, const SparseMatrix &matrix)
    {
        return matrix * scalar;
    }

    // Доступ к данным в формате CSR
    const vector<double> &getValues() const { return values; }
    const vector<int> &getRowPtr() const { return row_ptr; }
    const vector<int> &getColInd() const { return col_indices; }
};