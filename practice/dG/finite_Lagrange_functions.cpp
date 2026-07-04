#pragma once
#include <iostream>
#include <string>
#include <vector>
#include <memory>

using namespace std;

class LagrangeBasis
{
    int p_;
    int local_index_;
    int global_index_;

public:
    LagrangeBasis(int p, int local_index) : p_(p), local_index_(local_index), global_index_(-1)
    {
        if (p < 0 || local_index < 0 || local_index > p)
            throw std::invalid_argument("Invalid p or local_index");
    }

    double value(double x) const
    {
        double xi = static_cast<double>(local_index_) / p_;
        double result = 1.0;
        for (int j = 0; j <= p_; ++j)
        {
            if (j == local_index_)
                continue;
            double xj = static_cast<double>(j) / p_;
            result *= (x - xj) / (xi - xj);
        }
        return result;
    }

    double derivative(double x) const
    {
        // Правильная формула для производной полинома Лагранжа:
        // L_i'(x) = sum_{j != i} [ 1/(x_i - x_j) * prod_{k != i, k != j} (x - x_k)/(x_i - x_k) ]

        double xi = static_cast<double>(local_index_) / p_;
        double result = 0.0;

        for (int j = 0; j <= p_; ++j)
        {
            if (j == local_index_)
                continue;

            double xj = static_cast<double>(j) / p_;
            double term = 1.0 / (xi - xj);

            // Вычисляем произведение prod_{k != i, k != j} (x - x_k)/(x_i - x_k)
            for (int k = 0; k <= p_; ++k)
            {
                if (k == local_index_ || k == j)
                    continue;
                double xk = static_cast<double>(k) / p_;
                term *= (x - xk) / (xi - xk);
            }

            result += term;
        }

        return result;
    }

    void set_global_index(int gi) { global_index_ = gi; }
    int global_index() const { return global_index_; }
    int local_index() const { return local_index_; }
    int order() const { return p_; }
};

class FiniteElementSpace
{
protected:
    std::vector<std::shared_ptr<LagrangeBasis>> functions; // общие для всех функций одного типа
    std::vector<double> coefficients;                      // коэффициенты при каждой функции
    int p;                                                 // порядок (общий для всех функций в этом наборе)

public:
    explicit FiniteElementSpace(int p) : p(p) {}

    // Добавить базисную функцию (обычно вызывается в конструкторе наследника)
    void add_basis_function(std::shared_ptr<LagrangeBasis> func, double coeff = 1.0)
    {
        functions.push_back(func);
        coefficients.push_back(coeff);
    }

    // Значение i-й функции в точке
    double value(int i, double x) const
    {
        if (i < 0 || i >= static_cast<int>(functions.size()))
            throw std::out_of_range("Index out of range");
        return functions[i]->value(x);
    }

    // Производная i-й функции в точке
    double derivative(int i, double x) const
    {
        if (i < 0 || i >= static_cast<int>(functions.size()))
            throw std::out_of_range("Index out of range");
        return functions[i]->derivative(x);
    }

    // Комбинированное значение (сумма coeff_i * value_i)
    double evaluate(double x) const
    {
        double result = 0.0;
        for (size_t i = 0; i < functions.size(); ++i)
        {
            result += coefficients[i] * functions[i]->value(x);
        }
        return result;
    }

    // Установить коэффициенты (для изменения аппроксимации)
    void set_coefficients(const std::vector<double> &coeffs)
    {
        if (coeffs.size() != coefficients.size())
            throw std::invalid_argument("Coefficient count mismatch");
        coefficients = coeffs;
    }

    void set_global_indeces(const std::vector<int> &indexes)
    {
        if (indexes.size() != functions.size())
            throw std::invalid_argument("Size mismatch");
        for (size_t i = 0; i < functions.size(); ++i)
            functions[i]->set_global_index(indexes[i]);
    }

    int num_functions() const { return functions.size(); }

    vector<int> get_global_indeces()
    {
        vector<int> indeces;
        for (int i = 0; i < functions.size(); i++)
        {
            indeces.push_back(functions[i]->global_index());
        }
        return indeces;
    }

    // Получить порядок
    int order() const { return p; }
};

class LagrangeElementFunctions : public FiniteElementSpace
{
public:
    explicit LagrangeElementFunctions(int p) : FiniteElementSpace(p)
    {
        for (int i = 0; i <= p; ++i)
        {
            auto basis = std::make_shared<LagrangeBasis>(p, i);
            add_basis_function(basis, 1.0);
        }
    }
};

// class FiniteBoundFunctions : public FiniteFunctions
// {
// public:
//     FiniteBoundFunctions()
//     {
//         // Определяем одномерные базисные функции
//         LinearBasisFunction phi0(-1, 1, -1); // 1-xi
//         LinearBasisFunction phi1(1, 0, -1);  // xi

//         // Создаем 8 трехмерных базисных функций
//         add_basis_function({phi0, phi0}, 1);
//         add_basis_function({phi1, phi0}, 1);
//         add_basis_function({phi0, phi1}, 1);
//         add_basis_function({phi1, phi1}, 1);
//     }
// };

// int main()
// {
//     LagrangeElementFunctions linear(1);
//     LagrangeElementFunctions quadratic(2);
//     LagrangeElementFunctions cubic(3);
//     // cout << linear.value(0, 1/3) << endl;
//     quadratic.set_global_indeces({1, 3, 4});
//     vector<int> indeces = quadratic.get_global_indeces();
//     for (int i = 0; i < quadratic.order() + 1; i++)
//         cout << indeces[i] << endl;
//     // cout << quadratic.value(0, 1/3) << endl;

//     return 0;
// }