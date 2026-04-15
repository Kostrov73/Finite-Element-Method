#pragma once
#include <iostream>
#include <string>
#include <vector>

using namespace std;

class LinearBasisFunction
{
    // ax+b=0
    signed int a : 2;
    signed int b : 2;
    int global_number;

    void set_a_b(int a_, int b_)
    {
        if (a_ < 2 && a_ > -2)
            a = a_;
        if (b_ < 2 && b_ > -2)
            b = b_;
    }

public:
    LinearBasisFunction(int a, int b, int global_number)
        : global_number(global_number)
    {
        set_a_b(a, b);
    }

    double at(double x) const { return a * x + b; }
    void set_global(int i) { global_number = i; }
    int get_global() const { return global_number; }
    double derivative(double x) const { return a; }
};

class FiniteFunctions
{
    vector<LinearBasisFunction> linear_functions;
    vector<double> coefficients;

public:
    void add_basis_function(const LinearBasisFunction &basis_func, double coeff)
    {
        linear_functions.push_back(basis_func);
        coefficients.push_back(coeff);
    }

    double value(int i, double point) const
    {
        if (i < 0 || i >= linear_functions.size())

            throw out_of_range("Basis function index out of range");

        const auto &basis = linear_functions[i];

        double res = 1.0;
        res *= linear_functions[i].at(point);
        return res;
    }

    double value_with_coef(double point) const
    {
        double result = 0.0;
        for (size_t i = 0; i < linear_functions.size(); i++)
            result += coefficients[i] * value(i, point);
        return result;
    }

    // Установка коэффициентов
    void set_coefficients(const vector<double> &coeffs)
    {
        if (coeffs.size() != coefficients.size())
            throw invalid_argument("Number of coefficients must match number of basis functions");

        coefficients = coeffs;
    }

    // grad by local number
    double grad(int i, double point) const
    {
        double prod;
        prod = coefficients[i];
        prod *= linear_functions[i].derivative(point);

        return prod;
    }

    void set_global_numbers(vector<int> nodes)
    {
        for (int i = 0; i < linear_functions.size(); i++)
        {
            linear_functions[i].set_global(nodes[i]);
        }
    }
};

class FiniteElementFunctions : public FiniteFunctions
{
public:
    FiniteElementFunctions()
    {
        // Определяем одномерные базисные функции
        LinearBasisFunction phi0(-1, 1, -1); // 1-xi
        LinearBasisFunction phi1(1, 0, -1);  // xi

        // Создаем 2 одномерные базисные функций
        add_basis_function(phi1, 1);
        add_basis_function(phi0, 1);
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
//     FiniteElementFunctions fef;
//     fef.set_global_numbers({4, 7});
//     cout << fef.grad(0, 0.5) << endl;
//     return 0;
// }