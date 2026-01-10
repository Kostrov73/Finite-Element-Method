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
    vector<vector<LinearBasisFunction>> linear_functions;
    vector<double> coefficients;

public:
    void add_basis_function(const vector<LinearBasisFunction> &basis_func, double coeff)
    {
        linear_functions.push_back(basis_func);
        coefficients.push_back(coeff);
    }
    double value(int i, vector<double> point) const
    {
        if (i < 0 || i >= linear_functions.size())

            throw out_of_range("Basis function index out of range");

        const auto &basis = linear_functions[i];
        if (point.size() != basis.size()) // ← КРИТИЧЕСКАЯ ПРОВЕРКА
            throw invalid_argument(
                "Point dimension (" + to_string(point.size()) +
                ") != basis dimension (" + to_string(basis.size()) + ")");

        double res = 1.0;
        for (int j = 0; j < linear_functions[0].size(); j++)
            res *= linear_functions[i][j].at(point[j]);
        return res;
    }

    double value_with_coef(vector<double> point) const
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

    vector<double> grad(int i, vector<double> point) const
    {
        vector<double> res;
        double prod;
        for (int j = 0; j < linear_functions[0].size(); j++)
        {
            prod = coefficients[i];
            prod *= linear_functions[i][j].derivative(point[j]);
            for (int k = 0; k < linear_functions[0].size(); k++)
            {
                if (j != k)
                    prod *= linear_functions[i][k].at(point[k]);
            }
            res.push_back(prod);
        }
        return res;
    }

    void set_global_numbers(vector<int> nodes)
    {
        for (int i = 0; i < linear_functions.size(); i++)
        {
            linear_functions[i][0].set_global(nodes[i]);
            // linear_functions[i][1].set_global(nodes[i]);
            // linear_functions[i][2].set_global(nodes[i]);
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

        // Создаем 8 трехмерных базисных функций
        add_basis_function({phi0, phi0, phi0}, 1);
        add_basis_function({phi1, phi0, phi0}, 1);
        add_basis_function({phi0, phi1, phi0}, 1);
        add_basis_function({phi1, phi1, phi0}, 1);
        add_basis_function({phi0, phi0, phi1}, 1);
        add_basis_function({phi1, phi0, phi1}, 1);
        add_basis_function({phi0, phi1, phi1}, 1);
        add_basis_function({phi1, phi1, phi1}, 1);
    }
};

class FiniteBoundFunctions : public FiniteFunctions
{
public:
    FiniteBoundFunctions()
    {
        // Определяем одномерные базисные функции
        LinearBasisFunction phi0(-1, 1, -1); // 1-xi
        LinearBasisFunction phi1(1, 0, -1);  // xi

        // Создаем 8 трехмерных базисных функций
        add_basis_function({phi0, phi0}, 1);
        add_basis_function({phi1, phi0}, 1);
        add_basis_function({phi0, phi1}, 1);
        add_basis_function({phi1, phi1}, 1);
    }
};

// int main()
// {
//     FiniteElementFunctions fef;
//     fef.set_global_numbers({0, 1, 3, 4, 9, 10, 12, 13});
//     for (auto i : fef.grad(7, {0.5, 0.3, 0.2}))
//     {
//         cout << i << endl;
//     }
//     return 0;
// }