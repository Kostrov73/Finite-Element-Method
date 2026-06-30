// #pragma once
#include <iostream>
#include <string>
#include <vector>
#include <memory>

using namespace std;

class LegandreBasis
{
    unsigned int p;    // порядок функции Лагранжа
    int global_number; // глобальный номер фукнции

public:
    LegandreBasis() {}

    LegandreBasis(unsigned int p, int global_number)
        : p(p), global_number(global_number) {}

    virtual ~LegandreBasis() = default;

    explicit LegandreBasis(int p) : p(p)
    {
        if (p < 1)
            throw std::invalid_argument("Order must be at least 1");
    }

    double value(int i, double x) const
    {
        double result = 1.0;
        double xi = (double)i / p;
        for (int j = 0; j <= p; ++j)
        {
            if (j == i)
                continue;
            double xj = (double)j / p;
            result *= (x - xj) / (xi - xj);
        }
        return result;
    }

    double derivative(int i, double x) const
    {
        double Li = value(i, x);
        double sum = 0.0;
        for (int j = 0; j <= p; ++j)
        {
            if (j == i)
                continue;
            double xj = (double)j / p;
            sum += 1.0 / (x - xj);
        }
        return Li * sum;
    }

    int order() const { return p; }
};

class FiniteElementSpace
{
protected:
    std::vector<std::shared_ptr<LegandreBasis>> functions; // общие для всех функций одного типа
    std::vector<double> coefficients;                      // коэффициенты при каждой функции
    int p;                                                 // порядок (общий для всех функций в этом наборе)

public:
    explicit FiniteElementSpace(int p) : p(p) {}

    // Добавить базисную функцию (обычно вызывается в конструкторе наследника)
    void add_basis_function(std::shared_ptr<LegandreBasis> func, double coeff = 1.0)
    {
        functions.push_back(func);
        coefficients.push_back(coeff);
    }

    // Значение i-й функции в точке
    double value(int i, double x) const
    {
        if (i < 0 || i >= static_cast<int>(functions.size()))
            throw std::out_of_range("Index out of range");
        return functions[i]->value(i, x); // i-я функция (индекс совпадает с номером узла)
    }

    // Производная i-й функции в точке
    double derivative(int i, double x) const
    {
        if (i < 0 || i >= static_cast<int>(functions.size()))
            throw std::out_of_range("Index out of range");
        return functions[i]->derivative(i, x);
    }

    // Комбинированное значение (сумма coeff_i * value_i)
    double evaluate(double x) const
    {
        double result = 0.0;
        for (size_t i = 0; i < functions.size(); ++i)
        {
            result += coefficients[i] * functions[i]->value(static_cast<int>(i), x);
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

    // Получить порядок
    int order() const { return p; }
};

class LegandreElement : public FiniteElementSpace
{
public:
    // Конструктор принимает порядок p (>=1)
    explicit LegandreElement(int p) : FiniteElementSpace(p)
    {
        if (p < 1)
            throw std::invalid_argument("Order must be >= 1");
        auto basis = std::make_shared<LegandreBasis>(p);
        // Добавляем (p+1) функций с начальными коэффициентами 1.0
        for (int i = 0; i <= p; ++i)
        {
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

int main()
{
    LegandreElement linear(1);
    LegandreElement quadratic(2);
    LegandreElement cubic(3);
    // cout << linear.value(0, 1/3) << endl;
    // cout << quadratic.value(0, 1/3) << endl;
    cout << cubic.value(3, 0.0) << endl;
    cout << cubic.value(3, 1.0 / 3.0) << endl;
    cout << cubic.value(3, 2.0 / 3.0) << endl;
    cout << cubic.value(3, 1.0) << endl;

    return 0;
}