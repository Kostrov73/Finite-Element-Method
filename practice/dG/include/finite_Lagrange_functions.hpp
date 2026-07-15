#pragma once
#include <iostream>
#include <string>
#include <vector>
#include <memory>

namespace dG_FEM
{
    class LagrangeBasis
    {
        int p_;
        int local_index_;
        int global_index_;

    public:
        LagrangeBasis(int p, int local_index);

        double value(double x) const;

        double derivative(double x) const;

        void set_global_index(int gi);
        int global_index() const;
        int local_index() const;
        int order() const;
    };

    class FiniteElementSpace
    {
    protected:
        std::vector<std::shared_ptr<LagrangeBasis>> functions; // общие для всех функций одного типа
        std::vector<double> coefficients;                      // коэффициенты при каждой функции
        int p;                                                 // порядок (общий для всех функций в этом наборе)

    public:
        explicit FiniteElementSpace(int p);

        // Добавить базисную функцию (обычно вызывается в конструкторе наследника)
        void add_basis_function(std::shared_ptr<dG_FEM::LagrangeBasis> func, double coeff);

        // Значение i-й функции в точке
        double value(int i, double x) const;

        // Производная i-й функции в точке
        double derivative(int i, double x) const;

        // Комбинированное значение (сумма coeff_i * value_i)
        double evaluate(double x) const;

        // Установить коэффициенты (для изменения аппроксимации)
        void set_coefficients(const std::vector<double> &coeffs);

        void set_global_indeces(const std::vector<int> &indexes);

        int num_functions() const;

        std::vector<int> get_global_indeces();

        // Получить порядок
        int order() const;
    };

    class LagrangeElementFunctions : public FiniteElementSpace
    {
    public:
        explicit LagrangeElementFunctions(int p);
    };
} // namespace dG_FEM