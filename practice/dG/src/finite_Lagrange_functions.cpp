#include "finite_Lagrange_functions.hpp"

namespace dG_FEM
{
    LagrangeBasis::LagrangeBasis(int p, int local_index) : p_(p), local_index_(local_index), global_index_(-1)
    {
        if (p < 0 || local_index < 0 || local_index > p)
            throw std::invalid_argument("Invalid p or local_index");
    }

    double LagrangeBasis::value(double x) const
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

    double LagrangeBasis::derivative(double x) const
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

    void LagrangeBasis::set_global_index(int gi) { global_index_ = gi; }
    int LagrangeBasis::global_index() const { return global_index_; }
    int LagrangeBasis::local_index() const { return local_index_; }
    int LagrangeBasis::order() const { return p_; }

    FiniteElementSpace::FiniteElementSpace(int p) : p(p) {}

    // Добавить базисную функцию (обычно вызывается в конструкторе наследника)
    void FiniteElementSpace::add_basis_function(std::shared_ptr<dG_FEM::LagrangeBasis> func, double coeff = 1.0)
    {
        functions.push_back(func);
        coefficients.push_back(coeff);
    }

    // Значение i-й функции в точке
    double FiniteElementSpace::value(int i, double x) const
    {
        if (i < 0 || i >= static_cast<int>(functions.size()))
            throw std::out_of_range("Index out of range");
        return functions[i]->value(x);
    }

    // Производная i-й функции в точке
    double FiniteElementSpace::derivative(int i, double x) const
    {
        if (i < 0 || i >= static_cast<int>(functions.size()))
            throw std::out_of_range("Index out of range");
        return functions[i]->derivative(x);
    }

    // Комбинированное значение (сумма coeff_i * value_i)
    double FiniteElementSpace::evaluate(double x) const
    {
        double result = 0.0;
        for (size_t i = 0; i < functions.size(); ++i)
        {
            result += coefficients[i] * functions[i]->value(x);
        }
        return result;
    }

    // Установить коэффициенты (для изменения аппроксимации)
    void FiniteElementSpace::set_coefficients(const std::vector<double> &coeffs)
    {
        if (coeffs.size() != coefficients.size())
            throw std::invalid_argument("Coefficient count mismatch");
        coefficients = coeffs;
    }

    void FiniteElementSpace::set_global_indeces(const std::vector<int> &indexes)
    {
        if (indexes.size() != functions.size())
            throw std::invalid_argument("Size mismatch");
        for (size_t i = 0; i < functions.size(); ++i)
            functions[i]->set_global_index(indexes[i]);
    }

    int FiniteElementSpace::num_functions() const { return functions.size(); }

    std::vector<int> FiniteElementSpace::get_global_indeces()
    {
        std::vector<int> indeces;
        for (int i = 0; i < functions.size(); i++)
        {
            indeces.push_back(functions[i]->global_index());
        }
        return indeces;
    }

    int FiniteElementSpace::order() const { return p; }

    LagrangeElementFunctions::LagrangeElementFunctions(int p) : FiniteElementSpace(p)
    {
        for (int i = 0; i <= p; ++i)
        {
            auto basis = std::make_shared<dG_FEM::LagrangeBasis>(p, i);
            add_basis_function(basis, 1.0);
        }
    }

} // namespace dG_FEM