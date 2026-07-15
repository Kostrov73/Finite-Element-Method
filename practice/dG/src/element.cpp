#include "element.hpp"

namespace dG_FEM
{
    Element::Element() : index(-1), node_indices(2, -1), area(-1), functions(LagrangeElementFunctions(1)) {}

    // Конструктор принимает индекс, номер области, и 2 числа - номера узлов
    Element::Element(int idx, int area, int n1, int n2)
        : index(idx), area(area), node_indices({n1, n2}), functions(LagrangeElementFunctions(1)) {}

    // Конструктор принимает индекс, номер области, и список номеров узлов
    Element::Element(int idx, int area, std::vector<int> nodes)
        : index(idx), area(area), node_indices(nodes), functions(LagrangeElementFunctions(1)) {}

    // Конструктор принимает список номеров узлов
    Element::Element(std::vector<int> nodes)
        : node_indices(nodes), functions(LagrangeElementFunctions(1)) {}

    // Конструктор принимает индекс, номер области, порядок базисных функций и 2 числа - номера узлов
    Element::Element(int idx, int area, int p, int n1, int n2)
        : index(idx), area(area), node_indices({n1, n2}), functions(LagrangeElementFunctions(p)) {}

    // Конструктор принимает индекс, номер области, порядок базисных функций и список номеров узлов
    Element::Element(int idx, int area, int p, std::vector<int> nodes)
        : index(idx), area(area), node_indices(nodes), functions(LagrangeElementFunctions(p)) {}

    // Конструктор принимает список номеров узлов, порядок базисных функций
    Element::Element(int p, std::vector<int> nodes)
        : node_indices(nodes), functions(LagrangeElementFunctions(p)) {}

    void Element::print() const
    {
        std::cout << "Element " << index << ": [";
        for (size_t i = 0; i < node_indices.size(); ++i)
        {
            std::cout << node_indices[i];
            if (i < node_indices.size() - 1)
                std::cout << ", ";
        }
        std::cout << "] w/ " << functions.order() << " function order" << std::endl;
    }

    std::vector<int> Element::get_node_indices() const
    {
        return node_indices;
    }

    double Element::grad_of_i_func(int i, double xi) const
    {
        return functions.derivative(i, xi);
    }

    double Element::value_of_i_func(int i, double xi) const
    {
        return functions.value(i, xi);
    }

    // Геттер для индекса элемента
    int Element::get_index() const
    {
        return index;
    }

    int Element::get_area() const
    {
        return area;
    }

    int Element::get_order() const { return functions.order(); }

    void Element::set_global_dof(std::vector<int> indeces) { global_dof = indeces; }

    std::vector<int> Element::get_global_dof() const { return global_dof; }

    void Element::print_global_dof() const
    {
        for (auto i : global_dof)
            std::cout << i << " ";
        std::cout << std::endl;
    }

    double Element::computeJacobi(const std::vector<dG_FEM::Node> all_nodes) const
    {
        // сделать передачу координат точек в функцию
        std::vector<double> x_coord;
        double coord;
        for (dG_FEM::Node node : all_nodes)
        {
            if (count(node_indices.begin(), node_indices.end(), node.get_index()) > 0)
            {
                // поиск нужных узлов в общей сетке
                coord = node.get_coordinate();
                x_coord.push_back(coord);
            }
        }

        return std::abs(x_coord[0] - x_coord[1]);
    };
} // namespace dG_FEM