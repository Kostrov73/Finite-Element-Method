#pragma once
#include <iostream>
#include <vector>
#include <bits/stdc++.h>
#include <cmath>
#include <cstdlib>

#include "node.cpp"
#include "matrix.cpp"
// #include "finite_functions.cpp"
#include "finite_Lagrange_functions.cpp"

using namespace std;

class Element
{
    int index;
    int area;
    vector<int> node_indices;
    vector<int> global_dof;
    LagrangeElementFunctions functions;

public:
    Element() : index(-1), node_indices(2, -1), area(-1), functions(LagrangeElementFunctions(1)) {}

    // Конструктор принимает индекс, номер области, и 2 числа - номера узлов
    Element(int idx, int area, int n1, int n2)
        : index(idx), area(area), node_indices({n1, n2}), functions(LagrangeElementFunctions(1)) {}

    // Конструктор принимает индекс, номер области, и список номеров узлов
    Element(int idx, int area, vector<int> nodes)
        : index(idx), area(area), node_indices(nodes), functions(LagrangeElementFunctions(1)) {}

    // Конструктор принимает список номеров узлов
    Element(vector<int> nodes)
        : node_indices(nodes), functions(LagrangeElementFunctions(1)) {}

    // Конструктор принимает индекс, номер области, порядок базисных функций и 2 числа - номера узлов
    Element(int idx, int area, int p, int n1, int n2)
        : index(idx), area(area), node_indices({n1, n2}), functions(LagrangeElementFunctions(p)) {}

    // Конструктор принимает индекс, номер области, порядок базисных функций и список номеров узлов
    Element(int idx, int area, int p, vector<int> nodes)
        : index(idx), area(area), node_indices(nodes), functions(LagrangeElementFunctions(p)) {}

    // Конструктор принимает список номеров узлов, порядок базисных функций
    Element(int p, vector<int> nodes)
        : node_indices(nodes), functions(LagrangeElementFunctions(p)) {}

    void print() const
    {
        cout << "Element " << index << ": [";
        for (size_t i = 0; i < node_indices.size(); ++i)
        {
            cout << node_indices[i];
            if (i < node_indices.size() - 1)
                cout << ", ";
        }
        cout << "] w/ " << functions.order() << " function order" << endl;
    }

    vector<int> get_node_indices() const
    {
        return node_indices;
    }

    double grad_of_i_func(int i, double xi) const
    {
        return functions.derivative(i, xi);
    }

    double value_of_i_func(int i, double xi) const
    {
        return functions.value(i, xi);
    }

    // Геттер для индекса элемента
    int get_index() const
    {
        return index;
    }

    int get_area() const
    {
        return area;
    }

    int get_order() const { return functions.order(); }

    void set_global_dof(vector<int> indeces) { global_dof = indeces; }

    vector<int> get_global_dof() const { return global_dof; }

    void print_global_dof() const
    {
        for (auto i : global_dof)
            cout << i << " ";
        cout << endl;
    }

    double computeJacobi(const vector<Node> all_nodes) const
    {
        // сделать передачу координат точек в функцию
        vector<double> x_coord;
        double coord;
        for (Node node : all_nodes)
        {
            if (count(node_indices.begin(), node_indices.end(), node.get_index()) > 0)
            {
                // поиск нужных узлов в общей сетке
                coord = node.get_coordinate();
                x_coord.push_back(coord);
            }
        }

        return std::abs(x_coord[0] - x_coord[1]);
    }
};

// int main()
// {
//     Node n1(2, 3);
//     Node n2(3, 0);
//     Element e(0, 1, 2, 2, 3);

//     cout << e.computeJacobi({n1, n2}) << endl;
//     cout << e.value_of_i_func(0, 1.0/3.0) << endl;
//     return 0;
// }