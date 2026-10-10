#pragma once
#include <iostream>
#include <vector>
#include <bits/stdc++.h>

#include "node.cpp"
#include "matrix.cpp"
#include "finite_functions.cpp"

using namespace std;

class Element
{
    int index;
    int area;
    vector<int> node_indices;
    FiniteElementFunctions functions;

public:
    Element() : index(-1), node_indices(8, -1), area(-1) {}

    Element(int idx, int area, int n1, int n2, int n3, int n4, int n5, int n6, int n7, int n8)
        : index(idx), area(area), node_indices({n1, n2, n3, n4, n5, n6, n7, n8})
    {
        functions.set_global_numbers({n1, n2, n3, n4, n5, n6, n7, n8});
    }

    Element(int idx, int area, vector<int> n1)
        : index(idx), area(area), node_indices(n1)
    {
        functions.set_global_numbers(n1);
    }

    Element(vector<int> n1)
        : node_indices(n1) {}

    void print() const
    {
        cout << "Element " << index << ": [";
        for (size_t i = 0; i < node_indices.size(); ++i)
        {
            cout << node_indices[i];
            if (i < node_indices.size() - 1)
                cout << ", ";
        }
        cout << "]" << endl;
    }

    vector<int> get_node_indexes() const
    {
        return node_indices;
    }

    vector<double> grad_of_i_func(int i, double xi, double eta, double zeta) const
    {
        return functions.grad(i, {xi, eta, zeta});
    }

    double value_of_i_func(int i, double xi, double eta, double zeta) const
    {
        return functions.value(i, {xi, eta, zeta});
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

    Matrix computeJacobi(const vector<Node> all_nodes, vector<double> point) const
    {
        vector<double> x_coord, y_coord, z_coord, coord(3);
        //сделать передачу координат точек в функцию
        for (auto node : all_nodes)
        {
            if (count(node_indices.begin(), node_indices.end(), node.get_index()) > 0)
            { // поиск нужных узлов в общей сетке
                coord = node.get_coordinate();
                x_coord.push_back(coord[0]);
                y_coord.push_back(coord[1]);
                z_coord.push_back(coord[2]);
            }
        }

        FiniteElementFunctions x;
        FiniteElementFunctions y;
        FiniteElementFunctions z;
        x.set_coefficients(x_coord);
        y.set_coefficients(y_coord);
        z.set_coefficients(z_coord);

        Matrix J(3, 3);
        // l -- номер функции
        for (int l = 0; l < 8; l++)
        {
            J.add_vector_to_row(0, x.grad(l, point));
            J.add_vector_to_row(1, y.grad(l, point));
            J.add_vector_to_row(2, z.grad(l, point));
        }
        return J;
    }
};