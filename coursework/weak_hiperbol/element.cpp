#pragma once
#include <iostream>
#include <vector>
#include <bits/stdc++.h>
#include <cstdlib>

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
    Element() : index(-1), node_indices(2, -1), area(-1) {}

    Element(int idx, int area, int n1, int n2)
        : index(idx), area(area), node_indices({n1, n2})
    {
        functions.set_global_numbers({n1, n2});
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

    double grad_of_i_func(int i, double xi) const
    {
        return functions.grad(i, xi);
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

        return abs(x_coord[0] - x_coord[1]);
    }
};


// int main(){
//     Node n1(2, 3);
//     Node n2(3, 0);
//     Element e(0, 1, {2, 3});

//     cout << e.computeJacobi({n1, n2});
// }