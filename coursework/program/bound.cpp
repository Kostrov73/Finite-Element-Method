#pragma once
#include <iostream>
#include <cmath>
#include <vector>
#include <fstream>

#include "node.cpp"
#include "finite_functions.cpp"
#include "matrix.cpp"

using namespace std;

class Bound
{
    vector<int> nodes_indices;
    FiniteBoundFunctions functions;

public:
    uint8_t value;
    enum Type
    {
        XI_CONST,
        ETA_CONST,
        ZETA_CONST
    };
    Type bound_type; // Добавлено поле для хранения типа

    Bound(int value) { set_value(value); }
    Bound(vector<int> nodes) : nodes_indices(nodes) { set_value(0); }
    Bound(vector<int> nodes, Type t) : nodes_indices(nodes), bound_type(t) { set_value(0); }
    Bound(vector<int> nodes, int value, Type t) : nodes_indices(nodes), bound_type(t) { set_value(value); }

    void set_value(int ent_type)
    {
        if (ent_type >= 0 && ent_type < 2)
            value = ent_type;
        else
            value = 0;
    }

    void print() const
    {
        cout << "Bound: [";
        for (size_t i = 0; i < nodes_indices.size(); ++i)
        {
            cout << nodes_indices[i];
            if (i < nodes_indices.size() - 1)
                cout << ", ";
        }
        cout << "]" << endl;
    }

    vector<int> get_node_indexes() const
    {
        return nodes_indices;
    }

    vector<double> grad_of_i_func(int i, double xi, double eta) const
    {
        return functions.grad(i, {xi, eta});
    }

    double value_of_i_func(int i, vector<double> point) const
    {
        return functions.value(i, point);
    }

    Matrix computeJacobi(const vector<Node>& all_nodes, vector<double> point) const
    {

        int xi1_axis, xi2_axis;
        if (bound_type == Bound::XI_CONST)
        { // x = const → плоскость (y, z)
            xi1_axis = 1; xi2_axis = 2;
        }
        else if (bound_type == Bound::ETA_CONST)
        { // y = const → плоскость (x, z)
            xi1_axis = 0; xi2_axis = 2;
        }
        else if (bound_type == Bound::ZETA_CONST)
        { // z = const → плоскость (x, y)
            xi1_axis = 0; xi2_axis = 1;
        }
        vector<double> xi1_coord, xi2_coord, coord(2);
        // сделать передачу координат точек в функцию
        for (auto node : all_nodes)
        {
            if (count(nodes_indices.begin(), nodes_indices.end(), node.get_index()) > 0)
            { // поиск нужных узлов в общей сетке
                coord = node.get_coordinate();
                xi1_coord.push_back(coord[xi1_axis]);
                xi2_coord.push_back(coord[xi2_axis]);
            }
        }

        FiniteBoundFunctions xi1;
        FiniteBoundFunctions xi2;
        xi1.set_coefficients(xi1_coord);
        xi2.set_coefficients(xi2_coord);

        Matrix J(2, 2);
        // l -- номер функции
        for (int l = 0; l < 4; l++)
        {
            J.add_vector_to_row(0, xi1.grad(l, point));
            J.add_vector_to_row(1, xi2.grad(l, point));
        }
        return J;
    }
};