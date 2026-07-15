#pragma once
#include <iostream>
#include <vector>
#include <bits/stdc++.h>
#include <cmath>
#include <cstdlib>

#include "node.hpp"
#include "matrix.hpp"
#include "finite_Lagrange_functions.hpp"

namespace dG_FEM
{
    class Element
    {
        int index;
        int area;
        std::vector<int> node_indices;
        std::vector<int> global_dof;
        LagrangeElementFunctions functions;

    public:
        Element();

        // Конструктор принимает индекс, номер области, и 2 числа - номера узлов
        Element(int idx, int area, int n1, int n2);

        // Конструктор принимает индекс, номер области, и список номеров узлов
        Element(int idx, int area, std::vector<int> nodes);

        // Конструктор принимает список номеров узлов
        Element(std::vector<int> nodes);

        // Конструктор принимает индекс, номер области, порядок базисных функций и 2 числа - номера узлов
        Element(int idx, int area, int p, int n1, int n2);

        // Конструктор принимает индекс, номер области, порядок базисных функций и список номеров узлов
        Element(int idx, int area, int p, std::vector<int> nodes);

        // Конструктор принимает список номеров узлов, порядок базисных функций
        Element(int p, std::vector<int> nodes);

        void print() const;

        std::vector<int> get_node_indices() const;

        double grad_of_i_func(int i, double xi) const;

        double value_of_i_func(int i, double xi) const;

        // Геттер для индекса элемента
        int get_index() const;

        int get_area() const;

        int get_order() const;

        void set_global_dof(std::vector<int> indeces);

        std::vector<int> get_global_dof() const;

        void print_global_dof() const;

        double computeJacobi(const std::vector<dG_FEM::Node> all_nodes) const;
    };
} // namespace dG_FEM