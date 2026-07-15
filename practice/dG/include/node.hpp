#pragma once
#include <iostream>
#include <string>
#include <fstream>

namespace dG_FEM
{
    class Node
    {
        int index;
        double coordinate;

    public:
        // Конструктор принимает номер узла и координату
        Node(int n_index, double coordinate);

        void print() const;

        int get_index() const;

        double get_coordinate() const;
    };
} // namespace dG_FEM