#pragma once
#include <iostream>
#include <fstream>
#include <cmath>
#include <vector>
#include <iomanip>
#include <numeric>

#include "element.cpp"

using namespace std;

class Grid
{

public:
    int n;
    vector<Node> nodes;
    vector<Element> elements;

    Grid() = default;

    // Конструктор с загрузкой из файлов
    Grid(const string &nodes_file, const string &elements_file)
    {
        read_node(nodes_file);
        read_elements(elements_file);
    }

    void read_node(const string &filename)
    {
        ifstream in(filename);
        if (!in.is_open())
            throw runtime_error("Не удалось открыть файл: " + filename);

        int n;
        double x;
        in >> n;
        for (int i = 0; i < n; i++)
        {
            in >> x;
            nodes.emplace_back(i, x);
        }
    }

    void read_elements(const string &filename)
    {
        ifstream in(filename);
        if (!in.is_open())
            throw runtime_error("Не удалось открыть файл: " + filename);

        int n;
        int node1, node2, area, p;
        vector<int> temp_dof;
        int next_dof_index = 0;
        in >> n;
        for (int i = 0; i < n; i++)
        {
            in >> node1 >> node2 >> area >> p;

            temp_dof.resize(p + 1);
            iota(temp_dof.begin(), temp_dof.end(), next_dof_index);
            elements.emplace_back(i, area, p, vector<int>{node1, node2});
            elements[i].set_global_dof(temp_dof);

            next_dof_index = temp_dof.back() + 1;
        }
    }
    const Element &get_element(int i) const
    {
        return elements[i];
    }

    const Node &get_node(int i) const
    {
        return nodes[i];
    }

    int get_num_elements() const
    {
        return elements.size();
    }

    int get_num_nodes() const
    {
        return nodes.size();
    }

    // void print_global(int i){
    //     elements[i].print_global_numbers();
    // }

    void print_grid() const
    {
        for (const Node &node : nodes)
            node.print();
    }

    void print_elements() const
    {
        for (const Element element : elements)
            element.print();
    }

    void generate_grid(const string &filename,
                       double x_start, double x_end, int x_points)
    {
        ofstream out(filename);
        if (!out.is_open())
        {
            throw runtime_error("Не удалось создать файл: " + filename);
        }

        double x_step = (x_end - x_start) / (x_points - 1);

        int total_points = x_points;
        out << total_points << endl;

        for (int i = 0; i < x_points; i++)
        {
            double x = x_start + i * x_step;
            out << setprecision(15) << x << endl;
        }
    }

    void generate_elements_grid(const string &filename, int x_points, int p = 1)
    {
        ofstream out(filename);
        if (!out.is_open())
        {
            throw runtime_error("Не удалось создать файл: " + filename);
        }

        out << (x_points - 1) << endl;

        for (int i = 0; i < x_points - 1; i++)
        {
            out << i << " " << i + 1 << " " << 1.0 << " " << p << endl;
        }
    }

    // Функция принимает точку начала, конца, количество точек, порядок функции (опционально, по умолчанию - 1)
    void refill(double x_start, double x_end, int x_points, int p = 1)
    {
        n = x_points;

        generate_grid("tests/my_grid.txt",
                      x_start, x_end, x_points);
        generate_elements_grid("tests/elements.txt", x_points, p);

        nodes.clear();
        elements.clear();
        read_node("tests/my_grid.txt");
        read_elements("tests/elements.txt");
    }
};