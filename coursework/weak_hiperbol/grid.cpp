#pragma once
#include <iostream>
#include <fstream>
#include <cmath>
#include <vector>
#include <iomanip>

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
        int node1, node2, area;
        in >> n;
        for (int i = 0; i < n; i++)
        {
            in >> node1 >> node2 >> area;
            elements.emplace_back(i, area, vector<int>{node1, node2});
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
                       double x_start, double x_end, int n_points, double q = 1.0)
    {
        ofstream out(filename);
        if (!out.is_open())
        {
            throw runtime_error("Не удалось создать файл: " + filename);
        }

        vector<double> x_points;

        if (n_points <= 0)
        {
            out << 0 << endl;
            return;
        }

        if (n_points == 1)
        {
            out << 1 << endl;
            out << setprecision(15) << x_start << endl;
            return;
        }

        if (fabs(q - 1.0) < 1e-10)
        {
            // Равномерная сетка
            double h = (x_end - x_start) / (n_points - 1);
            for (int k = 0; k < n_points; k++)
            {
                double x = x_start + k * h;
                x_points.push_back(x);
            }
        }
        else
        {
            // Неравномерная сетка с геометрическим сгущением
            int intervals = n_points - 1;
            double sum = (pow(q, intervals) - 1) / (q - 1);
            double h1 = (x_end - x_start) / sum;

            double current = x_start;
            x_points.push_back(current);
            for (int k = 1; k < n_points; k++)
            {
                current += h1 * pow(q, k - 1);
                x_points.push_back(current);
            }
        }

        int total_points = x_points.size();
        out << total_points << endl;

        for (double x : x_points)
        {
            out << setprecision(15) << x << endl;
        }
    }

    void generate_elements_grid(const string &filename, int x_points)
    {
        ofstream out(filename);
        if (!out.is_open())
        {
            throw runtime_error("Не удалось создать файл: " + filename);
        }

        out << (x_points - 1) << endl;

        for (int i = 0; i < x_points - 1; i++)
        {
            out << i << " " << i + 1 << " " << 1.0 << endl;
        }
    }

    void refill(double x_start, double x_end, int n_points, double q = 1.0)
    {
        n = n_points;
        generate_grid("tests/my_grid.txt",
                      x_start, x_end, n_points, q);
        generate_elements_grid("tests/elements.txt", n_points);

        nodes.clear();
        elements.clear();
        read_node("tests/my_grid.txt");
        read_elements("tests/elements.txt");
    }
};