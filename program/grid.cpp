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
    int x_n, y_n, z_n;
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
        double x, y, z;
        in >> n;
        for (int i = 0; i < n; i++)
        {
            in >> x >> y >> z;
            nodes.emplace_back(i, vector<double>{x, y, z});
        }
    }

    void read_elements(const string &filename)
    {
        ifstream in(filename);
        if (!in.is_open())
            throw runtime_error("Не удалось открыть файл: " + filename);

        int n;
        int node1, node2, node3, node4, node5, node6, node7, node8, area;
        in >> n;
        for (int i = 0; i < n; i++)
        {
            in >> node1 >> node2 >> node3 >> node4 >> node5 >> node6 >> node7 >> node8 >> area;
            elements.emplace_back(i, area, vector<int>{node1, node2, node3, node4, node5, node6, node7, node8});
        }
    }
    const Element &get_element(int i) const
    {
        return elements[i];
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
                       double x_start, double x_end, int x_points,
                       double y_start, double y_end, int y_points,
                       double z_start, double z_end, int z_points)
    {
        ofstream out(filename);
        if (!out.is_open())
        {
            throw runtime_error("Не удалось создать файл: " + filename);
        }

        double x_step = (x_end - x_start) / (x_points - 1);
        double y_step = (y_end - y_start) / (y_points - 1);
        double z_step = (z_end - z_start) / (z_points - 1);

        int total_points = x_points * y_points * z_points;
        out << total_points << endl;

        // Генерируем в порядке: сначала все x для фиксированных y и z
        for (int k = 0; k < z_points; k++)
        {
            double z = z_start + k * z_step;
            for (int j = 0; j < y_points; j++)
            {
                double y = y_start + j * y_step;
                for (int i = 0; i < x_points; i++)
                {
                    double x = x_start + i * x_step + j * y_step;
                    out << setprecision(15) << x << " " << y << " " << z << endl;
                }
            }
        }
    }

    void generate_elements_grid(const string &filename, int x_points, int y_points, int z_points)
    {
        ofstream out(filename);
        if (!out.is_open())
        {
            throw runtime_error("Не удалось создать файл: " + filename);
        }

        out << (x_points - 1) * (y_points - 1) * (z_points - 1) << endl;

        for (int k = 0; k < z_points - 1; k++)
        {
            for (int j = 0; j < y_points - 1; j++)
            {
                for (int i = 0; i < x_points - 1; i++)
                {
                    out << (i + j * x_points + k * x_points * y_points) << " " << (i + j * x_points + k * x_points * y_points) + 1 << " "
                        << (i + j * x_points + k * x_points * y_points) + x_points << " " << (i + j * x_points + k * x_points * y_points) + 1 + x_points << " "
                        << (i + j * x_points + k * x_points * y_points) + (x_points * y_points) << " " << (i + j * x_points + k * x_points * y_points) + (x_points * y_points) + 1 << " "
                        << (i + j * x_points + k * x_points * y_points) + (x_points * y_points) + x_points << " " << (i + j * x_points + k * x_points * y_points) + 1 + (x_points * y_points) + x_points << " "
                        << 1.0 << endl;
                }
            }
        }
    }
    void refill(double x_start, double x_end, int x_points,
                double y_start, double y_end, int y_points,
                double z_start, double z_end, int z_points)
    {
        x_n = x_points;
        y_n = y_points;
        z_n = z_points;
        generate_grid("tests/my_grid.txt",
                      x_start, x_end, x_points,
                      y_start, y_end, y_points,
                      z_start, z_end, z_points);
        generate_elements_grid("tests/elements.txt", x_points, y_points, z_points);
        read_node("tests/my_grid.txt");
        read_elements("tests/elements.txt");
    }
};