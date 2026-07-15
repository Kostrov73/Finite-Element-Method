#pragma once
#include <iostream>
#include <fstream>
#include <cmath>
#include <vector>
#include <iomanip>
#include <numeric>
#include <filesystem>

#include "element.hpp"

namespace dG_FEM
{
    class Grid
    {

    public:
        int n;
        std::vector<dG_FEM::Node> nodes;
        std::vector<dG_FEM::Element> elements;

        Grid();

        // Конструктор с загрузкой из файлов
        Grid(const std::string &nodes_file, const std::string &elements_file);
        void read_node(const std::string &filename);

        void read_elements(const std::string &filename);

        dG_FEM::Element &get_element(int i);

        dG_FEM::Node &get_node(int i);

        int get_num_elements() const;

        int get_num_nodes() const;

        void print_grid() const;

        void print_elements() const;

        void generate_grid(const std::string &filename,
                           double x_start, double x_end, int x_points);

        void generate_elements_grid(const std::string &filename, int x_points, int p);

        // Функция принимает точку начала, конца, количество точек, порядок функции (опционально, по умолчанию - 1)
        void refill(double x_start, double x_end, int x_points, int p);
    };
} // namespace dG_FEM