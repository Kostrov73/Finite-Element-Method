#include "grid.hpp"

namespace dG_FEM
{
    Grid::Grid() = default;

    // Конструктор с загрузкой из файлов
    Grid::Grid(const std::string &nodes_file, const std::string &elements_file)
    {
        read_node(nodes_file);
        read_elements(elements_file);
    }

    void Grid::read_node(const std::string &filename)
    {
        std::ifstream in(filename);
        if (!in.is_open())
            throw std::runtime_error("Не удалось открыть файл: " + filename);

        int n;
        double x;
        in >> n;
        for (int i = 0; i < n; i++)
        {
            in >> x;
            nodes.emplace_back(i, x);
        }
    }

    void Grid::read_elements(const std::string &filename)
    {
        std::ifstream in(filename);
        if (!in.is_open())
            throw std::runtime_error("Не удалось открыть файл: " + filename);

        int n;
        int node1, node2, area, p;
        std::vector<int> temp_dof;
        int next_dof_index = 0;
        in >> n;
        for (int i = 0; i < n; i++)
        {
            in >> node1 >> node2 >> area >> p;

            temp_dof.resize(p + 1);
            iota(temp_dof.begin(), temp_dof.end(), next_dof_index);
            elements.emplace_back(i, area, p, std::vector<int>{node1, node2});
            elements[i].set_global_dof(temp_dof);

            next_dof_index = temp_dof.back() + 1;
        }
    }
    Element &Grid::get_element(int i)
    {
        return elements[i];
    }

    Node &Grid::get_node(int i)
    {
        return nodes[i];
    }

    int Grid::get_num_elements() const
    {
        return elements.size();
    }

    int Grid::get_num_nodes() const
    {
        return nodes.size();
    }

    void Grid::print_grid() const
    {
        for (const Node &node : nodes)
            node.print();
    }

    void Grid::print_elements() const
    {
        for (const Element &element : elements)
            element.print();
    }

    void Grid::generate_grid(const std::string &filename,
                             double x_start, double x_end, int x_points)
    {
        std::ofstream out(filename);
        if (!out.is_open())
        {
            throw std::runtime_error("Не удалось создать файл: " + filename);
        }

        double x_step = (x_end - x_start) / (x_points - 1);

        int total_points = x_points;
        out << total_points << std::endl;

        for (int i = 0; i < x_points; i++)
        {
            double x = x_start + i * x_step;
            out << std::setprecision(15) << x << std::endl;
        }
    }

    void Grid::generate_elements_grid(const std::string &filename, int x_points, int p = 1)
    {
        std::ofstream out(filename);
        if (!out.is_open())
        {
            throw std::runtime_error("Не удалось создать файл: " + filename);
        }

        out << (x_points - 1) << std::endl;

        for (int i = 0; i < x_points - 1; i++)
        {
            out << i << " " << i + 1 << " " << 1.0 << " " << p << std::endl;
        }
    }

    // Функция принимает точку начала, конца, количество точек, порядок функции (опционально, по умолчанию - 1)
    void Grid::refill(double x_start, double x_end, int x_points, int p = 1)
    {
        n = x_points;

        std::filesystem::create_directories("./data");

        generate_grid("data/nodes.txt",
                      x_start, x_end, x_points);
        generate_elements_grid("data/elements.txt", x_points, p);

        nodes.clear();
        elements.clear();
        read_node("data/nodes.txt");
        read_elements("data/elements.txt");
    }
} // namespace dG_FEM