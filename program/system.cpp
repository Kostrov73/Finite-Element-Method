#pragma once
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>

#include "special_matrix.cpp"
#include "bound.cpp"

#define COLOR_RED "\033[31m"
#define COLOR_GREEN "\033[32m"
#define COLOR_RESET "\033[0m"

using namespace std;

class System
{
    int n;
    int x_n, y_n, z_n;
    vector<double> t;

    GlobalMatrix gm;
    vector<double> f;
    vector<vector<double>> solution;

public:
    System(const Grid &gr) : gm(gr), n(gr.nodes.size()), f(n), solution(n)
    {
        x_n = gr.x_n;
        y_n = gr.y_n;
        z_n = gr.z_n;
    }

    System(const Grid &gr, vector<double> time_v) : gm(gr), n(gr.nodes.size()), f(n), solution(n), t(time_v)
    {
        x_n = gr.x_n;
        y_n = gr.y_n;
        z_n = gr.z_n;

        solution.resize(t.size(), vector<double>(n, 0.0));
        solution[0].resize(n, 0.0);

        for (int node_index = 0; node_index < n; node_index++)
        {
            vector<double> coord = gr.nodes[node_index].get_coordinate();
            solution[0][node_index] = u_0(coord); // Просто присваивание
        }
    }

    void accountingConditions(const Grid &gr, double current_time)
    {
        accountingSecondBoundaryConditions(gr, current_time);
        accountingThirdBoundaryConditions(gr, current_time);
        accountingFirstBoundaryConditions(gr, current_time);
        // gm.print();
        // printRightPart();
    }

    void solve(const Grid &gr, double tolerance = 1e-14, int max_iterations = 10000)
    {
        GlobalMatrix rgm(gr);
        vector<double> prev_f, matr_f;
        double d_t;

        prev_f = assembleGlobalForceVector(gr, t[0]);
        for (int i = 1; i < t.size(); i++)
        {
            GlobalMatrix M(gr), K(gr);
            d_t = t[i] - t[i - 1];


            M.assembleGlobalMass(gr, t[i]);
            K.assembleGlobalStiffness(gr, t[i]);
            // G.assembleGlobalReaction(gr, t[i]);

            gm = M + (d_t / 2.0) * K;
            rgm = M - (d_t / 2.0) * K;

            f = prev_f;
            prev_f = assembleGlobalForceVector(gr, t[i]);

            matr_f = rgm * solution[i - 1];
            for (int ii = 0; ii < n; ii++)
                f[ii] = d_t / 2.0 * (f[ii] + prev_f[ii]) + matr_f[ii];

            accountingConditions(gr, t[i]);
            solution[i] = solveConjugateGradient(tolerance, max_iterations);
        }
    }

    void outputSolutionInFile(const string &filename)
    {
        ofstream out(filename);
        if (!out.is_open())
        {
            throw runtime_error("Не удалось создать файл: " + filename);
        }
        for (int i = 0; i < t.size(); i++)
        {
            for (int j = 0; j < n; j++)
                out << setprecision(15) << solution[i][j] << " ";
            out << endl;
        }
    }

    void printRightPart()
    {
        cout << endl;
        for (auto i : f)
            cout << i << " ";
        cout << endl;
    }

    void printSolution()
    {
        for (vector<double> i : solution)
            for (double j : i)
                cout << setprecision(15) << j << endl;
        cout << endl;
    }

    void printSolutionWithError(const Grid &grid)
    {
        cout << "SOLUTION" << endl;
        cout << setw(2) << "Node"
             << setw(15) << "Numerical" << setw(15) << "Analytical"
             << setw(10) << "Error" << endl;
        cout << string(70, '-') << endl;
        for (int i = 0; i < t.size(); i++)
            for (int j = 0; j < n; j++)
            {
                const Node &node = grid.nodes[j];
                double AS = true_function(node.get_coordinate(), t[i]);
                double error = fabs(solution[i][j] - AS);

                if (error <= 1e-14)
                    error = 0;

                cout << fixed << setw(4) << j << " &"
                     << setw(10) << setprecision(3) << solution[i][j] << " &"
                     << setw(15) << AS << " &";

                if (error == 0)
                    cout << COLOR_GREEN << setw(15) << scientific << setprecision(2) << error << COLOR_RESET << endl;
                else
                {
                    cout << COLOR_RED << setw(15) << scientific << setprecision(2) << error << COLOR_RESET << endl;
                }
            }
    }
    // В классе System добавьте метод:
    double compute_l2_error(const Grid &grid) const
    {
        double error_sq = 0.0;
        double volume = 0.0;

        // 3-точечная квадратура для вычисления ошибки
        const vector<double> gauss_points = {0.06943184420297371,
                                             0.33000947820757187,
                                             0.6699905217924281,
                                             0.9305681557970263};
        const vector<double> w = {0.17392742256872692,
                                  0.32607257743127308,
                                  0.32607257743127308,
                                  0.17392742256872692};
        for (double current_time = 0; current_time < t.size(); current_time++)
            for (const auto &element : grid.elements)
            {
                vector<double> x_coord, y_coord, z_coord, coord(3);

                for (int node_index : element.get_node_indexes())
                {
                    coord = grid.nodes[node_index].get_coordinate();
                    x_coord.push_back(coord[0]);
                    y_coord.push_back(coord[1]);
                    z_coord.push_back(coord[2]);
                }

                FiniteElementFunctions x;
                FiniteElementFunctions y;
                FiniteElementFunctions z;
                x.set_coefficients(x_coord);
                y.set_coefficients(y_coord);
                z.set_coefficients(z_coord);
                for (int i = 0; i < 4; i++)
                {
                    for (int j = 0; j < 4; j++)
                    {
                        for (int k = 0; k < 4; k++)
                        {
                            double xi = gauss_points[i];
                            double eta = gauss_points[j];
                            double zeta = gauss_points[k];
                            double weight = w[i] * w[j] * w[k];

                            // Точное решение
                            double x_value = x.value_with_coef({xi, eta, zeta});
                            double y_value = y.value_with_coef({xi, eta, zeta});
                            double z_value = z.value_with_coef({xi, eta, zeta});
                            double u_exact = true_function({x_value, y_value, z_value}, current_time);

                            // Численное решение
                            double u_num = 0.0;
                            for (int ii = 0; ii < 8; ii++)
                            {
                                int node_idx = element.get_node_indexes()[ii];
                                double psi = element.value_of_i_func(ii, xi, eta, zeta);
                                u_num += solution[current_time][node_idx] * psi;
                            }

                            // Матрица Якоби и определитель
                            Matrix J = element.computeJacobi(grid.nodes, {xi, eta, zeta});
                            double detJ = fabs(J.determinant());

                            double diff = u_exact - u_num;
                            error_sq += diff * diff * weight * detJ;
                            volume += weight * detJ;
                        }
                    }
                }
            }

        return sqrt(error_sq / volume);
    }

    vector<double> fillRightPart(const Grid &grid, int index, double t)
    {
        vector<double> res(8);
        if (right_part({1, 1, 1}) == 0.0)
            return res;

        const Element &element = grid.elements[index];

        vector<double> x_coord, y_coord, z_coord, coord(3);

        for (int node_index : element.get_node_indexes())
        {
            coord = grid.nodes[node_index].get_coordinate();
            x_coord.push_back(coord[0]);
            y_coord.push_back(coord[1]);
            z_coord.push_back(coord[2]);
        }

        FiniteElementFunctions x;
        FiniteElementFunctions y;
        FiniteElementFunctions z;
        x.set_coefficients(x_coord);
        y.set_coefficients(y_coord);
        z.set_coefficients(z_coord);
        // Численное интегрирование (квадратура Гаусса 2×2×2)
        vector<double> gauss_points = {0.211324865405187, 0.788675134594813}; // точки для [0,1]
        vector<double> weights = {0.5, 0.5};
        for (double xi : gauss_points)
        {
            for (double eta : gauss_points)
            {
                for (double zeta : gauss_points)
                {
                    // Точки и веса для численного интегрирования по Гауссу
                    // double xi = gauss_points[i];
                    // double eta = gauss_points[j];
                    // double zeta = gauss_points[k];
                    // Для другого метода поменять вес
                    double weight = 0.125;

                    // Значения базисных функций в точке Гаусса
                    vector<double> psi_values(8);
                    for (int i = 0; i < 8; i++)
                        psi_values[i] = element.value_of_i_func(i, xi, eta, zeta);

                    double x_value = x.value_with_coef({xi, eta, zeta});
                    double y_value = y.value_with_coef({xi, eta, zeta});
                    double z_value = z.value_with_coef({xi, eta, zeta});

                    Matrix J_matrix = element.computeJacobi(grid.nodes, {xi, eta, zeta});

                    // J_matrix.print();

                    double detJ = J_matrix.determinant();

                    double f_val = right_part({x_value, y_value, z_value}, t);
                    for (int ii = 0; ii < 8; ++ii)
                        res[ii] += f_val * psi_values[ii] * weight * detJ;
                }
            }
        }
        return res;
    }

    vector<double> assembleGlobalForceVector(const Grid &grid, double t)
    {
        vector<double> local_force, return_force(grid.nodes.size(), 0.0);
        for (int i = 0; i < grid.elements.size(); i++)
        {
            local_force = fillRightPart(grid, i, t);

            // Добавление в глобальный вектор
            const Element &element = grid.elements[i];
            for (int j = 0; j < 8; j++)
            {
                int global_index = element.get_node_indexes()[j];
                return_force[global_index] += local_force[j];
            }
        }
        return return_force;
    }

    void accountingThirdBoundaryConditions(const Grid &grid, double t)
    {
        ifstream in("tests/boundary_conditions_3.txt");
        if (!in.is_open())
            throw runtime_error("Не удалось открыть файл: tests/boundary_conditions_3.txt");

        int num_faces, area;
        vector<int> nodes(4);
        in >> num_faces;

        for (int face_idx = 0; face_idx < num_faces; face_idx++)
        {
            in >> nodes[0] >> nodes[1] >> nodes[2] >> nodes[3] >> area;

            Bound bound(nodes);
            // Заполняем bound_type и value
            determineFaceType(nodes, grid, bound);

            vector<double> x_coord, y_coord, z_coord, coord(3);

            for (int node_index : nodes)
            {
                coord = grid.nodes[node_index].get_coordinate();
                x_coord.push_back(coord[0]);
                y_coord.push_back(coord[1]);
                z_coord.push_back(coord[2]);
            }

            FiniteBoundFunctions x;
            FiniteBoundFunctions y;
            FiniteBoundFunctions z;
            x.set_coefficients(x_coord);
            y.set_coefficients(y_coord);
            z.set_coefficients(z_coord);

            // Численное интегрирование (квадратура Гаусса 3×3×3)
            vector<double> gauss_points = {0.1127016653792583, 0.5, 0.8872983346207417}; // точки для [0,1]
            vector<double> weights = {5.0 / 18.0, 8.0 / 18.0, 5.0 / 18.0};

            double loc_xi1, loc_xi2, weight;
            // Для другого метода поменять вес
            for (int i = 0; i < 3; i++)
                for (int j = 0; j < 3; j++)
                {
                    // Точки и веса для численного интегрирования по Гауссу
                    loc_xi1 = gauss_points[i];
                    loc_xi2 = gauss_points[j];

                    weight = weights[i] * weights[j];

                    vector<double> psi_values(4);

                    //  Значения базисных функций в точке Гаусса
                    for (int ii = 0; ii < 4; ii++)
                        psi_values[ii] = bound.value_of_i_func(ii, {loc_xi1, loc_xi2});

                    Matrix J_matrix = bound.computeJacobi(grid.nodes, {loc_xi1, loc_xi2});

                    // J_matrix.print();
                    double detJ = J_matrix.determinant();

                    double x_value = x.value_with_coef({loc_xi1, loc_xi2});
                    double y_value = y.value_with_coef({loc_xi1, loc_xi2});
                    double z_value = z.value_with_coef({loc_xi1, loc_xi2});

                    double factor_m = alpha(area, {x_value, y_value, z_value}, t) * weight * abs(detJ);
                    double factor_v = beta(area, {x_value, y_value, z_value}, t) * weight * abs(detJ);

                    for (int ii = 0; ii < 4; ii++)
                    {
                        f[nodes[ii]] += psi_values[ii] * factor_v;
                        for (int jj = 0; jj < 4; jj++)
                            gm.add_to(nodes[ii], nodes[jj], psi_values[ii] * psi_values[jj] * factor_m);
                    }
                }
        }
    }

    void accountingSecondBoundaryConditions(const Grid &grid, double t)
    {
        ifstream in("tests/boundary_conditions_2.txt");
        if (!in.is_open())
            throw runtime_error("Не удалось открыть файл: tests/boundary_conditions_2.txt");

        int num_faces, area;
        vector<int> nodes(4);
        in >> num_faces;

        for (int face_idx = 0; face_idx < num_faces; face_idx++)
        {
            in >> nodes[0] >> nodes[1] >> nodes[2] >> nodes[3] >> area;

            Bound bound(nodes);
            // Заполняем bound_type и value
            determineFaceType(nodes, grid, bound);

            // vector<FiniteFunctions> funcs = getGlobalFunctions(grid, nodes);

            vector<double> x_coord, y_coord, z_coord, coord(3);

            for (int node_index : nodes)
            {
                coord = grid.nodes[node_index].get_coordinate();
                x_coord.push_back(coord[0]);
                y_coord.push_back(coord[1]);
                z_coord.push_back(coord[2]);
            }

            FiniteBoundFunctions x;
            FiniteBoundFunctions y;
            FiniteBoundFunctions z;
            x.set_coefficients(x_coord);
            y.set_coefficients(y_coord);
            z.set_coefficients(z_coord);

            // Численное интегрирование (квадратура Гаусса 3×3×3)
            vector<double> gauss_points = {0.1127016653792583, 0.5, 0.8872983346207417}; // точки для [0,1]
            vector<double> weights = {5.0 / 18.0, 8.0 / 18.0, 5.0 / 18.0};

            double loc_xi1, loc_xi2, weight;
            // Для другого метода поменять вес
            for (int i = 0; i < 3; i++)
                for (int j = 0; j < 3; j++)
                {
                    // Точки и веса для численного интегрирования по Гауссу
                    loc_xi1 = gauss_points[i];
                    loc_xi2 = gauss_points[j];

                    weight = weights[i] * weights[j];

                    vector<double> psi_values(4);

                    //  Значения базисных функций в точке Гаусса
                    for (int ii = 0; ii < 4; ii++)
                        psi_values[ii] = bound.value_of_i_func(ii, {loc_xi1, loc_xi2});

                    Matrix J_matrix = bound.computeJacobi(grid.nodes, {loc_xi1, loc_xi2});

                    // J_matrix.print();
                    double detJ = J_matrix.determinant();

                    double x_value = x.value_with_coef({loc_xi1, loc_xi2});
                    double y_value = y.value_with_coef({loc_xi1, loc_xi2});
                    double z_value = z.value_with_coef({loc_xi1, loc_xi2});

                    double factor = teta(area, {x_value, y_value, z_value}, t) * weight * abs(detJ);
                    for (int ii = 0; ii < 4; ii++)
                        f[nodes[ii]] += psi_values[ii] * factor;
                }
        }
    }

    void determineFaceType(const vector<int> &node_indices, const Grid &grid, Bound &bound)
    {
        vector<vector<double>> coordinates;
        for (int node_idx : node_indices)
        {
            coordinates.push_back(grid.nodes[node_idx].get_coordinate());
        }

        // Проверяем каждую координату (x, y, z)
        for (int dim = 0; dim < 3; dim++)
        {
            bool is_constant = true;
            double first_val = coordinates[0][dim];

            for (size_t i = 1; i < coordinates.size(); i++)
            {
                if (fabs(coordinates[i][dim] - first_val) > 1e-10)
                {
                    is_constant = false;
                    break;
                }
            }

            if (is_constant)
            {
                // Определяем тип грани
                switch (dim)
                {
                case 0:
                    bound.bound_type = Bound::XI_CONST;
                    break;
                case 1:
                    bound.bound_type = Bound::ETA_CONST;
                    break;
                case 2:
                    bound.bound_type = Bound::ZETA_CONST;
                    break;
                }

                // Определяем значение (0 для min-грани, 1 для max-грани)
                if (fabs(first_val - 0.0) < 1e-10)
                {
                    bound.set_value(0); // Грань на "минимальном" конце оси
                }
                else
                {
                    bound.set_value(1); // Грань на "максимальном" конце оси
                }

                return;
            }
        }

        // Если нет постоянной координаты, определяем ориентацию грани по разности координат
        if (coordinates.size() >= 3)
        {
            // Вычисляем диапазон координат для каждого измерения
            double min_x = coordinates[0][0], max_x = coordinates[0][0];
            double min_y = coordinates[0][1], max_y = coordinates[0][1];
            double min_z = coordinates[0][2], max_z = coordinates[0][2];

            for (const auto &coord : coordinates)
            {
                min_x = min(min_x, coord[0]);
                max_x = max(max_x, coord[0]);
                min_y = min(min_y, coord[1]);
                max_y = max(max_y, coord[1]);
                min_z = min(min_z, coord[2]);
                max_z = max(max_z, coord[2]);
            }

            // Определяем диапазоны изменения координат
            double range_x = max_x - min_x;
            double range_y = max_y - min_y;
            double range_z = max_z - min_z;

            // Находим минимальный диапазон, который указывает на ориентацию грани
            if (range_x <= range_y && range_x <= range_z)
            {
                // Грань ориентирована примерно параллельно YZ-плоскости (XI_CONST)
                bound.bound_type = Bound::XI_CONST;

                // Определяем значение: 0, если грань ближе к x=0, и 1, если ближе к x=1
                double avg_x = (min_x + max_x) / 2.0;
                if (avg_x < 0.5)
                {
                    bound.set_value(0); // грань ближе к x=0
                }
                else
                {
                    bound.set_value(1); // грань ближе к x=1
                }
            }
            else if (range_y <= range_z)
            {
                // Грань ориентирована примерно параллельно XZ-плоскости (ETA_CONST)
                bound.bound_type = Bound::ETA_CONST;

                // Определяем значение: 0, если грань ближе к y=0, и 1, если ближе к y=1
                double avg_y = (min_y + max_y) / 2.0;
                if (avg_y < 0.5)
                {
                    bound.set_value(0); // грань ближе к y=0
                }
                else
                {
                    bound.set_value(1); // грань ближе к y=1
                }
            }
            else
            {
                // Грань ориентирована примерно параллельно XY-плоскости (ZETA_CONST)
                bound.bound_type = Bound::ZETA_CONST;

                // Определяем значение: 0, если грань ближе к z=0, и 1, если ближе к z=1
                double avg_z = (min_z + max_z) / 2.0;
                if (avg_z < 0.5)
                {
                    bound.set_value(0); // грань ближе к z=0
                }
                else
                {
                    bound.set_value(1); // грань ближе к z=1
                }
            }

            return;
        }

        // Если все методы не сработали, выбрасываем ошибку
        string error_msg = "Could not determine face type for nodes [";
        for (int idx : node_indices)
            error_msg += to_string(idx) + " ";
        error_msg += "]";
        throw runtime_error(error_msg);
    }

    void accountingFirstBoundaryConditions(const Grid &grid, double t = 0)
    {
        ifstream in("tests/boundary_conditions_1.txt");
        if (!in.is_open())
            throw runtime_error("Не удалось открыть файл: tests/boundary_conditions_1.txt");

        int num_faces, area;
        vector<int> nodes(4);
        in >> num_faces;

        // Используем set чтобы избежать дублирования узлов
        unordered_set<int> processed_nodes;

        for (int face_idx = 0; face_idx < num_faces; face_idx++)
        {
            in >> nodes[0] >> nodes[1] >> nodes[2] >> nodes[3] >> area;

            for (int node : nodes)
            {
                // Пропускаем уже обработанные узлы
                if (processed_nodes.count(node))
                    continue;
                processed_nodes.insert(node);

                if (node >= n)
                {
                    cerr << "Error: Node index " << node << " out of bounds (n=" << n << ")" << endl;
                    continue;
                }

                vector<double> coord = grid.nodes[node].get_coordinate();
                // Получаем значение граничного условия для данной области
                double boundary_value = g(area, coord, t);
                // Обнуляем строку и столбец в матрице
                for (int other_node = 0; other_node < n; other_node++)

                    if (other_node != node)
                    {
                        f[other_node] -= gm.get(other_node, node) * boundary_value;
                        gm.set_to(node, other_node, 0.0);
                        gm.set_to(other_node, node, 0.0);
                    }

                // Устанавливаем диагональ и правую часть для граничного узла
                gm.set_to(node, node, 1.0);
                f[node] = boundary_value;
            }
        }
    }

    void generateAllConditions(vector<vector<int>> conditions)
    {
        int x_elem = x_n - 1;
        int y_elem = y_n - 1;
        int z_elem = z_n - 1;

        // out << (x_elem * y_elem) * 2 + (x_elem * z_elem) * 2 + (y_elem * z_elem) * 2 << endl;

        for (int ii = 0; ii < 3; ii++)
        {
            string filename = "tests/boundary_conditions_" + to_string((ii + 1)) + ".txt";
            ofstream out(filename);
            int counter = 0;
            for (int side : conditions[ii])
            {
                switch (side)
                {
                case 1:
                case 2:
                    // Bottom/Upper
                    {
                        int k = (side - 1) * z_elem;
                        for (int j = 0; j < y_elem; j++)
                            for (int i = 0; i < x_elem; i++)
                            {
                                out << i + j * x_n + k * x_n * y_n << " " << i + j * x_n + 1 + k * x_n * y_n << " "
                                    << i + j * x_n + x_n + k * x_n * y_n << " " << i + j * x_n + 1 + x_n + k * x_n * y_n << " "
                                    << side << endl;

                                counter++;
                            }
                        continue;
                    }
                case 3:
                case 4:
                {
                    // Left/Right
                    int i = (side - 3) * x_elem;
                    for (int k = 0; k < z_elem; k++)
                        for (int j = 0; j < y_elem; j++)
                        {
                            out << (i + j * x_n + k * x_n * y_n) << " " << (i + (j + 1) * x_n + k * x_n * y_n) << " "
                                << (i + j * x_n + (k + 1) * x_n * y_n) << " " << (i + (j + 1) * x_n + (k + 1) * x_n * y_n) << " "
                                << side << endl;

                            counter++;
                        }
                    continue;
                }
                case 5:
                case 6:
                {
                    // Front/Back
                    int j = (side - 5) * y_elem;
                    for (int k = 0; k < z_elem; k++)
                        for (int i = 0; i < x_elem; i++)
                        {
                            out << (i + j * x_n + k * x_n * y_n) << " " << (i + 1 + j * x_n + k * x_n * y_n) << " "
                                << (i + j * x_n + (k + 1) * x_n * y_n) << " " << (i + 1 + j * x_n + (k + 1) * x_n * y_n) << " "
                                << side << endl;

                            counter++;
                        }
                    continue;
                }
                }
            }
            out.close();
            ifstream in(filename);
            string content((istreambuf_iterator<char>(in)),
                           istreambuf_iterator<char>());
            in.close();

            ofstream fout(filename);
            fout << counter << endl
                 << content;
        }
    }

    // Вспомогательная функция для скалярного произведения
    static double dotProduct(const vector<double> &a, const vector<double> &b)
    {
        double result = 0.0;
        for (size_t i = 0; i < a.size(); ++i)
        {
            result += a[i] * b[i];
        }
        return result;
    }
    static double vectorNorm(const vector<double> &v)
    {
        return sqrt(dotProduct(v, v));
    }

    // Решение СЛАУ методом сопряженных градиентов
    vector<double> solveConjugateGradient(double eps, int max_iter)
    {
        vector<double> x(n, 0.0); // начальное приближение
        vector<double> r(n), p(n), Ap(n);

        // Вычисляем начальную невязку: r = b - Ax (где b - вектор f)
        r = gm * x;
        for (int i = 0; i < n; i++)
            r[i] = f[i] - r[i];
        p = r;

        double r_old = dotProduct(r, r);
        if (r_old == 0.0)
            return x;

        for (int iter = 0; iter < max_iter; iter++)
        {
            Ap = gm * p;
            double denom = dotProduct(p, Ap);
            if (abs(denom) < 1e-16)
                break; // избегаем деления на 0

            double alpha = r_old / denom;
            for (int i = 0; i < n; i++)
                x[i] += alpha * p[i];
            for (int i = 0; i < n; i++)
                r[i] -= alpha * Ap[i];

            double r_new = dotProduct(r, r);
            if (sqrt(r_new) < eps)
            {
                cout << "Converged in " << iter + 1 << " iterations\n";
                return x;
            }

            double beta = r_new / r_old;
            for (int i = 0; i < n; i++)
                p[i] = r[i] + beta * p[i];
            r_old = r_new;
        }

        cout << "Did not converge in " << max_iter << " iterations\n";
        return x;
    }
};