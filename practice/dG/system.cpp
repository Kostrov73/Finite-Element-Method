#pragma once
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>

#include "special_matrix.cpp"
// #include "bound.cpp"

#define COLOR_RED "\033[31m"
#define COLOR_GREEN "\033[32m"
#define COLOR_RESET "\033[0m"

using namespace std;

class System
{
    int n;

    GlobalMatrix gm;
    vector<double> f;
    vector<double> solution;

public:
    System(const Grid &gr) : gm(gr), n(gr.n), f(n), solution(n)
    {
        // gm.assembleGlobalStiffness(gr, t[0]);
        // gm.assembleGlobalMass(gr, t[0]);
        // gm.print();
        // printRightPart();
    }

    void accountingConditions(const Grid &gr, double t)
    {
        // accountingSecondBoundaryConditions(gr);
        // accountingThirdBoundaryConditions(gr);
        accountingFirstBoundaryConditions(gr, t);
        // gm.print();
        // printRightPart();
    }

    vector<double> solveStep(const Grid &gr, double t_prev, double t_curr,
                             const vector<double> &u_prev,
                             double tol, int max_iter) 
    {
        double dt = t_curr - t_prev;

        GlobalMatrix M(gr), K(gr);
        M.assembleGlobalMass(gr, t_curr);
        K.assembleGlobalStiffness(gr, t_curr);

        gm = M + (dt / 2.0) * K; // левая часть
        GlobalMatrix B = M - (dt / 2.0) * K; // часть правой части

        vector<double> F_prev = assembleGlobalForce(gr, t_prev);
        vector<double> F_curr = assembleGlobalForce(gr, t_curr);

        vector<double> Bu = B * u_prev;
        for (int i = 0; i < n; ++i)
            f[i] = Bu[i] + (dt / 2.0) * (F_curr[i] + F_prev[i]);

        accountingConditions(gr, t_curr);

        return solveConjugateGradient(tol, max_iter);
    }

    void outputSolutionInFile(const string &filename)
    {
        ofstream out(filename);
        if (!out.is_open())
        {
            throw runtime_error("Не удалось создать файл: " + filename);
        }
        for (double i : solution)
            out << setprecision(15) << i << endl;
    }

    void printRightPart()
    {
        cout << endl;
        for (auto i : f)
            cout << i << " ";
        cout << endl;
    }

    void printGlobalMatrix()
    {
        gm.print();
    }

    void printSolution()
    {
        for (auto i : solution)
            cout << setprecision(15) << i << " ";
        cout << endl;
    }

    // void printSolutionWithError(const Grid &grid)
    // {
    //     cout << "SOLUTION" << endl;
    //     cout << setw(2) << "Node"
    //          << setw(15) << "Numerical" << setw(15) << "Analytical"
    //          << setw(10) << "Error" << endl;
    //     cout << string(70, '-') << endl;

    //     for (int i = 0; i < solution.size(); i++)
    //     {
    //         const Node &n = grid.nodes[i];
    //         double AS = true_function(n.get_coordinate());
    //         double error = fabs(solution[i] - AS);

    //         if (error <= 1e-14)
    //             error = 0;

    //         cout << fixed << setw(4) << i << " &"
    //              << setw(10) << setprecision(3) << solution[i] << " &"
    //              << setw(15) << AS << " &";

    //         char a = 92;
    //         if (error == 0)
    //             cout << COLOR_GREEN << setw(15) << scientific << setprecision(2) << error << COLOR_RESET << endl;
    //         else
    //         {
    //             cout << COLOR_RED << setw(15) << scientific << setprecision(2) << error << COLOR_RESET << endl;
    //         }
    //     }
    // }

    // double compute_l2_error(const Grid &grid) const
    // {
    //     double error_sq = 0.0;
    //     double volume = 0.0;

    //     // 3-точечная квадратура для вычисления ошибки
    //     const vector<double> gauss_points = {0.06943184420297371,
    //                                          0.33000947820757187,
    //                                          0.6699905217924281,
    //                                          0.9305681557970263};
    //     const vector<double> w = {0.17392742256872692,
    //                               0.32607257743127308,
    //                               0.32607257743127308,
    //                               0.17392742256872692};

    //     for (const auto &element : grid.elements)
    //     {
    //         vector<double> x_coord;
    //         double coord;

    //         for (int node_index : element.get_node_indexes())
    //         {
    //             coord = grid.nodes[node_index].get_coordinate();
    //             x_coord.push_back(coord);
    //         }

    //         FiniteElementFunctions x;
    //         FiniteElementFunctions y;
    //         FiniteElementFunctions z;
    //         x.set_coefficients(x_coord);

    //         for (int i = 0; i < 4; i++)
    //         {
    //             for (int j = 0; j < 4; j++)
    //             {
    //                 for (int k = 0; k < 4; k++)
    //                 {
    //                     double xi = gauss_points[i];
    //                     double eta = gauss_points[j];
    //                     double zeta = gauss_points[k];
    //                     double weight = w[i] * w[j] * w[k];

    //                     // Точное решение
    //                     double x_value = x.value_with_coef(xi);
    //                     double u_exact = true_function(x_value);

    //                     // Численное решение
    //                     double u_num = 0.0;
    //                     for (int ii = 0; ii < 8; ii++)
    //                     {
    //                         int node_idx = element.get_node_indexes()[ii];
    //                         double psi = element.value_of_i_func(ii, xi);
    //                         u_num += solution[node_idx] * psi;
    //                     }

    //                     // Матрица Якоби и определитель
    //                     double detJ = element.computeJacobi(grid.nodes);

    //                     double diff = u_exact - u_num;
    //                     error_sq += diff * diff * weight * detJ;
    //                     volume += weight * detJ;
    //                 }
    //             }
    //         }
    //     }

    //     return sqrt(error_sq / volume);
    // }

    vector<double> fillRightPart(const Grid &grid, int index, double t)
    {
        vector<double> res(2);

        const Element &element = grid.elements[index];

        vector<double> x_coord;
        double coord;

        for (int node_index : element.get_node_indexes())
        {
            coord = grid.get_node(node_index).get_coordinate();
            x_coord.push_back(coord);
        }

        FiniteElementFunctions x;
        x.set_coefficients(x_coord);
        // Численное интегрирование (квадратура Гаусса 2)
        vector<double> gauss_points = {0.211324865405187, 0.788675134594813}; // точки для [0,1]
        vector<double> weights = {0.5, 0.5};
        for (double xi : gauss_points)
        {
            // Точки и веса для численного интегрирования по Гауссу
            // double xi = gauss_points[i];
            // Для другого метода поменять вес
            double weight = 0.5;

            // Значения базисных функций в точке Гаусса
            vector<double> psi_values(2);
            for (int i = 0; i < 2; i++)
                psi_values[i] = element.value_of_i_func(i, xi);

            double x_value = x.value_with_coef(xi);

            double detJ = element.computeJacobi(grid.nodes);

            double f_val = right_part(x_value, t);
            for (int ii = 0; ii < 2; ++ii)
                res[ii] += f_val * psi_values[ii] * weight * detJ;
        }

        return res;
    }

    vector<double> assembleGlobalForce(const Grid &grid, double t)
    {
        vector<double> local_force, return_force(grid.nodes.size(), 0.0);
        for (int i = 0; i < grid.elements.size(); i++)
        {
            local_force = fillRightPart(grid, i, t);

            // Добавление в глобальный вектор
            const Element &element = grid.elements[i];
            for (int j = 0; j < 2; j++)
            {
                int global_index = element.get_node_indexes()[j];
                return_force[global_index] += local_force[j];
            }
        }
        return return_force;
    }

    // void accountingThirdBoundaryConditions(const Grid &grid)
    // {
    //     ifstream in("tests/boundary_conditions_3.txt");
    //     if (!in.is_open())
    //         throw runtime_error("Не удалось открыть файл: tests/boundary_conditions_3.txt");

    //     int num_faces, area;
    //     vector<int> nodes(4);
    //     in >> num_faces;

    //     for (int face_idx = 0; face_idx < num_faces; face_idx++)
    //     {
    //         in >> nodes[0] >> nodes[1] >> nodes[2] >> nodes[3] >> area;

    //         Bound bound(nodes);
    //         // Заполняем bound_type и value
    //         determineFaceType(nodes, grid, bound);

    //         vector<double> x_coord, y_coord, z_coord, coord(3);

    //         for (int node_index : nodes)
    //         {
    //             coord = grid.nodes[node_index].get_coordinate();
    //             x_coord.push_back(coord[0]);
    //             y_coord.push_back(coord[1]);
    //             z_coord.push_back(coord[2]);
    //         }

    //         FiniteBoundFunctions x;
    //         x.set_coefficients(x_coord);

    //         // Численное интегрирование (квадратура Гаусса 3×3×3)
    //         vector<double> gauss_points = {0.1127016653792583, 0.5, 0.8872983346207417}; // точки для [0,1]
    //         vector<double> weights = {5.0 / 18.0, 8.0 / 18.0, 5.0 / 18.0};

    //         double loc_xi1, loc_xi2, weight;
    //         // Для другого метода поменять вес
    //         for (int i = 0; i < 3; i++)
    //             for (int j = 0; j < 3; j++)
    //             {
    //                 // Точки и веса для численного интегрирования по Гауссу
    //                 loc_xi1 = gauss_points[i];
    //                 loc_xi2 = gauss_points[j];

    //                 weight = weights[i] * weights[j];

    //                 vector<double> psi_values(4);

    //                 //  Значения базисных функций в точке Гаусса
    //                 for (int ii = 0; ii < 4; ii++)
    //                     psi_values[ii] = bound.value_of_i_func(ii, {loc_xi1, loc_xi2});

    //                 Matrix J_matrix = bound.computeJacobi(grid.nodes, {loc_xi1, loc_xi2});

    //                 // J_matrix.print();
    //                 double detJ = J_matrix.determinant();

    //                 double x_value = x.value_with_coef({loc_xi1, loc_xi2});
    //                 double y_value = y.value_with_coef({loc_xi1, loc_xi2});
    //                 double z_value = z.value_with_coef({loc_xi1, loc_xi2});

    //                 double factor_m = alpha(area, {x_value, y_value, z_value}) * weight * abs(detJ);
    //                 double factor_v = beta(area, {x_value, y_value, z_value}) * weight * abs(detJ);

    //                 for (int ii = 0; ii < 4; ii++)
    //                 {
    //                     f[nodes[ii]] += psi_values[ii] * factor_v;
    //                     for (int jj = 0; jj < 4; jj++)
    //                         gm.add_to(nodes[ii], nodes[jj], psi_values[ii] * psi_values[jj] * factor_m);
    //                 }
    //             }
    //     }
    // }

    // void accountingSecondBoundaryConditions(const Grid &grid)
    // {
    //     ifstream in("tests/boundary_conditions_2.txt");
    //     if (!in.is_open())
    //         throw runtime_error("Не удалось открыть файл: tests/boundary_conditions_2.txt");

    //     int num_faces, area;
    //     vector<int> nodes(4);
    //     in >> num_faces;

    //     for (int face_idx = 0; face_idx < num_faces; face_idx++)
    //     {
    //         in >> nodes[0] >> nodes[1] >> nodes[2] >> nodes[3] >> area;

    //         Bound bound(nodes);
    //         // Заполняем bound_type и value
    //         determineFaceType(nodes, grid, bound);

    //         // vector<FiniteFunctions> funcs = getGlobalFunctions(grid, nodes);

    //         vector<double> x_coord, y_coord, z_coord, coord(3);

    //         for (int node_index : nodes)
    //         {
    //             coord = grid.nodes[node_index].get_coordinate();
    //             x_coord.push_back(coord[0]);
    //             y_coord.push_back(coord[1]);
    //             z_coord.push_back(coord[2]);
    //         }

    //         FiniteBoundFunctions x;
    //         FiniteBoundFunctions y;
    //         FiniteBoundFunctions z;
    //         x.set_coefficients(x_coord);
    //         y.set_coefficients(y_coord);
    //         z.set_coefficients(z_coord);

    //         // Численное интегрирование (квадратура Гаусса 3×3×3)
    //         vector<double> gauss_points = {0.1127016653792583, 0.5, 0.8872983346207417}; // точки для [0,1]
    //         vector<double> weights = {5.0 / 18.0, 8.0 / 18.0, 5.0 / 18.0};

    //         double loc_xi1, loc_xi2, weight;
    //         // Для другого метода поменять вес
    //         for (int i = 0; i < 3; i++)
    //             for (int j = 0; j < 3; j++)
    //             {
    //                 // Точки и веса для численного интегрирования по Гауссу
    //                 loc_xi1 = gauss_points[i];
    //                 loc_xi2 = gauss_points[j];

    //                 weight = weights[i] * weights[j];

    //                 vector<double> psi_values(4);

    //                 //  Значения базисных функций в точке Гаусса
    //                 for (int ii = 0; ii < 4; ii++)
    //                     psi_values[ii] = bound.value_of_i_func(ii, {loc_xi1, loc_xi2});

    //                 Matrix J_matrix = bound.computeJacobi(grid.nodes, {loc_xi1, loc_xi2});

    //                 // J_matrix.print();
    //                 double detJ = J_matrix.determinant();

    //                 double x_value = x.value_with_coef({loc_xi1, loc_xi2});
    //                 double y_value = y.value_with_coef({loc_xi1, loc_xi2});
    //                 double z_value = z.value_with_coef({loc_xi1, loc_xi2});

    //                 double factor = teta(area, {x_value, y_value, z_value}) * weight * abs(detJ);
    //                 for (int ii = 0; ii < 4; ii++)
    //                     f[nodes[ii]] += psi_values[ii] * factor;
    //             }
    //     }
    // }

    void accountingFirstBoundaryConditions(const Grid &grid, double t)
    {
        ifstream in("tests/boundary_conditions_1.txt");
        if (!in.is_open())
            throw runtime_error("Не удалось открыть файл: tests/boundary_conditions_1.txt");

        int num_faces, area;
        int node;
        in >> num_faces;

        for (int face_idx = 0; face_idx < num_faces; face_idx++)
        {
            in >> node >> area;

            double coord = grid.nodes[node].get_coordinate();
            // Получаем значение граничного условия для данной области
            double boundary_value = g(area, coord, t);
            // Обнуляем строку и столбец в матрице
            for (int other_node = 0; other_node < n; other_node++)

                if (other_node != node)
                {
                    f[other_node] -= gm.get(other_node, node) * boundary_value;
                    gm.set_to(node, other_node, 0.0);
                    gm.set_to(other_node, node, 0.0);

                    // Устанавливаем диагональ и правую часть для граничного узла
                    gm.set_to(node, node, 1.0);
                    f[node] = boundary_value;
                }
        }
    }

    void generateAllConditions(vector<vector<int>> conditions)
    {
        int n_elem = n - 1;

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
                    // Left/Right
                    {
                        out << (n - 1) * (side - 1) << " " << side << endl;

                        counter++;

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