#pragma once
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>

#include "special_matrix.cpp"
// #include "bound.cpp"
#include "preconditioner.cpp"

#define COLOR_RED "\033[31m"
#define COLOR_GREEN "\033[32m"
#define COLOR_RESET "\033[0m"

using namespace std;

class System
{
    GlobalMatrix gm;
    int n;

    vector<double> f;
    vector<double> solution;

    int n_elem;

public:
    System(const Grid &gr) : gm(gr), n(gm.get_n()), f(n), solution(n), n_elem(gr.get_num_elements()) {}

    void accountingConditions(const Grid &gr, double t)
    {
        // accountingSecondBoundaryConditions(gr);
        // accountingThirdBoundaryConditions(gr);
        accountingFirstBoundaryConditions(gr, t);
    }

    vector<double> solveStep(const Grid &gr, double t_prev, double t_curr,
                              const vector<double> &u_prev,
                              double tol, int max_iter)
    {
        double dt = t_curr - t_prev;

        GlobalMatrix M(gr), K(gr), R(gr);
        M.assemblePureMass(gr, t_curr);
        K.assembleConvectionMatrix(gr, t_curr);
        K.assembleDeffusionMatrix(gr, t_curr);
        R.assembleReactionMass(gr, t_curr);

        // 2. Применяем МАТРИЧНЫЕ части ГУ к K (1 раз, т.к. lambda и v константы)
        applyBoundaryConditionsToMatrix(gr, t_curr, K);

        // 3. Считаем ВЕКТОРНЫЕ части ГУ для t_prev и t_curr (усреднение по Кранку-Николсону)
        vector<double> f_bc_prev(n, 0.0);
        vector<double> f_bc_curr(n, 0.0);
        applyBoundaryConditionsToVector(gr, t_prev, f_bc_prev);
        applyBoundaryConditionsToVector(gr, t_curr, f_bc_curr);

        // 3. Формируем схему Кранка-Николсон
        gm = M + (dt / 2.0) * K + (dt / 2.0) * R;             // левая часть
        GlobalMatrix B = M - (dt / 2.0) * K - (dt / 2.0) * R; // правая часть

        // 4. Собираем источники
        vector<double> F_prev = assembleGlobalForce(gr, t_prev);
        vector<double> F_curr = assembleGlobalForce(gr, t_curr);

        // 5. Формируем итоговую правую часть
        vector<double> Bu = B * u_prev;
        for (int i = 0; i < n; ++i)
            f[i] = Bu[i] + (dt / 2.0) * (F_curr[i] + F_prev[i] + f_bc_curr[i] + f_bc_prev[i]);

        // 6. Решаем систему
        ILU0Preconditioner precon(gm);
        cout << "Solving..." << endl;
        solution = solveGMRES(1e-15, 1000, 20, precon);

        return solution;
    }

    // Применяет ТОЛЬКО матричные части SIPG Dirichlet и Upwind к матрице K
    // (не зависит от g_val, поэтому вызывается 1 раз за шаг)
    void applyBoundaryConditionsToMatrix(const Grid &grid, double t, GlobalMatrix &K)
    {
        ifstream in("tests/boundary_conditions_1.txt");
        if (!in.is_open())
            return;

        int num_faces, area, node;
        in >> num_faces;

        for (int face_idx = 0; face_idx < num_faces; ++face_idx)
        {
            in >> node >> area;
            double coord = grid.nodes[node].get_coordinate();

            const Element *elem = nullptr;
            for (const auto &e : grid.elements)
            {
                auto nodes = e.get_node_indices();
                if (find(nodes.begin(), nodes.end(), node) != nodes.end())
                {
                    elem = &e;
                    break;
                }
            }
            if (!elem)
                continue;

            double xi_face = (area == 1) ? 0.0 : 1.0;
            double n_face = (area == 1) ? -1.0 : 1.0;
            int p = elem->get_order();
            double h = elem->computeJacobi(grid.nodes);

            // === ДИФФУЗИЯ: матричная часть SIPG Dirichlet ===
            double lambda_val = lambda(elem->get_area(), t);
            if (std::abs(lambda_val) > 1e-15)
            {
                double sigma_penalty = 2.0 * (p + 1) * (p + 1);
                double penalty_factor = sigma_penalty / h;
                LocalMatrix block(p + 1, p + 1);

                for (int i = 0; i <= p; ++i)
                {
                    double phi_i = elem->value_of_i_func(i, xi_face);
                    double dphi_i_dxi = elem->grad_of_i_func(i, xi_face);
                    double dphi_i_dn = n_face * dphi_i_dxi / h;

                    for (int j = 0; j <= p; ++j)
                    {
                        double phi_j = elem->value_of_i_func(j, xi_face);
                        double dphi_j_dxi = elem->grad_of_i_func(j, xi_face);
                        double dphi_j_dn = n_face * dphi_j_dxi / h;

                        // Consistency + Symmetry + Penalty (НЕ зависит от g_val)
                        block[i][j] = -lambda_val * dphi_j_dn * phi_i - lambda_val * dphi_i_dn * phi_j + penalty_factor * phi_j * phi_i;
                    }
                }
                K.add_local_matrix(block, elem->get_global_dof(), 1.0);
            }

            // === КОНВЕКЦИЯ: матричная часть Upwind (входящий поток) ===
            double v_face = v(coord);
            double vn = v_face * n_face;
            if (std::abs(v_face) > 1e-15 && vn < 0)
            {
                LocalMatrix block(p + 1, p + 1);
                for (int i = 0; i <= p; ++i)
                {
                    double phi_i = elem->value_of_i_func(i, xi_face);
                    for (int j = 0; j <= p; ++j)
                    {
                        double phi_j = elem->value_of_i_func(j, xi_face);
                        block[i][j] = -vn * phi_j * phi_i; // НЕ зависит от g_val
                    }
                }
                K.add_local_matrix(block, elem->get_global_dof(), 1.0);
            }
        }
    }

    // Применяет ТОЛЬКО векторные части SIPG Dirichlet и Upwind к вектору f_bc
    // (зависит от g_val, поэтому вызывается для t_prev и t_curr отдельно)
    void applyBoundaryConditionsToVector(const Grid &grid, double t, vector<double> &f_bc)
    {
        ifstream in("tests/boundary_conditions_1.txt");
        if (!in.is_open())
            return;

        int num_faces, area, node;
        in >> num_faces;

        for (int face_idx = 0; face_idx < num_faces; ++face_idx)
        {
            in >> node >> area;
            double coord = grid.nodes[node].get_coordinate();

            const Element *elem = nullptr;
            for (const auto &e : grid.elements)
            {
                auto nodes = e.get_node_indices();
                if (find(nodes.begin(), nodes.end(), node) != nodes.end())
                {
                    elem = &e;
                    break;
                }
            }
            if (!elem)
                continue;

            double xi_face = (area == 1) ? 0.0 : 1.0;
            double n_face = (area == 1) ? -1.0 : 1.0;
            int p = elem->get_order();
            double h = elem->computeJacobi(grid.nodes);

            // === ДИФФУЗИЯ: векторная часть SIPG Dirichlet ===
            double lambda_val = lambda(elem->get_area(), t);
            if (std::abs(lambda_val) > 1e-15)
            {
                double g_val = g(area, coord, t);
                double sigma_penalty = 2.0 * (p + 1) * (p + 1);
                double penalty_factor = sigma_penalty / h;

                for (int i = 0; i <= p; ++i)
                {
                    double phi_i = elem->value_of_i_func(i, xi_face);
                    double dphi_i_dxi = elem->grad_of_i_func(i, xi_face);
                    double dphi_i_dn = n_face * dphi_i_dxi / h;
                    int dof_i = elem->get_global_dof()[i];

                    // Вклад в правую часть (ЗАВИСИТ от g_val)
                    f_bc[dof_i] += -lambda_val * dphi_i_dn * g_val + penalty_factor * g_val * phi_i;
                }
            }

            // === КОНВЕКЦИЯ: векторная часть Upwind (входящий поток) ===
            double v_face = v(coord);
            double vn = v_face * n_face;
            if (std::abs(v_face) > 1e-15 && vn < 0)
            {
                double g_val = g(area, coord, t);
                for (int i = 0; i <= p; ++i)
                {
                    double phi_i = elem->value_of_i_func(i, xi_face);
                    int dof_i = elem->get_global_dof()[i];
                    f_bc[dof_i] += -vn * g_val * phi_i; // ЗАВИСИТ от g_val
                }
            }
        }
    }

    void solveStationary(const Grid &gr, double t)
    {
        // 1. Собираем матрицы (конвекция, диффузия, масса)
        gm.assembleConvectionMatrix(gr, t);
        gm.assembleDeffusionMatrix(gr, t);
        gm.assembleReactionMass(gr, t);

        // 2. Собираем правую часть (источники)
        f = assembleGlobalForce(gr, t);

        // 3. Добавляем вклады от внешних граней (граничные условия Дирихле)
        accountingConditions(gr, t); // модифицирует gm и f

        // 4. Решаем систему
        ILU0Preconditioner precon(gm); // строим ILU0-разложение
        cout << "Sonlving..." << endl;
        solution = solveGMRES(1e-14, 1000, 20, precon);
    }

    void outputSolutionInFile(const string &filename)
    {
        ofstream out(filename);
        if (!out.is_open())
        {
            throw runtime_error("Не удалось создать файл: " + filename);
        }
        for (double i : solution)
            out << setprecision(14) << i << endl;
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
            cout << setprecision(14) << i << " ";
        cout << endl;
    }

    void printSolutionWithError(const Grid &grid, double t)
    {
        cout << "SOLUTION (DG method)" << endl;
        cout << string(85, '=') << endl;
        cout << setw(6) << "DOF"
             << setw(12) << "x"
             << setw(15) << "Numerical"
             << setw(15) << "Analytical"
             << setw(15) << "Error" << endl;
        cout << string(85, '-') << endl;

        set<int> printed_dofs;

        cout << fixed;
        for (const auto &elem : grid.elements)
        {
            auto dof_indices = elem.get_global_dof();
            auto node_indices = elem.get_node_indices();
            int p = elem.get_order();

            // Вычисление координат через отображение xi -> x
            double x_left = grid.nodes[node_indices[0]].get_coordinate();
            double h = elem.computeJacobi(grid.nodes);

            for (int i = 0; i <= p; ++i)
            {
                int dof = dof_indices[i];

                // Пропускаем, если уже выводили этот DOF
                if (printed_dofs.count(dof))
                    continue;
                printed_dofs.insert(dof);

                // Локальная координата i-го узла базиса Лагранжа
                double xi = static_cast<double>(i) / p;

                // Физическая координата через отображение
                double x = x_left + xi * h;

                // Численное и аналитическое решения
                double num_sol = solution[dof];
                double ana_sol = true_function(x, t);
                double error = fabs(num_sol - ana_sol);

                // Форматированный вывод
                cout << setw(6) << dof
                     << setw(12) << setprecision(4) << x
                     << setw(15) << setprecision(8) << num_sol
                     << setw(15) << setprecision(8) << ana_sol;

                if (error <= 1e-14)
                    cout << setw(15) << COLOR_GREEN << scientific << setprecision(2) << 0.0 << COLOR_RESET << endl;
                else
                    cout << setw(15) << COLOR_RED << scientific << setprecision(2) << error << COLOR_RESET << endl;
                cout << fixed;
            }
        }
        cout << string(85, '=') << fixed << endl;
    }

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
        const Element &element = grid.elements[index];
        int p = element.get_order();

        vector<double> res(p + 1, 0.0);

        double x_left = grid.nodes[element.get_node_indices()[0]].get_coordinate();

        // vector<double> x_coord;
        // double coord;

        // for (int node_index : element.get_node_indices())
        // {
        //     coord = grid.get_node(node_index).get_coordinate();
        //     x_coord.push_back(coord);
        // }

        // LagrangeElementFunctions x(p);
        // x.set_coefficients(x_coord);
        auto [gauss_points, weights] = getGaussLegendrePoints(p + 2);

        for (int q = 0; q < (int)gauss_points.size(); ++q)
        {
            double xi = gauss_points[q];
            double weight = weights[q]; // Точки и веса для численного интегрирования по Гауссу

            // Значения базисных функций в точке Гаусса
            vector<double> psi_values(p + 1);
            for (int i = 0; i < p + 1; i++)
                psi_values[i] = element.value_of_i_func(i, xi);

            // double x_value = x.evaluate(xi);
            double detJ = element.computeJacobi(grid.nodes);

            double x_value = x_left + xi * detJ;

            double f_val = right_part(x_value, t);
            for (int ii = 0; ii < p + 1; ++ii)
                res[ii] += f_val * psi_values[ii] * weight * detJ;
        }

        return res;
    }

    vector<double> assembleGlobalForce(const Grid &grid, double t)
    {
        vector<double> local_force(n, 0.0), return_force(n, 0.0);
        for (int i = 0; i < grid.elements.size(); i++)
        {
            local_force = fillRightPart(grid, i, t);

            // Добавление в глобальный вектор
            const Element &element = grid.elements[i];
            for (int j = 0; j < element.get_order() + 1; j++)
            {
                int global_index = element.get_global_dof()[j];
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

        for (int face_idx = 0; face_idx < num_faces; ++face_idx)
        {
            in >> node >> area;
            double coord = grid.nodes[node].get_coordinate();

            // 1. Найти элемент, содержащий этот узел
            const Element *elem = nullptr;
            for (const auto &e : grid.elements)
            {
                auto nodes = e.get_node_indices();
                if (find(nodes.begin(), nodes.end(), node) != nodes.end())
                {
                    elem = &e;
                    break;
                }
            }
            if (!elem)
            {
                cerr << "Warning: узел " << node << " не найден ни в одном элементе\n";
                continue;
            }

            // 2. Определить, левая или правая грань
            double xi_face;
            double n_face; // внешняя нормаль
            if (area == 1)
            {
                xi_face = 0.0;
                n_face = -1.0; // левая грань, нормаль наружу влево
            }
            else if (area == 2)
            {
                xi_face = 1.0;
                n_face = +1.0; // правая грань, нормаль наружу вправо
            }
            else
            {
                continue;
            }

            double v_face = v(coord);
            double vn = v_face * n_face; // v * n
            int p = elem->get_order();
            double h = elem->computeJacobi(grid.nodes);

            // 3. КОНВЕКЦИЯ: Если поток входит (vn < 0), добавляем вклад
            if (std::abs(v_face) > 1e-15 && vn < 0) // Входящий поток
            {
                double g_val = g(area, coord, t);
                LocalMatrix block(p + 1, p + 1);

                for (int i = 0; i <= p; ++i)
                {
                    double phi_i = elem->value_of_i_func(i, xi_face);
                    int dof = elem->get_global_dof()[i];

                    // Вклад в правую часть
                    f[dof] += -vn * g_val * phi_i;

                    // Вклад в матрицу
                    for (int j = 0; j <= p; ++j)
                    {
                        double phi_j = elem->value_of_i_func(j, xi_face);
                        block[i][j] = -vn * phi_j * phi_i;
                    }
                }
                gm.add_local_matrix(block, elem->get_global_dof(), 1.0);
            }

            // 4. ДИФФУЗИЯ: SIPG Dirichlet граничные условия
            double lambda_val = lambda(elem->get_area(), t);
            if (std::abs(lambda_val) > 1e-15)
            {
                double g_val = g(area, coord, t);

                // Параметр штрафа для SIPG
                double sigma_penalty = 2.0 * (p + 1) * (p + 1);
                double penalty_factor = sigma_penalty / h;

                LocalMatrix block(p + 1, p + 1);

                for (int i = 0; i <= p; ++i)
                {
                    double phi_i = elem->value_of_i_func(i, xi_face);
                    double dphi_i_dxi = elem->grad_of_i_func(i, xi_face);
                    double dphi_i_dn = n_face * dphi_i_dxi / h; // производная по нормали
                    int dof_i = elem->get_global_dof()[i];

                    // Вклад в правую часть от SIPG Dirichlet
                    f[dof_i] += -lambda_val * dphi_i_dn * g_val + penalty_factor * g_val * phi_i;

                    // Вклад в матрицу от SIPG
                    for (int j = 0; j <= p; ++j)
                    {
                        double phi_j = elem->value_of_i_func(j, xi_face);
                        double dphi_j_dxi = elem->grad_of_i_func(j, xi_face);
                        double dphi_j_dn = n_face * dphi_j_dxi / h;

                        // Consistency + Symmetry + Penalty
                        block[i][j] = -lambda_val * dphi_j_dn * phi_i - lambda_val * dphi_i_dn * phi_j + penalty_factor * phi_j * phi_i;
                    }
                }
                gm.add_local_matrix(block, elem->get_global_dof(), 1.0);
            }
        }
    }

    void generateAllConditions(vector<vector<int>> conditions)
    {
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
                        out << n_elem * (side - 1) << " " << side << endl;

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
            result += a[i] * b[i];
        return result;
    }

    static double vectorNorm(const vector<double> &v)
    {
        return sqrt(dotProduct(v, v));
    }

    vector<double> solveGMRES(double eps, int max_iter, int m);
    vector<double> solveGMRES(double eps, int max_iter, int m, ILU0Preconditioner &M);
};