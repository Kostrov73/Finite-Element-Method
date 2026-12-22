#include "system.hpp"

#include <spdlog/spdlog.h>
#include <spdlog/sinks/basic_file_sink.h> // Если хотите писать в файл

#define COLOR_RED "\033[31m"
#define COLOR_GREEN "\033[32m"
#define COLOR_RESET "\033[0m"

namespace dG_FEM
{
    System::System(const Grid &gr) : gm(gr), n(gm.get_n()), f(n), solution(n), n_elem(gr.get_num_elements()) {}

    void System::accountingConditions(const Grid &gr, double t)
    {
        // accountingSecondBoundaryConditions(gr);
        // accountingThirdBoundaryConditions(gr);
        // accountingFirstBoundaryConditions(gr, t);
    }

    std::vector<double> System::solveCNStep(const Grid &gr, double t_prev, double t_curr,
                                            const std::vector<double> &u_prev, const Problem &problem,
                                            double tol, int max_iter)
    {
        double dt = t_curr - t_prev;

        GlobalMatrix M(gr), K(gr), R(gr);
        M.assemblePureMass(gr, t_curr, problem);
        K.assembleConvectionMatrix(gr, t_curr, problem);
        K.assembleDeffusionMatrix(gr, t_curr, problem);
        R.assembleReactionMass(gr, t_curr, problem);

        generateAllConditions({{1, 2}, {}, {}});

        // 2. Применяем МАТРИЧНЫЕ части ГУ к K (1 раз, т.к. diffusion и drift константы)
        applyBoundaryConditionsToMatrix(gr, t_curr, K, problem);

        // 3. Считаем ВЕКТОРНЫЕ части ГУ для t_prev и t_curr (усреднение по Кранку-Николсону)
        std::vector<double> f_bc_prev(n, 0.0);
        std::vector<double> f_bc_curr(n, 0.0);
        applyBoundaryConditionsToVector(gr, t_prev, f_bc_prev, problem);
        applyBoundaryConditionsToVector(gr, t_curr, f_bc_curr, problem);

        // 3. Формируем схему Кранка-Николсон
        gm = M + (dt / 2.0) * K + (dt / 2.0) * R;             // левая часть
        GlobalMatrix B = M - (dt / 2.0) * K - (dt / 2.0) * R; // правая часть

        // 4. Собираем источники
        std::vector<double> F_prev = assembleGlobalForce(gr, t_prev, problem);
        std::vector<double> F_curr = assembleGlobalForce(gr, t_curr, problem);

        // 5. Формируем итоговую правую часть
        std::vector<double> Bu = B * u_prev;
        for (int i = 0; i < n; ++i)
            f[i] = Bu[i] + (dt / 2.0) * (F_curr[i] + F_prev[i] + f_bc_curr[i] + f_bc_prev[i]);

        // 6. Решаем систему
        ILU0Preconditioner precon(gm);
        solution = solveGMRES(1e-16, 1000, 20, precon);

        return solution;
    }

    std::vector<double> System::solveGStep(const Grid &gr, double t_prev, double t_curr,
                                           const std::vector<double> &u_prev, const Problem &problem,
                                           double tol, int max_iter)
    {
        double dt = t_curr - t_prev;
        GlobalMatrix M(gr), K(gr), R(gr);
        M.assemblePureMass(gr, t_curr, problem);
        K.assembleConvectionMatrix(gr, t_curr, problem);
        K.assembleDeffusionMatrix(gr, t_curr, problem);
        R.assembleReactionMass(gr, t_curr, problem);

        // Implicit Euler: (M + dt*K + dt*R) u^{n+1} = M u^n + dt*F
        gm = M + dt * K + dt * R; // левая часть
        GlobalMatrix B = M;       // правая часть (только M!)

        std::vector<double> F_curr = assembleGlobalForce(gr, t_curr, problem);
        std::vector<double> Bu = B * u_prev;

        for (int i = 0; i < n; ++i)
            f[i] = Bu[i] + dt * F_curr[i];

        // Граничные условия
        applyBoundaryConditionsToMatrix(gr, t_curr, K, problem);
        std::vector<double> f_bc_curr(n, 0.0);
        applyBoundaryConditionsToVector(gr, t_curr, f_bc_curr, problem);
        for (int i = 0; i < n; ++i)
            f[i] += dt * f_bc_curr[i];

        ILU0Preconditioner precon(gm);
        solution = solveGMRES(1e-14, 1000, 20, precon);
        return solution;
    }

    // Применяет ТОЛЬКО матричные части SIPG Dirichlet и Upwind к матрице K
    // (не зависит от g_val, поэтому вызывается 1 раз за шаг)
    void System::applyBoundaryConditionsToMatrix(const Grid &grid, double t, GlobalMatrix &K, const Problem &problem)
    {
        std::ifstream in("data/boundary_conditions_1.txt");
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
            double lambda_val = problem.diffusion(area, coord);
            if (std::abs(lambda_val) > 1e-15)
            {
                double sigma_penalty = 2.0 * (p + 1) * (p + 1);

                double penalty_factor = sigma_penalty * lambda_val / h;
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
            double v_face = problem.drift(coord);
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
    void System::applyBoundaryConditionsToVector(const Grid &grid, double t, std::vector<double> &f_bc, const Problem &problem)
    {
        std::ifstream in("data/boundary_conditions_1.txt");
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
            double lambda_val = problem.diffusion(area, coord);
            if (std::abs(lambda_val) > 1e-15)
            {
                double g_val = problem.g(area, coord, t);
                double sigma_penalty = 2.0 * (p + 1) * (p + 1);

                double penalty_factor = sigma_penalty * lambda_val / h;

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
            double v_face = problem.drift(coord);
            double vn = v_face * n_face;
            if (std::abs(v_face) > 1e-15 && vn < 0)
            {
                double g_val = problem.g(area, coord, t);
                for (int i = 0; i <= p; ++i)
                {
                    double phi_i = elem->value_of_i_func(i, xi_face);
                    int dof_i = elem->get_global_dof()[i];
                    f_bc[dof_i] += -vn * g_val * phi_i; // ЗАВИСИТ от g_val
                }
            }
        }
    }

    void System::solveStationary(const Grid &gr, double t, const Problem &problem)
    {
        // 1. Собираем матрицы (конвекция, диффузия, масса)
        gm.assembleConvectionMatrix(gr, t, problem);
        gm.assembleDeffusionMatrix(gr, t, problem);
        gm.assembleReactionMass(gr, t, problem);

        // 2. Собираем правую часть (источники)
        f = assembleGlobalForce(gr, t, problem);

        // 3. Добавляем вклады от внешних граней (граничные условия Дирихле)
        accountingConditions(gr, t); // модифицирует gm и f

        // 4. Решаем систему
        ILU0Preconditioner precon(gm); // строим ILU0-разложение
        std::cout << "Sonlving..." << std::endl;
        solution = solveGMRES(1e-14, 1000, 20, precon);
    }

    void System::outputSolutionInFile(const std::string &filename)
    {
        std::ofstream out(filename);
        if (!out.is_open())
        {
            throw std::runtime_error("Не удалось создать файл: " + filename);
        }
        for (double i : solution)
            out << std::setprecision(14) << i << std::endl;
    }

    void System::printRightPart()
    {
        std::cout << std::endl;
        for (auto i : f)
            std::cout << i << " ";
        std::cout << std::endl;
    }

    void System::printGlobalMatrix()
    {
        gm.print();
    }

    void System::printSolution()
    {
        for (auto i : solution)
            std::cout << std::setprecision(14) << i << " ";
        std::cout << std::endl;
    }

    void System::printSolutionWithError(const Grid &grid, double t, const Problem &problem)
    {
        std::cout << "SOLUTION (DG method)" << std::endl;
        std::cout << std::string(85, '=') << std::endl;
        std::cout << std::setw(6) << "DOF"
                  << std::setw(12) << "x"
                  << std::setw(15) << "Numerical"
                  << std::setw(15) << "Analytical"
                  << std::setw(15) << "Error" << std::endl;
        std::cout << std::string(85, '-') << std::endl;

        std::set<int> printed_dofs;

        std::cout << std::fixed;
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
                double ana_sol = problem.exact_solution(x, t);
                double error = fabs(num_sol - ana_sol);

                // Форматированный вывод
                std::cout << std::setw(6) << dof
                          << std::setw(12) << std::setprecision(4) << x
                          << std::setw(15) << std::setprecision(8) << num_sol
                          << std::setw(15) << std::setprecision(8) << ana_sol;

                if (error <= 1e-14)
                    std::cout << std::setw(15) << COLOR_GREEN << std::scientific << std::setprecision(2) << 0.0 << COLOR_RESET << std::endl;
                else
                    std::cout << std::setw(15) << COLOR_RED << std::scientific << std::setprecision(2) << error << COLOR_RESET << std::endl;
                std::cout << std::fixed;
            }
        }
        std::cout << std::string(85, '=') << std::fixed << std::endl;
    }

    double System::computeL2Error(const Grid &grid, double t, const Problem &problem) const
    {
        double error_sq = 0.0;
        double volume = 0.0;

        for (const auto &element : grid.elements)
        {
            int p = element.get_order();

            // ✅ Берём p + 2 точки (или p + 3 для запаса)
            auto [gauss_points, weights] = dG_FEM::getGaussLegendrePoints(p + 2);

            double x_left = grid.nodes[element.get_node_indices()[0]].get_coordinate();
            double detJ = element.computeJacobi(grid.nodes);

            for (int q = 0; q < (int)gauss_points.size(); ++q)
            {
                double xi = gauss_points[q];
                double weight = weights[q];

                // Физическая координата
                double x = x_left + xi * detJ;

                // Точное решение
                double u_exact = problem.exact_solution(x, t);

                // Численное решение
                double u_num = 0.0;
                for (int i = 0; i <= p; ++i)
                {
                    double psi = element.value_of_i_func(i, xi);
                    int dof = element.get_global_dof()[i];
                    u_num += solution[dof] * psi;
                }

                double diff = u_exact - u_num;
                error_sq += diff * diff * weight * detJ;
                volume += weight * detJ;
            }
        }
        return sqrt(error_sq / volume);
    }

    double System::computeTotalMass(
        const Grid &grid,
        const std::vector<double> &solution)
    {
        double mass = 0.0;

        for (const auto &elem : grid.elements)
        {
            int p = elem.get_order();
            auto dof = elem.get_global_dof();
            auto idx = elem.get_node_indices();

            double h = elem.computeJacobi(grid.nodes);

            auto [pts, wts] = getGaussLegendrePoints(p + 2);

            for (size_t q = 0; q < pts.size(); ++q)
            {
                double val = 0.0;

                for (int i = 0; i <= p; ++i)
                    val += solution[dof[i]] * elem.value_of_i_func(i, pts[q]);

                mass += val * wts[q] * h;
            }
        }

        return mass;
    }

    double System::computeL1Error(
        const Grid &grid,
        double t,
        const Problem &problem) const
    {
        double error = 0.0;

        for (const auto &element : grid.elements)
        {
            int p = element.get_order();

            // Квадратура Гаусса
            // Увеличенное число точек полезно для разрывных решений
            auto [gauss_points, weights] =
                getGaussLegendrePoints(p + 3);

            double x_left =
                grid.nodes[element.get_node_indices()[0]].get_coordinate();

            double detJ = element.computeJacobi(grid.nodes);

            for (size_t q = 0; q < gauss_points.size(); ++q)
            {
                double xi = gauss_points[q];
                double weight = weights[q];

                // Физическая координата
                double x = x_left + xi * detJ;

                // Точное решение
                double u_exact = problem.exact_solution(x, t);

                // Численное DG-решение
                double u_num = 0.0;

                for (int i = 0; i <= p; ++i)
                {
                    double psi =
                        element.value_of_i_func(i, xi);

                    int dof = element.get_global_dof()[i];

                    u_num += solution[dof] * psi;
                }

                // Абсолютная ошибка
                error += std::abs(u_exact - u_num) * weight * detJ;
            }
        }

        return error;
    }

    std::vector<double> System::fillRightPart(const Grid &grid, int index, double t, const Problem &problem)
    {
        const Element &element = grid.elements[index];
        int p = element.get_order();

        std::vector<double> res(p + 1, 0.0);

        double x_left = grid.nodes[element.get_node_indices()[0]].get_coordinate();

        // std::vector<double> x_coord;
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
            std::vector<double> psi_values(p + 1);
            for (int i = 0; i < p + 1; i++)
                psi_values[i] = element.value_of_i_func(i, xi);

            // double x_value = x.evaluate(xi);
            double detJ = element.computeJacobi(grid.nodes);

            double x_value = x_left + xi * detJ;

            double f_val = problem.source(x_value, t);
            for (int ii = 0; ii < p + 1; ++ii)
                res[ii] += f_val * psi_values[ii] * weight * detJ;
        }

        return res;
    }

    std::vector<double> System::assembleGlobalForce(const Grid &grid, double t, const Problem &problem)
    {
        std::vector<double> local_force(n, 0.0), return_force(n, 0.0);
        for (int i = 0; i < grid.elements.size(); i++)
        {
            local_force = fillRightPart(grid, i, t, problem);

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
    //     ifstream in("data/boundary_conditions_3.txt");
    //     if (!in.is_open())
    //         throw runtime_error("Не удалось открыть файл: data/boundary_conditions_3.txt");

    //     int num_faces, area;
    //     std::vector<int> nodes(4);
    //     in >> num_faces;

    //     for (int face_idx = 0; face_idx < num_faces; face_idx++)
    //     {
    //         in >> nodes[0] >> nodes[1] >> nodes[2] >> nodes[3] >> area;

    //         Bound bound(nodes);
    //         // Заполняем bound_type и value
    //         determineFaceType(nodes, grid, bound);

    //         std::vector<double> x_coord, y_coord, z_coord, coord(3);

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
    //         std::vector<double> gauss_points = {0.1127016653792583, 0.5, 0.8872983346207417}; // точки для [0,1]
    //         std::vector<double> weights = {5.0 / 18.0, 8.0 / 18.0, 5.0 / 18.0};

    //         double loc_xi1, loc_xi2, weight;
    //         // Для другого метода поменять вес
    //         for (int i = 0; i < 3; i++)
    //             for (int j = 0; j < 3; j++)
    //             {
    //                 // Точки и веса для численного интегрирования по Гауссу
    //                 loc_xi1 = gauss_points[i];
    //                 loc_xi2 = gauss_points[j];

    //                 weight = weights[i] * weights[j];

    //                 std::vector<double> psi_values(4);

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
    //     ifstream in("data/boundary_conditions_2.txt");
    //     if (!in.is_open())
    //         throw runtime_error("Не удалось открыть файл: data/boundary_conditions_2.txt");

    //     int num_faces, area;
    //     std::vector<int> nodes(4);
    //     in >> num_faces;

    //     for (int face_idx = 0; face_idx < num_faces; face_idx++)
    //     {
    //         in >> nodes[0] >> nodes[1] >> nodes[2] >> nodes[3] >> area;

    //         Bound bound(nodes);
    //         // Заполняем bound_type и value
    //         determineFaceType(nodes, grid, bound);

    //         // std::vector<FiniteFunctions> funcs = getGlobalFunctions(grid, nodes);

    //         std::vector<double> x_coord, y_coord, z_coord, coord(3);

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
    //         std::vector<double> gauss_points = {0.1127016653792583, 0.5, 0.8872983346207417}; // точки для [0,1]
    //         std::vector<double> weights = {5.0 / 18.0, 8.0 / 18.0, 5.0 / 18.0};

    //         double loc_xi1, loc_xi2, weight;
    //         // Для другого метода поменять вес
    //         for (int i = 0; i < 3; i++)
    //             for (int j = 0; j < 3; j++)
    //             {
    //                 // Точки и веса для численного интегрирования по Гауссу
    //                 loc_xi1 = gauss_points[i];
    //                 loc_xi2 = gauss_points[j];

    //                 weight = weights[i] * weights[j];

    //                 std::vector<double> psi_values(4);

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

    void System::generateAllConditions(std::vector<std::vector<int>> conditions)
    {
        // out << (x_elem * y_elem) * 2 + (x_elem * z_elem) * 2 + (y_elem * z_elem) * 2 << std::endl;

        for (int ii = 0; ii < 3; ii++)
        {
            std::string filename = "data/boundary_conditions_" + std::to_string((ii + 1)) + ".txt";
            std::ofstream out(filename);
            int counter = 0;
            for (int side : conditions[ii])
            {
                switch (side)
                {
                case 1:
                case 2:
                    // Left/Right
                    {
                        out << n_elem * (side - 1) << " " << side << std::endl;

                        counter++;

                        continue;
                    }
                }
            }
            out.close();
            std::ifstream in(filename);
            std::string content((std::istreambuf_iterator<char>(in)),
                                std::istreambuf_iterator<char>());
            in.close();

            std::ofstream fout(filename);
            fout << counter << std::endl
                 << content;
        }
    }

    // Вспомогательная функция для скалярного произведения
    double System::dotProduct(const std::vector<double> &a, const std::vector<double> &b)
    {
        double result = 0.0;
        for (size_t i = 0; i < a.size(); ++i)
            result += a[i] * b[i];
        return result;
    }

    double System::vectorNorm(const std::vector<double> &drift)
    {
        return sqrt(dotProduct(drift, drift));
    }
} // namespace dG_FEM