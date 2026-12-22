#include "special_matrix.hpp"

#define SIPG_PENALTY 2.0

namespace dG_FEM
{
    // Возвращает точки и веса квадратуры Гаусса-Лежандра на отрезке [0, 1]
    std::pair<std::vector<double>, std::vector<double>> getGaussLegendrePoints(int n)
    {
        if (n < 1)
            throw std::invalid_argument("Number of Gauss points must be >= 1");

        switch (n)
        {
        case 1:
            return {
                {0.5},
                {1.0}};

        case 2:
            return {
                {0.211324865405187, 0.788675134594813},
                {0.5, 0.5}};

        case 3:
            return {
                {0.112701665379258, 0.5, 0.887298334620742},
                {5.0 / 18.0, 8.0 / 18.0, 5.0 / 18.0}};

        case 4:
            return {
                {0.069431844202974, 0.330009478207572, 0.669990521792428, 0.930568155797026},
                {0.173927422568727, 0.326072577431273, 0.326072577431273, 0.173927422568727}};

        case 5:
            return {
                {0.046910077030668, 0.230765344947159, 0.5, 0.769234655052841, 0.953089922969332},
                {0.118463442528094, 0.239314335249683, 0.284444444444444, 0.239314335249683, 0.118463442528094}};

        case 6:
            return {
                {0.033765242898424, 0.169395307233133, 0.380690406933133,
                 0.619309593066867, 0.830604692766867, 0.966234757101576},
                {0.085662246189585, 0.180380786524069, 0.233956967286345,
                 0.233956967286345, 0.180380786524069, 0.085662246189585}};
        case 7:
            return {
                {0.0254460438286208, 0.1292344072003028, 0.2970774243113014,
                 0.5,
                 0.7029225756886986, 0.8707655927996972, 0.9745539561713792},
                {0.0647424830844348, 0.1398526957446383, 0.1909150252525594,
                 0.2089795918367347,
                 0.1909150252525594, 0.1398526957446383, 0.0647424830844348}};
        default:
            throw std::invalid_argument("Gauss-Legendre points not tabulated for n = " + std::to_string(n) +
                                        ". Max supported: 7");
        }
    }

    // Конструктор для локальной матрицы фиксированного размера
    LocalMatrix::LocalMatrix(int index, int p) : index(index), Matrix(p, p) {}

    // Заполнение матрицы диффузии
    void LocalMatrix::fillDiffusionVolume(const Grid &grid, double t, const Problem &problem)
    {
        // Получаем элемент по индексу
        const Element &element = grid.elements[index];
        double x0 = grid.nodes[element.get_node_indices()[0]].get_coordinate();

        int p = element.get_order();

        auto [gauss_points, weights] = getGaussLegendrePoints(p + 2);

        for (int q = 0; q < (int)gauss_points.size(); ++q)
        {
            double xi = gauss_points[q];
            double weight = weights[q];
            // Вычисляем градиенты базисных функций
            std::vector<double> dN_dxi(p + 1);
            for (int ii = 0; ii < p + 1; ii++)
                dN_dxi[ii] = element.grad_of_i_func(ii, xi);

            double detJ = element.computeJacobi(grid.nodes);

            double invJ = 1.0 / detJ;

            double x_phys = x0 + xi * detJ;

            double lambda_val = problem.diffusion(element.get_area(), x_phys);

            // Умножаем на коэффициент и добавляем к data
            double factor = lambda_val * invJ * weight;
            for (int ii = 0; ii < p + 1; ii++)
                for (int jj = 0; jj < p + 1; jj++)
                    data[ii][jj] += dN_dxi[ii] * dN_dxi[jj] * factor;
        }
    }

    // Заполнение матрицы конвекции для dG
    void LocalMatrix::fillConvectionVolume(const Grid &grid, const Problem &problem)
    {
        const Element &elem = grid.elements[index];

        auto node_indices = elem.get_node_indices();
        const auto &nodes = grid.nodes;
        double x0 = nodes[node_indices[0]].get_coordinate();

        double detJ = elem.computeJacobi(grid.nodes);
        int p = elem.get_order();
        auto [gauss_points, weights] = getGaussLegendrePoints(p + 3);

        for (int q = 0; q < (int)gauss_points.size(); ++q)
        {
            double xi = gauss_points[q];
            double weight = weights[q];
            double x_phys = x0 + xi * detJ;

            for (int i = 0; i < p + 1; ++i)
            {
                double phi_i = elem.value_of_i_func(i, xi);
                for (int j = 0; j < p + 1; ++j)
                {
                    double dphi_j = elem.grad_of_i_func(j, xi) / detJ; // физическая производная
                    data[i][j] += problem.drift(x_phys) * dphi_j * phi_i * detJ * weight;
                }
            }
        }
    }

    void LocalMatrix::fillMassMatrix(const Grid &grid, const Problem &problem)
    {
        // Получаем элемент по индексу
        const Element &element = grid.elements[index];

        int p = element.get_order();
        auto [gauss_points, weights] = getGaussLegendrePoints(p + 2);
        double x0 = grid.nodes[element.get_node_indices()[0]].get_coordinate();

        for (int q = 0; q < (int)gauss_points.size(); ++q)
        {
            double xi = gauss_points[q];
            double weight = weights[q];

            std::vector<double> N(p + 1);
            for (int ii = 0; ii < p + 1; ii++)
                N[ii] = element.value_of_i_func(ii, xi);

            double detJ = element.computeJacobi(grid.nodes);

            double factor = problem.reaction(element.get_area(), x0 + xi * detJ) * detJ * weight;
            for (int ii = 0; ii < p + 1; ii++)
                for (int jj = 0; jj < p + 1; jj++)
                    data[ii][jj] += N[ii] * N[jj] * factor;
        }
    }

    void LocalMatrix::fillPureMassMatrix(const Grid &grid)
    {
        // Получаем элемент по индексу
        const Element &element = grid.elements[index];

        int p = element.get_order();
        auto [gauss_points, weights] = getGaussLegendrePoints(p + 2);
        double x0 = grid.nodes[element.get_node_indices()[0]].get_coordinate();

        for (int q = 0; q < (int)gauss_points.size(); ++q)
        {
            double xi = gauss_points[q];
            double weight = weights[q];

            std::vector<double> N(p + 1);
            for (int ii = 0; ii < p + 1; ii++)
                N[ii] = element.value_of_i_func(ii, xi);

            double detJ = element.computeJacobi(grid.nodes);

            double factor = detJ * weight;
            for (int ii = 0; ii < p + 1; ii++)
                for (int jj = 0; jj < p + 1; jj++)
                    data[ii][jj] += N[ii] * N[jj] * factor;
        }
    }

    GlobalMatrix::GlobalMatrix(const Grid &grid)
    {
        n = grid.nodes.size();
        build_matrix_portrait(grid);
    }

    GlobalMatrix::GlobalMatrix(const SparseMatrix &other) : SparseMatrix(other) {}

    GlobalMatrix::GlobalMatrix(int size)
    {
        n = size;
        row_ptr.resize(n + 1, 0);
    }

    GlobalMatrix &GlobalMatrix::operator=(const GlobalMatrix &other)
    {
        if (this != &other)
        {
            // Call parent class assignment operator
            SparseMatrix::operator=(other);
        }
        return *this;
    }

    GlobalMatrix &GlobalMatrix::operator=(const SparseMatrix &other)
    {
        if (static_cast<SparseMatrix *>(this) != &other)
        {
            SparseMatrix::operator=(other);
        }
        return *this;
    }

    // Addition assignment operator for GlobalMatrix
    GlobalMatrix &GlobalMatrix::operator+=(const GlobalMatrix &other)
    {
        if (n != other.n)
            throw std::invalid_argument("Matrix dimensions do not match for addition assignment");

        // Call parent class addition operator and assign result
        SparseMatrix result_sparse = static_cast<const SparseMatrix &>(*this) +
                                     static_cast<const SparseMatrix &>(other);

        // Assign the result back to this object
        static_cast<SparseMatrix &>(*this) = result_sparse;

        return *this;
    }

    // Subtraction assignment operator for GlobalMatrix
    GlobalMatrix &GlobalMatrix::operator-=(const GlobalMatrix &other)
    {
        if (n != other.n)
            throw std::invalid_argument("Matrix dimensions do not match for subtraction assignment");

        // Call parent class subtraction operator and assign result
        SparseMatrix result_sparse = static_cast<const SparseMatrix &>(*this) -
                                     static_cast<const SparseMatrix &>(other);

        // Assign the result back to this object
        static_cast<SparseMatrix &>(*this) = result_sparse;

        return *this;
    }

    int GlobalMatrix::get_n() const { return n; }

    void GlobalMatrix::build_matrix_portrait(const Grid &grid)
    {
        // 1. Определяем общее число степеней свободы (DOF)
        int total_dof = 0;
        for (const auto &elem : grid.elements)
            total_dof += elem.get_order() + 1; // p+1 на элемент
        n = total_dof;

        // 2. Временные множества для хранения связей (столбцов) для каждой строки
        std::vector<std::set<int>> connections(n);

        // 3. Внутриэлементные связи (диагональные блоки)
        for (const auto &elem : grid.elements)
        {
            auto dof = elem.get_global_dof(); // вектор размера p+1
            int sz = dof.size();
            for (int i = 0; i < sz; ++i)
            {
                for (int j = 0; j < sz; ++j)
                {
                    connections[dof[i]].insert(dof[j]);
                }
            }
        }

        // 4. Межэлементные связи от внутренних граней (upwind-потоки)
        //    Для каждой пары соседних элементов L и R добавляем все возможные связи
        //    между их степенями свободы (симметрично, чтобы портрет вмещал любые блоки)
        for (int e = 0; e < grid.elements.size() - 1; ++e)
        {
            const auto &L = grid.elements[e];
            const auto &R = grid.elements[e + 1];
            auto dofL = L.get_global_dof();
            auto dofR = R.get_global_dof();
            for (int i = 0; i < dofL.size(); ++i)
            {
                for (int j = 0; j < dofR.size(); ++j)
                {
                    connections[dofL[i]].insert(dofR[j]);
                    connections[dofR[j]].insert(dofL[i]); // для симметрии
                }
            }
        }

        // Преобразование множеств в CSR формат
        row_ptr.resize(n + 1);
        row_ptr[0] = 0;
        for (int i = 0; i < n; ++i)
        {
            row_ptr[i + 1] = row_ptr[i] + connections[i].size();
        }
        col_indices.resize(row_ptr[n]);
        values.resize(row_ptr[n], 0.0);

        int idx = 0;
        for (int i = 0; i < n; ++i)
        {
            for (int col : connections[i])
                col_indices[idx++] = col;
        }
    }
    void GlobalMatrix::add_block(const Matrix &block,
                                 const std::vector<int> &row_dofs,
                                 const std::vector<int> &col_dofs,
                                 double scalar)
    {
        int nr = block.rows();
        int nc = block.cols();
        if (row_dofs.size() < nr || col_dofs.size() < nc)
            throw std::invalid_argument("Not enough indices");

        for (int i = 0; i < nr; ++i)
        {
            int row = row_dofs[i];
            if (row < 0 || row >= n)
                throw std::out_of_range("Row index out of range");

            // Дополнительная проверка валидности row_ptr
            if (row_ptr[row] > row_ptr[row + 1])
                throw std::logic_error("Invalid row_ptr");
            if (row_ptr[row + 1] > (int)this->col_indices.size())
                throw std::out_of_range("row_ptr[row+1] exceeds col_indices size");

            for (int j = 0; j < nc; ++j)
            {
                int col = col_dofs[j];
                if (col < 0 || col >= n)
                    throw std::out_of_range("Column index out of range");

                bool found = false;
                for (int k = row_ptr[row]; k < row_ptr[row + 1]; ++k)
                {
                    if (k >= (int)this->col_indices.size()) // защита
                        throw std::out_of_range("k out of col_indices range");
                    if (this->col_indices[k] == col)
                    {
                        this->values[k] += block[i][j] * scalar;
                        found = true;
                        break;
                    }
                }
                if (!found)
                {
                    std::cerr << "Entry not found: row=" << row << ", col=" << col << std::endl;
                    throw std::runtime_error("Sparse matrix entry not found");
                }
            }
        }
    }

    // Метод для добавления локальной матрицы в глобальную
    void GlobalMatrix::add_local_matrix(const LocalMatrix &local_mat, const std::vector<int> &global_indices, double scalar)
    {
        int n = local_mat.rows();
        for (int i = 0; i < n; ++i)
        {
            int row = global_indices[i];
            for (int j = 0; j < n; ++j)
            {
                int col = global_indices[j];
                double value = local_mat[i][j] * scalar;

                // Находим позицию в глобальной матрице
                for (int k = row_ptr[row]; k < row_ptr[row + 1]; ++k)
                    if (col_indices[k] == col)
                    {
                        values[k] += value;
                        break;
                    }
            }
        }
    }

    // Матрица конвекции (первая производная) + upwind потоки
    void GlobalMatrix::assembleConvectionMatrix(const Grid &grid, double t, const Problem &problem, double scalar)
    {
        // 1. Объёмные интегралы конвекции
        for (int i = 0; i < grid.get_num_elements(); i++)
        {
            Element element = grid.elements[i];
            int nbf = element.get_order() + 1;
            LocalMatrix lm(i, nbf);
            lm.zero();
            lm.fillConvectionVolume(grid, problem);
            this->add_local_matrix(lm, element.get_global_dof(), scalar);
        }

        // 2. Upwind потоки на внутренних гранях
        for (int i = 0; i < grid.elements.size() - 1; ++i)
        {
            const Element &L = grid.elements[i];
            const Element &R = grid.elements[i + 1];
            auto node_indices = L.get_node_indices();
            double x_face = grid.nodes[node_indices[1]].get_coordinate();
            double v_face = problem.drift(x_face);

            if (std::abs(v_face) < 1e-15)
                continue;

            int pL = L.get_order(), pR = R.get_order();

            Matrix block_LL(pL + 1, pL + 1);
            Matrix block_RR(pR + 1, pR + 1);
            Matrix block_RL(pR + 1, pL + 1);
            Matrix block_LR(pL + 1, pR + 1);

            if (v_face > 0)
            {
                for (int r = 0; r <= pR; ++r)
                {
                    double phi_rR = R.value_of_i_func(r, 0.0);
                    for (int c = 0; c <= pR; ++c)
                        block_RR[r][c] += v_face * R.value_of_i_func(c, 0.0) * phi_rR;
                    for (int c = 0; c <= pL; ++c)
                        block_RL[r][c] -= v_face * L.value_of_i_func(c, 1.0) * phi_rR;
                }
            }
            else
            {
                for (int r = 0; r <= pL; ++r)
                {
                    double phi_rL = L.value_of_i_func(r, 1.0);
                    for (int c = 0; c <= pL; ++c)
                        block_LL[r][c] -= v_face * L.value_of_i_func(c, 1.0) * phi_rL;
                    for (int c = 0; c <= pR; ++c)
                        block_LR[r][c] += v_face * R.value_of_i_func(c, 0.0) * phi_rL;
                }
            }

            add_block(block_LL, L.get_global_dof(), L.get_global_dof(), scalar);
            add_block(block_RR, R.get_global_dof(), R.get_global_dof(), scalar);
            add_block(block_RL, R.get_global_dof(), L.get_global_dof(), scalar);
            add_block(block_LR, L.get_global_dof(), R.get_global_dof(), scalar);
        }
    }

    // Матрица жёсткости (вторая производная) + SIPG
    void GlobalMatrix::assembleDeffusionMatrix(const Grid &grid, double t, const Problem &problem, double scalar)
    {
        // 1. Объёмные интегралы диффузии
        for (int i = 0; i < grid.get_num_elements(); i++)
        {
            Element element = grid.elements[i];

            int nbf = element.get_order() + 1;
            LocalMatrix lm(i, nbf);
            lm.zero();
            lm.fillDiffusionVolume(grid, t, problem);
            this->add_local_matrix(lm, element.get_global_dof(), scalar);
        }

        // 2. SIPG слагаемые на внутренних гранях
        for (int i = 0; i < grid.elements.size() - 1; ++i)
        {
            const Element &L = grid.elements[i];
            const Element &R = grid.elements[i + 1];

            auto node_indices_L = L.get_node_indices();
            auto node_indices_R = R.get_node_indices();

            double x_face = grid.nodes[node_indices_L.back()].get_coordinate();

            int pL = L.get_order(), pR = R.get_order();
            double hL = L.computeJacobi(grid.nodes);
            double hR = R.computeJacobi(grid.nodes);
            double h_avg = 0.5 * (hL + hR);
            double lambda_L = problem.diffusion(L.get_area(), x_face);
            double lambda_R = problem.diffusion(R.get_area(), x_face);

            if (std::abs(lambda_L) < 1e-15 && std::abs(lambda_R) < 1e-15)
                continue;

            int p_max = std::max(pL, pR);

            // Коэффициент диффузии на грани.
            // Для положительного коэффициента берём максимум
            // с обеих сторон грани.
            double lambda_face = std::max(lambda_L, lambda_R);

            if (lambda_L < 0.0 || lambda_R < 0.0)
                throw std::runtime_error(
                    "Negative diffusion coefficient at interface");

            // Параметр штрафа SIPG
            double sigma_penalty = SIPG_PENALTY * (p_max + 1) * (p_max + 1);

            // Полный штрафной коэффициент
            double penalty_factor = sigma_penalty * lambda_face / h_avg;

            std::vector<double> phi_L_right(pL + 1), dphi_L_right(pL + 1);
            std::vector<double> phi_R_left(pR + 1), dphi_R_left(pR + 1);
            for (int k = 0; k <= pL; ++k)
            {
                phi_L_right[k] = L.value_of_i_func(k, 1.0);
                dphi_L_right[k] = L.grad_of_i_func(k, 1.0) / hL;
            }
            for (int k = 0; k <= pR; ++k)
            {
                phi_R_left[k] = R.value_of_i_func(k, 0.0);
                dphi_R_left[k] = R.grad_of_i_func(k, 0.0) / hR;
            }

            Matrix block_LL(pL + 1, pL + 1);
            Matrix block_RR(pR + 1, pR + 1);
            Matrix block_RL(pR + 1, pL + 1);
            Matrix block_LR(pL + 1, pR + 1);

            for (int r = 0; r <= pL; ++r)
                for (int c = 0; c <= pL; ++c)
                    block_LL[r][c] += -0.5 * lambda_L * dphi_L_right[c] * phi_L_right[r] - 0.5 * lambda_L * dphi_L_right[r] * phi_L_right[c] + penalty_factor * phi_L_right[c] * phi_L_right[r];

            for (int r = 0; r <= pR; ++r)
                for (int c = 0; c <= pR; ++c)
                    block_RR[r][c] += 0.5 * lambda_R * dphi_R_left[c] * phi_R_left[r] + 0.5 * lambda_R * dphi_R_left[r] * phi_R_left[c] + penalty_factor * phi_R_left[c] * phi_R_left[r];

            for (int r = 0; r <= pR; ++r)
                for (int c = 0; c <= pL; ++c)
                    block_RL[r][c] +=
                        0.5 * lambda_L * dphi_L_right[c] * phi_R_left[r] - 0.5 * lambda_R * dphi_R_left[r] * phi_L_right[c] - penalty_factor * phi_L_right[c] * phi_R_left[r];

            for (int r = 0; r <= pL; ++r)
                for (int c = 0; c <= pR; ++c)
                    block_LR[r][c] +=
                        -0.5 * lambda_R * dphi_R_left[c] * phi_L_right[r] + 0.5 * lambda_L * dphi_L_right[r] * phi_R_left[c] - penalty_factor * phi_R_left[c] * phi_L_right[r];

            add_block(block_LL, L.get_global_dof(), L.get_global_dof(), scalar);
            add_block(block_RR, R.get_global_dof(), R.get_global_dof(), scalar);
            add_block(block_RL, R.get_global_dof(), L.get_global_dof(), scalar);
            add_block(block_LR, L.get_global_dof(), R.get_global_dof(), scalar);
        }
    }

    void GlobalMatrix::assembleReactionMass(const Grid &grid, double t, const Problem &problem, double scalar)
    {
        Element element;
        double sigma_value;
        for (int i = 0; i < grid.get_num_elements(); i++)
        {
            element = grid.elements[i];
            sigma_value = problem.reaction(element.get_area(), t);
            if (sigma_value == 0.0)
                continue;

            int nbf = element.get_order() + 1;
            LocalMatrix lm(i, nbf);
            lm.zero();

            lm.fillMassMatrix(grid, problem);
            this->add_local_matrix(lm, element.get_global_dof(), scalar);
        }
    }

    void GlobalMatrix::assemblePureMass(const Grid &grid, double t, const Problem &problem, double scalar)
    {
        Element element;
        for (int i = 0; i < grid.get_num_elements(); i++)
        {
            element = grid.elements[i];

            int nbf = element.get_order() + 1;
            LocalMatrix lm(i, nbf);
            lm.zero();

            lm.fillPureMassMatrix(grid);
            this->add_local_matrix(lm, element.get_global_dof(), scalar);
        }
    }
} // namespace dG_FEM