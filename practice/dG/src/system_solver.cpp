#include "system.hpp"

namespace dG_FEM
{
    // ---------- GMRES(m) с ПРАВЫМ предобуславливанием ----------
    std::vector<double> System::solveGMRES(double eps, int max_iter, int m, ILU0Preconditioner &M)
    {
        std::vector<double> x(n, 0.0);
        double f_norm = vectorNorm(f);
        if (f_norm < 1e-16)
            return x;

        for (int outer = 0; outer < max_iter; ++outer)
        {
            // 1. Вычисляем начальную невязку r = f - A*x
            std::vector<double> r(n);
            std::vector<double> Ax = gm * x;
            for (int i = 0; i < n; ++i)
                r[i] = f[i] - Ax[i];

            double beta = vectorNorm(r);
            if (beta / f_norm < eps)
            {
                std::cout << "GMRES converged in " << outer << " restart(s)\n";
                return x;
            }

            // Подпространство Крылова
            std::vector<std::vector<double>> V(m + 1, std::vector<double>(n, 0.0));
            std::vector<std::vector<double>> H(m + 1, std::vector<double>(m, 0.0));
            std::vector<double> g(m + 1, 0.0);
            std::vector<double> cs(m, 0.0), sn(m, 0.0);
            std::vector<double> y(m, 0.0);

            for (int i = 0; i < n; ++i)
                V[0][i] = r[i] / beta;
            g[0] = beta;

            int k;
            for (k = 0; k < m; ++k)
            {
                // ✅ ПРАВОЕ ПРЕДОБУСЛАВЛИВАНИЕ: w = A * M^{-1} * V[k]
                std::vector<double> z(n);
                M.solve(V[k], z);               // z = M^{-1} * V[k]
                std::vector<double> w = gm * z; // w = A * z

                // Ортогонализация (модифицированный Грама–Шмидта)
                for (int j = 0; j <= k; ++j)
                {
                    H[j][k] = dotProduct(w, V[j]);
                    for (int i = 0; i < n; ++i)
                        w[i] -= H[j][k] * V[j][i];
                }

                H[k + 1][k] = vectorNorm(w);
                if (H[k + 1][k] > 1e-30)
                {
                    for (int i = 0; i < n; ++i)
                        V[k + 1][i] = w[i] / H[k + 1][k];
                }
                else
                {
                    break; // Базис закончился
                }

                // Применяем накопленные вращения Гивенса
                for (int j = 0; j < k; ++j)
                {
                    double temp = cs[j] * H[j][k] + sn[j] * H[j + 1][k];
                    H[j + 1][k] = -sn[j] * H[j][k] + cs[j] * H[j + 1][k];
                    H[j][k] = temp;
                }

                // Новое вращение
                double h_kk = H[k][k];
                double h_k1k = H[k + 1][k];
                double rho = sqrt(h_kk * h_kk + h_k1k * h_k1k);
                if (rho > 1e-30)
                {
                    cs[k] = h_kk / rho;
                    sn[k] = h_k1k / rho;
                }
                else
                {
                    cs[k] = 1.0;
                    sn[k] = 0.0;
                }

                H[k][k] = cs[k] * h_kk + sn[k] * h_k1k;
                H[k + 1][k] = 0.0;

                double gk = g[k];
                double gk1 = g[k + 1];
                g[k] = cs[k] * gk + sn[k] * gk1;
                g[k + 1] = -sn[k] * gk + cs[k] * gk1;

                if (fabs(g[k + 1]) / f_norm < eps)
                {
                    k++;
                    break;
                }
            }

            // Решаем верхнетреугольную H(0:k,0:k) * y = g(0:k)
            for (int i = k - 1; i >= 0; --i)
            {
                y[i] = g[i];
                for (int j = i + 1; j < k; ++j)
                    y[i] -= H[i][j] * y[j];
                y[i] /= (fabs(H[i][i]) > 1e-30) ? H[i][i] : 1.0;
            }

            // бновление решения с учетом правого предобуславливателя:
            // x_new = x_old + M^{-1} * V * y
            std::vector<double> correction(n, 0.0);
            for (int i = 0; i < k; ++i)
                for (int j = 0; j < n; ++j)
                    correction[j] += y[i] * V[i][j];

            std::vector<double> delta_x(n);
            M.solve(correction, delta_x); // delta_x = M^{-1} * correction

            for (int j = 0; j < n; ++j)
                x[j] += delta_x[j];

            // Вычисляем фактическую невязку для контроля
            std::vector<double> new_r = gm * x;
            for (int i = 0; i < n; ++i)
                new_r[i] = f[i] - new_r[i];

            double residual = vectorNorm(new_r);
            if (residual / f_norm < eps)
            {
                std::cout << "GMRES converged after " << outer + 1 << " restart(s)\n";
                return x;
            }
        }
        std::cerr << "GMRES did not converge\n";
        return x;
    }

    std::vector<double> System::solveGMRES(double eps, int max_iter, int restart)
    {
        // Проверка на пустую правую часть
        double f_norm = vectorNorm(f);
        if (f_norm < 1e-16)
        {
            return std::vector<double>(n, 0.0);
        }

        std::vector<double> x(n, 0.0); // начальное приближение

        // Внешний цикл рестартов
        for (int outer = 0; outer < max_iter; ++outer)
        {
            // Вычисляем невязку r = f - A*x
            std::vector<double> r(n);
            std::vector<double> Ax = gm * x; // умножение матрицы на вектор
            for (int i = 0; i < n; ++i)
            {
                r[i] = f[i] - Ax[i];
            }

            double beta = vectorNorm(r);
            if (beta / f_norm < eps)
            {
                std::cout << "GMRES converged in " << outer << " restart(s)\n";
                return x;
            }

            // Массивы для подпространства Крылова
            std::vector<std::vector<double>> V(restart + 1, std::vector<double>(n, 0.0));
            std::vector<std::vector<double>> H(restart + 1, std::vector<double>(restart, 0.0));
            std::vector<double> g(restart + 1, 0.0);
            std::vector<double> cs(restart, 0.0), sn(restart, 0.0);
            std::vector<double> y(restart, 0.0);

            // Нормируем начальную невязку
            for (int i = 0; i < n; ++i)
            {
                V[0][i] = r[i] / beta;
            }
            g[0] = beta;

            int k;
            for (k = 0; k < restart; ++k)
            {
                // --- Строим новый базисный вектор ---
                std::vector<double> w = gm * V[k]; // w = A * V[k]

                // Ортогонализация (модифицированный Грама–Шмидта)
                for (int j = 0; j <= k; ++j)
                {
                    H[j][k] = dotProduct(w, V[j]);
                    for (int i = 0; i < n; ++i)
                    {
                        w[i] -= H[j][k] * V[j][i];
                    }
                }
                H[k + 1][k] = vectorNorm(w);
                if (H[k + 1][k] > 1e-30)
                {
                    for (int i = 0; i < n; ++i)
                    {
                        V[k + 1][i] = w[i] / H[k + 1][k];
                    }
                }
                else
                {
                    // Базис закончился – выходим
                    break;
                }

                // --- Применяем вращения Гивенса к H и g ---
                for (int j = 0; j < k; ++j)
                {
                    double temp = cs[j] * H[j][k] + sn[j] * H[j + 1][k];
                    H[j + 1][k] = -sn[j] * H[j][k] + cs[j] * H[j + 1][k];
                    H[j][k] = temp;
                }

                // Вычисляем новые cs, sn для текущего столбца
                double h_kk = H[k][k];
                double h_k1k = H[k + 1][k];
                double rho = sqrt(h_kk * h_kk + h_k1k * h_k1k);
                if (rho > 1e-30)
                {
                    cs[k] = h_kk / rho;
                    sn[k] = h_k1k / rho;
                }
                else
                {
                    cs[k] = 1.0;
                    sn[k] = 0.0;
                }

                // Преобразуем текущий столбец H и вектор g
                H[k][k] = cs[k] * h_kk + sn[k] * h_k1k;
                H[k + 1][k] = 0.0;
                double gk = g[k];
                double gk1 = g[k + 1];
                g[k] = cs[k] * gk + sn[k] * gk1;
                g[k + 1] = -sn[k] * gk + cs[k] * gk1;

                // Проверка сходимости по невязке в подпространстве
                if (fabs(g[k + 1]) / f_norm < eps)
                {
                    k++;
                    break;
                }
            }

            // --- Решаем верхнетреугольную систему H(0:k,0:k) * y = g(0:k) ---
            for (int i = k - 1; i >= 0; --i)
            {
                y[i] = g[i];
                for (int j = i + 1; j < k; ++j)
                {
                    y[i] -= H[i][j] * y[j];
                }
                if (fabs(H[i][i]) > 1e-30)
                {
                    y[i] /= H[i][i];
                }
                else
                {
                    y[i] = 0.0; // предохранитель
                }
            }

            // --- Обновляем решение x = x + V * y ---
            for (int i = 0; i < k; ++i)
            {
                for (int j = 0; j < n; ++j)
                {
                    x[j] += y[i] * V[i][j];
                }
            }

            // --- Вычисляем фактическую невязку (для контроля) ---
            std::vector<double> new_r = gm * x;
            for (int i = 0; i < n; ++i)
            {
                new_r[i] = f[i] - new_r[i];
            }
            double residual = vectorNorm(new_r);
            if (residual / f_norm < eps)
            {
                std::cout << "GMRES converged after " << outer + 1 << " restart(s)\n";
                return x;
            }
        }

        std::cerr << "GMRES did not converge in " << max_iter << " iterations\n";
        return x;
    }
} // namespace dG_FEM