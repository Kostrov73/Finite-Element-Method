#include <iostream>
#include <vector>
#include <unordered_map>
#include <cmath>
#include <stdexcept>

#include "system.cpp"

using namespace std;

vector<double> System::solveLU(double tol)
{
    Matrix M = toDenseMatrix(gm);

    double *A = new double[n * n];
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            A[i * n + j] = M[i][j];

    vector<int> piv(n);
    for (int i = 0; i < n; ++i)
        piv[i] = i;

    const int NB = 256;
    for (int k = 0; k < n; k += NB)
    {
        int k_end = min(k + NB, n);
        for (int j = k; j < k_end; ++j)
        {
            double max_val = fabs(A[j * n + j]);
            int max_row = j;
            for (int i = j + 1; i < n; ++i)
            {
                double v = fabs(A[i * n + j]);
                if (v > max_val)
                {
                    max_val = v;
                    max_row = i;
                }
            }
            if (max_val < tol)
                throw runtime_error("Singular pivot at row " + to_string(j));

            if (max_row != j)
            {
                for (int col = 0; col < n; ++col)
                    swap(A[j * n + col], A[max_row * n + col]);
                swap(piv[j], piv[max_row]);
            }
            double diag = A[j * n + j];
#pragma omp parallel for
            for (int i = j + 1; i < n; ++i)
                A[i * n + j] /= diag;

#pragma omp parallel for collapse(2)
            for (int i = j + 1; i < n; ++i)
            {
                double factor = A[i * n + j];
                for (int col = j + 1; col < n; ++col)
                    A[i * n + col] -= factor * A[j * n + col];
            }
        }
    }

    vector<double> b_perm(n);
    for (int i = 0; i < n; ++i)
        b_perm[i] = f[piv[i]];

    vector<double> y(n);
    for (int i = 0; i < n; ++i)
    {
        double sum = 0.0;
        for (int j = 0; j < i; ++j)
            sum += A[i * n + j] * y[j];
        y[i] = b_perm[i] - sum;
    }

    vector<double> x(n);
    for (int i = n - 1; i >= 0; --i)
    {
        double sum = 0.0;
        for (int j = i + 1; j < n; ++j)
            sum += A[i * n + j] * x[j];
        x[i] = (y[i] - sum) / A[i * n + i];
    }

    delete[] A;
    return x;
}

vector<double> System::solveCGM(double eps, int max_iter)
{
    vector<double> r(n), p(n), Ap(n), res(n);
    r = gm * res;
    for (int i = 0; i < n; i++)
        r[i] = f[i] - r[i];
    p = r;
    double r_old = dotProduct(r, r);
    if (r_old == 0.0)
        return res;

    for (int iter = 0; iter < max_iter; iter++)
    {
        Ap = gm * p;
        double denom = dotProduct(p, Ap);
        if (fabs(denom) < 1e-30)
        {
            cout << "Warning: denominator too small in CG" << endl;
            return res;
        }
        double alpha = r_old / denom;
        for (int i = 0; i < n; i++)
            res[i] += alpha * p[i];
        for (int i = 0; i < n; i++)
            r[i] -= alpha * Ap[i];
        double r_new = dotProduct(r, r);
        if (sqrt(r_new) < eps)
        {
            // cout << "CG converged in " << iter + 1 << " iterations" << endl;
            return res;
        }
        double beta = r_new / r_old;
        for (int i = 0; i < n; i++)
            p[i] = r[i] + beta * p[i];
        r_old = r_new;
    }
    cout << "CG did not converge after " << max_iter << " iterations" << endl;
    return res;
}

// GMRES(m) с перезапусками
// gm      - матрица (несимметричная)
// f       - правая часть
// eps     - относительная точность
// max_iter - максимальное число итераций (внешних, т.е. перезапусков)
// m       - размер подпространства Крылова (обычно 30–100)
vector<double> System::solveGMRES(double eps, int max_iter, int m)
{
    vector<double> x(n, 0.0); // начальное приближение

    // Норма правой части для относительного критерия
    double f_norm = vectorNorm(f);
    if (f_norm < 1e-16)
        return x;

    // Основной цикл перезапусков
    for (int outer = 0; outer < max_iter; ++outer)
    {
        // Вычисляем начальную невязку r = f - A*x
        vector<double> r(n);
        vector<double> Ax = gm * x;
        for (int i = 0; i < n; ++i)
            r[i] = f[i] - Ax[i];

        double beta = vectorNorm(r);
        double r_norm = beta;

        // Относительная проверка сходимости
        if (r_norm / f_norm < eps)
        {
            cout << "GMRES converged in " << outer << " restart(s)\n";
            return x;
        }

        // Массивы для подпространства Крылова
        vector<vector<double>> V(m + 1, vector<double>(n, 0.0)); // базисные векторы
        vector<vector<double>> H(m + 1, vector<double>(m, 0.0)); // верхняя матрица Хессенберга
        vector<double> g(m + 1, 0.0);                            // правая часть в проекции (g[0] = beta)
        vector<double> y(m, 0.0);                                // решение в подпространстве
        vector<double> cs(m, 0.0), sn(m, 0.0);                   // вращения Гивенса

        // Нормируем начальный вектор невязки
        for (int i = 0; i < n; ++i)
            V[0][i] = r[i] / beta;
        g[0] = beta;

        // Внутренние итерации Арнольди
        int k;
        for (k = 0; k < m; ++k)
        {
            // Умножение матрицы на последний базисный вектор: v = A * V[k]
            vector<double> v = gm * V[k];

            // Ортогонализация Модифицированным Грама-Шмидта
            for (int j = 0; j <= k; ++j)
            {
                H[j][k] = dotProduct(v, V[j]);
                for (int i = 0; i < n; ++i)
                    v[i] -= H[j][k] * V[j][i];
            }
            H[k + 1][k] = vectorNorm(v);
            if (H[k + 1][k] > 1e-30)
            {
                for (int i = 0; i < n; ++i)
                    V[k + 1][i] = v[i] / H[k + 1][k];
            }
            else
            {
                // Подпространство вырождено – решение уже достижимо
                break;
            }

            // Применяем накопленные вращения Гивенса к новому столбцу H(0:k+1, k)
            for (int j = 0; j < k; ++j)
            {
                double temp = cs[j] * H[j][k] + sn[j] * H[j + 1][k];
                H[j + 1][k] = -sn[j] * H[j][k] + cs[j] * H[j + 1][k];
                H[j][k] = temp;
            }

            // Строим новое вращение для зануления H[k+1][k]
            double h_kk = H[k][k];
            double h_k1k = H[k + 1][k];
            double rho = sqrt(h_kk * h_kk + h_k1k * h_k1k);
            if (fabs(rho) < 1e-30)
            {
                cs[k] = 1.0;
                sn[k] = 0.0;
            }
            else
            {
                cs[k] = h_kk / rho;
                sn[k] = h_k1k / rho;
            }
            // Применяем вращение к H[:,k] и g[k], g[k+1]
            H[k][k] = cs[k] * h_kk + sn[k] * h_k1k;
            H[k + 1][k] = 0.0;
            double gk = g[k];
            double gk1 = g[k + 1];
            g[k] = cs[k] * gk + sn[k] * gk1;
            g[k + 1] = -sn[k] * gk + cs[k] * gk1;

            // Проверка сходимости на промежуточном шаге
            if (fabs(g[k + 1]) / f_norm < eps)
            {
                k++; // чтобы решение строилось с учётом последнего обновления
                break;
            }
        }

        // Решаем верхнетреугольную систему H(0:k, 0:k) * y = g(0:k)
        for (int i = k - 1; i >= 0; --i)
        {
            y[i] = g[i];
            for (int j = i + 1; j < k; ++j)
                y[i] -= H[i][j] * y[j];
            if (fabs(H[i][i]) < 1e-30)
            {
                cerr << "GMRES: singular Hessenberg matrix\n";
                y[i] = 0.0;
            }
            else
            {
                y[i] /= H[i][i];
            }
        }

        // Обновляем решение x = x + V * y
        for (int i = 0; i < k; ++i)
            for (int j = 0; j < n; ++j)
                x[j] += y[i] * V[i][j];

        // Вычисляем фактическую невязку (последний g[k+1] теоретически равна |r|)
        double residual = fabs(g[k]) * (k < m ? 1.0 : 0.0); // после последнего вращения g[k] — это норма
        // уточним норму невязки:
        vector<double> new_r = gm * x;
        for (int i = 0; i < n; ++i)
            new_r[i] = f[i] - new_r[i];
        residual = vectorNorm(new_r);
        r_norm = residual;

        if (r_norm / f_norm < eps)
        {
            cout << "GMRES converged after " << outer + 1 << " restart(s), " << k << " inner steps\n";
            return x;
        }
    }

    cerr << "GMRES did not converge within " << max_iter << " restarts\n";
    return x;
}

// ---------- GMRES(m) с правым предобуславливанием ----------
vector<double> System::solveGMRES(double eps, int max_iter, int m, ILU0Preconditioner &M)
{
    vector<double> x(n, 0.0);

    double f_norm = vectorNorm(f);
    if (f_norm < 1e-16)
        return x;

    for (int outer = 0; outer < max_iter; ++outer)
    {
        // Вычисляем начальную невязку r = f - A*x
        vector<double> r(n);
        vector<double> Ax = gm * x;
        for (int i = 0; i < n; ++i)
            r[i] = f[i] - Ax[i];

        double beta = vectorNorm(r);
        if (beta / f_norm < eps)
        {
            cout << "GMRES converged in " << outer << " restart(s)\n";
            return x;
        }

        // Подпространство Крылова
        vector<vector<double>> V(m + 1, vector<double>(n, 0.0));
        vector<vector<double>> H(m + 1, vector<double>(m, 0.0));
        vector<double> g(m + 1, 0.0);
        vector<double> cs(m, 0.0), sn(m, 0.0);
        vector<double> y(m, 0.0);

        // Нормируем начальную невязку
        for (int i = 0; i < n; ++i)
            V[0][i] = r[i] / beta;
        g[0] = beta;

        int k;
        for (k = 0; k < m; ++k)
        {
            // --- ПРАВЫЙ ПРЕДОБУСЛАВЛИВАТЕЛЬ: v = M^{-1} * (A * V[k])
            vector<double> w = gm * V[k]; // w = A * V[k]
            vector<double> v(n);
            M.solve(w, v); // v = M^{-1} * w

            // Ортогонализация (модифицированный Грама–Шмидта)
            for (int j = 0; j <= k; ++j)
            {
                H[j][k] = dotProduct(v, V[j]);
                for (int i = 0; i < n; ++i)
                    v[i] -= H[j][k] * V[j][i];
            }
            H[k + 1][k] = vectorNorm(v);
            if (H[k + 1][k] > 1e-30)
            {
                for (int i = 0; i < n; ++i)
                    V[k + 1][i] = v[i] / H[k + 1][k];
            }
            else
                break;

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

        // Обновление решения с применением предобуславливателя:
        // correction = V * y
        vector<double> correction(n, 0.0);
        for (int i = 0; i < k; ++i)
            for (int j = 0; j < n; ++j)
                correction[j] += y[i] * V[i][j];
        // delta_x = M^{-1} * correction
        vector<double> delta_x(n);
        M.solve(correction, delta_x);
        for (int j = 0; j < n; ++j)
            x[j] += delta_x[j];

        // Фактическая невязка (для контроля – можно вычислять редко)
        vector<double> new_r = gm * x;
        for (int i = 0; i < n; ++i)
            new_r[i] = f[i] - new_r[i];
        double residual = vectorNorm(new_r);
        if (residual / f_norm < eps)
        {
            cout << "GMRES converged after " << outer + 1 << " restart(s)\n";
            return x;
        }
    }
    cerr << "GMRES did not converge\n";
    return x;
}