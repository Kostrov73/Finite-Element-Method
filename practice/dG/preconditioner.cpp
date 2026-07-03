#include <iostream>
#include <vector>
#include <unordered_map>
#include <cmath>
#include <stdexcept>

#include "special_matrix.cpp"

using namespace std;

class ILU0Preconditioner
{
public:
    // Конструктор принимает любую матрицу, наследующую SparseMatrix
    ILU0Preconditioner(const SparseMatrix &A)
        : n(A.getRowPtr().size() - 1),
          row_ptr(A.getRowPtr()),
          col_ind(A.getColInd()),
          orig_values(A.getValues())
    {
        // Копируем структуру ненулевых элементов
        int nnz = row_ptr[n];
        L_val.assign(nnz, 0.0);
        U_val.assign(nnz, 0.0);

        // Строим отображение (строка, столбец) -> позиция в CSR
        buildPositionMap();

        // Выполняем ILU0-разложение
        decompose();
    }

    // Решение системы M * z = r, где M = L * U
    void solve(const vector<double> &r, vector<double> &z) const
    {
        int m = n;
        z.resize(m);
        vector<double> y(m, 0.0);

        // 1. Прямая подстановка: L * y = r  (L имеет единицы на диагонали)
        for (int i = 0; i < m; ++i)
        {
            double sum = 0.0;
            for (int jj = row_ptr[i]; jj < row_ptr[i + 1]; ++jj)
            {
                int j = col_ind[jj];
                if (j < i)
                { // нижняя треугольная часть L
                    sum += L_val[jj] * y[j];
                }
            }
            y[i] = r[i] - sum;
        }

        // 2. Обратная подстановка: U * z = y
        for (int i = m - 1; i >= 0; --i)
        {
            double sum = 0.0;
            int diag_pos = -1;
            for (int jj = row_ptr[i]; jj < row_ptr[i + 1]; ++jj)
            {
                int j = col_ind[jj];
                if (j == i)
                {
                    diag_pos = jj; // диагональный элемент U
                }
                else if (j > i)
                { // наддиагональная часть U
                    sum += U_val[jj] * z[j];
                }
            }
            if (diag_pos == -1 || fabs(U_val[diag_pos]) < 1e-30)
            {
                // Вырожденная матрица – возвращаем 0 (можно добавить сдвиг)
                z[i] = 0.0;
            }
            else
            {
                z[i] = (y[i] - sum) / U_val[diag_pos];
            }
        }
    }

private:
    int n;
    const vector<int> &row_ptr;
    const vector<int> &col_ind;
    const vector<double> &orig_values;
    vector<double> L_val;                    // значения L (строго нижний треугольник)
    vector<double> U_val;                    // значения U (верхний треугольник с диагональю)
    vector<unordered_map<int, int>> pos_map; // быстрый доступ по (строка, столбец)

    void buildPositionMap()
    {
        pos_map.resize(n);
        for (int i = 0; i < n; ++i)
        {
            for (int jj = row_ptr[i]; jj < row_ptr[i + 1]; ++jj)
            {
                pos_map[i][col_ind[jj]] = jj;
            }
        }
    }

    void decompose()
    {
        // Копируем исходные значения в U_val
        U_val = orig_values;

        // Предварительно находим позиции диагоналей для всех строк
        vector<int> diag_pos(n, -1);
        for (int i = 0; i < n; ++i)
        {
            for (int jj = row_ptr[i]; jj < row_ptr[i + 1]; ++jj)
            {
                if (col_ind[jj] == i)
                {
                    diag_pos[i] = jj;
                    break;
                }
            }
        }

        for (int i = 0; i < n; ++i)
        {
            if (diag_pos[i] == -1)
                continue; // Нет диагонали - пропускаем

            // --- 1. Вычисляем L[i][j] для j < i ---
            for (int jj = row_ptr[i]; jj < diag_pos[i]; ++jj)
            {
                int j = col_ind[jj]; // j < i

                double sum = 0.0;
                // Сумма по k от 0 до j-1: L[i][k] * U[k][j]
                for (int k = 0; k < j; ++k)
                {
                    // Ищем L[i][k] (должен быть в строке i, столбец k < i)
                    auto it_lik = pos_map[i].find(k);
                    if (it_lik == pos_map[i].end() || it_lik->second >= diag_pos[i])
                    {
                        continue; // L[i][k] нет в структуре
                    }

                    // Ищем U[k][j] (должен быть в строке k, столбец j >= k)
                    auto it_ukj = pos_map[k].find(j);
                    if (it_ukj == pos_map[k].end() || it_ukj->second < diag_pos[k])
                    {
                        continue; // U[k][j] нет в структуре
                    }

                    sum += L_val[it_lik->second] * U_val[it_ukj->second];
                }

                // Делим на U[j][j]
                double ujj = U_val[diag_pos[j]];
                if (fabs(ujj) > 1e-30)
                {
                    L_val[jj] = (U_val[jj] - sum) / ujj;
                }
                else
                {
                    L_val[jj] = 0.0; // Защита от деления на ноль
                }
            }

            // --- 2. Вычисляем U[i][j] для j >= i ---
            for (int jj = diag_pos[i]; jj < row_ptr[i + 1]; ++jj)
            {
                int j = col_ind[jj]; // j >= i

                double sum = 0.0;
                // Сумма по k от 0 до i-1: L[i][k] * U[k][j]
                for (int k = 0; k < i; ++k)
                {
                    // Ищем L[i][k]
                    auto it_lik = pos_map[i].find(k);
                    if (it_lik == pos_map[i].end() || it_lik->second >= diag_pos[i])
                    {
                        continue;
                    }

                    // Ищем U[k][j]
                    auto it_ukj = pos_map[k].find(j);
                    if (it_ukj == pos_map[k].end() || it_ukj->second < diag_pos[k])
                    {
                        continue;
                    }

                    sum += L_val[it_lik->second] * U_val[it_ukj->second];
                }

                U_val[jj] -= sum;
            }
        }
    }
};