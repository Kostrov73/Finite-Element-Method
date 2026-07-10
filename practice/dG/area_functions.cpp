#pragma once
#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <cmath>

using namespace std;

// Параметры модели Блэка-Шоулза
const double MU = 0.05;      // Дрейф (ожидаемая доходность)
const double SIGMA_BS = 0.2; // Волатильность
const double S0 = 0.30;


double true_function(double x, double t)
{
    // return x * (1 - x) * t * t;
    // return x * x * t;
    // return sin(x * t * M_PI);
    // Логнормальное распределение (стационарное решение при t→∞)
    // p(S) = 1 / (S * σ√(2πt)) * exp(-(ln(S/S0) - (μ - σ²/2)t)² / (2σ²t))
    if (t <= 1e-10)
        return 0.0;
    double drift = (MU - 0.5 * SIGMA_BS * SIGMA_BS) * t;
    double vol = SIGMA_BS * sqrt(t);
    double d = (log(x / S0) - drift) / vol;
    return exp(-0.5 * d * d) / (x * vol * sqrt(2.0 * M_PI));
}

double right_part(double x, double t)
{
    return 0.0;
    // return 2.0 + x * (1 - x) + 1.0 - 2.0 * x;
    // return -6.0 * x + 3.0 * x * x + x * x * x;
    // return ((3.0 - 4.0 * x) + (1.0 - 2.0 * x) * x + 2.0 * x * x * x * (1 - x)) * t * t + 2.0 * t * x * (1 - x);
    // return t * t * M_PI * M_PI * sin(x * t * M_PI) + t * M_PI * cos(x * t * M_PI) + x * M_PI * cos(x * t * M_PI);
}

double lambda(int i, double x)
{
    return 0.5 * SIGMA_BS * SIGMA_BS * x * x;

    // switch (i)
    // {
    // case 1:
    //     return 1.0;
    // default:
    //     return 7.0;
    // }
}

double v(double x)
{
    return (MU - 2.0 * SIGMA_BS * SIGMA_BS) * x;
}

double sigma(int i, double x)
{
    return MU - SIGMA_BS * SIGMA_BS;
}

double g(int idx, double x, double t)
{
    switch (idx)
    {
    case 1:
        return 0.0;
    case 2:
        return 0.0;
    default:
        return 0;
    }
}

double teta(int idx, double x, double t)
{
    switch (idx)
    {
    case 1:
        return 0;
    case 2:
        return 0;
    case 3:
        return -1;
    case 4:
        return 1;
    case 5:
        return -1;
    case 6:
        return 1;
    default:
        return 7;
    }
}
// К матрице
double alpha(int idx, double x, double t)
{
    return 1e20;
}

// К вектору
double beta(int idx, double x, double t)
{
    switch (idx)
    {
    case 1:
        return -lambda(idx, x) * x;
    case 2:
        return lambda(idx, x) * 0 + alpha(idx, x, t) * x;
    case 3:
        return -1;
    case 4:
        return 1;
    case 5:
        return 0;
    case 6:
        return 0;
    default:
        return 7;
    }
}

// vector<double> u_0(const Grid &grid, double t0)
// {
//     // 1. Вычисляем общую размерность матрицы (суммарное количество DOF)
//     int total_dof = 0;
//     for (const auto &elem : grid.elements)
//         total_dof += elem.get_order() + 1; // p+1 степеней свободы на элемент

//     vector<double> u0(total_dof, 0.0);

//     // 2. Заполняем вектор, вычисляя координаты каждой степени свободы
//     int current_dof = 0;
//     for (const auto &elem : grid.elements)
//     {
//         int p = elem.get_order();
//         auto node_indices = elem.get_node_indices();

//         // Физические координаты левой и правой границ элемента
//         double x_left = grid.nodes[node_indices.front()].get_coordinate();
//         double x_right = grid.nodes[node_indices.back()].get_coordinate();
//         double h = x_right - x_left; // длина элемента

//         // Перебираем все локальные DOF текущего элемента
//         for (int i = 0; i <= p; ++i)
//         {
//             // Локальная координата i-го узла базиса Лагранжа (от 0 до 1)
//             double xi = static_cast<double>(i) / p;

//             // Отображение в физическую координату
//             double x_phys = x_left + xi * h;

//             // Вычисляем точное решение в этой точке
//             u0[current_dof] = true_function(x_phys, t0);
//             current_dof++;
//         }
//     }

//     return u0;
// }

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
                                    ". Max supported: 6");
    }
}

// Вспомогательная функция: решение СЛАУ методом Гаусса
vector<double> solveLinearSystem(Matrix A, vector<double> b)
{
    int n = b.size();
    // Прямой ход
    for (int i = 0; i < n; ++i)
    {
        // Поиск ведущего элемента
        int max_row = i;
        for (int k = i + 1; k < n; ++k)
            if (fabs(A[k][i]) > fabs(A[max_row][i]))
                max_row = k;
        swap(A[i], A[max_row]);
        swap(b[i], b[max_row]);

        // Исключение
        for (int k = i + 1; k < n; ++k)
        {
            double factor = A[k][i] / A[i][i];
            for (int j = i; j < n; ++j)
                A[k][j] -= factor * A[i][j];
            b[k] -= factor * b[i];
        }
    }

    // Обратный ход
    vector<double> x(n, 0.0);
    for (int i = n - 1; i >= 0; --i)
    {
        x[i] = b[i];
        for (int j = i + 1; j < n; ++j)
            x[i] -= A[i][j] * x[j];
        x[i] /= A[i][i];
    }
    return x;
}

// Начальное условие: дельта-функция p(S,0) = δ(S - S0)
// Аппроксимируем узким гауссианом
vector<double> u_0(const Grid &grid, double t0)
{
    int total_dof = 0;
    for (const auto &elem : grid.elements)
        total_dof += elem.get_order() + 1;

    vector<double> u0(total_dof, 0.0);


    double eps = 0.01; // Ширина аппроксимации (подобрать под сетку)

    int current_dof = 0;
    for (const auto &elem : grid.elements)
    {
        int p = elem.get_order();
        auto node_indices = elem.get_node_indices();
        double S_left = grid.nodes[node_indices.front()].get_coordinate();
        double h = elem.computeJacobi(grid.nodes);

        for (int i = 0; i <= p; ++i)
        {
            double xi = static_cast<double>(i) / p;
            double S_phys = S_left + xi * h;

            // Регуляризованная дельта-функция (Гауссиан)
            double r = (S_phys - S0) / eps;
            u0[current_dof] = exp(-r * r) / (eps * sqrt(M_PI));
            current_dof++;
        }
    }
    return u0;
}