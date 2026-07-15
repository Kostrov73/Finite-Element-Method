#include "area_functions.hpp"

#include "grid.hpp" // если Grid определён здесь

namespace dG_FEM
{
    // // Параметры модели Блэка-Шоулза
    // const double R = 0.05;  // Дрейф (ожидаемая доходность)
    // const double VOL = 0.2; // Волатильность
    // const double S0 = 950.0;
    // const double EPS_INIT = 5.0; // ширина аппроксимации дельта-функции

    // double exact_solution(double x, double t)
    // {
    //     // return x * (1 - x) * t * t;
    //     // return x * x * t;
    //     // return sin(x * t * M_PI);
    //     // Логнормальное распределение (стационарное решение при t→∞)
    //     // p(S) = 1 / (S * σ√(2πt)) * exp(-(ln(S/S0) - (μ - σ²/2)t)² / (2σ²t))
    //     if (t <= 1e-10)
    //         return 0.0;
    //     double drift = (R - 0.5 * VOL * VOL) * t;
    //     double vol = VOL * sqrt(t);
    //     double d = (log(x / S0) - drift) / vol;
    //     return exp(-0.5 * d * d) / (x * vol * sqrt(2.0 * M_PI));
    // }

    // double source(double x, double t)
    // {
    //     return 0.0;
    //     // return 2.0 + x * (1 - x) + 1.0 - 2.0 * x;
    //     // return -6.0 * x + 3.0 * x * x + x * x * x;
    //     // return ((3.0 - 4.0 * x) + (1.0 - 2.0 * x) * x + 2.0 * x * x * x * (1 - x)) * t * t + 2.0 * t * x * (1 - x);
    //     // return t * t * M_PI * M_PI * sin(x * t * M_PI) + t * M_PI * cos(x * t * M_PI) + x * M_PI * cos(x * t * M_PI);
    // }

    // double diffusion(int i, double x)
    // {
    //     return 0.5 * VOL * VOL * x * x;

    //     // switch (i)
    //     // {
    //     // case 1:
    //     //     return 1.0;
    //     // default:
    //     //     return 7.0;
    //     // }
    // }

    // double drift(double x)
    // {
    //     return (R - VOL * VOL) * x;
    // }

    // double reaction(int i, double x)
    // {
    //     return R - VOL * VOL;
    // }

    // double g(int idx, double x, double t)
    // {
    //     switch (idx)
    //     {
    //     case 1:
    //         return 0.0;
    //     case 2:
    //         return 0.0;
    //     default:
    //         return 0;
    //     }
    // }

    // double teta(int idx, double x, double t)
    // {
    //     switch (idx)
    //     {
    //     case 1:
    //         return 0;
    //     case 2:
    //         return 0;
    //     case 3:
    //         return -1;
    //     case 4:
    //         return 1;
    //     case 5:
    //         return -1;
    //     case 6:
    //         return 1;
    //     default:
    //         return 7;
    //     }
    // }
    // // К матрице
    // double alpha(int idx, double x, double t)
    // {
    //     return 1e20;
    // }

    // // К вектору
    // double beta(int idx, double x, double t)
    // {
    //     switch (idx)
    //     {
    //     case 1:
    //         return -diffusion(idx, x) * x;
    //     case 2:
    //         return diffusion(idx, x) * 0 + alpha(idx, x, t) * x;
    //     case 3:
    //         return -1;
    //     case 4:
    //         return 1;
    //     case 5:
    //         return 0;
    //     case 6:
    //         return 0;
    //     default:
    //         return 7;
    //     }
    // }

    // std::vector<double> initial_condition(const Grid &grid, double t0)
    // {
    //     // 1. Вычисляем общую размерность матрицы (суммарное количество DOF)
    //     int total_dof = 0;
    //     for (const auto &elem : grid.elements)
    //         total_dof += elem.get_order() + 1; // p+1 степеней свободы на элемент

    //     std::vector<double> u0(total_dof, 0.0);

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
    //             u0[current_dof] = exact_solution(x_phys, t0);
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
                                        ". Max supported: 7");
        }
    }

    // // Начальное условие: дельта-функция p(S,0) = δ(S - S0)
    // // Аппроксимируем узким гауссианом
    // vector<double> initial_condition(const Grid &grid, double t0)
    // {
    //     int total_dof = 0;
    //     for (const auto &elem : grid.elements)
    //         total_dof += elem.get_order() + 1;

    //     vector<double> u0(total_dof, 0.0);
    //     int current_dof = 0;

    //     for (const auto &elem : grid.elements)
    //     {
    //         int p = elem.get_order();
    //         auto node_indices = elem.get_node_indices();
    //         double x_left = grid.nodes[node_indices.front()].get_coordinate();
    //         double h = elem.computeJacobi(grid.nodes);

    //         for (int i = 0; i <= p; ++i)
    //         {
    //             double xi = static_cast<double>(i) / p;
    //             double S_phys = x_left + xi * h;

    //             // Регуляризованная дельта-функция
    //             double d = (S_phys - S0) / EPS_INIT;
    //             u0[current_dof] = exp(-0.5 * d * d) / (EPS_INIT * sqrt(2.0 * M_PI));
    //             current_dof++;
    //         }
    //     }
    //     return u0;
    // }
    // vector<double> initial_condition(const Grid &grid, double t0)
    // {
    //     int total_dof = 0;
    //     for (const auto &elem : grid.elements)
    //         total_dof += elem.get_order() + 1;

    //     vector<double> u0(total_dof, 0.0);

    //     double eps = 0.01; // Ширина аппроксимации (подобрать под сетку)

    //     int current_dof = 0;
    //     for (const auto &elem : grid.elements)
    //     {
    //         int p = elem.get_order();
    //         auto node_indices = elem.get_node_indices();
    //         double S_left = grid.nodes[node_indices.front()].get_coordinate();
    //         double h = elem.computeJacobi(grid.nodes);

    //         for (int i = 0; i <= p; ++i)
    //         {
    //             double xi = static_cast<double>(i) / p;
    //             double S_phys = S_left + xi * h;

    //             // Регуляризованная дельта-функция (Гауссиан)
    //             double r = (S_phys - S0) / eps;
    //             u0[current_dof] = exp(-r * r) / (eps * sqrt(M_PI));
    //             current_dof++;
    //         }
    //     }
    //     return u0;
    // }

    // Тест для квадратного сигнала

    // double exact_solution(double x, double t)
    // {
    //     // Точное решение — импульс, который движется вправо со скоростью drift=1
    //     double x_shifted = x - t;
    //     // Периодическое продолжение или просто импульс на [0.2, 0.4]
    //     if (x_shifted >= 0.2 && x_shifted <= 0.4)
    //         return 1.0;
    //     return 0.0;
    // }

    // vector<double> initial_condition(const Grid &grid, double t0)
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
    //             u0[current_dof] = exact_solution(x_phys, t0);
    //             current_dof++;
    //         }
    //     }

    //     return u0;
    // }

    // double source(double x, double t) { return 0.0; } // Источников нет
    // double diffusion(int i, double x) { return 0.0; }        // Диффузии нет (чистая конвекция)
    // double drift(double x) { return 1.0; }                    // Скорость переноса
    // double reaction(int i, double t) { return 0.0; }
    // double g(int idx, double x, double t)
    // {
    //     return exact_solution(x, t); // Входящий поток слева
    // }

    // Параметры модели
    constexpr double R = 0.05;       // безрисковая ставка
    constexpr double VOL = 0.2;      // волатильность σ
    constexpr double S0 = 950.0;     // начальная цена (центр δ-функции)
    constexpr double EPS_INIT = 5.0; // ширина аппроксимации дельта-функции

    // Точное решение: логнормальная плотность вероятности
    double exact_solution(double S, double t)
    {
        if (t <= 1e-10 || S <= 0.0)
            return 0.0;

        double mu = (R - 0.5 * VOL * VOL) * t;
        double s2 = VOL * VOL * t;
        double d = log(S / S0) - mu;

        return exp(-0.5 * d * d / s2) / (S * sqrt(2.0 * M_PI * s2));
    }

    // Начальное условие: p(S,0) = δ(S - S0) → аппроксимация гауссианом
    std::vector<double> initial_condition(const Grid &grid, double t0)
    {
        int total_dof = 0;
        for (const auto &elem : grid.elements)
            total_dof += elem.get_order() + 1;

        std::vector<double> u0(total_dof, 0.0);
        int current_dof = 0;

        for (const auto &elem : grid.elements)
        {
            int p = elem.get_order();
            auto node_indices = elem.get_node_indices();
            double x_left = grid.nodes[node_indices.front()].get_coordinate();
            double h = elem.computeJacobi(grid.nodes);

            for (int i = 0; i <= p; ++i)
            {
                double xi = static_cast<double>(i) / p;
                double S_phys = x_left + xi * h;

                // Регуляризованная дельта-функция
                double d = (S_phys - S0) / EPS_INIT;
                u0[current_dof] = exp(-0.5 * d * d) / (EPS_INIT * sqrt(2.0 * M_PI));
                current_dof++;
            }
        }
        return u0;
    }

    double source(double S, double t) { return 0.0; }

    // Коэффициент диффузии: λ(S) = 0.5 * σ² * S²
    double diffusion(int area, double S) { return 0.5 * VOL * VOL * S * S; }

    // Скорость конвекции: drift(S) = (r - σ²) * S
    double drift(double S) { return (R - 0.2 * VOL * VOL) * S; }

    // Коэффициент реакции (источник/сток плотности)
    double reaction(int area, double S) { return R - VOL * VOL; }

    // Граничные условия: p(0,t)=0, p(S_max,t)=0
    // При S_max=2000 и T=1 вероятность на границах пренебрежимо мала
    double g(int idx, double S, double t) { return 0.0; }

} // namespace dG_FEM