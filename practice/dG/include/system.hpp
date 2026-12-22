#pragma once
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>

#include "special_matrix.hpp"
// #include "bound.cpp"
#include "preconditioner.hpp"
#include "problems/problem_factory.hpp"

#define COLOR_RED "\033[31m"
#define COLOR_GREEN "\033[32m"
#define COLOR_RESET "\033[0m"

namespace dG_FEM
{
    class System
    {
        GlobalMatrix gm;
        int n;

        std::vector<double> f;
        std::vector<double> solution;

        int n_elem;

    public:
        System(const dG_FEM::Grid &gr);

        void accountingConditions(const dG_FEM::Grid &gr, double t);

        std::vector<double> solveCNStep(const dG_FEM::Grid &gr, double t_prev, double t_curr,
                                        const std::vector<double> &u_prev, const Problem &problem,
                                        double tol, int max_iter);

        std::vector<double> solveGStep(const dG_FEM::Grid &gr, double t_prev, double t_curr,
                                       const std::vector<double> &u_prev, const Problem &problem,
                                       double tol, int max_iter);

        // Применяет ТОЛЬКО матричные части SIPG Dirichlet и Upwind к матрице K
        // (не зависит от g_val, поэтому вызывается 1 раз за шаг)
        void applyBoundaryConditionsToMatrix(const dG_FEM::Grid &grid, double t, GlobalMatrix &K, const Problem &problem);

        // Применяет ТОЛЬКО векторные части SIPG Dirichlet и Upwind к вектору f_bc
        // (зависит от g_val, поэтому вызывается для t_prev и t_curr отдельно)
        void applyBoundaryConditionsToVector(const dG_FEM::Grid &grid, double t, std::vector<double> &f_bc, const Problem &problem);

        void solveStationary(const dG_FEM::Grid &gr, double t, const Problem &problem);

        void outputSolutionInFile(const std::string &filename);

        void printRightPart();

        void printGlobalMatrix();

        void printSolution();

        void printSolutionWithError(const dG_FEM::Grid &grid, double t, const Problem &problem);

        double computeL2Error(const dG_FEM::Grid &grid, double t, const Problem &problem) const;

        double computeTotalMass(const Grid &grid, const std::vector<double> &solution);

        double computeL1Error(const dG_FEM::Grid &grid, double t, const Problem &problem) const;

        std::vector<double> fillRightPart(const dG_FEM::Grid &grid, int index, double t, const Problem &problem);

        std::vector<double> assembleGlobalForce(const dG_FEM::Grid &grid, double t, const Problem &problem);

        // void accountingThirdBoundaryConditions(const dG_FEM::Grid &grid);

        // void accountingSecondBoundaryConditions(const dG_FEM::Grid &grid);

        void generateAllConditions(std::vector<std::vector<int>> conditions);

        // Вспомогательная функция для скалярного произведения
        static double dotProduct(const std::vector<double> &a, const std::vector<double> &b);

        static double vectorNorm(const std::vector<double> &drift);

        std::vector<double> solveGMRES(double eps, int max_iter, int m);
        std::vector<double> solveGMRES(double eps, int max_iter, int m, ILU0Preconditioner &M);
    };
} // namespace dG_FEM