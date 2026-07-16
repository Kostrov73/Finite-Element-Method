#include <iostream>

#include "grid.hpp"
#include "time_series.hpp"
#include "problems/problem_factory.hpp"
#include "logger.hpp"

int main()
{
    dG_FEM::Logger::init();

    dG_FEM::Grid gr;
    gr.refill(0, 1, 65, 1);

    dG_FEM::TimeSeries ts(0.0, 1.0, 21);

    auto problem = dG_FEM::create_problem("square_wave");

    ts.solve(gr, *problem);
    ts.printSolutionInFile("solution.txt");

    ts.exportAllToVTK(gr);
    return 0;
}