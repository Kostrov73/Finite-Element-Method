#include <iostream>

#include "grid.hpp"
#include "time_series.hpp"
#include "problems/problem_factory.hpp"

int main()
{
    dG_FEM::Grid gr;
    gr.refill(0, 1, 5, 1);

    dG_FEM::TimeSeries ts(0.0, 1.0, 21);

    auto problem = dG_FEM::create_problem("square_wave");

    ts.solve(gr, *problem);
    ts.printSolutionInFile("solution.txt");
    return 0;
}