#include <iostream>

#include "grid.hpp"
#include "time_series.hpp"

int main()
{
    dG_FEM::Grid gr;
    gr.refill(900, 1050, 65, 4);

    dG_FEM::TimeSeries ts(0.0, 1.0, 101);
    ts.solve(gr);
    ts.printSolutionInFile("solution.txt");
    return 0;
}