#include <iostream>

// #include "time_series.cpp"
#include "grid.cpp"
#include "system.cpp"
#include "system_solver.cpp"

using namespace std;

int main()
{
    Grid gr;
    gr.refill(0, 1, 100, 2);

    System s(gr);
    s.generateAllConditions({{1, 2}, {}, {}});
    s.solveStationary(gr, 0.0);
    // s.printGlobalMatrix();
    // cout << endl;
    // s.printRightPart();
    // cout << endl;
    s.printSolution();
    cout << endl;

    // TimeSeries ts(0.0, 1.0, 5);
    // ts.solve(gr);
    // ts.printSolution();
    return 0;
}