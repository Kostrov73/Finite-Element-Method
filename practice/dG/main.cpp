#include <iostream>

// #include "time_series.cpp"
#include "grid.cpp"
#include "system.cpp"

using namespace std;

int main()
{
    Grid gr;
    gr.refill(0, 1, 5, 1);
    gr.print_elements();

    System s(gr);
    s.solveStationary(gr, 0);
    // s.printGlobalMatrix();
    // cout << endl;
    // s.printRightPart();
    // cout << endl;
    // s.printSolution();
    // cout << endl;
    // TimeSeries ts(0.0, 1.0, 5);
    // ts.solve(gr);
    // ts.printSolution();
    return 0;
}