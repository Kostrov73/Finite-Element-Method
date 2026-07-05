#include <iostream>

// #include "time_series.cpp"
#include "grid.cpp"
#include "time_series.cpp"


using namespace std;

int main()
{
    Grid gr;
    gr.refill(0, 1, 5, 3);

    TimeSeries ts(0.0, 1.0, 5);
    ts.solve(gr);
    ts.printSolution();
    return 0;
}