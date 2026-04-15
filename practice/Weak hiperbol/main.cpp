#include <iostream>

#include "time_series.cpp"

using namespace std;

int main()
{
    Grid gr;
    gr.refill(0.0, 1.0, 101);

    TimeSeries ts(0.0, 1.0, 33);

    ts.solve(gr);
    // ts.printSolutionWithError(gr);
    return 0;
}