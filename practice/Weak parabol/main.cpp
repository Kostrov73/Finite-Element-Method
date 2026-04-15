#include <iostream>


#include "time_series.cpp"

using namespace std;

int main()
{
    Grid gr;
    gr.refill(0, 1, 5);

    TimeSeries ts({0.0, 0.1, 0.5});
    ts.solve(gr);
    ts.print_solution();
    return 0;
}