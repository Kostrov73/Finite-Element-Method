#include <iostream>
#include <vector>
#include <string>


#include "time_series.cpp"

using namespace std;

int main()
{
    Grid gr;
    gr.refill(0, 1, 6,
              0, 1, 7,
              0, 1, 10);

    TimeSeries ts(0.0, 1.0, 50);
    ts.solve(gr);
    // ts.printSolution();
    ts.printSolutionInFile("tests/solution.txt");
    return 0;
}