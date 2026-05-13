#include <iostream>
#include <vector>
#include <string>


#include "time_series.cpp"

using namespace std;

int main()
{
    Grid gr;
    gr.refill(0, 1, 3,
              0, 1, 3,
              0, 1, 3);

    TimeSeries ts(0.0, 1.0, 5);
    ts.solve(gr);
    // ts.printSolution();
    ts.printSolutionInFile("tests/solution.txt");
    return 0;
}