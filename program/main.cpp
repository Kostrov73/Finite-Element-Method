#include <iostream>
#include <vector>
#include <string>


#include "time_series.cpp"

using namespace std;

int main()
{
    Grid gr;
    gr.refill(0, 1, 5,
              0, 1, 5,
              0, 1, 5);

    TimeSeries ts(0.0, 5.0, 33);
    ts.solve(gr);
    // ts.printSolution();
    ts.printSolutionInFile("tests/solution.txt");
    return 0;
}