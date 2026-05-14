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
        // , {{2, 3, 4, 6},
        //           {1},
        //           {5}});
    // ts.printSolution();
    // ts.printSolutionInFile("tests/solution.txt");
    return 0;
}