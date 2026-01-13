#include <iostream>
#include <vector>
#include <string>

#include "system.cpp"

using namespace std;

int main()
{
    Grid gr;
    gr.refill(0, 1, 4,
              0, 1, 4,
              0, 1, 4);

    System s(gr, {0.0, 0.25, 0.5, 0.75, 1.0});
    s.generateAllConditions({{1, 2, 3, 4, 5, 6}, {}, {}});
    s.solve(gr, 1e-14, 10000);
    s.printSolutionWithError(gr);
    s.outputSolutionInFile("tests/solution.txt");
    // cout << setprecision(15) << s.compute_l2_error(gr);
    return 0;
}