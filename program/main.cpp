#include <iostream>
#include <vector>
#include <string>

#include "system.cpp"

using namespace std;

int main()
{
    Grid gr;
    gr.refill(0, 1, 5,
              0, 1, 5,
              0, 1, 7);

    System s(gr);
    s.generateAllConditions({{3, 4, 5, 6}, {1, 2}, {}});
    s.accountingConditions(gr);
    s.solve(1e-14, 10000);
    s.printSolutionWithError(gr);
    s.outputSolutionInFile("tests/solution.txt");
    // cout << setprecision(15) << s.compute_l2_error(gr);
    return 0;
}