#pragma once
#include <iostream>
#include <string>
#include <fstream>

using namespace std;

class Node
{
    int index;
    vector<double> coordinate;
public:

    Node(int n_index, vector<double> coordinate) : index(n_index), coordinate(coordinate) {}

    void print() const
    {
        cout << "Node " << index << ": (" << coordinate[0] << ", " << coordinate[1] << ", " << coordinate[2] << ")" << endl;
    }
    int get_index() const {
        return index;
    }
    vector<double> get_coordinate() const {
        return coordinate;
    }
};