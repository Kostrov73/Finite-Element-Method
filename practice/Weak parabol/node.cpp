#pragma once
#include <iostream>
#include <string>
#include <fstream>

using namespace std;

class Node
{
    int index;
    double coordinate;
public:

    Node(int n_index, double coordinate) : index(n_index), coordinate(coordinate) {}

    void print() const
    {
        cout << "Node " << index << ": (" << coordinate << ")" << endl;
    }
    int get_index() const {
        return index;
    }
    double get_coordinate() const {
        return coordinate;
    }
};