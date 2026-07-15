#include "node.hpp"

namespace dG_FEM
{

    Node::Node(int n_index, double coordinate) : index(n_index), coordinate(coordinate) {};

    void Node::print() const
    {
        std::cout << "Node " << index << ": (" << coordinate << ")" << std::endl;
    };
    int Node::get_index() const
    {
        return index;
    };
    double Node::get_coordinate() const
    {
        return coordinate;
    };
} // namespace dG_FEM