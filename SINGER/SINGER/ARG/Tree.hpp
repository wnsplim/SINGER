//
//  Tree.hpp
//  SINGER
//
//  Created by Yun Deng on 4/12/22.
//

#ifndef Tree_hpp
#define Tree_hpp

#include <stdio.h>
#include <math.h>
#include <map>
#include <unordered_map>
#include <atomic>
#include "random_utils.hpp"
#include "Branch.hpp"
#include "Recombination.hpp"

class Tree {

public:
    
    map<Node *, Node *, compare_node> parents = {};
    
    Tree();
    
    double length();
    
    void insert_branch(const Branch &b);
    
    void delete_branch(const Branch &b);

    void forward_update(Recombination &r);
    
    void backward_update(Recombination &r);
    
    void remove(Branch b, Node *n);
    
    void add(Branch added_branch, Branch joining_branch, Node *n);
    
    Node *find_sibling(Node *n);
    
    Branch find_joining_branch(Branch removed_branch);
    
    pair<Branch, double> sample_uniform_cut_point();

    double prior_likelihood();

};

struct Node_slots {
    vector<Node *> keys = {};
    vector<int> values = {};
    int shift = 64;

    void reset(int n) {
        shift = 32 + __builtin_clz(max(2*n, 2) - 1);
        keys.assign((size_t) 1 << (64 - shift), nullptr);
        values.assign(keys.size(), -1);
    }

    size_t slot(Node *n) const {
        size_t h = (size_t) (((uintptr_t) n*0x9E3779B97F4A7C15ULL) >> shift);
        while (keys[h] != n and keys[h] != nullptr) {
            h = (h + 1) & (keys.size() - 1);
        }
        return h;
    }

    void insert(Node *n, int v) {
        size_t h = slot(n);
        keys[h] = n;
        values[h] = v;
    }
    int find(Node *n) const { return values[slot(n)]; }
};

class Flat_tree {

public:

    vector<pair<Node *, Node *>> parents = {};
    vector<double> lengths = {};
    int stamp = 0;

    void touch();

    void assign(const Tree &tree);

    void forward_update(const Recombination &r);

    double length() const;

};

#endif /* Tree_hpp */
