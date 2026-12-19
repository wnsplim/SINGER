//
//  Node.hpp
//  SINGER
//
//  Created by Yun Deng on 3/31/22.
//

#ifndef Node_hpp
#define Node_hpp

#include <stdio.h>
#include <iostream>
#include <fstream>
#include <vector>
#include <set>
#include <unordered_map>
#include <map>
#include <unordered_set>
#include <cassert>
#include <climits>
#include <algorithm>
#include <cmath>
#include <memory>
using namespace std;

class Node {
    
public:
    vector<pair<double, double>> mutation_sites = {{-1, 0}, {(double) INT_MAX, 0}};

    int index = 0;
    
    double time = 0;

    bool is_sample = false;

    Node(double t);
    
    void set_index(int index);

    void add_mutation(double pos);

    double get_state(double pos) const {
        auto lo = lower_bound(mutation_sites.begin(), mutation_sites.end(), pos, [](const pair<double, double> &e, double p) { return e.first < p; });
        return lo->first == pos ? lo->second : 0;
    }

    void set_site(double pos, double s);

    vector<double> missing_sites = {};
    vector<pair<double, double>> masked_intervals = {};

    bool is_missing(double pos);

    bool has_missing() const { return !missing_sites.empty() or !masked_intervals.empty(); }

    static vector<double> table_sites;

    static int site_index(double pos);

    vector<char> missing_table = {};

    void build_missing_table();

    bool missing_at(int s, double pos) { return s >= 0 ? missing_table[s] : is_missing(pos); }

    vector<pair<int, double>> width_table = {};

    double called_width(int bin, double assayed) const;
};

shared_ptr<Node> new_node(double t);

extern thread_local vector<pair<Node *, double>> *time_journal;

struct compare_node {
    
    bool operator() (const Node *n1, const Node *n2) const {
        if (n1->time != n2->time) {
            return n1->time < n2->time;
        } else if (n1->index != n2->index) {
            return n1->index < n2->index;
        } else {
            if (n1 != n2) {
                cerr << "bad comparison" << endl;
                exit(1);
            }
            return n1 < n2;
        }
    }

    bool operator() (const shared_ptr<Node> n1, const shared_ptr<Node> n2) const {
        if (n1->time != n2->time) {
            return n1->time < n2->time;
        } else if (n1->index != n2->index) {
            return n1->index < n2->index;
        } else {
            if (n1 != n2) {
                cerr << "bad comparison" << endl;
                exit(1);
            }
            return n1 < n2;
        }
    }
};

#endif /* Node_hpp */
