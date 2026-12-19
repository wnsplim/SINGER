//
//  Node.cpp
//  SINGER
//
//  Created by Yun Deng on 3/31/22.
//

#include "Node.hpp"

Node::Node(double t) {
    time = t;
}

void Node::set_index(int index) {
    this->index = index;
}

static inline bool site_less(const pair<double, double> &e, double p) {
    return e.first < p;
}

void Node::set_site(double pos, double s) {
    auto lo = lower_bound(mutation_sites.begin(), mutation_sites.end(), pos, site_less);
    if (lo != mutation_sites.end() and lo->first == pos) {
        lo->second = s;
        return;
    }
    mutation_sites.insert(lo, {pos, s});
}

void Node::add_mutation(double pos) {
    set_site(pos, 1);
}

bool Node::is_missing(double pos) {
    if (binary_search(missing_sites.begin(), missing_sites.end(), pos)) {
        return true;
    }
    auto it = upper_bound(masked_intervals.begin(), masked_intervals.end(), make_pair(pos, numeric_limits<double>::infinity()));
    return it != masked_intervals.begin() and prev(it)->second > pos;
}

vector<double> Node::table_sites = {};

int Node::site_index(double pos) {
    auto it = lower_bound(table_sites.begin(), table_sites.end(), pos);
    return it != table_sites.end() and *it == pos ? (int) (it - table_sites.begin()) : -1;
}

void Node::build_missing_table() {
    missing_table.resize(table_sites.size());
    for (size_t s = 0; s < table_sites.size(); s++) {
        missing_table[s] = is_missing(table_sites[s]);
    }
}

double Node::called_width(int bin, double assayed) const {
    auto lo = lower_bound(width_table.begin(), width_table.end(), bin, [](const pair<int, double> &e, int b) { return e.first < b; });
    return lo != width_table.end() and lo->first == bin ? lo->second : assayed;
}

shared_ptr<Node> new_node(double t) {
    return make_shared<Node>(t);
}

thread_local vector<pair<Node *, double>> *time_journal = nullptr;
