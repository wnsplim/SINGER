//
//  Recombination.hpp
//  SINGER
//
//  Created by Yun Deng on 4/9/22.
//

#ifndef Recombination_hpp
#define Recombination_hpp

#include <stdio.h>
#include "Branch.hpp"
#include "Demography.hpp"

class Recombination {
    
public:
    
    double pos;
    Branch source_branch;
    Branch target_branch;
    Branch source_sister_branch;
    Branch source_parent_branch;
    Branch recombined_branch;
    Branch merging_branch;
    Branch lower_transfer_branch;
    Branch upper_transfer_branch;
    double start_time = -1;
    Node *deleted_node = nullptr;
    Node *inserted_node = nullptr;
    set<Branch> deleted_branches = {};
    set<Branch> inserted_branches = {};
    
    Recombination();
    
    Recombination(set<Branch> db, set<Branch> ib);
    
    void set_pos(double x);
    
    bool affect(const Branch &b);
    
    bool create(const Branch &b);
    
    void find_nodes();

    void find_target_branch();

    void find_recomb_info();

    Branch trace_forward(double t, Branch curr_branch);

    Branch trace_backward(double t, Branch curr_branch);

    Branch next_joining_branch(Branch removed_branch, Branch joining_branch);

    void remove(Branch prev_removed_branch, Branch next_removed_branch, Branch prev_split_branch, Branch next_split_branch, Node *cut_node);

    void add(Branch prev_added_branch, Branch next_added_branch, Branch prev_joining_branch, Branch next_joining_branch, Node *cut_node);

    void break_front(Branch next_removed_branch, Branch next_split_branch, Node *cut_node);

    void break_end(Branch next_removed_branch, Branch next_split_branch, Node *cut_node);

    void simplify_branches();
    
    void add_deleted_branch(Branch b);
    
    void add_inserted_branch(Branch b);
    
    Branch search_upper_node(Node *n);

    Branch search_lower_node(Node *n);

    double log_lineage_factor(double cut_time, double t) const {
        double hi = min(inserted_node->time, t), lo = max(start_time, cut_time);
        return hi > lo ? -(demography.integral(hi) - demography.integral(lo)) : -0.0;
    }

};

#endif /* Recombination_hpp */
