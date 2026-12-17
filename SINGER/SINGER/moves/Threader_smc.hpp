//
//  Threader_smc.hpp
//  SINGER
//
//  Created by Yun Deng on 4/4/23.
//

#ifndef Threader_smc_hpp
#define Threader_smc_hpp

#include <stdio.h>
#include <array>
#include <chrono>
#include <deque>
#include <map>
#include <sstream>
#include <tuple>
#include "ARG.hpp"
#include "Emission.hpp"
#include "approx_BSP.hpp"
#include "TSP.hpp"

class Threader_smc {

public:

    Threader_smc(double c, double q);
    
    ~Threader_smc();
    
    void reset();

    void thread(ARG &a, Node_ptr n);

    void rethread_sample(ARG &a, Node *n);
    

    void exact_internal_rethread(ARG &a, tuple<double, Branch, double> cut_point);

    double cut_time = 0;
    double start = 0;
    double end = 0;
    int start_index = 0;
    int end_index = 0;
    approx_BSP bsp = approx_BSP();
    TSP tsp = TSP();
    double gap;
    double cutoff;
    static bool no_data;
    shared_ptr<Emission> be = make_shared<Emission>();
    shared_ptr<Emission> pe = make_shared<Emission>();
    Flat_tree emit_flat;
    Tree_order emit_order;
    Peel emit_peel;
    vector<Site_messages> site_pool = {};
    unordered_map<double, int> site_slot = {};
    vector<vector<Node *>> emit_nodes = {};
    int emit_trees = 0;
    bool sparse = false;
    bool accepted = false;
    double log_cut = 0;
    double log_rest = 0;
    double q_old = 0;
    Node *query_leaf = nullptr;
    Node *removed_upper = nullptr;
    Node *joined_upper = nullptr;
    vector<vector<Msg>> full_in = {};
    vector<double> full_empty = {};
    vector<int> full_stamp = {};
    vector<vector<Msg>> next_in = {};
    vector<int> slot_site = {};
    map<double, Branch> new_joining_branches = {};
    map<double, Branch> added_branches = {};
    double pos_lo = 0;
    Tree tree_lo;
    Tree tsp_tree;
    RSP_smc tsp_rsp;
    ARG new_arg;
    ARG old_arg;
    int resume_index = -1;
    vector<char> splits = {};
    map<double, Branch>::iterator resume_join_it;
    TSP saved_tsp;
    Tree saved_tree;
    map<double, Recombination>::iterator saved_recomb_it;
    vector<pair<double, int>>::iterator saved_mut_it;
    map<double, Branch>::iterator saved_query_it;
    Branch saved_prev_branch;
    Branch saved_next_branch;
    Node *saved_query_node = nullptr;
    double saved_curr_rho = 0;
    double saved_p_tree = 0;

    void find_resume_index(ARG &a);

    void get_boundary(ARG &a);
    
    void set_check_points(ARG &a);

    void prepare_emission_tree(ARG &a, bool &stale, const Tree *tree);

    void set_emission_sites(ARG &a, Emission &e, bool &stale, int bin, vector<pair<double, int>> &mut_set, Node *query_node, const Tree *tree);

    void set_emission_groups(ARG &a, Emission &e, bool &stale, int bin, Node *query_node, const Tree *tree);

    const vector<Pattern_group> &groups_of(ARG &a, int bin);

    const Site_messages *stored_pattern(ARG &a, double tree_x, Node *query_node, double unit, const vector<char> &forced, int base);

    void run_BSP(ARG &a);

    void run_TSP(ARG &a);

    void run_TSP(ARG &a, map<double, Branch> &jb, bool resume = false);
    
    void sample_joining_branches(ARG &a);

    void sample_joining_points(ARG &a);


    bool joins_deleted_node(ARG &a, map<double, Branch> &lineage);

    bool keeps_deleted_node(ARG &a);

    double cut_ratio(ARG &a);

    double log_passed(ARG &a, ARG &full);

    double exact_acceptance_ratio(ARG &a);

    double log_pi_ratio(ARG &a);

    double data_log_ratio(ARG &a);

    double history_log_ratio(ARG &a);

    vector<int> ratio_below = {};

    vector<vector<Pattern_group>> bin_groups = {};
    vector<char> bin_grouped = {};

    Flat_tree ratio_flat;
    Tree_order ratio_order;
    vector<vector<Msg>> ratio_ref = {};
    vector<vector<Msg>> ratio_pattern = {};
    Peel ratio_peel;
    vector<Msg> ratio_cell = {};
    vector<char> group_missing = {};
    int base_tree = -1;
    Node *base_query = nullptr;
    double base_unit = -1;
    const Site_messages *base_set[max_states] = {};
    map<tuple<double, Node *, double>, vector<int>> pattern_slot = {};
    vector<int> *tree_slots = nullptr;
    double slots_x = 0, slots_unit = 0;
    Node *slots_query = nullptr;
    deque<Site_messages> pattern_store = {};
    vector<vector<char>> pattern_forced = {};
    vector<int> pattern_base = {};
    int pattern_used = 0;
    int forced_n = 0;

};

#endif /* Threader_smc_hpp */
