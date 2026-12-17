//
//  approx_BSP.hpp
//  SINGER
//
//  Created by Yun Deng on 8/15/23.
//

#ifndef approx_BSP_hpp
#define approx_BSP_hpp

#include <stdio.h>
#include <deque>
#include <fstream>
#include "Tree.hpp"
#include "coalescent_calculator.hpp"
#include "approx_coalescent_calculator.hpp"
#include "Interval.hpp"
#include "Emission.hpp"

using Interval_ptr = Interval *;

class approx_BSP {
    
public:
    
    double cut_time = 0.0;
    double cutoff = 0;
    double epsilon = 1e-30;
    shared_ptr<Emission> eh;
    set<double> check_points = {};

    vector<double> rhos = {};
    vector<double> recomb_sums = {};
    vector<double> weight_sums = {};

    int curr_index = 0;
    vector<pair<int, vector<Interval_ptr>>>  state_spaces = {{INT_MAX, {}}};
    vector<Interval_ptr> curr_intervals = {};
    vector<Interval_ptr> temp_intervals = {};
    vector<pair<int, vector<double>>> times = {{INT_MAX, {}}};
    vector<pair<int, vector<double>>> weights = {{INT_MAX, {}}};
    
    static bool exact_calculator;
    shared_ptr<coalescent_calculator> cc;
    shared_ptr<approx_coalescent_calculator> ca;

    double prob(double x, double y) { return ca ? ca->prob(x, y) : cc->prob(x, y); }

    double find_median(double x, double y) { return ca ? ca->find_median(x, y) : cc->find_median(x, y); }

    vector<pair<Interval_info, vector<Interval_ptr>>> transfer_intervals = {};
    vector<pair<Interval_info, vector<double>>> transfer_weights = {};

    double prev_rho = -1;
    double prev_theta = -1;
    double prev_width = -1, prev_crho = -1, prev_scale = -1;
    Node *prev_node = nullptr;
    vector<double> null_logs = {};
    bool null_logs_valid = false;
    Node *log_node = nullptr;
    double log_crho = -1, log_scale = -1, log_unit = -1;
    vector<Edge_matrices> edge_cache = {};
    vector<double> norms = {}, alt_norms = {};
    long logs_stamp = 0, norm_stamp = -1, alt_stamp = -1;
    double norm_width = -1, alt_width = -1;
    double norm_counts[max_states] = {}, norm_unknown = -1;
    void update_norms(Node *query_node);
    
    int dim = 0;
    double recomb_sum = 0;
    double weight_sum = 0;
    vector<double> temp = {};
    vector<double> time_points = {};
    vector<double> raw_weights = {};
    vector<double> recomb_probs = {};
    vector<double> recomb_weights = {};
    vector<double> null_emit_probs = {};
    vector<double> mut_emit_probs = {};
    int sample_index = -1;
    vector<double> trace_back_probs = {};
    vector<double> eval_recomb_probs = {};
    const double *eval_rp_times = nullptr;
    size_t eval_rp_n = 0;
    double eval_rp_rho = -1;
    unique_ptr<double, void (*)(void *)> forward_probs = {nullptr, free};
    size_t forward_cap = 0;
    vector<size_t> row_starts = {0};
    size_t n_used = 0;

    set<Branch> valid_branches = {};
    
    size_t n_rows = 0;

    double *row(int i) { return forward_probs.get() + row_starts[i]; }

    size_t row_size(int i) { return row_starts[i + 1] - row_starts[i]; }

    approx_BSP();

    ~approx_BSP();

    void push_row(const vector<double> &v);

    void push_row(int n);

    void reset();

    void reserve_memory(int length);
    
    void start(Tree &tree, double t);
    
    void set_cutoff(double x);
    
    void set_emission(shared_ptr<Emission> e);
    
    void set_check_points(set<double> &p);
    
    void forward(double rho);

    void transfer(Recombination &r);

    void scale_row(int x, const vector<double> &w);

    void weigh_start(coalescent_calculator &c1, double t);

    void weigh_end(coalescent_calculator &c1, double rho, double t);

    void weigh_lineage(Recombination &r);

    double landing_weight(Recombination &r, int i);

    double get_recomb_prob(double rho, double t);
    
    void null_emit(double theta, Node *query_node);
    
    void mut_emit(Node *query_node);
    
    map<double, Branch> sample_joining_branches(int start_index, vector<double> &coordinates);

    double branch_log_q(map<double, Branch> &joining_branches, int start_index, vector<double> &coordinates);

    vector<int> step_bin = {};
    const vector<double> *bin_rhos = nullptr;
    vector<Branch> path_branch = {};

    double path_rows(map<double, Branch> &joining_branches, vector<double> &coordinates);

    void set_dimensions();
    
    void compute_recomb_probs(double rho);
    
    void compute_recomb_weights(double rho);
    
    void compute_null_emit_prob(double theta, Node *query_node);
    
    void compute_mut_emit_probs(Node *query_node);
    
    void transfer_helper(Interval_info &next_interval, Interval_ptr &prev_interval, double w);
    
    void transfer_helper(Interval_info &next_interval);
    
    void add_new_branches(Recombination &r);
    
    void compute_interval_info();
    
    void sanity_check(Recombination &r);
    
    void generate_intervals(Recombination &r);
    
    double get_overwrite_prob(Recombination &r, double lb, double ub);
    
    void process_interval(Recombination &r, int i);
    
    void process_source_interval(Recombination &r, int i);
    
    void process_target_interval(Recombination &r, int i);
    
    void process_other_interval(Recombination &r, int i);

    int get_prev_breakpoint(int x);
    
    vector<Interval_ptr> &get_state_space(int x);
    
    vector<double> &get_time_points(int x);
    
    vector<double> &get_raw_weights(int x);
    
    int get_interval_index(Interval_ptr interval, vector<Interval_ptr> &intervals);
    
    void simplify(map<double, Branch> &joining_branches);
    
    deque<Interval> arena = {};
    size_t n_arena = 0;
    size_t n_transfer_weights = 0;
    size_t n_transfer_intervals = 0;

    Interval_ptr make_interval(Branch b, double tl, double tu, int init_pos);

    Interval_ptr sample_curr_interval(int x);
    
    Interval_ptr sample_prev_interval(int x);
    
    Interval_ptr sample_source_interval(Interval_ptr interval, int x);
    
    int trace_back_helper(Interval_ptr interval, int x);
    
    double avg_num_states();
    
};

#endif /* approx_BSP_hpp */
