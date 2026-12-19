//
//  TSP.hpp
//  SINGER
//
//  Created by Yun Deng on 9/25/23.
//

#ifndef TSP_hpp
#define TSP_hpp

#include <stdio.h>
#include <deque>
#include "random_utils.hpp"
#include "Interval.hpp"
#include "Emission.hpp"
#include "coalescent_calculator.hpp"

class TSP {
    
public:
    
    double cut_time = 0;
    double gap = 0;
    int min_num = 1;
    double width_cap = 1;
    double epsilon = 1e-7;
    double sister_mass = 0;

    set<double> check_points = {};
    shared_ptr<Emission> eh;
    shared_ptr<coalescent_calculator> cc;
    shared_ptr<coalescent_calculator> cc1;

    double per_length(double rho, double L);
    static thread_local int counter;
    
    TSP();
    
    ~TSP();
    
    void set_gap(double q);
    
    void set_emission(shared_ptr<Emission> e);
    
    void set_check_points(set<double> &p);
    
    size_t n_rows = 0;

    deque<Interval> arena = {};
    size_t n_arena = 0;

    vector<Node_ptr> node_owner = {};

    Interval *make_interval(Branch b, double tl, double tu, int init_pos);

    void push_row(const vector<double> &v);

    void reset();

    vector<double> saved_row = {};

    vector<Interval> saved_intervals = {};

    void save_state(TSP &s);

    void restore_state(TSP &s);

    void reserve_memory(int length);

    void start(Branch &branch, double t);
    
    void set_interval_constraint(Recombination &r);
    
    void set_point_constraint(Recombination &r);
    
    Interval *search_point_interval(Recombination &r);
    
    void transfer(Recombination &r, Branch &prev_branch, Branch &next_branch);
    
    void recombine(Branch &prev_branch, Branch &next_branch);
    
    void forward(double rho);
    
    void null_emit(double theta, Node *query_node);
    
    void mut_emit(Node *query_node);
    
    map<double, Node *> sample_joining_nodes(int start_index, vector<double> &coordinates);

    double eval_joining_nodes(map<double, Branch> &old_jb, map<double, Branch> &old_ab, int start_index, vector<double> &coordinates);

    int find_old_interval(int x, const Branch &b, double t);

    bool pin_active = false;

    bool pinned(Interval *iv);

    double stay_mass(Interval *iv, vector<Interval *> &intervals, vector<double> &probs);

    double jump_mass(Interval *iv, vector<Interval *> &intervals, vector<double> &probs);

    double ffbs_stay_logq(int x, Interval *iv);

    double ffbs_jump_logq(int x, Interval *iv);

    void eval_time_at(Interval *interval, double t);

    int curr_index = 0;
    Branch curr_branch = Branch();
    vector<Interval *> curr_intervals = {};
    vector<pair<int, vector<Interval *>>>  state_spaces = {{INT_MAX, {}}};
    int n_spaces = 1;

    vector<pair<int, pair<double, double>>> swaps = {};
    size_t applied = 0;

    void rewind_to(int x);

    void forward_to(int x);

    vector<double> lower_sums = {};
    vector<double> upper_sums = {};
    vector<double> diagonals = {};
    vector<double> factors = {};
    vector<double> masses = {};
    vector<double> lower_diagonals = {};
    vector<double> stays = {};
    vector<double> selfs = {};

    struct Kernel {
        vector<double> lower, factors, stays, selfs, masses;
    };
    vector<Kernel> kernels = {};
    int n_kernels = 0;
    vector<int> kernel_at = {};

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

    vector<double> cd_lb = {}, cd_ub = {}, cd_time = {};
    vector<double> cd_diagonals = {}, cd_lower = {}, cd_factors = {}, cd_stays = {}, cd_selfs = {};
    double cd_rho = -1, cd_sister_mass = -1, cd_top = 0;
    bool cd_valid = false;
    vector<double> A = {}, Bv = {}, BA = {}, BB = {}, GA = {}, GB = {}, HA = {}, HB = {}, SA = {}, SB = {};
    double cc_lowest_change = numeric_limits<double>::infinity();

    struct Stored {
        Branch branch;
        double rho, sister_mass, cut_time;
        vector<double> key, times, diagonals, lower, factors, stays, selfs;
        vector<int> signs;
    };
    struct Store {
        vector<Stored> entries;
        size_t n = 0;
    };
    Store store = {};
    vector<double> key = {};
    bool find_stored(double rho);
    void keep_stored(double rho);
    struct Jump {
        bool empty = false;
        double m = 0, m2 = 0, q = 0, d = 0;
    };
    struct Masses {
        Branch branch;
        double sister_mass, cut_time;
        vector<double> key, times, time, fm;
        vector<int> signs;
        vector<Jump> base, self, lower, factor;
    };
    struct Mass_store {
        vector<Masses> entries;
        size_t n = 0;
    };
    Mass_store mass_store = {};
    Masses *find_masses();
    void build_masses(Masses &e);
    void assemble(const Masses &e, double rho);

    Interval *tb_interval = nullptr;
    Node *tb_keep = nullptr;
    int tb_kernel = -1;
    double tb_stay = 0;
    
    int dim = 0;
    vector<double> temp = {};
    vector<double> null_emit_probs = {};
    vector<double> mut_emit_probs = {};
    int sample_index = -1;
    double sel_log_q = 0;
    double time_log_q = 0;
    Node *find_node = nullptr;
    vector<double> trace_back_probs = {};
    vector<vector<double>> forward_probs = {};

    double non_recomb_prob(double rho, double s);


    double own_mass(double t, double lb, double ub);

    static double own_mass(coalescent_calculator &c0, coalescent_calculator &c1, double t, double lb, double ub);

    static double rejoin_density(coalescent_calculator &c0, coalescent_calculator &c1, double rho, double s, double t);

    void weigh_start(double t);

    void weigh_end(double rho, double t);

    void weigh_lineage(Recombination &r);

    void scale_row(vector<double> &f, const vector<double> &w);

    void fill_interval_time(Interval *iv);
    
    vector<double> generate_grid(double lb, double ub);

    double get_prop(double lb1, double ub1, double lb2, double ub2);
    
    void set_dimensions();
    
    void compute_null_emit_probs(double theta, Node *query_node);
    
    void compute_mut_emit_probs(Node *query_node);
    
    void compute_diagonals(double rho);

    void compute_lower_sums();

    void compute_upper_sums();

    void compute_factors();

    void compute_trace_back_probs(int x, Interval *interval, vector<Interval *> &intervals);
    
    void sanity_check(Recombination &r);
    
    void transfer_intervals(Recombination &r, Branch &prev_branch, Branch &next_branch);
    
    void generate_intervals(Branch &next_branch, double lb, double ub);
    
    void set_state_space(int x);

    vector<Interval *> &get_state_space(int x);
    
    int get_interval_index(Interval *interval, vector<Interval *> &intervals);
    
    int get_prev_breakpoint(int x);
    
    Interval *sample_curr_interval(int x);
    
    Interval *sample_prev_interval(Interval *interval, int x);
    
    Interval *sample_source_interval(Interval *interval, int x);
    
    Interval *sample_recomb_interval(Interval *interval, int x);
    
    int trace_back_helper(Interval *interval, int x);
    
    double sample_time(double lb, double ub);

    Node *sample_joining_node(Interval *interval);
};


#endif /* TSP_hpp */
