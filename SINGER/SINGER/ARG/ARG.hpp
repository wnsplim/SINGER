//
//  ARG.hpp
//  SINGER
//
//  Created by Yun Deng on 4/14/22.
//

#ifndef ARG_hpp
#define ARG_hpp

#include <stdio.h>
#include <map>
#include "Recombination.hpp"
#include "Tree.hpp"
#include "RSP_smc.hpp"
#include "Rate_map.hpp"
#include "Site_model.hpp"
#include <array>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <functional>
#include <mutex>
#include <atomic>
#include <utility>

template <class C> class Shared {

public:

    shared_ptr<C> p = make_shared<C>();

    Shared() {}

    Shared(const C &c) : p(make_shared<C>(c)) {}

    Shared &operator=(const C &c) {
        p = make_shared<C>(c);
        return *this;
    }

    operator C &() { return *p; }
    operator const C &() const { return *p; }
    template <class K> decltype(auto) operator[](const K &k) { return (*p)[k]; }
    template <class K> decltype(auto) operator[](const K &k) const { return as_const(*p)[k]; }
    auto begin() { return p->begin(); }
    auto end() { return p->end(); }
    auto begin() const { return as_const(*p).begin(); }
    auto end() const { return as_const(*p).end(); }
    size_t size() const { return p->size(); }
    bool empty() const { return p->empty(); }
    decltype(auto) front() const { return as_const(*p).front(); }
    void push_back(const typename C::value_type &v) { p->push_back(v); }
    template <class... A> decltype(auto) insert(A &&...a) { return p->insert(std::forward<A>(a)...); }
    template <class... A> void assign(A &&...a) { p->assign(std::forward<A>(a)...); }
    template <class... A> void resize(A &&...a) { p->resize(std::forward<A>(a)...); }
    void clear() { p->clear(); }
    template <class K> auto lower_bound(const K &k) const { return as_const(*p).lower_bound(k); }
    template <class K> auto find(const K &k) const { return as_const(*p).find(k); }
    template <class K> size_t count(const K &k) const { return p->count(k); }
};

typedef array<double, max_states> Msg;

const Msg ones = [] { Msg m; m.fill(1.0); return m; }();

inline void push_up(const double *T, int S, bool product, const Msg &m, Msg &parent) {
    if (product) {
        parent[0] *= m[0] + T[1]*m[1];
        parent[1] *= m[1] + T[2]*m[0];
        return;
    }
    for (int s = 0; s < S; s++) {
        double v = 0;
        for (int t = 0; t < S; t++) {
            v += T[S*s + t]*m[t];
        }
        parent[s] *= v;
    }
}

inline void transmit(const double *T, int S, bool product, const Msg &m, Msg &out) {
    if (product) {
        out[0] = m[0] + T[1]*m[1];
        out[1] = m[1] + T[2]*m[0];
        return;
    }
    for (int s = 0; s < S; s++) {
        double v = 0;
        for (int t = 0; t < S; t++) {
            v += T[S*s + t]*m[t];
        }
        out[s] = v;
    }
}

inline void transmit_up(const double *T, int S, bool product, const Msg &a, Msg &out) {
    if (product) {
        out[0] = a[0] + T[2]*a[1];
        out[1] = a[1] + T[1]*a[0];
        return;
    }
    for (int s = 0; s < S; s++) {
        double v = 0;
        for (int t = 0; t < S; t++) {
            v += T[S*t + s]*a[t];
        }
        out[s] = v;
    }
}

struct Genotype_likelihood {
    double pos;
    Node *leaves[2];
    int alleles;
    double L[16];
    int base[4];
};

struct Mutation_row {
    Branch branch;
    int state;
    char informed;
    double time;
};

struct Site {
    vector<char> leaf = {};
    vector<pair<Node *, char>> inner = {};
    vector<Mutation_row> rows = {};
    double rate = 0;

    int state(Node *n) const {
        if (n->is_sample) {
            return leaf[n->index];
        }
        auto it = lower_bound(inner.begin(), inner.end(), n, [](const pair<Node *, char> &e, Node *m) { return e.first < m; });
        return it != inner.end() and it->first == n ? it->second : 0;
    }

    void set(Node *n, int s);
};

struct Site_table {
    vector<Site> sites = {};
    vector<map<double, Site>> bins = {};
    vector<vector<pair<double, int>>> exception_sites = {};
    vector<vector<Msg>> full_in = {};
    vector<double> full_empty = {};
    vector<int> full_stamp = {};
};

struct Cell_row {
    double pos;
    int leaf[2];
    char state[2];
};

struct Read_row {
    double pos;
    int lower;
    int upper;
    int state;
    char informed;
    double time;
};

struct Bin_gaps {
    bool built = false;
    vector<int> sample = {};
    vector<int> d = {};
    vector<double> at = {};
    vector<double> before = {};
    double tail = 0;
    bool uniform = false;
    vector<int> full = {};
    double count = 0;
    vector<array<double, max_states>> bases = {};
    array<double, max_states> tail_bases = {};
    array<double, max_states> all_bases = {};
    array<double, max_states> count_bases = {};
    double all_count = 0;
};

struct Gap_table {
    mutex m;
    atomic<size_t> size{0};
    vector<Bin_gaps> bins = {};
};

struct Tree_order {
    vector<double> times = {};
    vector<int> up = {};
    vector<vector<int>> children = {};
    int top = -1;
    vector<int> leaf = {};
    Node_slots slots;

    void assign(const Flat_tree &flat, Node *root_node);

    int index_of(Node *n) const { return n->is_sample ? leaf[n->index] : slots.find(n); }
};

inline double masked_sum(const double *row, unsigned mask) {
    double v = 0;
    for (int a = 0; a < max_states; a++) {
        if (mask >> a & 1) {
            v += row[a];
        }
    }
    return v;
}

struct Edge_transitions {
    int stamp = -1;
    int model = -1;
    double unit = -1;
    vector<double> P = {};
};

struct Peel {
    vector<char> missing = {};
    vector<Msg> msg = {};
    vector<Msg> empty = {};
    int count[max_states] = {};
    int leaf[2] = {-1, -1};
    vector<int> path = {};
    vector<char> in_path = {};
    vector<Msg> alt = {};
    vector<Msg> outside = {};
    vector<char> in_main = {};
    mutable vector<Edge_transitions> trans = {};
    mutable int trans_next = 0;
};

struct Site_messages {
    double unit = 0;
    vector<Msg> in = {};
    vector<Msg> above = {};
    Msg nu = ones;
    int top = -1;
    int tree = -1;
    double empty_term = 0;
    double scale = 1;
    vector<Site_messages> alt = {};
    double z = 0;
    vector<Site_messages> parts = {};
    bool silent = false;
    vector<unsigned char> kind = {};
    vector<signed char> upper_state = {};
    vector<signed char> lower_state = {};
    vector<double> fixed = {};
    array<double, max_states> weight = ones;
    double rate = 1;
    double T = 0;
    int base = -1;
    int partner = -1;
};

enum Join_kind : unsigned char { E1, E2, ROOT };

struct Join_case {
    Join_kind kind = E1;
    bool query = false;
    int anchor = -1;
    double length = 0;
};

struct Pattern_group {
    vector<char> forced = {};
    vector<pair<double, double>> ranges = {};
    array<double, max_states> count = {};
    double unknown = 0;
};

struct Joint_terms {
    double fwd[4] = {0, 0, 0, 0};
    double T = 0;
    double A[max_states] = {};
    long double log_c[max_states] = {};
    long double F[max_states] = {};
    long double Fc[max_states] = {};
    long double R[max_states] = {};
};

struct Column_statistics {
    double pos = 0;
    int changes = 0;
    array<double, max_states> time = {};
};

struct History_statistics {
    array<array<double, max_states>, max_states> changes = {};
    array<double, max_states> time = {};
    array<double, max_states> root = {};
    vector<Column_statistics> columns = {};
    map<double, array<double, max_states + 1>> groups = {};
};

const double *edge_transitions(const Site_model &model, const Flat_tree &flat, double unit, const Peel &p);

struct Walk_part {
    double lo = 0;
    double hi = 0;
    map<double, Recombination>::iterator first;
    Flat_tree flat;
};

class ARG {
    
public:
    
    double Ne = 1;
    double time_offset = 0;
    Node_ptr root = new_node(numeric_limits<double>::infinity());
    Node *cut_node = nullptr;
    Node_ptr cut_node_owner = nullptr;
    double cut_time = 0;
    Shared<set<double>> mutation_sites;
    shared_ptr<Site_table> site_table = make_shared<Site_table>();
    Site &site_of(double pos);
    int site_bin = 0;
    void fill_sites(const vector<Node *> &leaves);
    void for_sites(const function<void(double, Site &)> &f);
    map<double, vector<Mutation_row>> history_rows();
    map<double, Recombination> recombinations = {};
    int bin_num = 0;
    double penalty = 1;
    double ancestral_prob = 0.5;
    Site_model model;
    bool augment = false;
    Shared<vector<char>> column_base;
    bool unknown_base() const { return column_base.empty() and model.states > 2; }
    bool any_missing = false;
    Shared<vector<double>> unassayed_sites;
    double sequence_length = 0;
    Shared<vector<double>> coordinates;
    Shared<vector<double>> rhos;
    Shared<vector<double>> thetas;
    vector<Node_ptr> node_owner = {};
    vector<Node_ptr> dead_nodes = {};
    vector<Node *> node_list = {};
    int num_samples = 0;
    void release_dead_nodes();
    void release_dead_nodes(vector<unordered_set<Node *>> &found);
    static void keep_records(const map<double, Recombination> &records, const map<double, Tree> &trees, unordered_set<Node *> &live);
    set<Node *, compare_node> sample_nodes = {};
    set<Node *, compare_node> node_set = {};
    map<double, Branch> joining_branches = {};
    map<double, Branch> removed_branches = {};
    
    double start = 0;
    double end = 0;
    double cut_pos = 0;
    Tree cut_tree;
    Tree start_tree;
    Branch left_branch;
    Branch right_branch;
    static double span_hmm;
    double window_lo = 0;
    double window_hi = INT_MAX;
    int edge = 0;
    double stretch = 0;

    ARG();
    
    ARG(double N, double l);
    
    ~ARG();
    
    void discretize(double s);

    void discretize(Rate_map &rm, Rate_map &mm, double start, double unit, double r);
    
    int get_index(double x);
    
    void compute_rhos_thetas(double r, double m, Rate_map &rm, Rate_map &mm, double start);
    
    void build_singleton_arg(const Node_ptr &n);
    
    void add_sample(const Node_ptr &n);
    
    void add_node(Node *n);
    
    void add_new_node(double t, bool sample);

    Tree get_tree_at(double x);

    map<double, Tree> anchors = {};
    vector<pair<double, double>> anchor_dirty = {};
    int anchor_step = 0;

    void anchors_changed(double lo, double hi);

    void rebuild_anchors();

    Node *get_query_node_at(double x);

    static double stop_prob(int n);

    bool draw_ends(const tuple<double, Branch, double> &cut_point, double &lo, double &hi);

    void remove(tuple<double, Branch, double> cut_point, double lo = -1, double hi = INT_MAX);

    void write_left_end(const Branch &join);

    void write_right_end(const Branch &join);

    void add(map<double, Branch> &new_joining_branches, map<double, Branch> &added_branches);

    bool empties_cut_span_end_recombination(map<double, Branch> &new_joining_branches, map<double, Branch> &added_branches);

    void smc_sample_recombinations(map<double, Branch> &lineage);

    void approx_sample_recombinations();

    void read_coordinates(string filename);

    void write_coordinates(string filename);

    void read_sample(string filename);

    double get_arg_length();


    tuple<double, Branch, double> sample_uniform_cut();

    Shared<vector<Genotype_likelihood>> genotype_likelihoods;

    Shared<unordered_map<Node *, vector<int>>> leaf_entries;

    void index_genotype_likelihoods();

    void index_missing(const vector<Node *> &leaves);

    Shared<vector<pair<double, int>>> site_list;

    vector<pair<double, int>>::iterator site_at(double x);

    void size_messages();

    pair<const int *, const int *> entries_in(Node *leaf, double x, double y) const;

    void site_missing(const Flat_tree &flat, double pos, vector<char> &missing);

    void root_prior(double *prior) const;

    Msg leaf_message(int code) const;

    int cell_code(const Genotype_likelihood &g, int h) const { return model.branch_product ? h : g.base[h]; }

    int cell_allele(const Genotype_likelihood &g, Node *leaf, double pos) {
        int s = site_of(pos).state(leaf);
        return model.branch_product ? s : (int) (find(g.base, g.base + g.alleles, s) - g.base);
    }

    int cell_count(const Genotype_likelihood &g) const { return g.alleles*g.alleles; }

    int cell_allele_of(const Genotype_likelihood &g, int c, int j) const { return j == 0 ? c % g.alleles : c / g.alleles; }

    int count_index(int code) const { return model.branch_product ? code : __builtin_ctz(code); }

    void peel_site(const Flat_tree &flat, const Tree_order &t, double unit, double pos, Peel &p, int base = -1, const vector<char> *forced_missing = nullptr, Node *partner = nullptr, int partner_state = 0, Node *leaf = nullptr, const Msg &tip = ones);

    double root_value(const Msg &top, bool seen0, bool seen1) const;

    double site_value(const Flat_tree &flat, const Tree_order &t, double unit, double pos, Peel &p);

    void emission_site(const Flat_tree &flat, const Tree_order &t, double unit, double pos, Node *query, Peel &p, Site_messages &s, int base = -1, const vector<char> *forced_missing = nullptr, Node *partner = nullptr, int partner_state = 0, Node *leaf = nullptr, const Msg &tip = ones);

    void cell_sum_site(const Flat_tree &flat, const Tree_order &t, double unit, const Genotype_likelihood &g, Node *leaf, Node *query, Peel &p, Site_messages &s);

    void emission_single(const Flat_tree &flat, const Tree_order &t, double unit, double pos, Node *query, Peel &p, Site_messages &s, int base, const vector<char> *forced_missing, Node *partner = nullptr, int partner_state = 0, Node *leaf = nullptr, const Msg &tip = ones);

    void sparse_site(const Flat_tree &flat, const Tree_order &t, double unit, double pos, Node *query, Node *removed, Node *joined, double cut, Peel &p, Site_messages &s, const vector<Msg> *full, const double *empty);

    void sparse_single(const Flat_tree &flat, const Tree_order &t, double unit, double pos, Node *query, Node *removed, Node *joined, double cut, Peel &p, Site_messages &s, const vector<Msg> &full, double empty);

    void graft_single(const Flat_tree &flat, const Tree_order &t, double unit, const vector<Msg> &in, const Branch &added, const Branch &joined, vector<Msg> &out) const;

    void draw_site_states(const Flat_tree &flat, const Tree_order &t, double unit, double pos, Peel &p, vector<int> &state, int &category, int base = -1, const vector<char> *forced_missing = nullptr);

    int node_state(const Site &s, Node *n) const { return __builtin_ctz((unsigned) s.state(n)); }

    int node_state(Node *n, double pos) { return node_state(site_of(pos), n); }

    int exception_base(int bin, double pos) const;

    void column_below(const Flat_tree &flat, const Tree_order &t, double pos, const vector<char> *forced, vector<int> &below);

    unsigned query_mask(const Tree_order &t, Node *query, const vector<int> &below, double pos, int base);

    Join_case join_case(const Flat_tree &flat, const Tree_order &t, const vector<int> &below, const Branch &b, double time, Node *query, bool query_data, double unit);

    int join_state(const Join_case &c, const Flat_tree &flat, const vector<Mutation_row> &rows, const Branch &b, double time, double pos);

    int branch_state(const vector<Mutation_row> &rows, const Branch &b, double time, double pos);

    double join_value(const Join_case &c, int s, unsigned mask) const;

    double node_weights(const Branch &b, double time, double t_d, int xu, int xl, unsigned mask, double unit, double *w) const;

    bool all_same_state(const Flat_tree &flat, const vector<int> &below, double pos, int base);

    bool only_replaced_changes(const vector<Mutation_row> &rows, int base, const Join_case &cn, const Join_case &co, const Branch &bn, const Branch &bo, double pos);

    map<array<double, 10>, Joint_terms> joint_cache = {};

    const Joint_terms &joint_terms(const Join_case &cn, const Join_case &co, const Branch &bn, double tn, const Branch &bo, double to, double T, double unit);

    long double joint_log_mix(const Joint_terms &j, const long double *v, int base) const;

    double pattern_entry(int b, double uT, double l) const;

    double group_entry(const Join_case &c, int b) const;

    double group_constant(const Join_case &c, int b, double uT) const;

    double data_length(const Flat_tree &flat, const Tree_order &t, const vector<int> &below) const;

    void pattern_weights(const Flat_tree &flat, const Tree_order &t, const vector<int> &below, double unit, array<double, max_states> &w) const;

    map<double, double> read_rates = {};

    vector<pair<double, double>> rate_journal = {};

    double column_rate(double pos) { return model.continuous_gamma() ? site_of(pos).rate : 1.0; }

    void journal_rate(double pos, double v, bool keep);

    int forced_size() const;

    void pattern_groups(int bin, int n, vector<Pattern_group> &out);

    void pattern_groups(int bin, int n, vector<Pattern_group> &out, vector<char> &forced);

    void history_site(const Flat_tree &flat, const Tree_order &t, double unit, double pos, Node *query, Site_messages &s, const Msg *weights = nullptr);

    void history_cell_site(const Flat_tree &flat, const Tree_order &t, double unit, const Genotype_likelihood &g, Node *query, Site_messages &s);

    void cell_join_weights(const Flat_tree &flat, const Tree_order &t, const vector<int> &below, const Genotype_likelihood &g, Node *query, const Branch &br, double time, double u, double *w);

    void draw_cells(map<double, Branch> &joins, map<double, Branch> &added, double x, double y);

    void history_pattern(const Flat_tree &flat, const Tree_order &t, double unit, const vector<char> &forced, Node *query, Site_messages &s);

    void pattern_fill(const Flat_tree &flat, const Tree_order &t, double unit, const vector<int> &below, Node *query, Site_messages &s);

    vector<pair<double, vector<Mutation_row>>> row_journal = {};
    unordered_map<double, int> row_journaled = {};
    vector<tuple<Node *, double, double>> history_journal = {};
    vector<pair<int, vector<pair<double, int>>>> exception_journal = {};
    unordered_set<int> exception_journaled = {};
    vector<int> history_below = {};
    vector<char> history_main = {};
    vector<char> history_forced = {};
    vector<Pattern_group> history_groups = {};

    vector<Mutation_row> &journal_rows(double pos);

    void journal_state(Node *n, double pos, int s);

    vector<pair<double, int>> &journal_exceptions(int bin);

    void restore_histories();

    void keep_histories();

    void detach_histories();

    void attach_histories(map<double, Branch> &joins, map<double, Branch> &added);

    void redraw_histories();

    void history_statistics(History_statistics &st);

    double statistics_log_density(const History_statistics &st) const;

    double alpha_log_density(const History_statistics &st) const;

    void redraw_rates(const History_statistics &st);

    vector<Read_row> read_rows = {};

    vector<double> read_model_values = {};

    void load_histories();

    void mark_informed(map<double, vector<Mutation_row>> &state);

    void mixture_counts(const Flat_tree &flat, const Tree_order &t, double unit, double pos, Peel &p, vector<Msg> &above, vector<double> &differs, vector<char> &informed_msg, vector<char> &informed_tip, int base = -1, const vector<char> *forced_missing = nullptr);

    void base_counts(double s, double t, array<double, max_states> &n) const;

    void entry_weights(const Flat_tree &flat, const Tree_order &t, double unit, double pos, const Genotype_likelihood &g, Peel &p, double *w);

    void set_entry(const Flat_tree &flat, const Tree_order &t, double unit, double pos, const Genotype_likelihood &g, int c, Peel &p);

    double collapsed_site_value(const Flat_tree &flat, const Tree_order &t, double unit, double pos, const Genotype_likelihood &g, Peel &p);

    void draw_states(const Flat_tree &flat, const Tree_order &t, double unit, const Peel &p, vector<int> &state);

    size_t draw_table_size(int nb) const { return (size_t) (2*model.states*model.states + 2*model.states)*nb + model.states + 1; }

    void draw_table(const Flat_tree &flat, const Tree_order &t, double unit, const Peel &p, double *table);

    void draw_from_table(const double *table, int nb, const Tree_order &t, vector<int> &state);

    void path_from_table(const double *table, int nb, int k, int a, int b, double x, vector<pair<double, int>> &path);

    void resample_site(const Flat_tree &flat, const Tree_order &t, int bin, double pos, size_t e, size_t f, Node *only, Peel &p);

    void resample_entries(Node *leaf, double x, double y);

    void resample_genotypes();

    void set_lengths(Flat_tree &flat, const function<double(Node *)> *time_of);

    void outside_messages(const Flat_tree &flat, const Tree_order &t, double unit, const Peel &p, vector<Msg> &above);

    void site_counts(const Flat_tree &flat, const Tree_order &t, double unit, const Peel &p, const vector<Msg> &above, vector<double> &differs, vector<char> &informed_msg, vector<char> &informed_tip);

    void draw_mutations(const function<double(Node *)> *time_of, map<double, vector<Mutation_row>> &out, bool state);

    vector<tuple<int, int, double, double>> branch_rows();

    int threads = 1;

    function<void(int, const function<void(int, int)> &)> parallel = [](int n, const function<void(int, int)> &f) {
        for (int i = 0; i < n; i++) {
            f(0, i);
        }
    };

    vector<Walk_part> walk_parts(int count = 0);

    int owner(int key, int keys) const { return (int) ((long long) key*threads/keys); }

    void build_gaps();

    int fine_parts() const { return 128*threads; }

    int wave_parts() const { return 4*threads; }

    int fold_wave_parts() const { return 2*threads; }

    void in_waves(int count, const function<void(int, int, Walk_part &)> &work, const function<void()> &flush, int folds = 0, const function<void(int, int)> &fold = nullptr);

    void informed_edges(int count, const function<void(int, int, double, Node *, Node *, double, double)> &add, const function<void()> &flush, int folds = 0, const function<void(int, int)> &fold = nullptr);

    void informed_edges(Walk_part &w, const vector<pair<double, double>> &global, const function<void(Node *, Node *, double, double)> &add);

    void expected_counts(Walk_part &w, const function<double(Node *)> *time_of, const function<void(int, int, Node *, Node *, double, double, double)> &add);

    void expected_counts(int count, const function<double(Node *)> *time_of, const function<void(int, int, double, int, int, Node *, Node *, double, double, double)> &add, const function<void()> &flush, int folds = 0, const function<void(int, int)> &fold = nullptr);

    void mapping_counts(const function<double(Node *)> *time_of, const vector<tuple<int, int, double, double>> &rows, const map<double, vector<Mutation_row>> &draws, vector<double> &expected, vector<double> &informed_bases);

    Shared<vector<double>> assayed;
    Shared<vector<pair<double, double>>> masked;

    void compute_assayed();

    void clear_remove_info();

    double corrected_smc_prior(map<double, Branch> &joining, map<double, Branch> &lineage, int lo, int hi, double p, const Tree &tree_p, vector<pair<double, bool>> &passed);

    Flat_tree likelihood_tree;

    Tree_order likelihood_order;

    Peel likelihood_peel;

    vector<vector<Msg>> reference_msg = {}, pattern_msg = {};

    void reference_peel(const Flat_tree &flat, const Tree_order &t, double unit, vector<Msg> &msg, int base = 0) const;

    void repeel_path(const Flat_tree &flat, const Tree_order &t, double unit, int k, vector<Msg> &msg) const;

    double mutation_log_likelihood(map<double, Branch> &lineage, double x, double y, double p, const Tree &tree_p);

    shared_ptr<Gap_table> gap_table = make_shared<Gap_table>();

    const Bin_gaps &gaps_of(int bin) const;

    Branch lineage_branch_before(map<double, Branch> &lineage, double x);

    set<double> get_check_points();

    bool check_disjoint_nodes(double x, double y);

    Recombination new_recombination(double pos, Branch prev_added_branch, Branch prev_joining_branch, Branch next_added_branch, Branch next_joining_branch);

    void remove_empty_recombinations();

    void create_node_set();

    void number_nodes();

    vector<Cell_row> cell_rows();

    void write_sample(string filename, const vector<Cell_row> &cells, const vector<double> &rescaled, const map<double, vector<Mutation_row>> &draws, const vector<tuple<int, int, double, double>> &rows, const vector<double> &expected, const vector<double> &informed_bases);

    void read_nodes(const vector<double> &times);

    void read_branches(const vector<double> &v);

    void read_recombs(const vector<double> &v);

    void read_cells(string filename);

};

bool compare_edge(const tuple<int, int, double, double>& edge1, const tuple<int, int, double, double>& edge2);


#endif /* ARG_hpp */
