//
//  Sampler.hpp
//  SINGER
//
//  Created by Yun Deng on 3/31/23.
//

#ifndef Sampler_hpp
#define Sampler_hpp

#include <stdio.h>
#include <chrono>
#include <sstream>
#include <filesystem>
#include <charconv>
#include <thread>
#include <mutex>
#include <condition_variable>
#include <atomic>
#include <queue>
#include "ARG.hpp"
#include "Threader_smc.hpp"
#include "Emission.hpp"
#include "Scaler.hpp"
#include "Rate_map.hpp"
#include "Data_reader.hpp"

struct Round_log {
    vector<tuple<double, double, char>> moves = {};
    vector<pair<double, double>> changed = {};
};

struct Window {
    double lo, hi;
    map<double, Recombination> records = {};
};

struct Version {
    vector<pair<double, shared_ptr<Recombination>>> records = {};
    vector<pair<double, shared_ptr<Tree>>> anchors = {};
};

struct Part_state {
    shared_ptr<Version> current = nullptr;
    int holder = -1;
    vector<int> reserved = {};
    vector<pair<int, shared_ptr<Version>>> touched = {};
};

struct Site_copy {
    vector<pair<int, Site>> sites = {};
    vector<pair<int, map<double, Site>>> bins = {};
    vector<pair<int, vector<pair<double, int>>>> exceptions = {};
    int full_lo = 0;
    vector<vector<Msg>> full_in = {};
    vector<double> full_empty = {};
    vector<int> full_stamp = {};
};

enum Update_state { NEW, WAITING, RUNNING, WRITTEN };

enum Take_result { TAKEN, WAITS, WALK_AGAIN };

struct Walk_again {};

struct Update {
    atomic<bool> stop{false};
    Update_state state = NEW;
    int stopper = -1;
    int dep = -1;
    bool queued = false;
    bool lowest = false;
    int first = -1, last = -1;
    int reserved_first = -1, reserved_last = -1;
    vector<shared_ptr<Version>> seen = {};
    double s = 0, e = 0, e_key = 0;
    Site_copy sites;
    vector<pair<Node *, double>> times = {};
    vector<Node_ptr> nodes = {};
    int made = 0;
    Round_log log;
    vector<int> waiters = {};
    vector<int> blocked = {};
    vector<uint64_t> prints = {};
};

class Sampler {

public:

    vector<Window> parts = {};
    vector<Part_state> part_state = {};
    long long round_updates = 0;
    int threads = 0;
    double part_length = 16000;
    int waiting_per_core = 4;
    vector<ARG> thread_args = {};
    vector<unique_ptr<Threader_smc>> thread_threaders = {};
    vector<thread> workers = {};
    mutex lock;
    condition_variable block_done;
    vector<condition_variable> work_ready = {}, parts_changed = {};
    vector<mutex> work_lock = {};
    vector<int> given = {}, idle_workers = {};
    atomic<bool> shutdown{false};
    long long block_begin = 0;
    int block_size = 0, next_new = 0, low = 0, waiting = 0, block_base = 0;
    atomic<long long> takebacks{0};
    uint64_t stream_key = 0;
    vector<unique_ptr<Update>> updates = {};
    priority_queue<int, vector<int>, greater<int>> ready = {};
    vector<Node_ptr> dropped = {};
    vector<thread> pool = {};
    mutex pool_call, pool_lock;
    condition_variable pool_done;
    struct Pool_thread {
        mutex lock;
        condition_variable start;
        long long round = 0;
    };
    vector<Pool_thread> pool_threads = {};
    const function<void(int, int)> *pool_task = nullptr;
    int pool_n = 0;
    atomic<int> pool_next{0}, pool_active{0};
    long long pool_round = 0;
    bool pool_stop = false;

    double rho_unit = 4e-3;
    double Ne = 1;
    Rate_map recomb_map;
    Rate_map mut_map;
    double mut_rate = 0;
    double recomb_rate = 0;
    string output_prefix = "";
    double start = 0;
    double end = 0;
    double sequence_length = 0;
    ARG arg;
    bool augment = false;
    int ploidy = 2;
    vector<double> tip_times = {};
    double tip_offset = 0;
    double bsp_c = 0.01;
    double tsp_q = 0.05;
    int random_seed = 0;
    bool seed_given = false;
    double penalty = 1;
    double polar = 0.99;
    int scaling_rep = 5;
    int scaling_bin = 100;
    Site_model model;
    string model_name = "binary";
    int gamma_k = 1;
    int sample_index = 0;
    int thin_log = 0;
    int thin_log_pos = 100;
    long long moves_done = 0;
    vector<double> log_positions = {};
    vector<double> log_stats = {};
    vector<vector<int>> log_histories = {};
    vector<char> log_dirty = {};
    vector<char> log_changed = {};
    int code_width = 2;
    ofstream summary_file;
    ofstream trees_file;
    bool log_moves = false;
    ofstream moves_file;
    set<Node_ptr, compare_node> sample_nodes = {};
    vector<Node_ptr> ordered_sample_nodes = {};
    Data_reader data;

    Sampler();

    void set_precision(double c, double q);

    void set_input_file_prefix(string f);

    void set_output_file_prefix(string f);

    Node_ptr new_sample(int i);

    void read_tip_ages(string filename, double g);

    void order_samples();

    void load_data(double start_pos, double end_pos);

    void set_model();

    void load_states(vector<Node *> &leaves);

    void update_model(const function<double()> &log_likelihood, int repeats, bool substitution, bool alpha);

    void update_model();

    void set_augment();

    void start_model(bool resume);

    void write_model();

    void set_missing(vector<Node *> &leaves);

    void set_entries(vector<Node *> &leaves);

    void build_singleton_arg();

    void iterative_start();

    void sweep_samples();

    void start_summary(bool resume);

    void refresh_summary();

    void write_summary_row();

    void write_trees_row();

    void assemble();

    Tree tree_at(double x);

    long long record_count();

    void parallel(int n, const function<void(int, int)> &f);

    void wake(int count);

    void attempt(Threader_smc &threader, ARG &a, Round_log &out);

    void write_round(Round_log &out);

    void make_parts();

    int part_of(double x);

    void keep(Update &u, ARG &a);

    void restore(Update &u);

    uint64_t fingerprint(int p);

    Update &at(int u) { return *updates[u]; }

    void push_ready(int u);

    void reserve(int u);

    void unreserve(int u);

    bool new_allowed();

    int pick();

    void hand_out(bool new_numbers);

    void unblock(Update &U);

    void wake_up();

    void give_back(int t, int u, int dep);

    void walk(int u);

    Take_result take(int t, int u);

    void run_update(int t, int u);

    void write_update(int u);

    void work(int t);

    void run_block(long long from, int n);

    ~Sampler();

    void run_moves(Threader_smc &threader, int num_moves);

    void burn_in(int num_moves, int spacing);

    void internal_sample(int num_iters, int spacing);

    void resume_internal_sample(int num_iters, int spacing, int burn);

    vector<double> rescale();

    void write_output(string filename);

    void start_log();

    void write_log(long long iteration, string type);

    void load_resume_arg(string filename);

    void read_resume_point(const vector<string> &words, string filename);
};

#endif /* Sampler_hpp */
