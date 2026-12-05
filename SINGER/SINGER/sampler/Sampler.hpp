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
#include "ARG.hpp"
#include "Threader_smc.hpp"
#include "Emission.hpp"
#include "Scaler.hpp"
#include "Rate_map.hpp"
#include "Data_reader.hpp"

class Sampler {

public:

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
