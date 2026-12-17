//
//  main.cpp
//  SINGER
//
//  Created by Yun Deng on 3/13/23.
//

#include <iostream>
#include <fstream>
#include <sstream>
#include <set>
#include "Sampler.hpp"

static bool parse_rate(const string &value, double &rate) {
    try {
        size_t end = 0;
        double x = stod(value, &end);
        if (end == value.size()) {
            rate = x;
            return true;
        }
    } catch (const exception &) {}
    return false;
}

int main(int argc, const char * argv[]) {
    bool resume = false;
    bool no_data = false;
    bool log_moves = false;
    string tip_ages_file = "";
    string mask_file = "";
    string mask_p_file = "";
    string chrom_n = "";
    string chrom_p = "";
    bool genotype_lik = false;
    bool phase = false;
    string calls_file = "";
    string chrom_name = "";
    double g = -1;
    double r = -1, m = -1, Ne = -1;
    int num_iters = 0;
    int spacing = 1;
    double start_pos = -1, end_pos = -1;
    string input_filename = "", output_prefix = "";
    string r_value = "", m_value = "";
    double penalty = 1;
    double polar = 0.5;
    string model_name = "binary";
    int gamma_k = 1;
    bool augment = false;
    bool pruning = false;
    int burnin = 2000;
    int thin_log = -1;
    int thin_log_pos = 100;
    int scaling_rep = -1;
    int scaling_bin = 100;
    double epsilon_hmm = 0.1;
    double epsilon_psmc = 1.0/5;
    int ploidy = 2;
    int seed = 42;
    bool seed_given = false;
    vector<string> args(argv + 1, argv + argc);
    vector<pair<string, string>> given;
    for (int i = 0; i < (int) args.size(); i++) {
        if (args[i][0] == '-') {
            string value = i + 1 < (int) args.size() and args[i + 1][0] != '-' ? args[i + 1] : "";
            given.push_back({args[i], value});
        }
    }
    for (auto &g : given) {
        if (g.first == "-resume") {
            resume = true;
        }
        if (g.first == "-output") {
            output_prefix = g.second;
        }
    }
    set<string> ckp_skip = {"-resume", "-n", "-seed", "-output"};
    if (resume and !output_prefix.empty()) {
        ifstream ckp(output_prefix + ".ckp");
        if (!ckp.good()) {
            cerr << "Error: -resume needs the checkpoint " << output_prefix << ".ckp, which was not found. " << endl;
            exit(1);
        }
        string line;
        while (getline(ckp, line)) {
            istringstream iss(line);
            string flag, value;
            iss >> flag;
            getline(iss, value);
            size_t p = value.find_first_not_of(' ');
            value = p == string::npos ? "" : value.substr(p);
            bool found = false;
            for (auto &g : given) {
                if (g.first == flag) {
                    found = true;
                    if (g.second != value) {
                        cerr << "Error: " << flag << " " << g.second << " differs from the checkpoint's " << flag << " " << value << ". " << endl;
                        exit(1);
                    }
                }
            }
            if (!found) {
                args.push_back(flag);
                if (!value.empty()) {
                    args.push_back(value);
                }
            }
        }
    }
    int n_args = (int) args.size();
    for (int i = 0; i < n_args; ++i) {
        string arg = args[i];
        if (arg == "-resume") {
            if (i + 1 < n_args && args[i+1][0] != '-') {
                cerr << "Error: -resume flag doesn't take any value. " << endl;
                exit(1);
            }
            resume = true;
        }
        else if (arg == "-no_data") {
            if (i + 1 < n_args && args[i+1][0] != '-') {
                cerr << "Error: -no_data flag doesn't take any value. " << endl;
                exit(1);
            }
            no_data = true;
        }
        else if (arg == "-log_moves") {
            log_moves = true;
        }
        else if (arg == "-tip_ages") {
            if (i + 1 >= n_args || args[i+1][0] == '-') {
                cerr << "Error: -tip_ages flag cannot be empty. " << endl;
                exit(1);
            }
            tip_ages_file = args[++i];
        }
        else if (arg == "-mask_n") {
            if (i + 1 >= n_args || args[i+1][0] == '-') {
                cerr << "Error: -mask_n flag cannot be empty. " << endl;
                exit(1);
            }
            mask_file = args[++i];
        }
        else if (arg == "-mask_p") {
            if (i + 1 >= n_args || args[i+1][0] == '-') {
                cerr << "Error: -mask_p flag cannot be empty. " << endl;
                exit(1);
            }
            mask_p_file = args[++i];
        }
        else if (arg == "-genotype_lik") {
            if (i + 1 < n_args && args[i+1][0] != '-') {
                cerr << "Error: -genotype_lik flag doesn't take any value. " << endl;
                exit(1);
            }
            genotype_lik = true;
        }
        else if (arg == "-phase") {
            if (i + 1 < n_args && args[i+1][0] != '-') {
                cerr << "Error: -phase flag doesn't take any value. " << endl;
                exit(1);
            }
            phase = true;
        }
        else if (arg == "-genotype_calls") {
            if (i + 1 >= n_args || args[i+1][0] == '-') {
                cerr << "Error: -genotype_calls flag cannot be empty. " << endl;
                exit(1);
            }
            calls_file = args[++i];
        }
        else if (arg == "-chrom") {
            if (i + 1 >= n_args || args[i+1][0] == '-') {
                cerr << "Error: -chrom flag cannot be empty. " << endl;
                exit(1);
            }
            chrom_name = args[++i];
        }
        else if (arg == "-chrom_n") {
            if (i + 1 >= n_args || args[i+1][0] == '-') {
                cerr << "Error: -chrom_n flag cannot be empty. " << endl;
                exit(1);
            }
            chrom_n = args[++i];
        }
        else if (arg == "-chrom_p") {
            if (i + 1 >= n_args || args[i+1][0] == '-') {
                cerr << "Error: -chrom_p flag cannot be empty. " << endl;
                exit(1);
            }
            chrom_p = args[++i];
        }
        else if (arg == "-g") {
            if (i + 1 >= n_args || args[i+1][0] == '-') {
                cerr << "Error: -g flag cannot be empty. " << endl;
                exit(1);
            }
            try {
                g = stod(args[++i]);
            } catch (const invalid_argument&) {
                cerr << "Error: -g flag expects a number. " << endl;
                exit(1);
            }
        }
        else if (arg == "-Ne") {
            if (i + 1 >= n_args || args[i+1][0] == '-') {
                cerr << "Error: -Ne flag cannot be empty. " << endl;
                exit(1);
            }
            try {
                Ne = stod(args[++i]);
            } catch (const invalid_argument&) {
                cerr << "Error: -Ne flag expects a number. " << endl;
                exit(1);
            }
        }
        else if (arg == "-r") {
            if (i + 1 >= n_args || args[i+1][0] == '-') {
                cerr << "Error: -r flag cannot be empty. " << endl;
                exit(1);
            }
            r_value = args[++i];
        }
        else if (arg == "-m") {
            if (i + 1 >= n_args || args[i+1][0] == '-') {
                cerr << "Error: -m flag cannot be empty. " << endl;
                exit(1);
            }
            m_value = args[++i];
        }
        else if (arg == "-penalty") {
            if (i + 1 >= n_args || args[i+1][0] == '-') {
                cerr << "Error: -penalty flag cannot be empty. " << endl;
                exit(1);
            }
            try {
                penalty = stod(args[++i]);
            } catch (const invalid_argument&) {
                cerr << "Error: -penalty flag expects a number. " << endl;
                exit(1);
            }
            if (penalty <= 0) {
                cerr << "Error: -penalty must be positive. " << endl;
                exit(1);
            }
        }
        else if (arg == "-polar") {
            if (i + 1 >= n_args || args[i+1][0] == '-') {
                cerr << "Error: -polar flag cannot be empty. " << endl;
                exit(1);
            }
            try {
                polar = stod(args[++i]);
            } catch (const invalid_argument&) {
                cerr << "Error: -polar flag expects a number. " << endl;
                exit(1);
            }
            if (polar <= 0 or polar >= 1) {
                cerr << "Error: -polar flag expects a number between 0 and 1. " << endl;
                exit(1);
            }
        }
        else if (arg == "-burnin") {
            if (i + 1 >= n_args || args[i+1][0] == '-') {
                cerr << "Error: -burnin flag cannot be empty. " << endl;
                exit(1);
            }
            try {
                burnin = stoi(args[++i]);
            } catch (const invalid_argument&) {
                cerr << "Error: -burnin flag expects a number. " << endl;
                exit(1);
            }
            if (burnin < 0) {
                cerr << "Error: -burnin flag expects a number of at least 0. " << endl;
                exit(1);
            }
        }
        else if (arg == "-thin_log" or arg == "-thin_log_pos") {
            if (i + 1 >= n_args || args[i+1][0] == '-') {
                cerr << "Error: " << arg << " flag cannot be empty. " << endl;
                exit(1);
            }
            try {
                (arg == "-thin_log" ? thin_log : thin_log_pos) = stoi(args[++i]);
            } catch (const invalid_argument&) {
                cerr << "Error: " << arg << " flag expects a number. " << endl;
                exit(1);
            }
            if (thin_log_pos < 1) {
                cerr << "Error: -thin_log_pos flag expects a number of at least 1. " << endl;
                exit(1);
            }
        }
        else if (arg == "-scaling_rep") {
            if (i + 1 >= n_args || args[i+1][0] == '-') {
                cerr << "Error: -scaling_rep flag cannot be empty. " << endl;
                exit(1);
            }
            try {
                scaling_rep = stoi(args[++i]);
            } catch (const invalid_argument&) {
                cerr << "Error: -scaling_rep flag expects a number. " << endl;
                exit(1);
            }
        }
        else if (arg == "-scaling_bin") {
            if (i + 1 >= n_args || args[i+1][0] == '-') {
                cerr << "Error: -scaling_bin flag cannot be empty. " << endl;
                exit(1);
            }
            try {
                scaling_bin = stoi(args[++i]);
            } catch (const invalid_argument&) {
                cerr << "Error: -scaling_bin flag expects a number. " << endl;
                exit(1);
            }
            if (scaling_bin < 1) {
                cerr << "Error: -scaling_bin must be at least 1. " << endl;
                exit(1);
            }
        }
        else if (arg == "-hmm_epsilon") {
            if (i + 1 >= n_args || args[i+1][0] == '-') {
                cerr << "Error: -hmm_epsilon flag cannot be empty. " << endl;
                exit(1);
            }
            try {
                epsilon_hmm = stod(args[++i]);
            } catch (const invalid_argument&) {
                cerr << "Error: -hmm_epsilon flag expects a number. " << endl;
                exit(1);
            }
        }
        else if (arg == "-hmm_span") {
            if (i + 1 >= n_args || args[i+1][0] == '-') {
                cerr << "Error: -hmm_span flag cannot be empty. " << endl;
                exit(1);
            }
            try {
                ARG::span_hmm = stod(args[++i]);
            } catch (const invalid_argument&) {
                cerr << "Error: -hmm_span flag expects a number. " << endl;
                exit(1);
            }
            if (!(ARG::span_hmm > 0)) {
                cerr << "Error: -hmm_span must be above 0. " << endl;
                exit(1);
            }
        }
        else if (arg == "-psmc_bins") {
            if (i + 1 >= n_args || args[i+1][0] == '-') {
                cerr << "Error: -psmc_epsilon flag cannot be empty. " << endl;
                exit(1);
            }
            try {
                epsilon_psmc = 1.0/stod(args[++i]);
            } catch (const invalid_argument&) {
                cerr << "Error: -p flag expects a number. " << endl;
                exit(1);
            }
        }
        else if (arg == "-start") {
            if (i + 1 >= n_args || args[i+1][0] == '-') {
                cerr << "Error: -start flag cannot be empty. " << endl;
                exit(1);
            }
            try {
                start_pos = stod(args[++i]);
            } catch (const invalid_argument&) {
                cerr << "Error: -start flag expects a number. " << endl;
                exit(1);
            }
        }
        else if (arg == "-end") {
            if (i + 1 >= n_args || args[i+1][0] == '-') {
                cerr << "Error: -end flag cannot be empty. " << endl;
                exit(1);
            }
            try {
                end_pos = stod(args[++i]);
            } catch (const invalid_argument&) {
                cerr << "Error: -end flag expects a number. " << endl;
                exit(1);
            }
        }
        else if (arg == "-input") {
            if (i + 1 >= n_args || args[i+1][0] == '-') {
                cerr << "Error: -input flag cannot be empty. " << endl;
                exit(1);
            }
            input_filename = args[++i];
        }
        else if (arg == "-model") {
            if (i + 1 >= n_args || args[i+1][0] == '-') {
                cerr << "Error: -model flag expects binary, JC, K3ST, F81, HKY or GTR. " << endl;
                exit(1);
            }
            model_name = args[++i];
            if (model_name != "binary" and model_name != "JC" and model_name != "K3ST" and model_name != "F81" and model_name != "HKY" and model_name != "GTR") {
                cerr << "Error: -model flag expects binary, JC, K3ST, F81, HKY or GTR. " << endl;
                exit(1);
            }
        }
        else if (arg == "-gamma") {
            if (i + 1 >= n_args || args[i+1][0] == '-') {
                cerr << "Error: -gamma flag expects the number of rate categories. " << endl;
                exit(1);
            }
            try {
                gamma_k = stoi(args[++i]);
            } catch (...) {
                cerr << "Error: -gamma flag expects a number. " << endl;
                exit(1);
            }
            if (gamma_k < 0) {
                cerr << "Error: -gamma must be 0 or at least 1. " << endl;
                exit(1);
            }
        }
        else if (arg == "-augment") {
            if (i + 1 < n_args && args[i+1][0] != '-') {
                cerr << "Error: -augment flag doesn't take any value. " << endl;
                exit(1);
            }
            augment = true;
        }
        else if (arg == "-pruning") {
            if (i + 1 < n_args && args[i+1][0] != '-') {
                cerr << "Error: -pruning flag doesn't take any value. " << endl;
                exit(1);
            }
            pruning = true;
        }
        else if (arg == "-output") {
            if (i + 1 >= n_args || args[i+1][0] == '-') {
                cerr << "Error: -output flag cannot be empty. " << endl;
                exit(1);
            }
            output_prefix = args[++i];
        }
        else if (arg == "-n") {
            if (i + 1 >= n_args || args[i+1][0] == '-') {
                cerr << "Error: -n flag cannot be empty. " << endl;
                exit(1);
            }
            try {
                num_iters = stoi(args[++i]);
            } catch (const invalid_argument&) {
                cerr << "Error: -n flag expects a number. " << endl;
                exit(1);
            }
        }
        else if (arg == "-thin") {
            if (i + 1 >= n_args || args[i+1][0] == '-') {
                cerr << "Error: -thin flag cannot be empty. " << endl;
                exit(1);
            }
            try {
                spacing = stoi(args[++i]);
            } catch (const invalid_argument&) {
                cerr << "Error: -thin flag expects a number. " << endl;
                exit(1);
            }
        }
        else if (arg == "-seed") {
            if (i + 1 >= n_args || args[i+1][0] == '-') {
                cerr << "Error: -seed flag cannot be empty. " << endl;
                exit(1);
            }
            try {
                seed = stoi(args[++i]);
                seed_given = true;
            } catch (const invalid_argument&) {
                cerr << "Error: -seed flag expects a number. " << endl;
                exit(1);
            }
        }
        else if (arg == "-ploidy") {
            if (i + 1 >= n_args || args[i+1][0] == '-') {
                cerr << "Error: -ploidy flag expects a value (1 or 2)." << endl;
                exit(1);
            }

            try {
                ploidy = stoi(args[++i]);
            } catch (const invalid_argument&) {
                cerr << "Error: -ploidy expects 1 or 2." << endl;
                exit(1);
            }

            if (ploidy != 1 && ploidy != 2) {
                cerr << "Error: -ploidy must be 1 or 2." << endl;
                exit(1);
            }
        }
        else {
            cerr << "Error: Unknown flag. " << arg << endl;
            exit(1);
        }
    }
    if (m_value.size() == 0) {
        cerr << "-m flag missing. " << endl;
        exit(1);
    }
    bool m_is_rate = parse_rate(m_value, m);
    if (r_value.size() == 0) {
        if (!m_is_rate) {
            cerr << "Error: -r is required when -m is a rate map file. " << endl;
            exit(1);
        }
        r_value = m_value;
    }
    bool r_is_rate = parse_rate(r_value, r);
    if (Ne < 0) {
        cerr << "-Ne flag missing or invalid value. " << endl;
        exit(1);
    }
    if (input_filename.size() == 0) {
        cerr << "-input flag missing or invalid value. " << endl;
        exit(1);
    }
    if (output_prefix.size() == 0) {
        cerr << "-output flag missing or invalid value. " << endl;
        exit(1);
    }
    if (num_iters < 0) {
        cerr << "-num_iters flag is invalid. " << endl;
        exit(1);
    }
    if (spacing < 1) {
        cerr << "-thin flag is invalid. " << endl;
        exit(1);
    }
    if (tip_ages_file.size() > 0 and g <= 0) {
        cerr << "Error: -g (generation time in years) must be provided with -tip_ages. " << endl;
        exit(1);
    }
    if (thin_log < 0) {
        thin_log = max(1, (int) round(spacing/100.0));
    }
    if (scaling_rep < 0) {
        scaling_rep = model_name == "binary" ? 1 : 0;
    }
    Sampler sampler;
    sampler.thin_log = thin_log;
    sampler.thin_log_pos = thin_log_pos;
    sampler.penalty = penalty;
    sampler.polar = polar;
    sampler.scaling_rep = scaling_rep;
    Threader_smc::no_data = no_data;
    sampler.scaling_bin = scaling_bin;
    sampler.set_precision(epsilon_hmm, epsilon_psmc);
    sampler.set_input_file_prefix(input_filename);
    sampler.set_output_file_prefix(output_prefix);
    auto refuse = [](const string &message) {
        cerr << "Error: " << message << endl;
        exit(1);
    };
    auto given_flag = [&](const string &flag) { return find(args.begin(), args.end(), flag) != args.end(); };
    bool alignment = sampler.data.is_alignment();
    bool four_state = model_name != "binary";
    if (alignment) {
        if (!four_state) {
            refuse("an alignment input needs -model JC, K3ST, F81, HKY or GTR. ");
        }
        if (ploidy == 2 and given_flag("-ploidy")) {
            refuse("each sequence of an alignment is one haplotype, so -ploidy 2 applies to VCF input only. ");
        }
        ploidy = 1;
        for (string flag : {"-mask_n", "-mask_p", "-chrom", "-chrom_n", "-chrom_p", "-phase", "-genotype_lik", "-genotype_calls"}) {
            if (given_flag(flag)) {
                refuse(flag + " applies to VCF input only. ");
            }
        }
    } else if (model_name == "F81" or model_name == "HKY" or model_name == "GTR") {
        refuse("a VCF has no bases at its invariant sites, which F81, HKY and GTR need for the base frequencies; a VCF input takes -model binary, JC or K3ST. ");
    }
    if (ploidy == 1 and (genotype_lik or phase)) {
        refuse("-genotype_lik and -phase need -ploidy 2. ");
    }
    if (four_state) {
        for (string flag : {"-polar", "-penalty"}) {
            if (given_flag(flag)) {
                refuse(flag + " applies to the binary model only. ");
            }
        }
        if (augment and pruning) {
            refuse("-augment and -pruning cannot be given together. ");
        }
        if (augment and gamma_k > 1) {
            refuse("-augment takes -gamma 0 or 1. ");
        }
        if (pruning and gamma_k == 0) {
            refuse("-pruning takes -gamma 1 or more. ");
        }
    } else {
        for (string flag : {"-augment", "-gamma"}) {
            if (given_flag(flag)) {
                refuse(flag + " applies to JC, K3ST, F81, HKY and GTR. ");
            }
        }
    }
    augment = four_state and !pruning and gamma_k <= 1;
    sampler.Ne = ploidy*Ne;
    sampler.recomb_rate = r*sampler.Ne;
    sampler.mut_rate = m*sampler.Ne;
    if (!r_is_rate) {
        sampler.recomb_map.load_map(r_value, start_pos, end_pos);
        sampler.recomb_rate = sampler.recomb_map.mean_rate(start_pos, end_pos)*sampler.Ne;
    }
    if (!m_is_rate) {
        sampler.mut_map.load_map(m_value, start_pos, end_pos);
        sampler.mut_rate = sampler.mut_map.mean_rate(start_pos, end_pos)*sampler.Ne;
    }
    if (sampler.mut_rate == 0) {
        cerr << "Error: the mutation rate is set to 0. " << endl;
        exit(1);
    }
    if (sampler.recomb_rate == 0) {
        cerr << "Warning: the recombination rate is set to 0; are you sure? " << endl;
    }
    if (!resume) {
        ofstream ckp(output_prefix + ".ckp");
        for (auto &g : given) {
            if (ckp_skip.count(g.first) == 0) {
                ckp << g.first << " " << g.second << "\n";
            }
        }
        for (auto &d : vector<pair<string, int>>{{"-burnin", burnin}, {"-thin_log", thin_log}, {"-thin_log_pos", thin_log_pos}}) {
            if (none_of(given.begin(), given.end(), [&](const pair<string, string> &g) { return g.first == d.first; })) {
                ckp << d.first << " " << d.second << "\n";
            }
        }
    }
    sampler.model_name = model_name;
    sampler.gamma_k = gamma_k;
    sampler.ploidy = ploidy;
    if (tip_ages_file.size() > 0) {
        sampler.read_tip_ages(tip_ages_file, g);
    }
    sampler.augment = augment;
    sampler.log_moves = log_moves;
    sampler.random_seed = seed;
    sampler.seed_given = seed_given;
    sampler.start = start_pos;
    sampler.end = end_pos;
    sampler.data.chrom_name = chrom_name;
    sampler.data.chrom_n = chrom_n;
    sampler.data.chrom_p = chrom_p;
    sampler.data.genotype_lik = genotype_lik and !no_data;
    sampler.data.phase = phase and !no_data;
    sampler.data.four_state = four_state;
    if (calls_file.size() > 0 and !genotype_lik) {
        cerr << "Warning: -genotype_calls is ignored without -genotype_lik. " << endl;
    } else {
        sampler.data.calls = calls_file;
    }
    if (mask_file.size() > 0) {
        sampler.data.read_mask(mask_file, start_pos);
    }
    if (mask_p_file.size() > 0) {
        sampler.data.read_positive_mask(mask_p_file, start_pos, end_pos);
    }
    if (resume) {
        sampler.sequence_length = end_pos - start_pos;
        sampler.resume_internal_sample(num_iters, spacing, burnin);
        return 0;
    }
    sampler.load_data(start_pos, end_pos);
    sampler.iterative_start();
    sampler.start_summary(false);
    sampler.burn_in(burnin, spacing);
    sampler.internal_sample(num_iters, spacing);
    return 0;
}
