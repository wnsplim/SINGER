//
//  RSP_smc.hpp
//  SINGER
//
//  Created by Yun Deng on 3/13/23.
//

#ifndef RSP_smc_hpp
#define RSP_smc_hpp

#include <stdio.h>
#include <math.h>
#include <map>
#include "random_utils.hpp"
#include "Branch.hpp"
#include "Tree.hpp"
#include "Recombination.hpp"
#include "Demography.hpp"

class RSP_smc {
    
public:
    
    RSP_smc();

    void set_tree(Tree &tree);

    double sister_mass(double lo, double hi);

    void sample_recombination(Recombination &r, double cut_time, Tree &tree, const Branch &own);

    double log_start_density(Recombination &r);

    double log_start_marginal(Recombination &r, double cut_time, const Branch &own);

    void set_tree(const Flat_tree &tree);

    void update_tree(const Recombination &r);

    double visible_length(const Flat_tree &tree);

    void approx_sample_recombination(Recombination &r, double cut_time);

private:

    vector<double> level_times = {};
    vector<double> level_counts = {};
    vector<double> level_g = {};
    vector<double> level_lambda = {};

    void set_levels();

    void extend_levels(int i, int above);

    int level_of(double s);

    double lambda(double s);

    vector<pair<double, Node *>> events = {};
    Node_slots slots;
    vector<int> levels = {};
    vector<double> a_sum = {}, e_sum = {}, eg_sum = {}, g_tail = {}, e_lev = {}, g_lev = {};
    int stale = 0;

    double level_mass(int j, double a, double b, double lam_hi, double extra);

    double exp_lambda_integral(double lo, double hi);

    double draw_start_time(double lo, double hi);

    vector<Branch> source_candidates(Recombination &r);

    double start_lower_bound(const Branch &candidate, double cut_time, const Branch &own);

    double choose_time(double lb, double ub);

};

#endif /* RSP_smc_hpp */
