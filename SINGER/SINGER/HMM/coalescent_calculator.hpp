//
//  coalescent_calculator.hpp
//  SINGER
//
//  Created by Yun Deng on 6/25/23.
//

#ifndef coalescent_calculator_hpp
#define coalescent_calculator_hpp

#include <stdio.h>
#include <map>
#include <math.h>
#include "Branch.hpp"
#include "Tree.hpp"
#include "Recombination.hpp"
#include "Demography.hpp"

class coalescent_calculator {

public:

    double cut_time;
    int extra = 0;

    coalescent_calculator(double t);

    ~coalescent_calculator();

    void start(set<Branch> &branches);

    void start(Tree &tree);

    void update(Recombination &r);

    void update(double t_old, double t_new);

    double tail(double x);

    double prob(double x, double y);

    double rel_prob(double x, double y);

    double prob_inv(double x, double y, double u);

    double log_density(double x, double y, double s);

    double find_median(double x, double y);

    double surv(double x);

    double surv_inv(double p);

    double recomb_mass(double s, double t);

    int locate(double x);

    int advance(double x, int j);

    double tail(double x, int j, double &s);

    double recomb_mass(double x, int j, double d, double &m);

    double recomb_density(double x);

    size_t num_times() const { return t.size(); }

    const vector<double> &times() const { return t; }

    const vector<int> &signs() const { return sgn; }

private:

    vector<double> t = {};
    vector<int> sgn = {};
    vector<int> kk = {};
    vector<double> G = {};
    vector<double> Lam = {};
    vector<double> E = {};
    vector<double> T = {};
    vector<double> W = {};
    vector<double> B = {};
    int rebuild_from = 0;
    double memo_x[4] = {}, memo_t[4] = {};
    int memo_n = 0, memo_next = 0;

    void set_events(vector<pair<double, int>> &events);

    void refresh();

    double tail_at(double x);

};

#endif /* coalescent_calculator_hpp */
