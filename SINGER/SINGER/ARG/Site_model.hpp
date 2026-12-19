//
//  Site_model.hpp
//  SINGER
//

#ifndef Site_model_hpp
#define Site_model_hpp

#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>
#include <utility>
using namespace std;

const int max_states = 4;

class Site_model {

public:

    int states = 2;
    string name = "binary";
    bool branch_product = true;
    vector<double> pi = {0.5, 0.5};
    vector<double> rates = {1.0};
    double alpha = 0;
    int categories = 1;
    double kappa = 1;
    vector<double> exchangeabilities = {1.0};
    int stamp = 0;
    int closed_form = 0;
    double closed_rate[3] = {};

    void set(const string &model, const vector<double> &frequencies, const vector<double> &exchangeabilities, double kappa);

    void closed_terms(double x, double *E) const;

    double closed_value(const double *E, int i, int j) const;

    void set_gamma(int k, double shape);

    void refresh() {
        set(name, pi, exchangeabilities, kappa);
        set_gamma(categories, alpha);
    }

    vector<double> values() const {
        if (branch_product) {
            return {};
        }
        vector<double> v = {kappa};
        v.insert(v.end(), pi.begin(), pi.end());
        v.insert(v.end(), exchangeabilities.begin(), exchangeabilities.end());
        v.push_back(alpha);
        return v;
    }

    void set_values(const vector<double> &v) {
        if (v.empty()) {
            return;
        }
        kappa = v[0];
        copy(v.begin() + 1, v.begin() + 1 + pi.size(), pi.begin());
        copy(v.begin() + 1 + pi.size(), v.end() - 1, exchangeabilities.begin());
        alpha = v.back();
        refresh();
    }

    bool has_kappa() const { return name == "HKY"; }

    bool has_frequencies() const { return name == "F81" or name == "HKY" or name == "GTR"; }

    bool has_exchangeabilities() const { return name == "GTR" or name == "K3ST"; }

    vector<int> exchangeability_classes() const {
        if (name == "K3ST") {
            return {0, 1, 2, 2, 1, 0};
        }
        return {0, 1, 2, 3, 4, 5};
    }

    bool continuous_gamma() const { return categories == 0; }

    bool base_symmetric() const { return name == "JC" or name == "K3ST"; }

    void transition(double x, double *T) const {
        if (branch_product) {
            T[0] = 1;
            T[1] = x;
            T[2] = x;
            T[3] = 1;
            return;
        }
        int SS = states*states;
        if (memo_stamp != stamp) {
            memo_stamp = stamp;
            fill(memo_x, memo_x + (1 << memo_bits), NAN);
        }
        uint64_t bits;
        memcpy(&bits, &x, sizeof bits);
        size_t slot = (size_t) ((bits*0x9E3779B97F4A7C15ULL) >> (64 - memo_bits));
        if (memo_x[slot] == x) {
            memcpy(T, &memo_T[SS*slot], SS*sizeof(double));
            return;
        }
        transition_eigen(x, T);
        memo_x[slot] = x;
        memcpy(&memo_T[SS*slot], T, SS*sizeof(double));
    }

    void transition_eigen(double x, double *T) const;

    double transition_entry(double x, int i, int j) const;

    double transition_dot(double x, int i, const double *w) const;

    double rate(int i, int j) const { return rate_matrix[states*i + j]; }

    double rate_integrated_entry(int b, double A, double l) const;

    long double log_rate_integrated_stay(int b, long double A, long double l) const;

    double h(int b, double x) const;

    vector<double> h_max = {};

    double sample_change_rate(int b, double A, double l) const;

    long double node_expectation(int b, double A, double l1, double l2, double l3, double l0) const;

    double node_excess(int b, double x1, double x2, double x3, double x0) const;

    double node_rate(int b, double A, double l1, double l2, double l3, double l0) const;

    double node_sum(double x1, double x2, double x3, int xu, int xl, const double *w) const;

    void count_matrix(double x, double *M) const;

    void sample_path(int a, int b, double x, double P_ab, vector<pair<double, int>> &path, bool change = false, double first_draw = -1) const;

    static double regularized_gamma(double a, double x);

private:

    vector<double> rate_matrix = {};
    vector<double> eigenvalues = {};
    vector<double> left = {};
    vector<double> right = {};
    vector<double> coupling = {};
    vector<double> cijk = {};
    vector<double> count_tensor = {};
    vector<double> distinct = {};
    vector<double> cijg = {};
    vector<double> split_terms = {};
    static const int memo_bits = 12;
    static thread_local int memo_stamp;
    static thread_local double memo_x[1 << memo_bits];
    static thread_local double memo_T[(max_states*max_states) << memo_bits];

    void decompose();

    void find_h_max();
};

#endif /* Site_model_hpp */
