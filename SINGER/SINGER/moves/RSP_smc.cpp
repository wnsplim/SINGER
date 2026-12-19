//
//  RSP_smc.cpp
//  SINGER
//
//  Created by Yun Deng on 3/13/23.
//

#include "RSP_smc.hpp"

RSP_smc::RSP_smc() {
}

void RSP_smc::set_tree(Tree &tree) {
    events.clear();
    for (auto &x : tree.parents) {
        if (x.first->time > 0) {
            events.push_back({x.first->time, x.first});
        }
    }
    sort(events.begin(), events.end());
    set_levels();
}

void RSP_smc::set_levels() {
    level_times.assign(1, 0.0);
    level_lambda.assign(1, 0.0);
    int above = 0;
    for (auto &e : events) {
        above += e.second->is_sample ? -1 : 1;
    }
    level_counts.assign(1, 1.0 + above);
    level_g.assign(1, 0.0);
    extend_levels(0, above);
}

void RSP_smc::extend_levels(int i, int above) {
    int n = (int) events.size();
    while (i < n) {
        double t = events[i].first;
        int j = (int) level_times.size();
        while (i < n and events[i].first == t) {
            above -= events[i].second->is_sample ? -1 : 1;
            i++;
        }
        double g = demography.integral(t);
        level_lambda.push_back(level_lambda[j-1] + level_counts[j-1]*(g - level_g[j-1]));
        level_times.push_back(t);
        level_counts.push_back(1.0 + above);
        level_g.push_back(g);
    }
}

int RSP_smc::level_of(double s) {
    const double *base = level_times.data();
    int len = (int) level_times.size();
    while (len > 1) {
        int half = len/2;
        base = (base[half] <= s) ? base + half : base;
        len -= half;
    }
    return (int) (base - level_times.data());
}

double RSP_smc::lambda(double s) {
    int j = level_of(s);
    return level_lambda[j] + level_counts[j]*(demography.integral(s) - level_g[j]);
}

double RSP_smc::level_mass(int j, double a, double b, double lam_hi, double extra) {
    double k = level_counts[j] + extra;
    double top = lambda(b) + (extra > 0 ? demography.integral(b) : 0) - lam_hi;
    if (demography.same_epoch(a, b)) {
        double bottom = lambda(a) + (extra > 0 ? demography.integral(a) : 0) - lam_hi;
        return (exp(top) - exp(bottom))/(k*demography.rate(a));
    }
    return exp(top)*demography.back(k, a, b);
}

double RSP_smc::exp_lambda_integral(double lo, double hi) {
    double lam_hi = lambda(hi);
    double total = 0;
    int j = level_of(lo);
    double a = lo;
    while (a < hi) {
        double b = (j + 1 < (int) level_times.size()) ? min(level_times[j+1], hi) : hi;
        total += level_mass(j, a, b, lam_hi, 0);
        a = b;
        j += 1;
    }
    return total;
}

double RSP_smc::sister_mass(double lo, double hi) {
    double lam_hi = lambda(hi) + demography.integral(hi);
    double total = 0;
    int j = level_of(lo);
    double a = lo;
    while (a < hi) {
        double b = (j + 1 < (int) level_times.size()) ? min(level_times[j+1], hi) : hi;
        total += level_mass(j, a, b, lam_hi, 1);
        a = b;
        j += 1;
    }
    return total;
}

double RSP_smc::draw_start_time(double lo, double hi) {
    double lam_hi = lambda(hi);
    vector<double> piece_lo, piece_hi, piece_mass;
    int j = level_of(lo);
    double a = lo;
    while (a < hi) {
        double b = (j + 1 < (int) level_times.size()) ? min(level_times[j+1], hi) : hi;
        piece_lo.push_back(a);
        piece_hi.push_back(b);
        piece_mass.push_back(level_mass(j, a, b, lam_hi, 0));
        a = b;
        j += 1;
    }
    double w = uniform_random()*accumulate(piece_mass.begin(), piece_mass.end(), 0.0);
    int p = 0;
    while (p + 1 < (int) piece_mass.size() and w > piece_mass[p]) {
        w -= piece_mass[p];
        p += 1;
    }
    double k = level_counts[level_of(piece_lo[p])];
    if (!demography.same_epoch(piece_lo[p], piece_hi[p])) {
        return demography.solve_back(k, piece_lo[p], piece_hi[p], uniform_random()*demography.back(k, piece_lo[p], piece_hi[p]));
    }
    double h = k*demography.rate(piece_lo[p]);
    double u = piece_lo[p] + log1p(uniform_random()*expm1(h*(piece_hi[p] - piece_lo[p])))/h;
    return min(max(u, piece_lo[p]), piece_hi[p]);
}

vector<Branch> RSP_smc::source_candidates(Recombination &r) {
    vector<Branch> candidates;
    for (Branch b : r.deleted_branches) {
        if (b.upper_node == r.deleted_node and b.lower_node->time < r.inserted_node->time) {
            if (r.create(Branch(b.lower_node, r.inserted_node))) {
                candidates.push_back(b);
            }
        }
    }
    return candidates;
}

double RSP_smc::start_lower_bound(const Branch &candidate, double cut_time, const Branch &own) {
    double lo = candidate.lower_node->time;
    return (candidate == own) ? max(cut_time, lo) : lo;
}

void RSP_smc::sample_recombination(Recombination &r, double cut_time, Tree &tree, const Branch &own) {
    if (r.start_time > 0) {
        return;
    }
    if (r.deleted_branches.size() == 0) {
        return;
    }
    set_tree(tree);
    double join_time = r.inserted_node->time;
    double lam_join = lambda(join_time);
    vector<Branch> candidates = source_candidates(r);
    vector<double> weights(candidates.size(), 0.0);
    for (int i = 0; i < (int) candidates.size(); i++) {
        double lo = start_lower_bound(candidates[i], cut_time, own);
        double hi = min(join_time, candidates[i].upper_node->time);
        if (lo < hi) {
            weights[i] = exp_lambda_integral(lo, hi)*exp(lambda(hi) - lam_join);
        }
    }
    double total = accumulate(weights.begin(), weights.end(), 0.0);
    if (total <= 0) {
        cerr << "no candidates in smc sampling at position " << r.pos << endl;
        exit(1);
    }
    double w = uniform_random()*total;
    int c = 0;
    while (c + 1 < (int) candidates.size() and w > weights[c]) {
        w -= weights[c];
        c += 1;
    }
    r.source_branch = candidates[c];
    r.start_time = draw_start_time(start_lower_bound(r.source_branch, cut_time, own), min(join_time, r.source_branch.upper_node->time));
    r.find_target_branch();
    r.find_recomb_info();
}

double RSP_smc::log_start_density(Recombination &r) {
    double join_time = r.inserted_node->time;
    double lo = r.source_branch.lower_node->time;
    double hi = min(join_time, r.source_branch.upper_node->time);
    if (r.start_time < lo or r.start_time > hi) {
        return -numeric_limits<double>::infinity();
    }
    return lambda(r.start_time) - lambda(join_time);
}

double RSP_smc::log_start_marginal(Recombination &r, double cut_time, const Branch &own) {
    double join_time = r.inserted_node->time;
    double lam_join = lambda(join_time);
    double total = 0;
    for (Branch &b : source_candidates(r)) {
        double lo = start_lower_bound(b, cut_time, own);
        double hi = min(join_time, b.upper_node->time);
        if (lo < hi) {
            total += exp_lambda_integral(lo, hi)*exp(lambda(hi) - lam_join);
        }
    }
    return log(total);
}

void RSP_smc::set_tree(const Flat_tree &tree) {
    events.clear();
    for (auto &x : tree.parents) {
        if (x.first->time > 0) {
            events.push_back({x.first->time, x.first});
        }
    }
    set_levels();
    stale = 0;
}

void RSP_smc::update_tree(const Recombination &r) {
    auto has_lower = [](const set<Branch> &s, Node *n) {
        return any_of(s.begin(), s.end(), [n](const Branch &b) { return b.lower_node == n; });
    };
    auto at = [&](double t) {
        return lower_bound(events.begin(), events.end(), t, [](const pair<double, Node *> &e, double x) { return e.first < x; });
    };
    double lo = numeric_limits<double>::infinity();
    for (const Branch &b : r.deleted_branches) {
        Node *n = b.lower_node;
        if (n->time > 0 and !has_lower(r.inserted_branches, n)) {
            auto it = at(n->time);
            while (it->second != n) {
                ++it;
            }
            events.erase(it);
            lo = min(lo, n->time);
        }
    }
    for (const Branch &b : r.inserted_branches) {
        Node *n = b.lower_node;
        if (n->time > 0 and !has_lower(r.deleted_branches, n)) {
            events.insert(at(n->time), {n->time, n});
            lo = min(lo, n->time);
        }
    }
    int js = (int) (lower_bound(level_times.begin(), level_times.end(), lo) - level_times.begin());
    level_times.resize(js);
    level_counts.resize(js);
    level_g.resize(js);
    level_lambda.resize(js);
    extend_levels((int) (at(lo) - events.begin()), (int) level_counts[js-1] - 1);
    stale = min(stale, js);
}

double RSP_smc::visible_length(const Flat_tree &tree) {
    int m = (int) level_times.size();
    int j0 = max(stale - 1, 0);
    a_sum.resize(m);
    e_sum.resize(m);
    eg_sum.resize(m);
    g_tail.resize(m);
    e_lev.resize(m);
    g_lev.resize(m);
    a_sum[0] = 0;
    e_sum[0] = 0;
    eg_sum[0] = 0;
    g_tail[m-1] = 0;
    for (int j = j0; j + 1 < m; j++) {
        double k = level_counts[j];
        double d = level_times[j+1] - level_times[j];
        double decay = -expm1(-k*(level_g[j+1] - level_g[j]));
        double b = demography.back(k, level_times[j], level_times[j+1]);
        e_lev[j] = demography.same_epoch(level_times[j], level_times[j+1]) ? exp(level_lambda[j+1])*decay/(k*demography.rate(level_times[j])) : exp(level_lambda[j+1])*b;
        g_lev[j] = exp(-level_lambda[j])*decay/k;
        a_sum[j+1] = a_sum[j] + d/k - b/k;
        e_sum[j+1] = e_sum[j] + e_lev[j];
    }
    for (int j = m - 2; j >= 0; j--) {
        g_tail[j] = g_tail[j+1] + g_lev[j];
    }
    for (int j = 0; j + 1 < m; j++) {
        eg_sum[j+1] = eg_sum[j] + e_lev[j]*g_tail[j+1];
    }
    int nb = (int) tree.parents.size();
    levels.resize(nb);
    slots.reset(nb/2);
    for (int i = 0, j = 0; i < nb; i++) {
        Node *c = tree.parents[i].first;
        while (j + 1 < m and level_times[j + 1] <= c->time) {
            j++;
        }
        levels[i] = j;
        if (!c->is_sample) {
            slots.insert(c, j);
        }
    }
    double length = 0, total = 0;
    for (int i = 0; i < (int) tree.parents.size(); i++) {
        Node *p = tree.parents[i].second;
        if (p->index == -1) {
            continue;
        }
        length += tree.lengths[i];
        int jc = levels[i], jp = slots.find(p);
        total += (a_sum[jp] - a_sum[jc]) + (eg_sum[jp] - eg_sum[jc]) - g_tail[jp]*(e_sum[jp] - e_sum[jc]);
    }
    stale = m;
    return length - total;
}

void RSP_smc::approx_sample_recombination(Recombination &r, double cut_time) {
    if (r.start_time > 0) {
        return;
    }
    if (r.deleted_branches.size() == 0) {
        return;
    }
    vector<Branch> source_candidates;
    for (Branch b : r.deleted_branches) {
        if (b.upper_node == r.deleted_node and b.lower_node->time < r.inserted_node->time) {
            if (r.create(Branch(b.lower_node, r.inserted_node))) {
                source_candidates.push_back(b);
            }
        }
    }
    double lb1, lb2, ub1, ub2;
    if (source_candidates.size() == 1) {
        r.source_branch = source_candidates[0];
        lb1 = max(cut_time, r.source_branch.lower_node->time);
        ub1 = min(r.source_branch.upper_node->time, r.inserted_node->time);
        r.start_time = choose_time(lb1, ub1);
    } else if (source_candidates.size() == 2) {
        lb1 = max(cut_time, source_candidates[0].lower_node->time);
        lb2 = max(cut_time, source_candidates[1].lower_node->time);
        ub1 = min(source_candidates[0].upper_node->time, r.inserted_node->time);
        ub2 = min(source_candidates[1].upper_node->time, r.inserted_node->time);
        if (0.5 <= (ub1 - lb1)/(ub1 + ub2 - lb1 - lb2)) {
            r.source_branch = source_candidates[0];
            r.start_time = choose_time(lb1, ub1);
        } else {
            r.source_branch = source_candidates[1];
            r.start_time = choose_time(lb2, ub2);
        }
    } else {
        cerr << "no candidates in smc sampling at position " << r.pos << endl;
        exit(1);
    }
    if (r.deleted_node->time == r.inserted_node->time) {
        if (time_journal != nullptr) {
            time_journal->push_back({r.inserted_node, r.inserted_node->time});
        }
        r.inserted_node->time = nextafter(r.inserted_node->time, numeric_limits<double>::infinity());
    }
    r.find_target_branch();
    r.find_recomb_info();
    assert(r.target_branch != Branch());
    assert(r.merging_branch != Branch());
    assert(r.start_time >= cut_time);
    double ub = min(r.deleted_node->time, r.inserted_node->time);
    if (r.start_time >= ub) {
        r.start_time = nextafter(ub, -numeric_limits<double>::infinity());
    }
}

double RSP_smc::choose_time(double lb, double ub) {
    assert(!isinf(ub));
    double mt = log(0.5*(exp(lb) + exp(ub)));
    if (ub - lb < 0.01) {
        mt = 0.5*(lb + ub);
    }
    assert(mt >= lb and mt <= ub);
    return mt;
}
