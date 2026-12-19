//
//  Threader_smc.cpp
//  SINGER
//
//  Created by Yun Deng on 4/4/23.
//

#include "Threader_smc.hpp"

bool Threader_smc::no_data = false;

static const double split_prob = 1.0/16;

static void check_drawn_density(double q_new, double h_new) {
    if (!(isfinite(q_new) and isfinite(h_new))) {
        cerr << "Error: the proposal density of the drawn path is not finite (branch " << q_new << ", time " << h_new << ")." << endl;
        exit(1);
    }
}

static void check_ratio(double ar) {
    if (isnan(ar)) {
        cerr << "Error: the acceptance ratio of a proposal is not a number." << endl;
        exit(1);
    }
}

Threader_smc::Threader_smc(double c, double q) {
    cutoff = c;
    gap = q;
}

Threader_smc::~Threader_smc() {
}

void Threader_smc::reset() {
    bsp.reset();
    tsp.reset();
    tsp.store.n = 0;
    tsp.mass_store.n = 0;
    new_joining_branches.clear();
    added_branches.clear();
    cut_time = 0;
    start = 0;
    end = 0;
    start_index = 0;
    end_index = 0;
    resume_index = -1;
    splits.clear();
    site_slot.clear();
    emit_trees = 0;
    base_tree = -1;
    pattern_slot.clear();
    tree_slots = nullptr;
    pattern_used = 0;
}

static bool held_between(ARG &a, Node *n, double x, double y) {
    auto it = a.recombinations.find(x);
    if (it == a.recombinations.end() or it->second.inserted_node != n) {
        return false;
    }
    for (++it; it != a.recombinations.end() and it->first < y; ++it) {
        if (it->second.deleted_node == n) {
            return false;
        }
    }
    return true;
}

static bool has_gap_node(const map<double, Branch> &branches, ARG &a) {
    map<Node *, double> left_at;
    Node *current = nullptr;
    for (auto &x : branches) {
        Node *n = x.second.upper_node;
        if (n == current) {
            continue;
        }
        if (current != nullptr) {
            left_at[current] = x.first;
        }
        auto it = left_at.find(n);
        if (it != left_at.end() and !held_between(a, n, it->second, x.first)) {
            return true;
        }
        current = n;
    }
    return false;
}

void Threader_smc::thread(ARG &a, Node_ptr n) {
    cout << "Iteration: " << a.sample_nodes.size() << endl;
    cut_time = n->time;
    a.cut_time = cut_time;
    a.add_sample(n);
    get_boundary(a);
    set_check_points(a);
    cout << get_time() << " : begin BSP" << endl;
    run_BSP(a);
    cout << "BSP avg num of states: " << bsp.avg_num_states() << endl;
    cout << get_time() << " : begin sampling branches" << endl;
    sample_joining_branches(a);
    cout << get_time() << " : begin TSP" << endl;
    run_TSP(a);
    cout << get_time() << " : begin sampling points" << endl;
    sample_joining_points(a);
    cout << get_time() << " : begin adding" << endl;
    a.add(new_joining_branches, added_branches);
    cout << get_time() << " : begin sampling recombination" << endl;
    a.approx_sample_recombinations();
    a.clear_remove_info();
    cout << get_time() << " : finish" << endl;
    cout << "Number of recombinations: " << a.recombinations.size() - 2 << endl;
}

void Threader_smc::rethread_sample(ARG &a, Node *n) {
    cut_time = n->time + 1e-10;
    a.cut_pos = 0;
    a.cut_tree = a.get_tree_at(0);
    a.remove({0.0, Branch(n, a.cut_tree.parents[n]), cut_time});
    get_boundary(a);
    set_check_points(a);
    run_BSP(a);
    sample_joining_branches(a);
    run_TSP(a);
    sample_joining_points(a);
    if (keeps_deleted_node(a) and !has_gap_node(added_branches, a)) {
        a.add(new_joining_branches, added_branches);
    } else {
        a.add(a.joining_branches, a.removed_branches);
    }
    a.approx_sample_recombinations();
    a.clear_remove_info();
}

void Threader_smc::exact_internal_rethread(ARG &a, tuple<double, Branch, double> cut_point) {
    cut_time = get<2>(cut_point);
    sparse = !a.augment and !no_data;
    log_cut = -INFINITY;
    log_rest = -INFINITY;
    accepted = false;
    double lo, hi;
    if (a.draw_ends(cut_point, lo, hi)) {
        return;
    }
    a.remove(cut_point, lo, hi);
    if (a.augment) {
        a.detach_histories();
    }
    get_boundary(a);
    if (a.augment) {
        bin_grouped.assign(end_index - start_index, 0);
        bin_groups.resize(max(bin_groups.size(), bin_grouped.size()));
    }
    set_check_points(a);
    Node *query = a.removed_branches.begin()->second.lower_node;
    query_leaf = query;
    double ar = 0;
    if (!has_gap_node(a.removed_branches, a)) {
        run_BSP(a);
        q_old = bsp.branch_log_q(a.joining_branches, start_index, a.coordinates);
        if (!isinf(q_old)) {
            sample_joining_branches(a);
            find_resume_index(a);
            run_TSP(a);
            sample_joining_points(a);
            if (!has_gap_node(added_branches, a) and !joins_deleted_node(a, added_branches) and !a.empties_cut_span_end_recombination(new_joining_branches, added_branches)) {
                ar = exact_acceptance_ratio(a);
            }
        }
    }
    check_ratio(ar);
    accepted = uniform_random() < ar;
    if (accepted) {
        if (a.augment) {
            a.draw_cells(new_joining_branches, added_branches, start, end);
            a.attach_histories(new_joining_branches, added_branches);
            a.keep_histories();
        }
        a.add(new_joining_branches, added_branches);
        a.smc_sample_recombinations(added_branches);
        if (!a.augment) {
            a.resample_entries(query, start, end);
        }
        int K = (int) a.model.rates.size();
        for (int slot = 0; sparse and slot < (int) site_slot.size(); slot++) {
            if (a.site_table->full_stamp[slot_site[slot]] != a.model.stamp) {
                continue;
            }
            for (int c = 0; c < K; c++) {
                a.site_table->full_in[slot_site[slot]*K + c].swap(next_in[slot*K + c]);
            }
        }
    } else {
        a.add(a.joining_branches, a.removed_branches);
        a.smc_sample_recombinations(a.removed_branches);
        if (a.augment) {
            a.restore_histories();
        }
    }
    query_leaf = nullptr;
    a.clear_remove_info();
}

double Threader_smc::log_pi_ratio(ARG &a) {
    int lo = max(start_index - 1, 0);
    int hi = min(end_index, a.bin_num - 1);
    pos_lo = a.coordinates[lo];
    tree_lo = a.start_tree;
    {
        auto it = a.recombinations.upper_bound(start);
        while (it != a.recombinations.begin()) {
            --it;
            if (it->first < pos_lo) break;
            tree_lo.backward_update(it->second);
        }
    }
    double pi_new = a.corrected_smc_prior(new_joining_branches, added_branches, lo, hi, pos_lo, tree_lo, new_passed);
    double pi_old = a.corrected_smc_prior(a.joining_branches, a.removed_branches, lo, hi, pos_lo, tree_lo, old_passed);
    if (no_data) {
        return pi_new - pi_old;
    }
    if (a.augment) {
        return pi_new - pi_old + history_log_ratio(a);
    }
    return pi_new - pi_old + data_log_ratio(a);
}

double Threader_smc::history_log_ratio(ARG &a) {
    ratio_flat.assign(a.start_tree);
    auto recomb_it = a.recombinations.upper_bound(start);
    auto mut_it = a.mutation_sites.lower_bound(start);
    auto oj = a.joining_branches.begin(), on = a.removed_branches.begin();
    auto nj = new_joining_branches.begin(), nn = added_branches.begin();
    Branch bo, bn, ro, rn;
    bool stale = true, unknown = a.unknown_base();
    long double ll = 0;
    double w4[max_states];
    auto node_log_value = [&](const Branch &b, double time, double t_d, int xu, int xl, unsigned mask, double u) {
        return logl(a.node_weights(b, time, t_d, xu, xl, mask, u, w4)) - logl(a.model.transition_entry(u*(b.upper_node->time - b.lower_node->time), xu, xl));
    };
    for (int i = start_index; i < end_index; i++) {
        check_stop();
        double x = a.coordinates[i];
        while (oj != a.joining_branches.end() and oj->first <= x) {
            bo = oj->second;
            ++oj;
        }
        while (on != a.removed_branches.end() and on->first <= x) {
            ro = on->second;
            ++on;
        }
        while (nj != new_joining_branches.end() and nj->first <= x) {
            bn = nj->second;
            ++nj;
        }
        while (nn != added_branches.end() and nn->first <= x) {
            rn = nn->second;
            ++nn;
        }
        if (recomb_it->first == x) {
            ratio_flat.forward_update(recomb_it->second);
            ++recomb_it;
            stale = true;
        }
        if (stale) {
            ratio_order.assign(ratio_flat, a.root.get());
            stale = false;
        }
        double unit = a.penalty*a.thetas[i]/(a.coordinates[i + 1] - x);
        Node *query = ro.lower_node;
        double to = ro.upper_node->time, tn = rn.upper_node->time;
        for (const Pattern_group &g : groups_of(a, i)) {
            a.column_below(ratio_flat, ratio_order, x, &g.forced, ratio_below);
            bool data = query->is_sample ? !g.forced[query->index] : ratio_below[ratio_order.index_of(query)] > 0;
            if (!data or ratio_below[ratio_order.top] == 0) {
                continue;
            }
            Join_case co = a.join_case(ratio_flat, ratio_order, ratio_below, bo, to, query, true, unit), cn = a.join_case(ratio_flat, ratio_order, ratio_below, bn, tn, query, true, unit);
            const Joint_terms &J = a.joint_terms(cn, co, bn, tn, bo, to, unit*a.data_length(ratio_flat, ratio_order, ratio_below), unit);
            for (int b = unknown ? -1 : 0; b < (unknown ? 0 : a.model.states); b++) {
                double n = b < 0 ? g.unknown : g.count[b];
                if (n > 0) {
                    ll += n*(a.joint_log_mix(J, J.F, b) - a.joint_log_mix(J, J.R, b));
                }
            }
        }
        auto column = [&](double pos, int base) {
            a.column_below(ratio_flat, ratio_order, pos, nullptr, ratio_below);
            unsigned mask = a.query_mask(ratio_order, query, ratio_below, pos, base);
            if (mask == 0) {
                return;
            }
            double u = ratio_below[ratio_order.top] > 0 ? unit*a.column_rate(pos) : unit;
            auto [elo, ehi] = a.entries_in(query, pos, nextafter(pos, numeric_limits<double>::infinity()));
            if (elo != ehi) {
                const Genotype_likelihood &g = a.genotype_likelihoods[*elo];
                double wn[16], wo[16];
                a.cell_join_weights(ratio_flat, ratio_order, ratio_below, g, query, bn, tn, u, wn);
                a.cell_join_weights(ratio_flat, ratio_order, ratio_below, g, query, bo, to, u, wo);
                long double sn = 0, so = 0;
                for (int c = 0; c < a.cell_count(g); c++) {
                    sn += wn[c];
                    so += wo[c];
                }
                ll += logl(sn) - logl(so);
                return;
            }
            Join_case co = a.join_case(ratio_flat, ratio_order, ratio_below, bo, to, query, true, u), cn = a.join_case(ratio_flat, ratio_order, ratio_below, bn, tn, query, true, u);
            if (co.anchor < 0) {
                ll += logl(a.join_value(cn, -1, mask)) - logl(a.join_value(co, -1, mask));
                return;
            }
            const vector<Mutation_row> &rows = a.site_of(pos).rows;
            if (base >= 0 and a.only_replaced_changes(rows, base, cn, co, bn, bo, pos)) {
                const Joint_terms &J = a.joint_terms(a.join_case(ratio_flat, ratio_order, ratio_below, bn, tn, query, true, unit), a.join_case(ratio_flat, ratio_order, ratio_below, bo, to, query, true, unit), bn, tn, bo, to, unit*a.data_length(ratio_flat, ratio_order, ratio_below), unit);
                int b = unknown ? -1 : base;
                ll += a.joint_log_mix(J, J.F, b) - a.joint_log_mix(J, J.R, b);
                return;
            }
            auto log_value = [&](const Join_case &c, const Branch &br, double time) {
                if (c.kind == E1) {
                    int xu = a.node_state(br.upper_node, pos);
                    return node_log_value(br, time, query->time, xu, a.branch_state(rows, br, br.lower_node->time, pos), mask, u);
                }
                return logl(a.join_value(c, a.join_state(c, ratio_flat, rows, br, time, pos), mask));
            };
            ll += log_value(cn, bn, tn) - log_value(co, bo, to);
        };
        while (*mut_it < a.coordinates[i + 1]) {
            column(*mut_it, -1);
            ++mut_it;
        }
        for (auto &e : a.site_table->exception_sites[i]) {
            column(e.first, e.second);
        }
    }
    return ll;
}

double Threader_smc::data_log_ratio(ARG &a) {
    ratio_flat.assign(a.start_tree);
    int S = a.model.states, nbase = S == 2 ? 1 : S, K = (int) a.model.rates.size();
    bool sym = a.model.base_symmetric();
    int ncomp = sym ? 1 : nbase;
    ratio_ref.resize(nbase*K);
    ratio_pattern.resize(nbase*K);
    Msg prior = {};
    a.root_prior(prior.data());
    double T[max_states*max_states];
    Msg zero = {};
    auto [qi, qe] = a.entries_in(a.removed_branches.begin()->second.lower_node, start, end);
    auto recomb_it = a.recombinations.upper_bound(start);
    auto mut_it = a.mutation_sites.lower_bound(start);
    auto oj = a.joining_branches.begin(), on = a.removed_branches.begin();
    auto nj = new_joining_branches.begin(), nn = added_branches.begin();
    Branch bo, bn, ro, rn;
    vector<char> main;
    vector<int> path;
    int samples = (int) a.sample_nodes.size();
    vector<char> missing(samples, 0), target(samples, 0), seen(samples, 0);
    vector<int> missing_list, touched;
    int observed_main = 0, observed_sub = 0;
    double unit = -1, p_common = 1;
    bool order_stale = true, ref_valid = false, pattern_valid = false, pattern_value_valid = false, z_valid = false;
    array<double, max_states> ref_value = {}, pattern_value = {};
    double ref_value_u = 0, pattern_value_u = 0;
    bool unknown = a.unknown_base();
    double z_diff = 0;

    auto above = [&](const vector<Msg> &msg, int d, double u) {
        path.clear();
        for (int k = d; k != ratio_order.top; k = ratio_order.up[k]) {
            path.push_back(k);
        }
        Msg A = prior;
        int v = ratio_order.top;
        for (int j = (int) path.size() - 1; j >= 0; j--) {
            int c = path[j];
            Msg B = A;
            for (int sib : ratio_order.children[v]) {
                if (sib != c) {
                    a.model.transition(u*ratio_flat.lengths[sib], T);
                    push_up(T, S, a.model.branch_product, msg[sib], B);
                }
            }
            if (j == 0) {
                return B;
            }
            a.model.transition(u*ratio_flat.lengths[c], T);
            transmit_up(T, S, a.model.branch_product, B, A);
            v = c;
        }
        return A;
    };
    auto join = [&](const Branch &b, double time, Node *query, const Msg &nu, const Msg &m_d, const Msg &up, double u) {
        Msg d, n, m, v;
        a.model.transition(u*(time - b.lower_node->time), T);
        transmit(T, S, a.model.branch_product, m_d, d);
        a.model.transition(u*(time - query->time), T);
        transmit(T, S, a.model.branch_product, nu, n);
        for (int q = 0; q < S; q++) {
            m[q] = d[q]*n[q];
        }
        double w = 0;
        if (b.upper_node == a.root.get()) {
            for (int q = 0; q < S; q++) {
                w += prior[q]*m[q];
            }
            return w;
        }
        a.model.transition(u*(b.upper_node->time - time), T);
        transmit(T, S, a.model.branch_product, m, v);
        for (int q = 0; q < S; q++) {
            w += up[q]*v[q];
        }
        return w;
    };
    auto log_z = [&](const Branch &b, double time, Node *query) {
        double l2 = unit*(time - b.lower_node->time), l3 = unit*(time - query->time);
        double p = p_common*(1 + l2)*(1 + l3);
        if (b.upper_node != a.root.get()) {
            double l1 = unit*(b.upper_node->time - time);
            p *= (1 + l1)/(1 + l1 + l2);
        }
        return log1p((p - 1)/a.penalty);
    };
    auto pattern_w = [&](const vector<vector<Msg>> &set, int b, double &w_o, double &w_n) {
        Node *query = ro.lower_node;
        int kq = ratio_order.index_of(query), kd_o = ratio_order.index_of(bo.lower_node), kd_n = ratio_order.index_of(bn.lower_node);
        w_o = w_n = 0;
        for (int k = 0; k < K; k++) {
            const vector<Msg> &msg = set[b*K + k];
            double u = unit*a.model.rates[k];
            Msg up_o = bo.upper_node == a.root.get() ? zero : above(msg, kd_o, u);
            Msg up_n = bn.upper_node == a.root.get() ? zero : above(msg, kd_n, u);
            w_o += join(bo, ro.upper_node->time, query, msg[kq], msg[kd_o], up_o, u);
            w_n += join(bn, rn.upper_node->time, query, msg[kq], msg[kd_n], up_n, u);
        }
    };
    auto pattern_log_ratio = [&](const vector<vector<Msg>> &set, int b) {
        double c = a.model.branch_product ? (1 - a.penalty)*(prior[0] + prior[1]*(observed_main == 0 and observed_sub == 0 ? 1.0 : 0.0)) : 0.0;
        double w_o, w_n;
        pattern_w(set, b, w_o, w_n);
        return log((w_n - c)/(w_o - c));
    };
    auto pattern_log_ratio_unknown = [&](const vector<vector<Msg>> &set) {
        if (sym) {
            return pattern_log_ratio(set, 0);
        }
        double sum_o = 0, sum_n = 0;
        for (int b = 0; b < S; b++) {
            double w_o, w_n;
            pattern_w(set, b, w_o, w_n);
            sum_o += w_o;
            sum_n += w_n;
        }
        return log(sum_n/sum_o);
    };
    auto apply_pattern = [&]() {
        if (!pattern_valid) {
            for (int i = 0; i < ncomp*K; i++) {
                ratio_pattern[i] = ratio_ref[i];
                for (int s : missing_list) {
                    int k = ratio_order.leaf[s];
                    ratio_pattern[i][k] = ones;
                    a.repeel_path(ratio_flat, ratio_order, unit*a.model.rates[i % K], k, ratio_pattern[i]);
                }
            }
            pattern_valid = true;
            pattern_value_valid = false;
        }
        for (int s : touched) {
            if (target[s] != missing[s]) {
                missing[s] = target[s];
                int k = ratio_order.leaf[s];
                for (int i = 0; i < ncomp*K; i++) {
                    ratio_pattern[i][k] = missing[s] ? ones : a.leaf_message(a.model.branch_product ? 0 : 1 << (i/K));
                    a.repeel_path(ratio_flat, ratio_order, unit*a.model.rates[i % K], k, ratio_pattern[i]);
                }
                (main[k] ? observed_main : observed_sub) += missing[s] ? -1 : 1;
                pattern_value_valid = false;
            }
        }
        if (!pattern_value_valid) {
            for (int b = 0; b < nbase; b++) {
                pattern_value[b] = b < ncomp ? pattern_log_ratio(ratio_pattern, b) : pattern_value[0];
            }
            if (unknown) {
                pattern_value_u = pattern_log_ratio_unknown(ratio_pattern);
            }
            pattern_value_valid = true;
        }
    };
    auto entry_log_ratio = [&](const Genotype_likelihood &g, double pos) {
        Node *query = ro.lower_node;
        a.peel_site(ratio_flat, ratio_order, unit, pos, ratio_peel);
        int nc = a.cell_count(g);
        int kl[2] = {ratio_order.index_of(g.leaves[0]), ratio_order.index_of(g.leaves[1])};
        int kq = ratio_order.index_of(query), kd_o = ratio_order.index_of(bo.lower_node), kd_n = ratio_order.index_of(bn.lower_node);
        double w_o = 0, w_n = 0;
        for (int c = 0; c < nc; c++) {
            if (g.L[c] == 0) {
                continue;
            }
            ratio_cell = ratio_peel.msg;
            int count[max_states];
            copy(ratio_peel.count, ratio_peel.count + max_states, count);
            for (int j = 0; j < 2; j++) {
                if (!ratio_peel.missing[kl[j]]) {
                    int code = a.cell_code(g, a.cell_allele_of(g, c, j));
                    count[a.count_index(a.site_of(pos).state(g.leaves[j]))] -= 1;
                    count[a.count_index(code)] += 1;
                    ratio_cell[kl[j]] = a.leaf_message(code);
                    a.repeel_path(ratio_flat, ratio_order, unit, kl[j], ratio_cell);
                }
            }
            double empty = (1 - a.penalty)*(prior[0]*(count[1] == 0) + prior[1]*(count[0] == 0));
            Msg up_o = bo.upper_node == a.root.get() ? zero : above(ratio_cell, kd_o, unit);
            Msg up_n = bn.upper_node == a.root.get() ? zero : above(ratio_cell, kd_n, unit);
            w_o += g.L[c]*(join(bo, ro.upper_node->time, query, ratio_cell[kq], ratio_cell[kd_o], up_o, unit) - empty);
            w_n += g.L[c]*(join(bn, rn.upper_node->time, query, ratio_cell[kq], ratio_cell[kd_n], up_n, unit) - empty);
        }
        return log(w_n/w_o);
    };

    double ll = 0;
    for (int i = start_index; i < end_index; i++) {
        check_stop();
        double x = a.coordinates[i];
        bool moved = false;
        while (oj != a.joining_branches.end() and oj->first <= x) {
            bo = oj->second;
            ++oj;
            moved = true;
        }
        while (on != a.removed_branches.end() and on->first <= x) {
            ro = on->second;
            ++on;
            moved = true;
        }
        while (nj != new_joining_branches.end() and nj->first <= x) {
            bn = nj->second;
            ++nj;
            moved = true;
        }
        while (nn != added_branches.end() and nn->first <= x) {
            rn = nn->second;
            ++nn;
            moved = true;
        }
        if (recomb_it->first == x) {
            ratio_flat.forward_update(recomb_it->second);
            ++recomb_it;
            order_stale = true;
        }
        double c = a.penalty*a.thetas[i]/(a.coordinates[i + 1] - x);
        if (order_stale or c != unit) {
            if (order_stale) {
                ratio_order.assign(ratio_flat, a.root.get());
                main.assign(ratio_flat.parents.size(), 0);
                main[ratio_order.top] = 1;
                for (int k = (int) ratio_flat.parents.size() - 1; k >= 0; k--) {
                    if (k != ratio_order.top and ratio_order.up[k] >= 0 and main[ratio_order.up[k]]) {
                        main[k] = 1;
                    }
                }
                order_stale = false;
            }
            unit = c;
            for (int b = 0; b < ncomp; b++) {
                for (int k = 0; k < K; k++) {
                    a.reference_peel(ratio_flat, ratio_order, unit*a.model.rates[k], ratio_ref[b*K + k], b);
                }
            }
            p_common = 1;
            observed_main = observed_sub = 0;
            for (int k = 0; k < (int) ratio_flat.parents.size(); k++) {
                Node *l = ratio_flat.parents[k].first;
                if (l->is_sample) {
                    (main[k] ? observed_main : observed_sub) += 1;
                }
                if (k != ratio_order.top and ratio_flat.parents[k].second != a.cut_node) {
                    p_common *= 1 + unit*ratio_flat.lengths[k];
                }
            }
            for (int s : missing_list) {
                (main[ratio_order.leaf[s]] ? observed_main : observed_sub) -= 1;
            }
            ref_valid = pattern_valid = z_valid = false;
        }
        if (moved) {
            ref_valid = pattern_value_valid = z_valid = false;
        }
        if (!z_valid) {
            z_diff = a.model.branch_product ? log_z(bn, rn.upper_node->time, rn.lower_node) - log_z(bo, ro.upper_node->time, ro.lower_node) : 0.0;
            z_valid = true;
        }
        ll -= a.assayed[i]*z_diff;
        if (!ref_valid) {
            int all_main = observed_main, all_sub = observed_sub;
            for (int s : missing_list) {
                (main[ratio_order.leaf[s]] ? all_main : all_sub) += 1;
            }
            swap(observed_main, all_main);
            swap(observed_sub, all_sub);
            for (int b = 0; b < nbase; b++) {
                ref_value[b] = b < ncomp ? pattern_log_ratio(ratio_ref, b) : ref_value[0];
            }
            if (unknown) {
                ref_value_u = pattern_log_ratio_unknown(ratio_ref);
            }
            swap(observed_main, all_main);
            swap(observed_sub, all_sub);
            ref_valid = true;
        }
        double rest = a.assayed[i];
        array<double, max_states> rest_b = {};
        const Bin_gaps *gp = (a.any_missing or S != 2) ? &a.gaps_of(i) : nullptr;
        if (S != 2) {
            rest_b = gp->all_bases;
        }
        auto score = [&](double count, const array<double, max_states> &bases) {
            apply_pattern();
            if (S == 2) {
                ll += count*pattern_value[0];
                rest -= count;
            } else if (unknown) {
                ll += count*pattern_value_u;
                rest -= count;
            } else {
                for (int b = 0; b < S; b++) {
                    ll += bases[b]*pattern_value[b];
                    rest_b[b] -= bases[b];
                }
            }
        };
        if (a.any_missing) {
            const Bin_gaps &g = *gp;
            if (g.uniform and g.full == missing_list) {
                touched.clear();
                score(g.count, g.count_bases);
            } else if (!g.sample.empty()) {
                touched = missing_list;
                for (int s : touched) {
                    target[s] = 0;
                    seen[s] = 1;
                }
                for (size_t j = 0; j < g.sample.size(); j++) {
                    if (g.before[j] > 0) {
                        score(g.before[j], g.bases[j]);
                    }
                    int s = g.sample[j];
                    target[s] = g.d[j] < 0;
                    if (!seen[s]) {
                        seen[s] = 1;
                        touched.push_back(s);
                    }
                }
                if (g.tail > 0) {
                    score(g.tail, g.tail_bases);
                }
                missing_list.clear();
                for (int s : touched) {
                    seen[s] = 0;
                    if (missing[s]) {
                        missing_list.push_back(s);
                    }
                }
                sort(missing_list.begin(), missing_list.end());
            }
        }
        while (*mut_it < a.coordinates[i + 1]) {
            while (qi != qe and a.genotype_likelihoods[*qi].pos < *mut_it) {
                qi++;
            }
            if (qi != qe and a.genotype_likelihoods[*qi].pos == *mut_it) {
                ll += entry_log_ratio(a.genotype_likelihoods[*qi], *mut_it);
            } else {
                int slot = site_slot.at(*mut_it);
                const Site_messages &s = site_pool[slot];
                Node *query = ro.lower_node;
                int kd_o = ratio_order.index_of(bo.lower_node), kd_n = ratio_order.index_of(bn.lower_node);
                double w_o = 0, w_n = 0;
                auto add = [&](const Site_messages &m) {
                    w_o += join(bo, ro.upper_node->time, query, m.nu, m.in[kd_o], m.above[kd_o], m.unit);
                    w_n += join(bn, rn.upper_node->time, query, m.nu, m.in[kd_n], m.above[kd_n], m.unit);
                };
                add(s);
                for (const Site_messages &part : s.parts) {
                    add(part);
                }
                ll += log((w_n - s.empty_term)/(w_o - s.empty_term));
                if (sparse) {
                    int site = slot_site[slot];
                    for (int c = 0; c < K; c++) {
                        const Site_messages &m = c == 0 ? s : s.parts[c - 1];
                        if (a.site_table->full_stamp[site] != a.model.stamp) {
                            a.graft_single(ratio_flat, ratio_order, m.unit, m.in, ro, bo, a.site_table->full_in[site*K + c]);
                            a.site_table->full_empty[site*K + c] = m.empty_term;
                        }
                        a.graft_single(ratio_flat, ratio_order, m.unit, m.in, rn, bn, next_in[slot*K + c]);
                    }
                    a.site_table->full_stamp[site] = a.model.stamp;
                }
            }
            rest -= 1;
            ++mut_it;
        }
        if (S == 2) {
            ll += rest*ref_value[0];
        } else if (unknown) {
            ll += rest*ref_value_u;
        } else {
            for (int b = 0; b < S; b++) {
                ll += rest_b[b]*ref_value[b];
            }
        }
    }
    return ll;
}

static bool joined_at(map<double, Branch> &m, double x, double y, Node *n) {
    auto it = m.upper_bound(x);
    --it;
    for (; it != m.end() and it->first < y; ++it) {
        if (it->second.upper_node != n) {
            return false;
        }
    }
    return true;
}

bool Threader_smc::joins_deleted_node(ARG &a, map<double, Branch> &lineage) {
    map<Node *, double> deleted_at;
    for (auto it = a.recombinations.upper_bound(a.start); it != a.recombinations.end() and it->first <= a.end; ++it) {
        Recombination &r = it->second;
        auto d = deleted_at.find(r.inserted_node);
        if (d != deleted_at.end()) {
            if (joined_at(lineage, d->second, it->first, r.inserted_node)) {
                return true;
            }
            deleted_at.erase(d);
        }
        deleted_at[r.deleted_node] = it->first;
    }
    return false;
}

bool Threader_smc::keeps_deleted_node(ARG &a) {
    map<Node *, double> deleted_at;
    for (auto it = a.recombinations.upper_bound(a.start); it != a.recombinations.end() and it->first <= a.end; ++it) {
        Recombination &r = it->second;
        auto d = deleted_at.find(r.inserted_node);
        if (d != deleted_at.end()) {
            if (joined_at(a.removed_branches, d->second, it->first, r.inserted_node) and !joined_at(added_branches, d->second, it->first, r.inserted_node)) {
                return false;
            }
            deleted_at.erase(d);
        }
        deleted_at[r.deleted_node] = it->first;
    }
    return true;
}

void Threader_smc::get_boundary(ARG &a) {
    start = a.start;
    end = a.end;
    start_index = a.get_index(start);
    end_index = a.get_index(end);
}

void Threader_smc::set_check_points(ARG &a) {
    set<double> check_points = a.get_check_points();
    bsp.set_check_points(check_points);
    tsp.set_check_points(check_points);
}

void Threader_smc::prepare_emission_tree(ARG &a, bool &stale, const Tree *tree) {
    if (!stale) {
        return;
    }
    if (tree != nullptr) {
        emit_flat.assign(*tree);
    }
    emit_order.assign(emit_flat, a.root.get());
    if (emit_trees == (int) emit_nodes.size()) {
        emit_nodes.emplace_back();
    }
    vector<Node *> &nodes = emit_nodes[emit_trees++];
    nodes.clear();
    for (auto &x : emit_flat.parents) {
        nodes.push_back(x.first);
    }
    stale = false;
}

const Site_messages *Threader_smc::stored_pattern(ARG &a, double tree_x, Node *query_node, double unit, const vector<char> &forced, int base) {
    if (tree_slots == nullptr or slots_x != tree_x or slots_query != query_node or slots_unit != unit) {
        tree_slots = &pattern_slot[make_tuple(tree_x, query_node, unit)];
        slots_x = tree_x;
        slots_query = query_node;
        slots_unit = unit;
    }
    for (int i : *tree_slots) {
        if (pattern_base[i] == base and pattern_forced[i] == forced) {
            return &pattern_store[i];
        }
    }
    if (pattern_used == (int) pattern_store.size()) {
        pattern_store.emplace_back();
        pattern_forced.emplace_back();
        pattern_base.push_back(0);
    }
    Site_messages &s = pattern_store[pattern_used];
    if (a.augment) {
        a.history_pattern(emit_flat, emit_order, unit, forced, query_node, s);
    } else {
        a.emission_site(emit_flat, emit_order, unit, 0.0, query_node, emit_peel, s, base, &forced);
    }
    s.tree = emit_trees - 1;
    pattern_forced[pattern_used] = forced;
    pattern_base[pattern_used] = base;
    tree_slots->push_back(pattern_used);
    return &pattern_store[pattern_used++];
}

const vector<Pattern_group> &Threader_smc::groups_of(ARG &a, int bin) {
    int j = bin - start_index;
    if (!bin_grouped[j]) {
        a.pattern_groups(bin, forced_n, bin_groups[j]);
        bin_grouped[j] = 1;
    }
    return bin_groups[j];
}

void Threader_smc::set_emission_groups(ARG &a, Emission &e, bool &stale, int bin, Node *query_node, const Tree *tree) {
    e.groups.clear();
    e.group_weights.clear();
    if (a.model.branch_product) {
        return;
    }
    bool sym = a.model.base_symmetric();
    prepare_emission_tree(a, stale, tree);
    double unit = a.penalty*a.thetas[bin]/(a.coordinates[bin + 1] - a.coordinates[bin]);
    int S = a.model.states;
    e.unit = unit;
    double tree_x = prev(a.recombinations.upper_bound(a.coordinates[bin]))->first;
    bool new_base = base_tree != emit_trees - 1 or base_query != query_node or base_unit != unit;
    if (new_base) {
        base_tree = emit_trees - 1;
        base_query = query_node;
        base_unit = unit;
    }
    if (a.augment) {
        const vector<Pattern_group> &groups = groups_of(a, bin);
        e.unknown = a.unknown_base();
        if (new_base) {
            base_set[0] = stored_pattern(a, tree_x, query_node, unit, groups[0].forced, -1);
        }
        e.main_pattern = base_set[0];
        for (int b = 0; b < S; b++) {
            e.base_counts[b] = e.unknown ? 0.0 : groups[0].count[b];
        }
        e.unknown_count = e.unknown ? groups[0].unknown : 0.0;
        e.patterns.clear();
        for (size_t j = 1; j < groups.size(); j++) {
            array<double, max_states + 1> n = {};
            copy(groups[j].count.begin(), groups[j].count.begin() + S, n.begin());
            n[S] = groups[j].unknown;
            e.patterns.push_back({stored_pattern(a, tree_x, query_node, unit, groups[j].forced, -1), n});
        }
        return;
    }
    const Bin_gaps &g = a.gaps_of(bin);
    group_missing.assign(forced_n, 0);
    for (int b = 0; new_base and b < S; b++) {
        base_set[b] = sym and b > 0 ? base_set[0] : stored_pattern(a, tree_x, query_node, unit, group_missing, b);
    }
    copy(base_set, base_set + S, e.base_groups);
    bool unknown = a.unknown_base();
    array<double, max_states> rest = g.all_bases;
    double rest_unknown = unknown ? g.all_count : 0.0;
    vector<const Site_messages *> used_groups;
    vector<size_t> unknown_slots;
    vector<double> unknown_weights;
    auto add_group = [&](const array<double, max_states> &n, double count) {
        if (unknown) {
            unknown_slots.push_back(used_groups.size());
            unknown_weights.push_back(count);
        }
        for (int b = 0; b < S; b++) {
            if (!unknown and n[b] <= 0) {
                continue;
            }
            used_groups.push_back(stored_pattern(a, tree_x, query_node, unit, group_missing, sym ? 0 : b));
            if (!unknown) {
                e.group_weights.push_back(n[b]);
            }
        }
    };
    for (size_t j = 0; j < g.sample.size(); j++) {
        if (g.before[j] > 0) {
            add_group(g.bases[j], g.before[j]);
            for (int b = 0; b < S; b++) {
                rest[b] -= g.bases[j][b];
            }
            rest_unknown -= g.before[j];
        }
        group_missing[g.sample[j]] = g.d[j] < 0;
    }
    if (g.tail > 0) {
        add_group(g.tail_bases, g.tail);
        for (int b = 0; b < S; b++) {
            rest[b] -= g.tail_bases[b];
        }
        rest_unknown -= g.tail;
    }
    for (int b = 0; b < S; b++) {
        e.base_counts[b] = rest[b];
    }
    e.unknown_count = unknown ? rest_unknown : 0.0;
    e.unknown_groups.clear();
    if (unknown) {
        for (size_t i = 0; i < unknown_slots.size(); i++) {
            array<const Site_messages *, max_states> set = {};
            for (int b = 0; b < S; b++) {
                set[b] = used_groups[unknown_slots[i] + b];
            }
            e.unknown_groups.push_back({set, unknown_weights[i]});
        }
    } else {
        e.groups = used_groups;
    }
}

void Threader_smc::set_emission_sites(ARG &a, Emission &e, bool &stale, int bin, vector<pair<double, int>> &mut_set, Node *query_node, const Tree *tree) {
    double unit = a.penalty*a.thetas[bin]/(a.coordinates[bin + 1] - a.coordinates[bin]);
    for (auto &m : mut_set) {
        if (site_slot.count(m.first) == 0) {
            prepare_emission_tree(a, stale, tree);
            int slot = (int) site_slot.size();
            if (slot == (int) site_pool.size()) {
                site_pool.emplace_back();
            }
            site_pool[slot].alt.clear();
            if (a.augment) {
                auto [lo, hi] = a.entries_in(query_node, m.first, nextafter(m.first, numeric_limits<double>::infinity()));
                if (lo != hi) {
                    a.history_cell_site(emit_flat, emit_order, unit, a.genotype_likelihoods[*lo], query_node, site_pool[slot]);
                } else {
                    a.history_site(emit_flat, emit_order, unit, m.first, query_node, site_pool[slot]);
                }
            } else if (sparse) {
                int K = (int) a.model.rates.size(), site = (int) (a.site_at(m.first) - a.site_list.begin());
                a.size_messages();
                if (slot >= (int) slot_site.size()) {
                    slot_site.resize(slot + 1);
                    next_in.resize((slot + 1)*K);
                }
                slot_site[slot] = site;
                auto [lo, hi] = a.entries_in(query_leaf, m.first, nextafter(m.first, numeric_limits<double>::infinity()));
                if (lo != hi) {
                    a.site_table->full_stamp[site] = -1;
                    a.cell_sum_site(emit_flat, emit_order, unit, a.genotype_likelihoods[*lo], query_leaf, query_node, emit_peel, site_pool[slot]);
                } else if (a.site_table->full_stamp[site] == a.model.stamp) {
                    a.sparse_site(emit_flat, emit_order, unit, m.first, query_node, removed_upper, joined_upper, cut_time, emit_peel, site_pool[slot], &a.site_table->full_in[site*K], &a.site_table->full_empty[site*K]);
                } else {
                    a.emission_site(emit_flat, emit_order, unit, m.first, query_node, emit_peel, site_pool[slot]);
                }
            } else {
                auto [lo, hi] = a.entries_in(query_leaf, m.first, nextafter(m.first, numeric_limits<double>::infinity()));
                if (lo != hi) {
                    a.cell_sum_site(emit_flat, emit_order, unit, a.genotype_likelihoods[*lo], query_leaf, query_node, emit_peel, site_pool[slot]);
                } else {
                    a.emission_site(emit_flat, emit_order, unit, m.first, query_node, emit_peel, site_pool[slot]);
                }
            }
            site_pool[slot].tree = emit_trees - 1;
            site_slot[m.first] = slot;
        }
    }
    e.sites.clear();
    for (auto &m : mut_set) {
        e.sites.push_back(&site_pool[site_slot[m.first]]);
    }
}

void Threader_smc::run_BSP(ARG &a) {
    forced_n = a.forced_size();
    bsp.reserve_memory(end_index - start_index);
    bsp.set_cutoff(cutoff);
    bsp.set_emission(pe);
    pe->model = &a.model;
    pe->order = &emit_order;
    pe->augment = a.augment;
    bsp.start(a.start_tree, cut_time);
    coalescent_calculator c1(cut_time);
    c1.extra = 1;
    c1.start(a.start_tree);
    if (a.left_branch != Branch()) {
        bsp.weigh_start(c1, a.left_branch.upper_node->time);
    }
    auto recomb_it = a.recombinations.upper_bound(start);
    auto mut_it = a.site_at(start);
    auto query_it = a.removed_branches.begin();
    vector<pair<double, int>> mut_set = {};
    Node *query_node = nullptr;
    bool varying = varying_rate(a, start_index, end_index);
    Tree tree;
    if (varying) {
        tree = a.start_tree;
    }
    emit_flat.assign(a.start_tree);
    bool stale = true;
    double curr_rho = a.thetas[start_index]/(a.coordinates[start_index + 1] - a.coordinates[start_index]);
    double p_tree = branch_product(a.start_tree, a.penalty, curr_rho, a.cut_node);
    if (splits.empty()) {
        splits.resize(end_index - start_index);
        for (char &s : splits) {
            s = uniform_random() < split_prob;
        }
    }
    bool mergeable = a.model.branch_product and !a.augment and !varying;
    bsp.bin_rhos = a.rhos.p.get();
    bsp.step_bin.assign(1, start_index);
    bool open_run = false;
    int run_first = 0;
    double run_rho = 0, run_width = 0, run_theta = 0, run_crho = 0, run_scale = 0;
    auto flush = [&]() {
        if (open_run) {
            bsp.forward(run_rho);
            bsp.step_bin.push_back(run_first);
            pe->crho = run_crho;
            pe->norm_scale = run_scale;
            pe->bin_width = run_width;
            bsp.null_emit(run_theta, query_node);
            open_run = false;
        }
    };
    for (int i = start_index; i < end_index; i++) {
        check_stop();
        bool query_change = a.coordinates[i] == query_it->first;
        bool record = a.coordinates[i] == recomb_it->first;
        mut_set.clear();
        while (mut_it->first < a.coordinates[i + 1]) {
            mut_set.push_back(*mut_it);
            mut_it++;
        }
        if (a.augment) {
            for (auto &e : a.site_table->exception_sites[i]) {
                mut_set.push_back({e.first, -1});
            }
        }
        bool plain = mergeable and !record and a.coordinates[i] != start and (mut_set.empty() or no_data);
        bool run_break = query_change and query_it->second.lower_node != query_node;
        if (plain and open_run and !run_break and !splits[i - start_index]) {
            if (query_change) {
                if (sparse) {
                    removed_upper = query_it->second.upper_node;
                    joined_upper = a.joining_branches.at(query_it->first).upper_node;
                }
                query_it++;
            }
            run_rho += a.rhos[i - 1];
            run_width += called_width(query_node, a, i);
            run_theta += a.thetas[i];
            continue;
        }
        flush();
        if (query_change) {
            query_node = query_it->second.lower_node;
            if (sparse) {
                removed_upper = query_it->second.upper_node;
                joined_upper = a.joining_branches.at(query_it->first).upper_node;
            }
            query_it++;
        }
        if (record) {
            Recombination &r = recomb_it->second;
            recomb_it++;
            bsp.transfer(r);
            bsp.step_bin.push_back(i);
            emit_flat.forward_update(r);
            if (a.right_branch != Branch()) {
                c1.update(r);
            }
            stale = true;
            if (varying) {
                tree.forward_update(r);
                curr_rho = -1;
            } else {
                p_tree = update_branch_product(p_tree, r, a.penalty*curr_rho, a.cut_node);
            }
        } else if (plain) {
            open_run = true;
            run_first = i;
            run_rho = a.rhos[i - 1];
            run_width = called_width(query_node, a, i);
            run_theta = a.thetas[i];
        } else if (a.coordinates[i] != start) {
            bsp.forward(a.rhos[i - 1]);
            bsp.step_bin.push_back(i);
        }
        double rho = a.thetas[i]/(a.coordinates[i + 1] - a.coordinates[i]);
        if (varying and rho != curr_rho) {
            p_tree = branch_product(tree, a.penalty, rho, a.cut_node);
            curr_rho = rho;
        }
        pe->set_tree_product(a.penalty, no_data ? 0.0 : rho, p_tree, called_width(query_node, a, i));
        if (plain) {
            run_crho = pe->crho;
            run_scale = pe->norm_scale;
            continue;
        }
        set_emission_groups(a, *pe, stale, i, query_node, nullptr);
        if (mut_set.size() > 0 and !no_data) {
            set_emission_sites(a, *pe, stale, i, mut_set, query_node, nullptr);
        } else {
            pe->sites.clear();
        }
        if ((mut_set.size() > 0 or !pe->groups.empty() or !pe->unknown_groups.empty() or !pe->patterns.empty()) and !no_data) {
            bsp.mut_emit(query_node);
        } else {
            bsp.null_emit(a.thetas[i], query_node);
        }
    }
    flush();
    bsp.step_bin.push_back(end_index);
    if (bsp.check_points.count(end) > 0) {
        bsp.sanity_check(a.recombinations[end]);
    }
    if (a.right_branch != Branch()) {
        bsp.weigh_end(c1, a.rhos[end_index - 1], a.right_branch.upper_node->time);
    }
}

void Threader_smc::run_TSP(ARG &a) {
    run_TSP(a, new_joining_branches);
}

void Threader_smc::find_resume_index(ARG &a) {
    auto new_it = new_joining_branches.upper_bound(start);
    auto old_it = a.joining_branches.upper_bound(start);
    Branch new_branch = new_joining_branches.begin()->second;
    Branch old_branch = a.joining_branches.begin()->second;
    for (int i = start_index; i < end_index; i++) {
        check_stop();
        auto old_at = old_it;
        if (a.coordinates[i] == new_it->first) {
            new_branch = new_it->second;
            new_it++;
        }
        if (a.coordinates[i] == old_it->first) {
            old_branch = old_it->second;
            old_it++;
        }
        if (new_branch != old_branch) {
            if (i > start_index) {
                resume_index = i;
                resume_join_it = old_at;
            }
            return;
        }
    }
}

void Threader_smc::run_TSP(ARG &a, map<double, Branch> &jb, bool resume) {
    tsp.reserve_memory(end_index - start_index);
    tsp.set_gap(gap);
    tsp.set_emission(be);
    be->model = &a.model;
    be->order = a.model.branch_product ? nullptr : &emit_order;
    be->augment = a.augment;
    map<double, Recombination>::iterator recomb_it;
    map<double, Branch>::iterator join_it;
    vector<pair<double, int>>::iterator mut_it;
    map<double, Branch>::iterator query_it;
    Branch prev_branch;
    Branch next_branch;
    Node *query_node = nullptr;
    vector<pair<double, int>> mut_set = {};
    bool varying;
    auto set_sister_mass = [&](Branch &b) {
        double lo = b.lower_node->time;
        if (lo < cut_time) {
            tsp_rsp.set_tree(tsp_tree);
            tsp.sister_mass = tsp_rsp.sister_mass(lo, cut_time);
        } else {
            tsp.sister_mass = 0;
        }
    };
    double curr_rho;
    double p_tree;
    int first = start_index;
    if (resume) {
        tsp.restore_state(saved_tsp);
        recomb_it = saved_recomb_it;
        join_it = resume_join_it;
        mut_it = saved_mut_it;
        query_it = saved_query_it;
        prev_branch = saved_prev_branch;
        next_branch = saved_next_branch;
        query_node = saved_query_node;
        varying = varying_rate(a, start_index, end_index);
        tsp_tree = saved_tree;
        curr_rho = saved_curr_rho;
        p_tree = saved_p_tree;
        first = resume_index;
    } else {
        tsp.cc = make_shared<coalescent_calculator>(cut_time);
        tsp.cc->start(a.start_tree);
        tsp.cc1 = make_shared<coalescent_calculator>(cut_time);
        tsp.cc1->extra = 1;
        tsp.cc1->start(a.start_tree);
        Branch start_branch = jb.begin()->second;
        tsp.start(start_branch, cut_time);
        if (a.left_branch != Branch()) {
            tsp.weigh_start(a.left_branch.upper_node->time);
        }
        recomb_it = a.recombinations.upper_bound(start);
        join_it = jb.upper_bound(start);
        mut_it = a.site_at(start);
        query_it = a.removed_branches.lower_bound(start);
        prev_branch = start_branch;
        next_branch = start_branch;
        varying = varying_rate(a, start_index, end_index);
        tsp_tree = a.start_tree;
        set_sister_mass(start_branch);
        curr_rho = a.thetas[start_index]/(a.coordinates[start_index + 1] - a.coordinates[start_index]);
        p_tree = branch_product(a.start_tree, a.penalty, curr_rho, a.cut_node);
    }
    bool stale = true;
    for (int i = first; i < end_index; i++) {
        check_stop();
        if (i == resume_index and !resume) {
            tsp.save_state(saved_tsp);
            saved_recomb_it = recomb_it;
            saved_mut_it = mut_it;
            saved_query_it = query_it;
            saved_prev_branch = prev_branch;
            saved_next_branch = next_branch;
            saved_query_node = query_node;
            saved_tree = tsp_tree;
            saved_curr_rho = curr_rho;
            saved_p_tree = p_tree;
        }
        if (a.coordinates[i] == query_it->first) {
            query_node = query_it->second.lower_node;
            query_it++;
        }
        if (a.coordinates[i] == join_it->first) {
            next_branch = join_it->second;
            join_it++;
        }
        if (a.coordinates[i] == recomb_it->first) {
            Recombination &r = recomb_it->second;
            recomb_it++;
            tsp.transfer(r, prev_branch, next_branch);
            tsp_tree.forward_update(r);
            stale = true;
            if (!varying) {
                p_tree = update_branch_product(p_tree, r, a.penalty*curr_rho, a.cut_node);
            } else {
                curr_rho = -1;
            }
            prev_branch = next_branch;
            set_sister_mass(next_branch);
        } else if (prev_branch != next_branch) {
            tsp.recombine(prev_branch, next_branch);
            prev_branch = next_branch;
            set_sister_mass(next_branch);
        } else if (a.coordinates[i] != start) {
            tsp.forward(a.rhos[i - 1]);
        }
        double rho = a.thetas[i]/(a.coordinates[i+1] - a.coordinates[i]);
        if (varying and rho != curr_rho) {
            p_tree = branch_product(tsp_tree, a.penalty, rho, a.cut_node);
            curr_rho = rho;
        }
        be->set_tree_product(a.penalty, no_data ? 0.0 : rho, p_tree, called_width(query_node, a, i));
        mut_set.clear();
        while (mut_it->first < a.coordinates[i+1]) {
            mut_set.push_back(*mut_it);
            mut_it++;
        }
        if (a.augment) {
            for (auto &e : a.site_table->exception_sites[i]) {
                mut_set.push_back({e.first, -1});
            }
        }
        set_emission_groups(a, *be, stale, i, query_node, &tsp_tree);
        if (mut_set.size() > 0 and !no_data) {
            set_emission_sites(a, *be, stale, i, mut_set, query_node, &tsp_tree);
            if (stale) {
                Node *n = next_branch.lower_node;
                const vector<Node *> &nodes = emit_nodes[be->sites[0]->tree];
                be->flat_index = (int) (lower_bound(nodes.begin(), nodes.end(), n, compare_node()) - nodes.begin());
            }
        } else {
            be->sites.clear();
        }
        if ((mut_set.size() > 0 or !be->groups.empty() or !be->unknown_groups.empty() or !be->patterns.empty()) and !no_data) {
            tsp.mut_emit(query_node);
        } else {
            tsp.null_emit(a.thetas[i], query_node);
        }
    }
    if (tsp.check_points.count(end) > 0) {
        tsp.sanity_check(a.recombinations[end]);
    }
    if (a.right_branch != Branch()) {
        tsp.weigh_end(a.rhos[end_index - 1], a.right_branch.upper_node->time);
    }
}

void Threader_smc::sample_joining_branches(ARG &a) {
    new_joining_branches = bsp.sample_joining_branches(start_index, a.coordinates);
}

void Threader_smc::sample_joining_points(ARG &a) {
    map<double, Node *> added_nodes = tsp.sample_joining_nodes(start_index, a.coordinates);
    a.node_owner.insert(a.node_owner.end(), tsp.node_owner.begin(), tsp.node_owner.end());
    tsp.node_owner.clear();
    for (auto &x : added_nodes) {
        added_branches[x.first] = Branch(a.get_query_node_at(x.first), x.second);
    }
}

static double pruned_height(ARG &a) {
    for (auto &x : a.cut_tree.parents) {
        if (x.second == a.root.get()) {
            return x.first->time;
        }
    }
    return 0;
}


double Threader_smc::cut_ratio(ARG &a) {
    double cut_height = pruned_height(a);
    double pruned_length = a.cut_tree.length();
    auto old_join_it = a.joining_branches.upper_bound(a.cut_pos);
    old_join_it--;
    auto new_join_it = new_joining_branches.upper_bound(a.cut_pos);
    new_join_it--;
    auto old_add_it = a.removed_branches.upper_bound(a.cut_pos);
    old_add_it--;
    auto new_add_it = added_branches.upper_bound(a.cut_pos);
    new_add_it--;
    double old_join_time = old_add_it->second.upper_node->time;
    double new_join_time = new_add_it->second.upper_node->time;
    double old_length = pruned_length + old_join_time - cut_time;
    double new_length = pruned_length + new_join_time - cut_time;
    if (old_join_it->second.upper_node == a.root.get()) {
        old_length += old_join_time - cut_height;
    }
    if (new_join_it->second.upper_node == a.root.get()) {
        new_length += new_join_time - cut_height;
    }
    return old_length/new_length;
}

double Threader_smc::log_passed(ARG &a, vector<pair<double, bool>> &records) {
    double v = 0;
    auto it = upper_bound(records.begin(), records.end(), a.cut_pos, [](double x, const pair<double, bool> &r) { return x < r.first; });
    auto passed = [&](const pair<double, bool> &r, int &n) {
        if (!r.second) {
            v += log(1 - ARG::stop_prob(n));
        } else {
            n++;
        }
    };
    int n = 0;
    for (auto left = make_reverse_iterator(it); left != records.rend(); ++left) {
        passed(*left, n);
    }
    n = 0;
    for (; it != records.end(); ++it) {
        passed(*it, n);
    }
    return v;
}

double Threader_smc::exact_acceptance_ratio(ARG &a) {
    double jac = cut_ratio(a);
    double q_new = bsp.branch_log_q(new_joining_branches, start_index, a.coordinates);
    double h_new = tsp.sel_log_q + tsp.time_log_q;
    if (a.joining_branches != new_joining_branches) {
        if (resume_index >= 0) {
            run_TSP(a, a.joining_branches, true);
        } else {
            set<double> check_points = tsp.check_points;
            tsp.reset();
            tsp.check_points = check_points;
            run_TSP(a, a.joining_branches);
        }
    }
    double h_old = tsp.eval_joining_nodes(a.joining_branches, a.removed_branches, start_index, a.coordinates);
    check_drawn_density(q_new, h_new);
    log_rest = log_pi_ratio(a) + (log_passed(a, new_passed) - log_passed(a, old_passed)) + (q_old - q_new) + (h_old - h_new);
    log_cut = log(jac);
    return exp(log_rest + log_cut);
}
