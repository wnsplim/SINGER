//
//  approx_BSP.cpp
//  SINGER
//
//  Created by Yun Deng on 8/15/23.
//

#include "approx_BSP.hpp"
#include "TSP.hpp"

template <class V, class K>
static typename V::value_type::second_type &keyed_slot(V &v, const K &key) {
    auto it = lower_bound(v.begin(), v.end(), key,
                          [](const typename V::value_type &e, const K &k) { return e.first < k; });
    if (it != v.end() and !(key < it->first)) {
        return it->second;
    }
    return v.insert(it, {key, {}})->second;
}

template <class V, class K>
static typename V::value_type::second_type &recycled_slot(V &v, size_t &n, const K &key) {
    auto it = lower_bound(v.begin(), v.begin() + n, key,
                          [](const typename V::value_type &e, const K &k) { return e.first < k; });
    if (it != v.begin() + n and !(key < it->first)) {
        return it->second;
    }
    size_t p = it - v.begin();
    if (n == v.size()) {
        v.emplace_back();
    }
    rotate(v.begin() + p, v.begin() + n, v.begin() + n + 1);
    v[p].first = key;
    v[p].second.clear();
    n++;
    return v[p].second;
}

template <class V>
static typename V::value_type::second_type &keyed_lookup(V &v, int key) {
    auto it = upper_bound(v.begin(), v.end(), key,
                          [](int k, const typename V::value_type &e) { return k < e.first; });
    --it;
    return it->second;
}

bool approx_BSP::exact_calculator = false;

approx_BSP::approx_BSP() {}

approx_BSP::~approx_BSP() {
    vector<size_t>().swap(row_starts);
    vector<pair<int, vector<Interval_ptr>>>().swap(state_spaces);
    vector<pair<int, vector<double>>>().swap(times);
    vector<pair<int, vector<double>>>().swap(weights);
}

void approx_BSP::push_row(int n) {
    if (n_used + n > forward_cap) {
        forward_cap = 2*forward_cap + n;
        forward_probs.reset((double *) realloc(forward_probs.release(), forward_cap*sizeof(double)));
    }
    n_used += n;
    row_starts.push_back(n_used);
    n_rows++;
}

void approx_BSP::push_row(const vector<double> &v) {
    push_row((int) v.size());
    copy(v.begin(), v.end(), row((int) n_rows - 1));
}

void approx_BSP::reset() {
    n_rows = 0;
    n_used = 0;
    row_starts.assign(1, 0);
    curr_index = 0;
    state_spaces.assign(1, {INT_MAX, {}});
    times.assign(1, {INT_MAX, {}});
    weights.assign(1, {INT_MAX, {}});
    curr_intervals.clear();
    temp_intervals.clear();
    rhos.clear();
    recomb_sums.clear();
    weight_sums.clear();
    n_transfer_intervals = 0;
    n_transfer_weights = 0;
    temp.clear();
    trace_back_probs.clear();
    valid_branches.clear();
    check_points.clear();
    prev_rho = -1;
    prev_theta = -1;
    prev_node = nullptr;
    null_logs_valid = false;
    eval_rp_times = nullptr;
    eval_rp_n = 0;
    eval_rp_rho = -1;
    dim = 0;
    recomb_sum = 0;
    weight_sum = 0;
    sample_index = -1;
    cc = nullptr;
    ca = nullptr;
    n_arena = 0;
}

void approx_BSP::reserve_memory(int length) {
    row_starts.reserve(length + 1);
}

void approx_BSP::start(Tree &tree, double t) {
    cut_time = t;
    curr_index = 0;
    null_logs_valid = false;
    for (auto &x : tree.parents) {
        if (x.second->time > cut_time) {
            valid_branches.insert(Branch(x.first, x.second));
        }
    }
    double lb = 0;
    double ub = 0;
    Interval_ptr new_interval = nullptr;
    cc = make_shared<coalescent_calculator>(cut_time);
    cc->start(valid_branches);
    if (!exact_calculator) {
        ca = make_shared<approx_coalescent_calculator>(cut_time);
        ca->start(valid_branches);
    }
    for (auto &x : tree.parents) {
        if (x.second->time > cut_time) {
            lb = max(x.first->time, cut_time);
            ub = x.second->time;
            new_interval = make_interval(Branch(x.first, x.second), lb, ub, curr_index);
            new_interval->source_pos = curr_index;
            curr_intervals.push_back(new_interval);
            temp.push_back(prob(lb, ub));
        }
    }
    cutoff = min(0.01, cutoff/curr_intervals.size());
    push_row(temp);
    weight_sums.push_back(0.0);
    set_dimensions();
    compute_interval_info();
    keyed_slot(state_spaces, curr_index) = curr_intervals;
    temp.clear();
}

void approx_BSP::set_cutoff(double x) {
    cutoff = x;
}

void approx_BSP::set_emission(shared_ptr<Emission> e) {
    eh = e;
}

void approx_BSP::set_check_points(set<double> &p) {
    check_points = p;
}

void approx_BSP::forward(double rho) {
    rhos.push_back(rho);
    compute_recomb_probs(rho);
    compute_recomb_weights(rho);
    prev_rho = rho;
    curr_index += 1;
    const double *rp = recomb_probs.data();
    {
        const double *fp = row(curr_index - 1);
        int n = (int) recomb_probs.size();
        double a0 = 0, a1 = 0, a2 = 0, a3 = 0;
        int k = 0;
        for (; k + 3 < n; k += 4) {
            a0 += rp[k]*fp[k];     a1 += rp[k+1]*fp[k+1];
            a2 += rp[k+2]*fp[k+2]; a3 += rp[k+3]*fp[k+3];
        }
        for (; k < n; k++) {
            a0 += rp[k]*fp[k];
        }
        recomb_sum = (a0 + a1) + (a2 + a3);
    }
    push_row(dim);
    double *curr_probs = row(curr_index);
    const double *prev_probs = row(curr_index - 1);
    const double *rweights = recomb_weights.data();
    for (int i = 0; i < dim; i++) {
        curr_probs[i] = prev_probs[i]*(1 - rp[i]) + recomb_sum*rweights[i];
    }
    recomb_sums.push_back(recomb_sum);
    weight_sums.push_back(weight_sum);
}

void approx_BSP::transfer(Recombination &r) {
    rhos.push_back(0);
    prev_rho = -1;
    prev_theta = -1;
    null_logs_valid = false;
    recomb_sums.push_back(0);
    weight_sums.push_back(0);
    sanity_check(r);
    weigh_lineage(r);
    curr_index += 1;
    n_transfer_weights = 0;
    n_transfer_intervals = 0;
    temp.clear();
    temp_intervals.clear();
    for (int i = 0; i < curr_intervals.size(); i++) {
        process_interval(r, i);
    }
    add_new_branches(r);
    generate_intervals(r);
    set_dimensions();
    if (ca) {
        ca->update(r);
    }
    cc->update(r);
    compute_interval_info();
    keyed_slot(state_spaces, curr_index) = curr_intervals;
}

void approx_BSP::scale_row(int x, const vector<double> &w) {
    double *f = row(x);
    double sum = 0;
    for (int i = 0; i < dim; i++) {
        f[i] *= w[i];
        sum += f[i];
    }
    for (int i = 0; i < dim; i++) {
        f[i] /= sum;
    }
}

void approx_BSP::weigh_start(coalescent_calculator &c1, double t) {
    vector<double> w(dim);
    for (int i = 0; i < dim; i++) {
        w[i] = TSP::own_mass(*cc, c1, t, curr_intervals[i]->lb, curr_intervals[i]->ub);
    }
    fill(row(0), row(0) + dim, 1.0);
    scale_row(0, w);
}

void approx_BSP::weigh_end(coalescent_calculator &c1, double rho, double t) {
    vector<double> w(dim);
    for (int i = 0; i < dim; i++) {
        w[i] = TSP::rejoin_density(*cc, c1, rho, time_points[i], t);
    }
    scale_row(curr_index, w);
}

void approx_BSP::weigh_lineage(Recombination &r) {
    vector<double> w(dim);
    for (int i = 0; i < dim; i++) {
        w[i] = exp(r.log_lineage_factor(cut_time, time_points[i]));
    }
    scale_row(curr_index, w);
}

double approx_BSP::landing_weight(Recombination &r, int i) {
    double lb = max(cut_time, r.start_time);
    double t = find_median(lb, r.recombined_branch.upper_node->time);
    return exp(-(demography.integral(t) - demography.integral(lb)) - r.log_lineage_factor(cut_time, time_points[i]));
}

double approx_BSP::get_recomb_prob(double rho, double t) {
    return -expm1(-rho*(t - cut_time));
}

void approx_BSP::null_emit(double theta, Node *query_node) {
    compute_null_emit_prob(theta, query_node);
    prev_theta = theta;
    prev_node = query_node;
    double ws = 0;
    double *curr_probs = row(curr_index);
    const double *emit_probs = null_emit_probs.data();
    double s0 = 0, s1 = 0, s2 = 0, s3 = 0;
    int i = 0;
    for (; i + 3 < dim; i += 4) {
        double p0 = curr_probs[i], p1 = curr_probs[i+1];
        double p2 = curr_probs[i+2], p3 = curr_probs[i+3];
        p0 = (p0 > 0) ? max(epsilon, p0*emit_probs[i]) : 0.0;
        p1 = (p1 > 0) ? max(epsilon, p1*emit_probs[i+1]) : 0.0;
        p2 = (p2 > 0) ? max(epsilon, p2*emit_probs[i+2]) : 0.0;
        p3 = (p3 > 0) ? max(epsilon, p3*emit_probs[i+3]) : 0.0;
        curr_probs[i] = p0; curr_probs[i+1] = p1;
        curr_probs[i+2] = p2; curr_probs[i+3] = p3;
        s0 += p0; s1 += p1; s2 += p2; s3 += p3;
    }
    for (; i < dim; i++) {
        double p = curr_probs[i];
        p = (p > 0) ? max(epsilon, p*emit_probs[i]) : 0.0;
        curr_probs[i] = p;
        s0 += p;
    }
    ws = (s0 + s1) + (s2 + s3);
    if (!(ws > 0)) {
        cerr << "Error: the branch HMM's forward probabilities sum to " << ws << " at step " << curr_index << "." << endl;
        exit(1);
    }
    double inv_ws = 1.0/ws;
    for (int j = 0; j < dim; j++) {
        curr_probs[j] *= inv_ws;
    }
}

void approx_BSP::mut_emit(Node *query_node) {
    compute_mut_emit_probs(query_node);
    double ws = 0;
    double *curr_probs = row(curr_index);
    const double *emit_probs = mut_emit_probs.data();
    double s0 = 0, s1 = 0, s2 = 0, s3 = 0;
    int i = 0;
    for (; i + 3 < dim; i += 4) {
        double p0 = curr_probs[i], p1 = curr_probs[i+1];
        double p2 = curr_probs[i+2], p3 = curr_probs[i+3];
        p0 = (p0 > 0) ? max(epsilon, p0*emit_probs[i]) : 0.0;
        p1 = (p1 > 0) ? max(epsilon, p1*emit_probs[i+1]) : 0.0;
        p2 = (p2 > 0) ? max(epsilon, p2*emit_probs[i+2]) : 0.0;
        p3 = (p3 > 0) ? max(epsilon, p3*emit_probs[i+3]) : 0.0;
        curr_probs[i] = p0; curr_probs[i+1] = p1;
        curr_probs[i+2] = p2; curr_probs[i+3] = p3;
        s0 += p0; s1 += p1; s2 += p2; s3 += p3;
    }
    for (; i < dim; i++) {
        double p = curr_probs[i];
        p = (p > 0) ? max(epsilon, p*emit_probs[i]) : 0.0;
        curr_probs[i] = p;
        s0 += p;
    }
    ws = (s0 + s1) + (s2 + s3);
    if (!(ws > 0)) {
        cerr << "Error: the branch HMM's forward probabilities sum to " << ws << " at step " << curr_index << "." << endl;
        exit(1);
    }
    double inv_ws = 1.0/ws;
    for (int j = 0; j < dim; j++) {
        curr_probs[j] *= inv_ws;
    }
}

map<double, Branch> approx_BSP::sample_joining_branches(int start_index, vector<double> &coordinates) {
    prev_rho = -1;
    vector<pair<int, Branch>> segments = {};
    int x = curr_index;
    Interval_ptr interval = sample_curr_interval(x);
    Branch last = interval->branch;
    while (true) {
        check_stop();
        x = trace_back_helper(interval, x);
        segments.push_back({x, interval->branch});
        if (x == 0) {
            break;
        } else if (x == get_prev_breakpoint(x)) {
            x -= 1;
            interval = sample_source_interval(interval, x);
        } else {
            x -= 1;
            interval = sample_prev_interval(x);
        }
    }
    map<double, Branch> joining_branches = {};
    Branch prev_branch = Branch();
    for (auto it = segments.rbegin(); it != segments.rend(); ++it) {
        int r = it->first, s = step_bin[r];
        if (r > 0 and r != get_prev_breakpoint(r) and it->second != prev_branch) {
            int e = step_bin[r + 1];
            double w = rhos[r - 1]*uniform_random();
            for (; s + 1 < e; s++) {
                w -= (*bin_rhos)[s - 1];
                if (w <= 0) break;
            }
        }
        joining_branches[coordinates[s]] = it->second;
        prev_branch = it->second;
    }
    joining_branches[coordinates[step_bin[curr_index + 1]]] = last;
    simplify(joining_branches);
    return joining_branches;
}

double approx_BSP::path_rows(map<double, Branch> &joining_branches, vector<double> &coordinates) {
    path_branch.resize(curr_index + 1);
    double lf = 0;
    auto it = joining_branches.begin();
    Branch b = it->second;
    ++it;
    for (int x = 0; x <= curr_index; x++) {
        double last = coordinates[step_bin[x + 1] - 1];
        int changes = 0;
        double c = 0;
        while (it->first <= last) {
            if (it->second != b) {
                changes++;
                c = it->first;
                b = it->second;
            }
            ++it;
        }
        if (changes > 1) {
            return -numeric_limits<double>::infinity();
        }
        if (changes == 1 and x > 0 and x != get_prev_breakpoint(x)) {
            int cb = (int) (lower_bound(coordinates.begin(), coordinates.end(), c) - coordinates.begin());
            lf += log((*bin_rhos)[cb - 1]/rhos[x - 1]);
        }
        path_branch[x] = b;
    }
    return lf;
}

double approx_BSP::branch_log_q(map<double, Branch> &joining_branches, int start_index, vector<double> &coordinates) {
    double lf = path_rows(joining_branches, coordinates);
    if (isinf(lf)) {
        return lf;
    }
    auto branch_at = [&](int x) {
        return path_branch[x];
    };
    int x = curr_index;
    vector<Interval_ptr> &last = get_state_space(x);
    const double *fx = row(x);
    double ws = accumulate(fx, fx + row_size(x), 0.0);
    Branch b = branch_at(x);
    vector<double> mass(last.size(), 0.0), prev_mass;
    double total = 0;
    for (int i = 0; i < (int) last.size(); i++) {
        if (last[i]->branch == b) {
            mass[i] = fx[i]/ws;
            total += mass[i];
        }
    }
    if (total <= 0) {
        return -numeric_limits<double>::infinity();
    }
    for (double &v : mass) v /= total;
    double lq = log(total) + lf;
    vector<int> on_branch;
    vector<double> on_mass;
    const vector<Interval_ptr> *on_space = nullptr;
    Branch on_b;
    while (x > 0) {
        int y = get_prev_breakpoint(x);
        vector<Interval_ptr> &curr = get_state_space(x);
        if (x > y and path_branch[x - 1] == b) {
            if (on_space != &curr or on_b != b) {
                on_branch.clear();
                for (int i = 0; i < (int) curr.size(); i++) {
                    if (curr[i]->branch == b) on_branch.push_back(i);
                }
                on_mass.resize(on_branch.size());
                on_space = &curr;
                on_b = b;
            }
            vector<double> &ts = get_time_points(x);
            vector<double> &rw = get_raw_weights(x);
            double rho = rhos[x - 1];
            double rs = recomb_sums[x - 1];
            double wsum = weight_sums[x];
            const double *fp = row(x - 1);
            double jump = 0;
            if (eval_rp_times != ts.data() or eval_rp_n != ts.size() or eval_rp_rho != rho) {
                eval_recomb_probs.resize(ts.size());
                for (int i = 0; i < (int) ts.size(); i++) eval_recomb_probs[i] = get_recomb_prob(rho, ts[i]);
                eval_rp_times = ts.data();
                eval_rp_n = ts.size();
                eval_rp_rho = rho;
            }
            for (int k = 0; k < (int) on_branch.size(); k++) {
                int i = on_branch[k];
                on_mass[k] = 0;
                if (mass[i] == 0) continue;
                double stay = 1;
                if (rs > 0 and curr[i]->full(cut_time)) {
                    double rb = eval_recomb_probs[i];
                    double non_recomb = (1 - rb)*fp[i];
                    double all = non_recomb + rs*rw[i]*rb/wsum;
                    stay = (all > 0) ? non_recomb/all : 0;
                }
                on_mass[k] += mass[i]*stay;
                jump += mass[i]*(1 - stay);
            }
            if (jump > 0) {
                for (int k = 0; k < (int) on_branch.size(); k++) {
                    int i = on_branch[k];
                    on_mass[k] += jump*eval_recomb_probs[i]*fp[i]/rs;
                }
            }
            total = 0;
            for (int k = 0; k < (int) on_branch.size(); k++) {
                total += on_mass[k];
            }
            if (total <= 0) {
                return -numeric_limits<double>::infinity();
            }
            for (int k = 0; k < (int) on_branch.size(); k++) {
                mass[on_branch[k]] = on_mass[k]/total;
            }
            lq += log(total);
            x -= 1;
            continue;
        }
        vector<Interval_ptr> &prev = get_state_space(x - 1);
        prev_mass.assign(prev.size(), 0.0);
        if (x > y) {
            vector<double> &ts = get_time_points(x);
            vector<double> &rw = get_raw_weights(x);
            double rho = rhos[x - 1];
            double rs = recomb_sums[x - 1];
            double wsum = weight_sums[x];
            const double *fp = row(x - 1);
            double jump = 0;
            if (eval_rp_times != ts.data() or eval_rp_n != ts.size() or eval_rp_rho != rho) {
                eval_recomb_probs.resize(ts.size());
                for (int i = 0; i < (int) ts.size(); i++) eval_recomb_probs[i] = get_recomb_prob(rho, ts[i]);
                eval_rp_times = ts.data();
                eval_rp_n = ts.size();
                eval_rp_rho = rho;
            }
            for (int i = 0; i < (int) curr.size(); i++) {
                if (mass[i] == 0) continue;
                double stay = 1;
                if (rs > 0 and curr[i]->full(cut_time)) {
                    double rb = eval_recomb_probs[i];
                    double non_recomb = (1 - rb)*fp[i];
                    double all = non_recomb + rs*rw[i]*rb/wsum;
                    stay = (all > 0) ? non_recomb/all : 0;
                }
                prev_mass[i] += mass[i]*stay;
                jump += mass[i]*(1 - stay);
            }
            if (jump > 0) {
                for (int i = 0; i < (int) prev.size(); i++) {
                    prev_mass[i] += jump*eval_recomb_probs[i]*fp[i]/rs;
                }
            }
        } else {
            for (int i = 0; i < (int) curr.size(); i++) {
                if (mass[i] == 0) continue;
                Interval_ptr iv = curr[i];
                if (iv->start_pos == x) {
                    double sw = accumulate(iv->source_weights.begin(), iv->source_weights.end(), 0.0);
                    for (int k = 0; k < (int) iv->source_intervals.size(); k++) {
                        prev_mass[get_interval_index(iv->source_intervals[k], prev)] += mass[i]*iv->source_weights[k]/sw;
                    }
                } else {
                    prev_mass[get_interval_index(iv, prev)] += mass[i];
                }
            }
        }
        x -= 1;
        b = branch_at(x);
        total = 0;
        for (int i = 0; i < (int) prev.size(); i++) {
            if (prev[i]->branch != b) prev_mass[i] = 0;
            total += prev_mass[i];
        }
        if (total <= 0) {
            return -numeric_limits<double>::infinity();
        }
        for (double &v : prev_mass) v /= total;
        lq += log(total);
        mass.swap(prev_mass);
    }
    return lq;
}

Interval_ptr approx_BSP::make_interval(Branch b, double tl, double tu, int init_pos) {
    if (n_arena == arena.size()) {
        arena.emplace_back(b, tl, tu, init_pos);
        n_arena++;
        return &arena.back();
    }
    Interval &x = arena[n_arena++];
    assert(tl <= tu);
    assert(b.lower_node->time <= tl and b.upper_node->time >= tu);
    x.branch = b;
    x.lb = tl;
    x.ub = tu;
    x.start_pos = init_pos;
    x.weight = 0.0;
    x.time = 0.0;
    x.source_pos = 0;
    x.node = nullptr;
    x.source_weights.clear();
    x.source_intervals.clear();
    return &x;
}

void approx_BSP::set_dimensions() {
    dim = (int) curr_intervals.size();
    time_points.resize(dim); time_points.assign(dim, 0);
    raw_weights.resize(dim); raw_weights.assign(dim, 0);
    recomb_probs.resize(dim); recomb_probs.assign(dim, 0);
    recomb_weights.resize(dim); recomb_weights.assign(dim, 0);
    null_emit_probs.resize(dim); null_emit_probs.assign(dim, 0);
    mut_emit_probs.resize(dim); mut_emit_probs.assign(dim, 0);
}

void approx_BSP::compute_recomb_probs(double rho) {
    if (prev_rho == rho) {
        return;
    }
    for (int i = 0; i < dim; i++) {
        recomb_probs[i] = get_recomb_prob(rho, time_points[i]);
    }
}

void approx_BSP::compute_recomb_weights(double rho) {
    if (prev_rho == rho) {
        return;
    }
    for (int i = 0; i < dim; i++) {
        if (curr_intervals[i]->full(cut_time)) {
            recomb_weights[i] = recomb_probs[i]*raw_weights[i];
        }
    }
    weight_sum = accumulate(recomb_weights.begin(), recomb_weights.end(), 0.0);
    if (rho == 0) {
        return;
    }
    for (int i = 0; i < dim; i++) {
        recomb_weights[i] /= weight_sum;
    }
}

void approx_BSP::compute_null_emit_prob(double theta, Node *query_node) {
    if (!eh->model->branch_product) {
        update_norms(query_node);
        copy(norms.begin(), norms.end(), null_emit_probs.begin());
        return;
    }
    if (theta == prev_theta and query_node == prev_node and eh->bin_width == prev_width and eh->crho == prev_crho and eh->norm_scale == prev_scale) {
        return;
    }
    update_norms(query_node);
    prev_width = eh->bin_width;
    prev_crho = eh->crho;
    prev_scale = eh->norm_scale;
    copy(norms.begin(), norms.end(), null_emit_probs.begin());
}

void approx_BSP::update_norms(Node *query_node) {
    if (!eh->model->branch_product) {
        int S = eh->model->states;
        if (!(null_logs_valid and query_node == log_node and eh->unit == log_unit)) {
            int K = (int) eh->model->rates.size();
            null_logs.resize((S + 1)*dim);
            edge_cache.resize(K*dim);
            for (int i = 0; i < dim; i++) {
                eh->edge_matrices(curr_intervals[i]->branch, time_points[i], query_node, &edge_cache[K*i]);
                eh->null_logs_base(curr_intervals[i]->branch, &edge_cache[K*i], &null_logs[(S + 1)*i]);
            }
            null_logs_valid = true;
            log_node = query_node;
            log_unit = eh->unit;
            logs_stamp++;
        }
        const double *c = eh->base_counts;
        double u = eh->unknown_count;
        if (norm_stamp == logs_stamp and u == norm_unknown and equal(c, c + S, norm_counts)) {
            return;
        }
        norm_stamp = logs_stamp;
        norm_unknown = u;
        copy(c, c + S, norm_counts);
        norms.resize(dim);
        for (int i = 0; i < dim; i++) {
            const double *l = &null_logs[(S + 1)*i];
            double v = 0;
            for (int b = 0; b < S; b++) {
                v += c[b]*l[b];
            }
            norms[i] = exp(-(v + u*l[S]));
        }
        return;
    }
    if (!(null_logs_valid and query_node == log_node and eh->crho == log_crho and eh->norm_scale == log_scale)) {
        null_logs.resize(dim);
        for (int i = 0; i < dim; i++) {
            null_logs[i] = eh->null_log(curr_intervals[i]->branch, time_points[i], query_node);
        }
        null_logs_valid = true;
        log_node = query_node;
        log_crho = eh->crho;
        log_scale = eh->norm_scale;
        logs_stamp++;
    }
    if (norm_stamp == logs_stamp and norm_width == eh->bin_width) {
        return;
    }
    norms.swap(alt_norms);
    swap(norm_stamp, alt_stamp);
    swap(norm_width, alt_width);
    if (norm_stamp == logs_stamp and norm_width == eh->bin_width) {
        return;
    }
    norms.resize(dim);
    for (int i = 0; i < dim; i++) {
        norms[i] = exp(-eh->bin_width*null_logs[i]);
    }
    norm_stamp = logs_stamp;
    norm_width = eh->bin_width;
}

void approx_BSP::compute_mut_emit_probs(Node *query_node) {
    update_norms(query_node);
    if (!eh->model->branch_product) {
        int K = (int) eh->model->rates.size();
        for (int i = 0; i < dim; i++) {
            mut_emit_probs[i] = eh->mut_emit(curr_intervals[i]->branch, norms[i], &edge_cache[K*i]);
        }
        return;
    }
    for (int i = 0; i < dim; i++) {
        mut_emit_probs[i] = eh->mut_emit(curr_intervals[i]->branch, time_points[i], query_node, norms[i]);
    }
}

void approx_BSP::transfer_helper(Interval_info &next_interval, Interval_ptr &prev_interval, double w) {
    recycled_slot(transfer_weights, n_transfer_weights, next_interval).push_back(w);
    recycled_slot(transfer_intervals, n_transfer_intervals, next_interval).push_back(prev_interval);
}

void approx_BSP::transfer_helper(Interval_info &next_interval) {
    recycled_slot(transfer_weights, n_transfer_weights, next_interval);
    recycled_slot(transfer_intervals, n_transfer_intervals, next_interval);
}

void approx_BSP::add_new_branches(Recombination &r) {
    Interval_info next_interval;
    if (r.merging_branch != Branch() and r.merging_branch.upper_node->time > cut_time) {
        next_interval = Interval_info(r.merging_branch, max(cut_time, r.merging_branch.lower_node->time), r.merging_branch.upper_node->time);
        transfer_helper(next_interval);
    }
    if (r.recombined_branch != Branch() and r.recombined_branch.upper_node->time > cut_time) {
        next_interval = Interval_info(r.recombined_branch, max(cut_time, r.recombined_branch.lower_node->time), r.recombined_branch.upper_node->time);
        transfer_helper(next_interval);
    }
}

void approx_BSP::compute_interval_info() {
    double t;
    double p;
    for (int i = 0; i < curr_intervals.size(); i++) {
        const Interval_ptr &interval = curr_intervals[i];
        if (interval->start_pos == curr_index) {
            p = prob(interval->lb, interval->ub);
            t = find_median(interval->lb, interval->ub);
            interval->weight = p;
            interval->time = t;
            raw_weights[i] = p;
            time_points[i] = t;
        } else {
            raw_weights[i] = interval->weight;
            time_points[i] = interval->time;
        }
    }
    keyed_slot(times, curr_index) = time_points;
    keyed_slot(weights, curr_index) = raw_weights;
}

void approx_BSP::sanity_check(Recombination &r) {
    for (int i = 0; i < curr_intervals.size(); i++) {
        const Interval_ptr& interval = curr_intervals[i];
        if (interval->lb == interval->ub and interval->lb == r.inserted_node->time and interval->branch != r.target_branch) {
            row(curr_index)[i] = 0;
        }
        if (interval->lb == interval->ub and interval->lb == r.inserted_node->time and interval->branch == r.target_branch and interval->node != r.inserted_node) {
            row(curr_index)[i] = 0;
        }
    }
}

void approx_BSP::generate_intervals(Recombination &r) {
    Branch b;
    double lb;
    double ub;
    double p;
    Interval_info interval;
    Interval_ptr new_interval = nullptr;
    auto y = transfer_intervals.begin();
    auto x_end = transfer_weights.begin() + n_transfer_weights;
    for (auto x = transfer_weights.begin(); x != x_end; ++x, ++y) {
        interval = x->first;
        auto &weights = x->second;
        auto &intervals = y->second;
        b = interval.branch;
        lb = interval.lb;
        ub = interval.ub;
        p = accumulate(weights.begin(), weights.end(), 0.0);
        assert(!isnan(p));
        if (lb == max(cut_time, b.lower_node->time)) {
            new_interval = make_interval(b, lb, ub, curr_index);
            temp_intervals.push_back(new_interval);
            temp.push_back(p);
            new_interval->source_weights.assign(weights.begin(), weights.end());
            new_interval->source_intervals.assign(intervals.begin(), intervals.end());
        } else if (p > cutoff) {
            new_interval = make_interval(b, lb, ub, curr_index);
            temp_intervals.push_back(new_interval);
            temp.push_back(p);
            new_interval->source_weights.assign(weights.begin(), weights.end());
            new_interval->source_intervals.assign(intervals.begin(), intervals.end());
            if (lb == ub) {
                if (b == r.merging_branch and lb == r.deleted_node->time) {
                    new_interval->node = r.deleted_node;
                } else {
                    assert(new_interval->source_intervals.size() == 1);
                    new_interval->node = new_interval->source_intervals.front()->node;
                }
            }
            assert(new_interval->lb < new_interval->ub or new_interval->node != nullptr);
        }
    }
    push_row(temp);
    curr_intervals.swap(temp_intervals);
}

double approx_BSP::get_overwrite_prob(Recombination &r, double lb, double ub) {
    if (check_points.count(r.pos) > 0) {
        return 0.0;
    }
    double p1 = prob(lb, ub);
    double p2 = prob(max(cut_time, r.start_time), r.inserted_node->time);
    if (p1 == 0 and p2 == 0) {
        return 1.0;
    }
    double overwrite_prob = p2/(p1 + p2);
    assert(!isnan(overwrite_prob));
    return overwrite_prob;
}

void approx_BSP::process_interval(Recombination &r, int i) {
    const Branch &prev_branch = curr_intervals[i]->branch;
    if (prev_branch == r.source_branch) {
        process_source_interval(r, i);
    } else if (prev_branch == r.target_branch) {
        process_target_interval(r, i);
    } else {
        process_other_interval(r, i);
    }
}

void approx_BSP::process_source_interval(Recombination &r, int i) {
    double w1, w2;
    Interval_ptr prev_interval = curr_intervals[i];
    double p = row(curr_index - 1)[i];
    double point_time = r.source_branch.upper_node->time;
    Interval_info next_interval;
    if (prev_interval->ub <= r.start_time) {
        next_interval = Interval_info(r.recombined_branch, prev_interval->lb, prev_interval->ub);
        transfer_helper(next_interval, prev_interval, p);
    } else if (prev_interval->lb >= r.start_time) {
        next_interval = Interval_info(r.merging_branch, point_time, point_time);
        transfer_helper(next_interval, prev_interval, p);
    } else {
        w1 = prob(prev_interval->lb, r.start_time);
        w2 = prob(r.start_time, prev_interval->ub);
        if (w1 == 0 and w2 == 0) {
            w1 = 1;
            w2 = 0;
        } else {
            w1 = w1/(w1 + w2);
            w2 = 1 - w1;
        }
        next_interval = Interval_info(r.recombined_branch, prev_interval->lb, r.start_time);
        transfer_helper(next_interval, prev_interval, w1*p);
        next_interval = Interval_info(r.merging_branch, point_time, point_time);
        transfer_helper(next_interval, prev_interval, w2*p);
    }
}

void approx_BSP::process_target_interval(Recombination &r, int i) {
    double w0, w1, w2;
    Interval_ptr prev_interval = curr_intervals[i];
    double p = row(curr_index - 1)[i];
    double join_time = r.inserted_node->time;
    Interval_info next_interval;
    if (prev_interval->lb == prev_interval->ub and prev_interval->lb == join_time) {
        double a = max(cut_time, r.start_time);
        double held = cc->rel_prob(a, join_time)*cc->surv(a)/cc->surv(join_time);
        next_interval = Interval_info(r.recombined_branch, a, r.recombined_branch.upper_node->time);
        transfer_helper(next_interval, prev_interval, held*p*landing_weight(r, i));
    } else if (prev_interval->lb >= join_time) {
        next_interval = Interval_info(r.upper_transfer_branch, prev_interval->lb, prev_interval->ub);
        transfer_helper(next_interval, prev_interval, p);
    } else if (prev_interval->ub <= join_time) {
        next_interval = Interval_info(r.lower_transfer_branch, prev_interval->lb, prev_interval->ub);
        transfer_helper(next_interval, prev_interval, p);
    } else {
        w0 = get_overwrite_prob(r, prev_interval->lb, prev_interval->ub);
        w1 = prob(prev_interval->lb, join_time);
        w2 = prob(join_time, prev_interval->ub);
        if (w1 + w2 == 0) {
            w1 = 0;
            w2 = 0;
            w0 = 1.0;
        } else {
            w1 = w1/(w1 + w2);
            w2 = 1 - w1;
            if (w0 < 1) {
                w0 = w0/(1 - w0);
            } else {
                w1 = 0;
                w2 = 0;
            }
        }
        next_interval = Interval_info(r.lower_transfer_branch, prev_interval->lb, join_time);
        transfer_helper(next_interval, prev_interval, w1*p);
        next_interval = Interval_info(r.upper_transfer_branch, join_time, prev_interval->ub);
        transfer_helper(next_interval, prev_interval, w2*p);
        next_interval = Interval_info(r.recombined_branch, max(r.start_time, cut_time), r.recombined_branch.upper_node->time);
        transfer_helper(next_interval, prev_interval, w0*p*landing_weight(r, i));
    }
}

void approx_BSP::process_other_interval(Recombination &r, int i) {
    Interval_ptr prev_interval = curr_intervals[i];
    double p = row(curr_index - 1)[i];
    if (prev_interval->branch != r.source_sister_branch and prev_interval->branch != r.source_parent_branch) {
        if (prev_interval->full(cut_time)) {
            temp_intervals.push_back(prev_interval);
            temp.push_back(p);
        } else if (p > cutoff) {
            temp_intervals.push_back(prev_interval);
            temp.push_back(p);
        }
    } else if (p > cutoff) {
        Interval_info next_interval = Interval_info(r.merging_branch, prev_interval->lb, prev_interval->ub);
        transfer_helper(next_interval, prev_interval, p);
    }
}

int approx_BSP::get_prev_breakpoint(int x) {
    auto state_it = upper_bound(state_spaces.begin(), state_spaces.end(), x,
                                [](int k, const pair<int, vector<Interval_ptr>> &e) { return k < e.first; });
    state_it--;
    return state_it->first;
}

vector<Interval_ptr> &approx_BSP::get_state_space(int x) {
    return keyed_lookup(state_spaces, x);
}

vector<double> &approx_BSP::get_time_points(int x) {
    return keyed_lookup(times, x);
}

vector<double> &approx_BSP::get_raw_weights(int x) {
    return keyed_lookup(weights, x);
}

int approx_BSP::get_interval_index(Interval_ptr interval, vector<Interval_ptr > &intervals) {
    return (int) distance(intervals.begin(), find(intervals.begin(), intervals.end(), interval));
}
 
void approx_BSP::simplify(map<double, Branch> &joining_branches) {
    map<double, Branch> simplified_joining_branches = {};
    Branch curr_branch = joining_branches.begin()->second;
    simplified_joining_branches[joining_branches.begin()->first] = curr_branch;
    for (auto x : joining_branches) {
        if (x.second != curr_branch) {
            simplified_joining_branches.insert(x);
            curr_branch = x.second;
        }
    }
    simplified_joining_branches[joining_branches.rbegin()->first] = joining_branches.rbegin()->second;
    joining_branches = simplified_joining_branches;
}

Interval_ptr approx_BSP::sample_curr_interval(int x) {
    vector<Interval_ptr > &intervals = get_state_space(x);
    const double *fx = row(x);
    double w = accumulate(fx, fx + row_size(x), 0.0)*uniform_random();
    int i = 0;
    for (; i + 1 < (int) intervals.size(); i++) {
        w -= fx[i];
        if (w <= 0) break;
    }
    sample_index = i;
    return intervals[i];
}

Interval_ptr approx_BSP::sample_prev_interval(int x) {
    vector<Interval_ptr > &intervals = get_state_space(x);
    vector<double> &prev_times = get_time_points(x);
    double rho = rhos[x];
    double w = recomb_sums[x]*uniform_random();
    int i = 0;
    for (; i + 1 < (int) intervals.size(); i++) {
        w -= get_recomb_prob(rho, prev_times[i])*row(x)[i];
        if (w <= 0) break;
    }
    sample_index = i;
    return intervals[i];
}

Interval_ptr approx_BSP::sample_source_interval(Interval_ptr interval, int x) {
    vector<Interval_ptr> &intervals = interval->source_intervals;
    vector<double> &weights = interval->source_weights;
    vector<Interval_ptr> &prev_intervals = get_state_space(x);
    if (x == interval->start_pos - 1) {
        double w = accumulate(weights.begin(), weights.end(), 0.0)*uniform_random();
        int i = 0;
        for (; i + 1 < (int) weights.size(); i++) {
            w -= weights[i];
            if (w <= 0) break;
        }
        sample_index = get_interval_index(intervals[i], prev_intervals);
        return intervals[i];
    } else {
        sample_index = get_interval_index(interval, prev_intervals);
        assert(prev_intervals[sample_index] == interval);
        return interval;
    }
}

int approx_BSP::trace_back_helper(Interval_ptr interval, int x) {
    int y = get_prev_breakpoint(x);
    if (!interval->full(cut_time)) {
        return y;
    }
    vector<double> &ts = get_time_points(x);
    assert(sample_index < ts.size());
    double t = ts[sample_index];
    double w = get_raw_weights(x)[sample_index];
    double p = uniform_random();
    double q = 1;
    double shrinkage = 0;
    double recomb_prob = 0;
    double non_recomb_prob = 0;
    while (x > y) {
        recomb_sum = recomb_sums[x - 1];
        weight_sum = weight_sums[x];
        if (recomb_sum == 0) {
            shrinkage = 1;
        } else {
            recomb_prob = get_recomb_prob(rhos[x - 1], t);
            non_recomb_prob = (1 - recomb_prob)*row(x - 1)[sample_index];
            shrinkage = non_recomb_prob/(non_recomb_prob + recomb_sum*w*recomb_prob/weight_sum);
            assert(shrinkage >= 0 and shrinkage <= 1);
        }
        q *= shrinkage;
        if (p >= q) {
            return x;
        }
        x -= 1;
    }
    return y;
}

double approx_BSP::avg_num_states() {
    int span = 0;
    double count = 0;
    auto x = state_spaces.begin();
    ++x;
    while (x->first != INT_MAX) {
        count += x->second.size()*(x->first - (x - 1)->first);
        span = x->first;
        ++x;
    }
    return (double) count/span;
}
