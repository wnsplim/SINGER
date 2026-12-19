//
//  Scaler.cpp
//  SINGER
//
//  Created by Yun Deng on 1/3/24.
//

#include "Scaler.hpp"

Scaler::Scaler() {}

void Scaler::reset() {
    rates.clear();
    accumulated_arg_length.clear();
    old_grid.assign(1, 0);
    new_grid.assign(1, 0);
    expected_arg_length.clear();
    observed_arg_length.clear();
    scaling_factors.clear();
}

void Scaler::compute_deltas(ARG &a, Rate_map &mm, double start, double m) {
    auto span_length = [&](double x, double y) {
        return mm.coordinates.empty() ? y - x : mm.segment_distance(start + x, start + y)/m;
    };
    int N = (int) a.node_list.size(), W = a.fold_wave_parts(), T = max(1, a.threads/4);
    vector<double> delta(N, 0.0);
    vector<vector<vector<pair<int, double>>>> by_owner(2*W, vector<vector<pair<int, double>>>(T));
    a.informed_edges(a.fine_parts(), [&](int, int j, double, Node *child, Node *parent, double x0, double x1) {
        double w = span_length(x0, x1);
        if (a.threads == 1) {
            delta[child->index] += w;
            delta[parent->index] -= w;
            return;
        }
        by_owner[j][(long long) child->index*T/N].push_back({child->index, w});
        by_owner[j][(long long) parent->index*T/N].push_back({parent->index, -w});
    }, nullptr, T, [&](int b, int set) {
        for (int j = set*W; j < set*W + W; j++) {
            for (auto &[node, w] : by_owner[j][b]) {
                delta[node] += w;
            }
            vector<pair<int, double>>().swap(by_owner[j][b]);
        }
    });
    heterochronous = (*a.sample_nodes.rbegin())->time > 0;
    sorted_nodes.clear();
    node_deltas.clear();
    for (Node *n : a.sample_nodes) {
        sorted_nodes.push_back(n);
        node_deltas.push_back(delta[n->index]);
    }
    vector<tuple<double, int, Node *>> inner;
    for (auto it = a.node_list.begin() + a.sample_nodes.size(); it != a.node_list.end(); ++it) {
        inner.push_back({(*it)->time, (*it)->index, *it});
    }
    sort(inner.begin(), inner.end());
    for (auto &x : inner) {
        sorted_nodes.push_back(get<2>(x));
        node_deltas.push_back(delta[get<1>(x)]);
    }
    children.clear();
    if (heterochronous) {
        vector<int> order(sorted_nodes.size());
        iota(order.begin(), order.end(), 0);
        compare_node cmp;
        sort(order.begin(), order.end(), [&](int i, int j) { return cmp(sorted_nodes[i], sorted_nodes[j]); });
        vector<Node *> nodes_sorted;
        vector<double> deltas_sorted;
        for (int i : order) {
            nodes_sorted.push_back(sorted_nodes[i]);
            deltas_sorted.push_back(node_deltas[i]);
        }
        sorted_nodes = nodes_sorted;
        node_deltas = deltas_sorted;
        for (auto &x : a.recombinations) {
            for (const Branch &b : x.second.inserted_branches) {
                if (b.upper_node != a.root.get()) {
                    children[b.upper_node].push_back(b.lower_node);
                }
            }
        }
    }
    times.clear();
    position.assign(N, 0);
    for (int i = 0; i < (int) sorted_nodes.size(); i++) {
        times.push_back(sorted_nodes[i]->time);
        position[sorted_nodes[i]->index] = i;
    }
}

void Scaler::compute_old_grid() {
    expected_arg_length.resize(num_windows);
    rates.resize(sorted_nodes.size());
    accumulated_arg_length.resize(sorted_nodes.size());
    partial_sum(node_deltas.begin(), node_deltas.end(), rates.begin());
    assert(rates.back() > -1);
    for (int i = 1; i < sorted_nodes.size(); i++) {
        accumulated_arg_length[i] = accumulated_arg_length[i-1] + rates[i-1]*(times[i] - times[i-1]);
    }
    double unit_arg_length = accumulated_arg_length.back()/num_windows;
    double partial_arg_length = 0;
    int new_index = 0;
    double residue = 0;
    for (int i = 1; i <= num_windows; i++) {
        partial_arg_length = accumulated_arg_length.back()*i/num_windows;
        auto it = upper_bound(accumulated_arg_length.begin(), accumulated_arg_length.end(), partial_arg_length);
        new_index = (int) distance(accumulated_arg_length.begin(), it);
        new_index = min((int) sorted_nodes.size() - 1, new_index);
        residue = accumulated_arg_length[new_index] - partial_arg_length;
        residue = max(0.0, residue);
        expected_arg_length[i-1] = unit_arg_length;
        old_grid.push_back(times[new_index] - residue/rates[new_index - 1]);
    }
    old_grid.back() = nextafter(times.back(), INT_MAX);
}

void Scaler::compute_new_grid(double theta) {
    for (auto &x : observed_arg_length) {
        x /= theta;
    }
    double base_time = 0;
    double scaling_factor = 0;
    for (int i = 1; i < old_grid.size(); i++) {
        scaling_factor = observed_arg_length[i-1]/expected_arg_length[i-1];
        scaling_factors.push_back(scaling_factor);
        base_time += (old_grid[i] - old_grid[i-1])*scaling_factor;
        new_grid.push_back(base_time);
    }
}

void Scaler::map_mutations(ARG &a) {
    observed_arg_length.assign(num_windows, 0.0);
    function<double(Node *)> time_of = [&](Node *n) { return n == a.root.get() ? n->time : times[position[n->index]]; };
    int T = max(1, min(a.threads/4, num_windows/6));
    vector<double> load(num_windows);
    for (int j = 0; j < num_windows; j++) {
        load[j] = 1 + max(0.0, rates[upper_bound(times.begin(), times.end(), old_grid[j]) - times.begin() - 1]);
    }
    partial_sum(load.begin(), load.end(), load.begin());
    vector<int> first_bin(T + 1, num_windows), owner_of(num_windows);
    first_bin[0] = 0;
    for (int j = 0, b = 0; j < num_windows; j++) {
        while (b + 1 < T and load[j] > load.back()*(b + 1)/T) {
            first_bin[++b] = j;
        }
        owner_of[j] = b;
    }
    for (int b = T - 1; b > 0; b--) {
        first_bin[b] = min(first_bin[b], first_bin[b + 1]);
    }
    int W = a.fold_wave_parts();
    vector<vector<array<double, 3>>> entries(2*W);
    vector<vector<pair<int, int>>> owners(2*W);
    atomic<int> folding[2] = {T, T};
    a.expected_counts(a.fine_parts(), &time_of, [&](int, int i, double, int, int, Node *lower, Node *upper, double w, double d, double) {
        double e = w*d, lb = time_of(lower), ub = time_of(upper);
        int i0 = (int) (upper_bound(old_grid.begin(), old_grid.end(), lb) - old_grid.begin()) - 1;
        if (a.threads == 1) {
            add_mutation(e, lb, ub, i0, num_windows);
            return;
        }
        int i1 = (int) (lower_bound(old_grid.begin(), old_grid.end(), ub) - old_grid.begin()) - 1;
        entries[i].push_back({e, lb, ub});
        owners[i].push_back({owner_of[i0], owner_of[max(i0, i1)]});
    }, nullptr, T, [&](int b, int set) {
        for (int j = set*W; j < set*W + W; j++) {
            for (size_t k = 0; k < entries[j].size(); k++) {
                if (owners[j][k].first <= b and b <= owners[j][k].second) {
                    add_mutation(entries[j][k][0], entries[j][k][1], entries[j][k][2], first_bin[b], first_bin[b + 1]);
                }
            }
        }
        if (--folding[set] == 0) {
            folding[set] = T;
            for (int j = set*W; j < set*W + W; j++) {
                vector<array<double, 3>>().swap(entries[j]);
                vector<pair<int, int>>().swap(owners[j]);
            }
        }
    });
}

void Scaler::add_mutation(double w, double lb, double ub, int first, int last) {
    if (isinf(ub)) {
        return;
    }
    int index = first;
    while (old_grid[index + 1] <= lb) {
        index++;
    }
    while (index < last and old_grid[index] < ub) {
        observed_arg_length[index] += w*(min(ub, old_grid[index + 1]) - max(lb, old_grid[index]))/(ub - lb);
        index++;
    }
}

void Scaler::rescale(ARG &a, double theta) {
    compute_old_grid();
    map_mutations(a);
    compute_new_grid(theta);
    int k = 0;
    double old_t = 0;
    double new_t = 0;
    for (int i = 0; i < sorted_nodes.size(); i++) {
        if (sorted_nodes[i]->is_sample) {
            continue;
        }
        while (times[i] > old_grid[k+1]) {
            k++;
        }
        new_t = scaling_factors[k]*(times[i] - old_grid[k]) + new_grid[k];
        assert(new_t >= old_t);
        times[i] = new_t;
        old_t = new_t;
    }
    if (heterochronous) {
        for (int i = 0; i < sorted_nodes.size(); i++) {
            if (sorted_nodes[i]->is_sample) {
                continue;
            }
            double lb = 0;
            for (Node *c : children[sorted_nodes[i]]) {
                lb = max(lb, times[position[c->index]]);
            }
            if (times[i] <= lb) {
                times[i] = lb + 1e-6;
            }
        }
    }
}
