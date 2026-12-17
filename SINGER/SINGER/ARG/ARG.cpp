//
//  ARG.cpp
//  SINGER
//
//  Created by Yun Deng on 4/14/22.
//

#include "ARG.hpp"
#include "Data_reader.hpp"
#include <fstream>

double ARG::span_hmm = 10;

ARG::ARG() {}

ARG::ARG(double N, double l) {
    root->set_index(-1);
    Ne = N;
    sequence_length = l;
    end = l;
    Recombination r = Recombination({}, {});
    r.set_pos(0.0);
    recombinations[0] = r;
    r = Recombination({}, {});
    r.set_pos(INT_MAX);
    recombinations[INT_MAX] = r;
    mutation_sites.insert(INT_MAX);
}

ARG::~ARG() {
}

void ARG::discretize(double s) {
    auto recomb_it = recombinations.upper_bound(0);
    double curr_pos = 0;
    while (curr_pos < sequence_length) {
        coordinates.push_back(curr_pos);
        if (recomb_it->first < curr_pos + s) {
            curr_pos = recomb_it->first;
            recomb_it++;
        } else {
            curr_pos = min(curr_pos + s, sequence_length);
        }
    }
    coordinates.push_back(sequence_length);
    bin_num = (int) coordinates.size() - 1;
}

void ARG::discretize(Rate_map &rm, Rate_map &mm, double start, double unit, double r) {
    auto recomb_it = recombinations.upper_bound(0);
    int j = rm.coordinates.empty() ? 0 : rm.find_index(start);
    int k = mm.coordinates.empty() ? 0 : mm.find_index(start);
    double curr_pos = 0;
    while (curr_pos < sequence_length) {
        coordinates.push_back(curr_pos);
        double rate = r;
        double next_pos = sequence_length;
        if (!rm.coordinates.empty()) {
            while (rm.coordinates[j + 1] - start <= curr_pos) {
                j++;
            }
            rate = (rm.rate_distances[j + 1] - rm.rate_distances[j])/(rm.coordinates[j + 1] - rm.coordinates[j]);
            next_pos = min(next_pos, rm.coordinates[j + 1] - start);
        }
        if (!mm.coordinates.empty()) {
            while (mm.coordinates[k + 1] - start <= curr_pos) {
                k++;
            }
            next_pos = min(next_pos, mm.coordinates[k + 1] - start);
        }
        double s = rate > 0 ? min(max(1.0, round(unit/rate)), 100.0) : 100.0;
        next_pos = min(next_pos, curr_pos + s);
        if (recomb_it->first < next_pos) {
            curr_pos = recomb_it->first;
            recomb_it++;
        } else {
            curr_pos = next_pos;
        }
    }
    coordinates.push_back(sequence_length);
    bin_num = (int) coordinates.size() - 1;
}

int ARG::get_index(double x) {
    auto it = upper_bound(coordinates.begin(), coordinates.end(), x);
    --it;
    return (int) distance(coordinates.begin(), it);
}

void ARG::compute_rhos_thetas(double r, double m, Rate_map &rm, Rate_map &mm, double start) {
    int n = (int) coordinates.size() - 1;
    for (int i = 0; i < n; i++) {
        double x = start + coordinates[i], y = start + coordinates[i+1];
        rhos.push_back(rm.coordinates.empty() ? r*(coordinates[i+1] - coordinates[i]) : rm.segment_distance(x, y)*Ne);
        thetas.push_back(mm.coordinates.empty() ? m*(coordinates[i+1] - coordinates[i]) : mm.segment_distance(x, y)*Ne);
    }
}

void ARG::build_singleton_arg(const Node_ptr &n) {
    add_sample(n);
    Recombination r = Recombination({}, {Branch(n, root)});
    r.set_pos(0.0);
    recombinations[0] = r;
}

void ARG::add_sample(const Node_ptr &n) {
    node_owner.push_back(n);
    n->is_sample = true;
    sample_nodes.insert(n.get());
    for (auto &x : n->mutation_sites) {
        mutation_sites.insert(x.first);
    }
    bin_gaps.clear();
    removed_branches.clear();
    removed_branches[0] = Branch(n, root);
    removed_branches[sequence_length] = Branch();
    anchors_changed(0, INT_MAX);
    start_tree = get_tree_at(0);
    cut_pos = 0;
    start = 0;
    end = sequence_length;
}

void ARG::add_node(Node *n) {
    if (n != root.get() and n != nullptr) {
        node_set.insert(n);
    }
}

void ARG::add_new_node(double t, bool sample) {
    if (!isinf(t)) {
        Node_ptr n = new_node(t);
        n->index = (int) node_set.size();
        n->is_sample = sample;
        node_owner.push_back(n);
        node_set.insert(n.get());
        node_list.push_back(n.get());
        if (sample) {
            sample_nodes.insert(n.get());
        }
    }
}

Tree ARG::get_tree_at(double x) {
    if (anchor_step == 0) {
        anchor_step = max(8, (int) sqrt((double) recombinations.size()));
        anchor_dirty.push_back({0, (double) INT_MAX});
    }
    if (!anchor_dirty.empty()) {
        rebuild_anchors();
    }
    Tree tree;
    auto recomb_it = recombinations.begin();
    auto a = anchors.upper_bound(x);
    if (a != anchors.begin()) {
        --a;
        tree = a->second;
        recomb_it = recombinations.upper_bound(a->first);
    }
    while (recomb_it->first <= x) {
        tree.forward_update(recomb_it->second);
        recomb_it++;
    }
    return tree;
}

void ARG::anchors_changed(double lo, double hi) {
    if (lo <= 0 and hi >= INT_MAX) {
        anchor_step = max(8, (int) sqrt((double) recombinations.size()));
    }
    anchors.erase(anchors.lower_bound(lo), anchors.upper_bound(hi));
    anchor_dirty.push_back({lo, hi});
}

void ARG::rebuild_anchors() {
    sort(anchor_dirty.begin(), anchor_dirty.end());
    vector<pair<double, double>> merged = {};
    for (auto &d : anchor_dirty) {
        if (!merged.empty() and d.first <= merged.back().second) {
            merged.back().second = max(merged.back().second, d.second);
        } else {
            merged.push_back(d);
        }
    }
    for (auto &d : merged) {
        Tree tree;
        auto it = recombinations.begin();
        auto a = anchors.lower_bound(d.first);
        if (a != anchors.begin()) {
            --a;
            tree = a->second;
            it = recombinations.upper_bound(a->first);
        }
        int count = 0;
        while (it != recombinations.end() and it->first <= d.second) {
            tree.forward_update(it->second);
            count += 1;
            if (count % anchor_step == 0 and it->first >= d.first) {
                anchors[it->first] = tree;
            }
            ++it;
        }
    }
    anchor_dirty.clear();
}

static vector<map<double, Recombination>::node_type> spare_records;

void ARG::window_copy_into(ARG &c, double lo_pos) {
    c.cut_node = cut_node;
    c.cut_time = cut_time;
    c.anchor_dirty.clear();
    while (!c.recombinations.empty()) {
        spare_records.push_back(c.recombinations.extract(c.recombinations.begin()));
    }
    if (spare_records.size() > recombinations.size()) {
        spare_records.resize(recombinations.size());
    }
    auto copy_record = [&](const pair<const double, Recombination> &e) {
        if (spare_records.empty()) {
            c.recombinations.insert(c.recombinations.end(), e);
            return;
        }
        auto nh = move(spare_records.back());
        spare_records.pop_back();
        nh.key() = e.first;
        nh.mapped() = e.second;
        c.recombinations.insert(c.recombinations.end(), move(nh));
    };
    copy_record(*recombinations.begin());
    auto r_it = recombinations.lower_bound(lo_pos);
    if (r_it == recombinations.begin()) {
        ++r_it;
    }
    for (; r_it != recombinations.end() and r_it->first <= end; ++r_it) {
        copy_record(*r_it);
    }
    copy_record(*recombinations.rbegin());
    c.sequence_length = sequence_length;
    if (c.coordinates.size() != coordinates.size()) {
        c.coordinates = coordinates;
        c.rhos = rhos;
    }
    c.start = start;
    c.end = end;
    c.start_tree = start_tree;
    c.left_branch = left_branch;
}

Node *ARG::get_query_node_at(double x) {
    auto query_it = removed_branches.upper_bound(x);
    query_it--;
    return query_it->second.lower_node;
}

double ARG::stop_prob(int n) {
    return 0.5*(1 - exp(-n/span_hmm));
}

bool ARG::draw_ends(const tuple<double, Branch, double> &cut_point, double &lo, double &hi) {
    double pos = get<0>(cut_point), t = get<2>(cut_point);
    vector<pair<Node *, Recombination *>> before, after;
    lo = -1;
    hi = INT_MAX;
    int n = 0;
    Branch right = get<1>(cut_point);
    for (auto it = std::prev(recombinations.upper_bound(pos)); ; --it) {
        Recombination &r = it->second;
        Branch left = r.trace_backward(t, right);
        if (left == Branch() or left.upper_node == root.get()) {
            break;
        }
        if (left.upper_node == r.deleted_node and right.upper_node == r.inserted_node) {
            if (uniform_random() < stop_prob(n)) {
                lo = r.pos;
                break;
            }
        } else {
            n++;
        }
        if (left.upper_node != right.upper_node) {
            before.push_back({right.upper_node, &r});
        }
        right = left;
    }
    n = 0;
    Branch left = get<1>(cut_point);
    for (auto it = recombinations.upper_bound(pos); ; ++it) {
        Recombination &r = it->second;
        right = r.trace_forward(t, left);
        if (right == Branch() or right.upper_node == root.get()) {
            break;
        }
        if (left.upper_node == r.deleted_node and right.upper_node == r.inserted_node) {
            if (uniform_random() < stop_prob(n)) {
                hi = r.pos;
                break;
            }
        } else {
            n++;
        }
        if (right.upper_node != left.upper_node) {
            after.push_back({right.upper_node, &r});
        }
        left = right;
    }
    vector<pair<Node *, Recombination *>> changes(before.rbegin(), before.rend());
    changes.insert(changes.end(), after.begin(), after.end());
    for (size_t k = 0; k + 1 < changes.size(); k++) {
        if (changes[k].first != changes[k].second->inserted_node and changes[k].first != changes[k + 1].second->deleted_node) {
            return true;
        }
    }
    return false;
}

void ARG::write_left_end(const Branch &join) {
    Node *p = left_branch.upper_node;
    Recombination r({left_branch, Branch(join.lower_node, p), Branch(p, join.upper_node)}, {join, Branch(left_branch.lower_node, cut_node)});
    r.set_pos(start);
    recombinations[start] = r;
}

void ARG::write_right_end(const Branch &join) {
    Node *p = right_branch.upper_node;
    Recombination r({join, Branch(right_branch.lower_node, cut_node)}, {right_branch, Branch(join.lower_node, p), Branch(p, join.upper_node)});
    r.set_pos(end);
    recombinations[end] = r;
    removed_branches[end] = Branch();
    joining_branches[end] = Branch();
}

void ARG::remove(tuple<double, Branch, double> cut_point, double lo, double hi) {
    double pos;
    Branch center_branch;
    tie(pos, center_branch, cut_time) = cut_point;
    cut_node_owner = new_node(cut_time);
    cut_node = cut_node_owner.get();
    cut_node->set_index(-2);
    Tree forward_tree = cut_tree;
    Tree backward_tree = cut_tree;
    auto f_it = recombinations.upper_bound(pos);
    auto b_it = recombinations.upper_bound(pos);
    Branch prev_joining_branch;
    Branch next_joining_branch;
    Branch prev_removed_branch = center_branch;
    Branch next_removed_branch = center_branch;
    while (next_removed_branch != Branch()) {
        Recombination &r = f_it->second;
        prev_joining_branch = forward_tree.find_joining_branch(prev_removed_branch);
        forward_tree.forward_update(r);
        next_removed_branch = r.trace_forward(cut_time, prev_removed_branch);
        if (next_removed_branch.upper_node == root.get()) {
            next_removed_branch = Branch();
        }
        next_joining_branch = forward_tree.find_joining_branch(next_removed_branch);
        r.remove(prev_removed_branch, next_removed_branch, prev_joining_branch, next_joining_branch, cut_node);
        removed_branches[min(r.pos, sequence_length)] = next_removed_branch;
        joining_branches[min(r.pos, sequence_length)] = next_joining_branch;
        f_it++;
        prev_removed_branch = next_removed_branch;
        if (r.pos == hi) {
            break;
        }
    }
    right_branch = next_removed_branch;
    Branch right_join = next_joining_branch;
    next_removed_branch = center_branch;
    prev_removed_branch = center_branch;
    while (prev_removed_branch != Branch()) {
        b_it--;
        Recombination &r = b_it->second;
        removed_branches[r.pos] = prev_removed_branch;
        next_joining_branch = backward_tree.find_joining_branch(next_removed_branch);
        joining_branches[r.pos] = next_joining_branch;
        backward_tree.backward_update(r);
        prev_removed_branch = r.trace_backward(cut_time, next_removed_branch);
        if (prev_removed_branch.upper_node == root.get()) {
            prev_removed_branch = Branch();
        }
        if (prev_removed_branch == Branch()) {
            backward_tree.forward_update(r);
        }
        prev_joining_branch = backward_tree.find_joining_branch(prev_removed_branch);
        r.remove(prev_removed_branch, next_removed_branch, prev_joining_branch, next_joining_branch, cut_node);
        next_removed_branch = prev_removed_branch;
        if (r.pos == lo) {
            break;
        }
    }
    left_branch = prev_removed_branch;
    start = removed_branches.begin()->first;
    end = removed_branches.rbegin()->first;
    remove_empty_recombinations();
    anchors_changed(start, end);
    cut_tree.remove(center_branch, cut_node);
    backward_tree.remove(left_branch == Branch() ? removed_branches.begin()->second : left_branch, cut_node);
    start_tree = move(backward_tree);
    if (left_branch != Branch()) {
        write_left_end(prev_joining_branch);
    }
    if (right_branch != Branch()) {
        write_right_end(right_join);
    }
}

void ARG::add(map<double, Branch> &new_joining_branches, map<double, Branch> &added_branches) {
    auto join_it = new_joining_branches.begin();
    auto add_it = added_branches.begin();
    auto recomb_it = recombinations.lower_bound(start);
    Branch prev_joining_branch = Branch();
    Branch next_joining_branch = Branch();
    Branch prev_added_branch = Branch();
    Branch next_added_branch = Branch();
    while (add_it != added_branches.end() and add_it->first < sequence_length) {
        assert(add_it->first <= join_it->first);
        if (recomb_it->first == add_it->first) {
            Recombination &r = recomb_it->second;
            recomb_it++;
            if (join_it->first == add_it->first) {
                next_joining_branch = join_it->second;
                join_it++;
            }
            next_added_branch = add_it->second;
            add_it++;
            r.add(prev_added_branch, next_added_branch, prev_joining_branch, next_joining_branch, cut_node);
            prev_joining_branch = next_joining_branch;
            prev_added_branch = next_added_branch;
        } else {
            if (join_it->first == add_it->first) {
                next_joining_branch = join_it->second;
                join_it++;
            }
            next_added_branch = add_it->second;
            new_recombination(add_it->first, prev_added_branch, prev_joining_branch, next_added_branch, next_joining_branch);
            add_it++;
            prev_joining_branch = next_joining_branch;
            prev_added_branch = next_added_branch;
        }
    }
    remove_empty_recombinations();
    anchors_changed(start, end);
    start_tree.add(added_branches.begin()->second, new_joining_branches.begin()->second, cut_node);
}

bool ARG::empties_cut_span_end_recombination(map<double, Branch> &new_joining_branches, map<double, Branch> &added_branches) {
    auto join_it = new_joining_branches.begin();
    auto add_it = added_branches.begin();
    double first = added_branches.begin()->first, last = added_branches.rbegin()->first;
    Branch prev_joining_branch, next_joining_branch, prev_added_branch, next_added_branch;
    while (add_it != added_branches.end() and add_it->first < sequence_length) {
        double pos = add_it->first;
        if (join_it != new_joining_branches.end() and join_it->first == pos) {
            next_joining_branch = join_it->second;
            join_it++;
        }
        next_added_branch = add_it->second;
        add_it++;
        if ((pos == first and pos > 0) or pos == last) {
            auto rit = recombinations.find(pos);
            if (rit != recombinations.end()) {
                Recombination r = rit->second;
                r.add(prev_added_branch, next_added_branch, prev_joining_branch, next_joining_branch, cut_node);
                if (r.deleted_branches.empty() and r.inserted_branches.empty()) {
                    return true;
                }
            }
        }
        prev_joining_branch = next_joining_branch;
        prev_added_branch = next_added_branch;
    }
    return false;
}

Branch ARG::lineage_branch_before(map<double, Branch> &lineage, double x) {
    auto it = lineage.lower_bound(x);
    if (it == lineage.begin()) {
        return left_branch;
    }
    return prev(it)->second;
}

void ARG::smc_sample_recombinations(map<double, Branch> &lineage) {
    RSP_smc rsp = RSP_smc();
    Tree tree = start_tree;
    auto it = recombinations.upper_bound(start);
    if (left_branch != Branch()) {
        Recombination &r = prev(it)->second;
        Tree left = start_tree;
        left.backward_update(r);
        rsp.sample_recombination(r, cut_time, left, left_branch);
    }
    while (it->first < end) {
        Recombination &r = it->second;
        rsp.sample_recombination(r, cut_time, tree, lineage_branch_before(lineage, r.pos));
        assert(r.start_time > 0);
        tree.forward_update(r);
        it++;
    }
    if (right_branch != Branch()) {
        rsp.sample_recombination(it->second, cut_time, tree, lineage_branch_before(lineage, end));
    }
}

void ARG::approx_sample_recombinations() {
    RSP_smc rsp = RSP_smc();
    auto it = recombinations.lower_bound(start);
    while (it->first <= end and it->first < sequence_length) {
        Recombination &r = it->second;
        if (r.pos > 0) {
            rsp.approx_sample_recombination(r, cut_time);
            assert(r.start_time > 0);
            assert(r.start_time <= r.inserted_node->time);
            assert(r.start_time <= r.deleted_node->time);
        }
        it++;
    }
}

void ARG::read_coordinates(string filename) {
    for (double x : Data_reader::read_numbers(filename, "input file not found")) {
        coordinates.push_back(x);
    }
    bin_num = (int) coordinates.size() - 1;
    return;
}

void ARG::write_coordinates(string filename) {
    ofstream file;
    file.open(filename);
    file << std::setprecision(std::numeric_limits<double>::max_digits10) << std::fixed;
    for (auto x : coordinates) {
        file << x << "\n";
    }
    return;
}

template <class T> static void put(ofstream &f, T x) {
    f.write(reinterpret_cast<const char *>(&x), sizeof(T));
}

template <class T> static T get(ifstream &f) {
    T x;
    f.read(reinterpret_cast<char *>(&x), sizeof(T));
    return x;
}

struct Sample_file {
    vector<int32_t> parents;
    vector<double> times, rec_pos, rec_start;
    vector<int32_t> rec_source, rec_target;
    vector<Cell_row> cells;
    vector<Read_row> rows;
    vector<double> model_values;
    map<double, double> rates;
};

static Sample_file read_sample_file(string filename) {
    ifstream f(filename, ios::binary);
    if (!f) {
        cerr << "input file not found: " << filename << endl;
        exit(1);
    }
    Sample_file s;
    int64_t h[6];
    for (int64_t &x : h) {
        x = get<int64_t>(f);
    }
    get<double>(f);
    for (int64_t i = 0; i < h[1]; i++) {
        s.parents.push_back(get<int32_t>(f));
    }
    for (int64_t i = 0; i < h[2]; i++) {
        s.times.push_back(get<double>(f));
    }
    f.seekg(h[4]*h[2]*sizeof(double), ios::cur);
    for (int64_t i = 0; i < h[3]; i++) {
        s.rec_pos.push_back(get<double>(f));
        s.rec_source.push_back(get<int32_t>(f));
        s.rec_start.push_back(get<double>(f));
        s.rec_target.push_back(get<int32_t>(f));
    }
    int64_t m = get<int64_t>(f);
    for (int64_t i = 0; i < m; i++) {
        Read_row r;
        r.pos = get<double>(f);
        r.lower = get<int32_t>(f);
        r.upper = get<int32_t>(f);
        r.state = get<int8_t>(f);
        r.informed = get<int8_t>(f);
        r.time = get<double>(f);
        s.rows.push_back(r);
    }
    f.seekg(get<int64_t>(f)*2*sizeof(double), ios::cur);
    int64_t c = get<int64_t>(f);
    for (int64_t i = 0; i < c; i++) {
        Cell_row r;
        r.pos = get<double>(f);
        for (int k = 0; k < 2; k++) {
            r.leaf[k] = get<int32_t>(f);
            r.state[k] = get<int8_t>(f);
        }
        s.cells.push_back(r);
    }
    int64_t v = get<int64_t>(f);
    for (int64_t i = 0; i < v; i++) {
        s.model_values.push_back(get<double>(f));
    }
    int64_t q = get<int64_t>(f);
    for (int64_t i = 0; i < q; i++) {
        double x = get<double>(f);
        s.rates[x] = get<double>(f);
    }
    if (!f) {
        cerr << "Error: " << filename << " is not a complete sample file. " << endl;
        exit(1);
    }
    return s;
}

void ARG::read_sample(string filename) {
    Sample_file s = read_sample_file(filename);
    read_rows = s.rows;
    read_model_values = s.model_values;
    site_rate = s.rates;
    read_nodes(s.times);
    int f = (int) s.parents.size(), top = (int) s.times.size();
    vector<int> par(top + 1, -2), kid0(top + 1, -1), kid1(top + 1, -1);
    vector<double> left(top + 1, 0), rows, recombs;
    auto end = [&](int c, double x) {
        rows.insert(rows.end(), {left[c], x, par[c] == top ? -1.0 : (double) par[c], (double) c});
    };
    auto link = [&](int c, int p, double x) {
        par[c] = p;
        (kid0[p] < 0 ? kid0[p] : kid1[p]) = c;
        left[c] = x;
    };
    auto unlink = [&](int c) {
        (kid0[par[c]] == c ? kid0[par[c]] : kid1[par[c]]) = -1;
    };
    for (int c = 0; c < f; c++) {
        link(c, s.parents[c] < 0 ? top : s.parents[c], 0);
    }
    for (int j = 0; j < (int) s.rec_pos.size(); j++) {
        double x = s.rec_pos[j];
        int src = s.rec_source[j], g = s.rec_target[j], k = f + j;
        int d = par[src], sib = kid0[d] == src ? kid1[d] : kid0[d], pd = par[d];
        end(src, x);
        end(sib, x);
        end(d, x);
        unlink(d);
        if (g == sib) {
            link(sib, k, x);
            link(src, k, x);
            link(k, pd, x);
        } else {
            int u = par[g];
            end(g, x);
            unlink(g);
            link(sib, pd, x);
            link(src, k, x);
            link(g, k, x);
            link(k, u, x);
        }
        par[d] = -2;
        recombs.insert(recombs.end(), {x, (double) src, (double) d, s.rec_start[j]});
    }
    for (int c = 0; c < top; c++) {
        if (par[c] != -2) {
            end(c, sequence_length);
        }
    }
    read_branches(rows);
    read_recombs(recombs);
}

vector<Cell_row> ARG::cell_rows() {
    vector<Cell_row> rows;
    for (auto &g : genotype_likelihoods) {
        Cell_row r = {g.pos, {-1, -1}, {0, 0}};
        for (int h = 0; h < 2; h++) {
            r.leaf[h] = g.leaves[h]->index;
            r.state[h] = cell_allele(g, g.leaves[h], g.pos);
        }
        rows.push_back(r);
    }
    return rows;
}

void ARG::read_cells(string filename) {
    vector<Cell_row> cells = read_sample_file(filename).cells;
    for (size_t i = 0; i < cells.size(); i++) {
        const Cell_row &r = cells[i];
        for (int h = 0; h < 2; h++) {
            node_list[r.leaf[h]]->write_state(r.pos, cell_code(genotype_likelihoods[i], r.state[h]));
        }
    }
}

void ARG::compute_assayed() {
    int n = (int) coordinates.size() - 1;
    assayed.resize(n);
    for (int i = 0; i < n; i++) {
        assayed[i] = coordinates[i+1] - coordinates[i];
    }
    for (double x : unassayed_sites) {
        if (x >= 0 and x < sequence_length) {
            assayed[get_index(x)] -= 1;
        }
    }
    for (auto &m : masked) {
        double lo = max(0.0, m.first);
        double hi = min(sequence_length, m.second);
        for (int i = get_index(lo); lo < hi and i < n and coordinates[i] < hi; i++) {
            assayed[i] -= min(hi, coordinates[i+1]) - max(lo, coordinates[i]);
        }
    }
}

void ARG::clear_remove_info() {
    removed_branches.clear();
    joining_branches.clear();
    cut_node = nullptr;
    left_branch = Branch();
    right_branch = Branch();
}

void ARG::index_genotype_likelihoods() {
    leaf_entries.clear();
    for (int i = 0; i < (int) genotype_likelihoods.size(); i++) {
        for (Node *leaf : genotype_likelihoods[i].leaves) {
            if (leaf != nullptr) {
                leaf_entries[leaf].push_back(i);
            }
        }
    }
}

static double searched_width(Node *n, double w, double x0, double x1) {
    vector<double> &ms = n->missing_sites;
    auto lo = lower_bound(ms.begin(), ms.end(), x0);
    auto hi = lower_bound(lo, ms.end(), x1);
    w -= (double) (hi - lo);
    vector<pair<double, double>> &v = n->masked_intervals;
    auto it = upper_bound(v.begin(), v.end(), make_pair(x0, numeric_limits<double>::infinity()));
    if (it != v.begin()) {
        --it;
    }
    for (; it != v.end() and it->first < x1; ++it) {
        w -= max(0.0, min(it->second, x1) - max(it->first, x0));
    }
    return w;
}

vector<pair<double, int>>::iterator ARG::site_at(double x) {
    if (site_list.size() != mutation_sites.size()) {
        site_list.clear();
        for (double m : mutation_sites) {
            site_list.push_back({m, Node::site_index(m)});
        }
    }
    return lower_bound(site_list.begin(), site_list.end(), x, [](const pair<double, int> &e, double p) { return e.first < p; });
}

void ARG::index_missing(const vector<Node *> &leaves) {
    set<double> sites = mutation_sites;
    for (Node *n : leaves) {
        for (auto &x : n->mutation_sites) {
            sites.insert(x.first);
        }
    }
    Node::table_sites.assign(sites.begin(), sites.end());
    for (Node *n : leaves) {
        if (!n->has_missing()) {
            continue;
        }
        n->build_missing_table();
        vector<int> bins;
        for (double x : n->missing_sites) {
            bins.push_back(get_index(x));
        }
        for (auto &v : n->masked_intervals) {
            for (int i = get_index(max(0.0, v.first)); i < bin_num and coordinates[i] < v.second; i++) {
                bins.push_back(i);
            }
        }
        sort(bins.begin(), bins.end());
        bins.erase(unique(bins.begin(), bins.end()), bins.end());
        for (int i : bins) {
            n->width_table.push_back({i, searched_width(n, assayed[i], coordinates[i], coordinates[i + 1])});
        }
    }
}

pair<const int *, const int *> ARG::entries_in(Node *leaf, double x, double y) const {
    auto it = leaf_entries.find(leaf);
    if (it == leaf_entries.end()) {
        return {nullptr, nullptr};
    }
    const vector<int> &v = it->second;
    auto pos_less = [&](int i, double p) { return genotype_likelihoods[i].pos < p; };
    auto lo = lower_bound(v.begin(), v.end(), x, pos_less);
    auto hi = lower_bound(lo, v.end(), y, pos_less);
    return {v.data() + (lo - v.begin()), v.data() + (hi - v.begin())};
}

int Tree_order::index_of(const Flat_tree &flat, Node *n) const {
    int k = (int) (lower_bound(times.begin(), times.end(), n->time) - times.begin());
    while (flat.parents[k].first != n) {
        k++;
    }
    return k;
}

void Tree_order::assign(const Flat_tree &flat, Node *root_node) {
    int nb = (int) flat.parents.size();
    times.resize(nb);
    for (int k = 0; k < nb; k++) {
        times[k] = flat.parents[k].first->time;
        flat.parents[k].first->flat_index = k;
    }
    up.assign(nb, -1);
    children.resize(nb);
    for (vector<int> &v : children) {
        v.clear();
    }
    top = -1;
    leaf.clear();
    for (int k = 0; k < nb; k++) {
        Node *l = flat.parents[k].first;
        if (l->is_sample) {
            if (l->index >= (int) leaf.size()) {
                leaf.resize(l->index + 1, -1);
            }
            leaf[l->index] = k;
        }
        if (flat.parents[k].second == root_node) {
            top = k;
        } else if (flat.parents[k].second->flat_index >= 0) {
            up[k] = flat.parents[k].second->flat_index;
            children[up[k]].push_back(k);
        }
    }
}

void ARG::site_missing(const Flat_tree &flat, double pos, vector<char> &missing) {
    int nb = (int) flat.parents.size();
    missing.assign(nb, 0);
    int site = any_missing ? Node::site_index(pos) : -1;
    for (int k = 0; k < nb; k++) {
        Node *l = flat.parents[k].first;
        missing[k] = l->is_sample and any_missing and l->has_missing() and l->missing_at(site, pos);
    }
}

void ARG::root_prior(double *prior) const {
    if (model.branch_product) {
        prior[0] = ancestral_prob;
        prior[1] = 1 - ancestral_prob;
        return;
    }
    for (int s = 0; s < model.states; s++) {
        prior[s] = model.pi[s];
    }
}

Msg ARG::leaf_message(int code) const {
    Msg m = {};
    if (model.branch_product) {
        m[0] = code == 0 ? 1.0 : 0.0;
        m[1] = code == 1 ? 1.0 : 0.0;
        return m;
    }
    for (int s = 0; s < model.states; s++) {
        m[s] = (code >> s) & 1 ? 1.0 : 0.0;
    }
    return m;
}

void ARG::base_counts(double s, double t, array<double, max_states> &n) const {
    long long lo = (long long) max(0.0, ceil(s)), hi = (long long) min((double) column_base.size(), ceil(t));
    for (long long x = lo; x < hi; x++) {
        if (column_base[x] >= 0) {
            n[column_base[x]] += 1;
        }
    }
}

const double *edge_transitions(const Site_model &model, const Flat_tree &flat, double unit, const Peel &p) {
    for (const Edge_transitions &e : p.trans) {
        if (e.stamp == flat.stamp and e.model == model.stamp and e.unit == unit) {
            return e.P.data();
        }
    }
    int K = (int) model.rates.size(), slot;
    if ((int) p.trans.size() < K) {
        p.trans.emplace_back();
        slot = (int) p.trans.size() - 1;
    } else {
        slot = p.trans_next;
        p.trans_next = (p.trans_next + 1) % K;
    }
    Edge_transitions &e = p.trans[slot];
    e.stamp = flat.stamp;
    e.model = model.stamp;
    e.unit = unit;
    int SS = model.states*model.states;
    e.P.resize(SS*flat.lengths.size());
    for (size_t k = 0; k < flat.lengths.size(); k++) {
        model.transition(unit*flat.lengths[k], &e.P[SS*k]);
    }
    return e.P.data();
}

static inline const double *edge_matrix(const Site_model &model, const double *P, double x, int k, double *T) {
    if (P != nullptr) {
        return P + model.states*model.states*k;
    }
    model.transition(x, T);
    return T;
}

void ARG::peel_site(const Flat_tree &flat, const Tree_order &t, double unit, double pos, Peel &p, int base, const vector<char> *forced_missing, Node *partner, int partner_state, Node *leaf, const Msg &tip) {
    int nb = (int) flat.parents.size(), S = model.states;
    if (forced_missing != nullptr) {
        p.missing.assign(nb, 0);
        for (int k = 0; k < nb; k++) {
            Node *l = flat.parents[k].first;
            p.missing[k] = l->is_sample and (*forced_missing)[l->index];
        }
    } else {
        site_missing(flat, pos, p.missing);
    }
    p.msg.assign(nb, ones);
    p.empty.assign(nb, ones);
    fill(p.count, p.count + max_states, 0);
    bool product = model.branch_product;
    double T[max_states*max_states];
    const double *P = product ? nullptr : edge_transitions(model, flat, unit, p);
    for (int k = 0; k < nb; k++) {
        Node *l = flat.parents[k].first;
        if (l == leaf and !p.missing[k]) {
            p.msg[k] = tip;
            p.empty[k] = tip;
        } else if (l->is_sample and !p.missing[k]) {
            int code = base >= 0 ? (product ? base : 1 << base) : l == partner ? partner_state : (int) l->get_state(pos);
            p.msg[k] = leaf_message(code);
            p.empty[k] = p.msg[k];
            int h = product ? code : ((code & (code - 1)) == 0 ? __builtin_ctz(code) : -1);
            if (h >= 0) {
                p.count[h] += 1;
            }
        }
        if (t.up[k] >= 0) {
            push_up(edge_matrix(model, P,unit*flat.lengths[k], k, T), S, product, p.msg[k], p.msg[t.up[k]]);
            for (int s = 0; s < S; s++) {
                p.empty[t.up[k]][s] *= p.empty[k][s];
            }
        }
    }
}

double ARG::root_value(const Msg &top, bool seen0, bool seen1) const {
    double prior[max_states] = {};
    root_prior(prior);
    bool seen[2] = {seen0, seen1};
    double v = 0;
    for (int s = 0; s < model.states; s++) {
        double missing_term = model.branch_product and !seen[1 - s] ? 1 - penalty : 0.0;
        v += prior[s]*(top[s] - missing_term);
    }
    return v/penalty;
}

double ARG::site_value(const Flat_tree &flat, const Tree_order &t, double unit, double pos, Peel &p) {
    int K = (int) model.rates.size();
    if (K == 1) {
        peel_site(flat, t, unit, pos, p);
        return root_value(p.msg[t.top], p.count[0] > 0, p.count[1] > 0);
    }
    double v = 0;
    for (int k = 0; k < K; k++) {
        peel_site(flat, t, unit*model.rates[k], pos, p);
        v += root_value(p.msg[t.top], p.count[0] > 0, p.count[1] > 0);
    }
    return v/K;
}

void ARG::emission_site(const Flat_tree &flat, const Tree_order &t, double unit, double pos, Node *query, Peel &p, Site_messages &s, int base, const vector<char> *forced_missing, Node *partner, int partner_state, Node *leaf, const Msg &tip) {
    int K = (int) model.rates.size();
    emission_single(flat, t, unit*model.rates[0], pos, query, p, s, base, forced_missing, partner, partner_state, leaf, tip);
    s.parts.resize(K - 1);
    for (int k = 1; k < K; k++) {
        emission_single(flat, t, unit*model.rates[k], pos, query, p, s.parts[k - 1], base, forced_missing, partner, partner_state, leaf, tip);
    }
}

void ARG::emission_single(const Flat_tree &flat, const Tree_order &t, double unit, double pos, Node *query, Peel &p, Site_messages &s, int base, const vector<char> *forced_missing, Node *partner, int partner_state, Node *leaf, const Msg &tip) {
    int nb = (int) flat.parents.size(), S = model.states;
    s.parts.clear();
    peel_site(flat, t, unit, pos, p, base, forced_missing, partner, partner_state, leaf, tip);
    Msg prior = {};
    root_prior(prior.data());
    double T[max_states*max_states];
    bool product = model.branch_product;
    const double *P = product ? nullptr : edge_transitions(model, flat, unit, p);
    s.unit = unit;
    s.top = t.top;
    s.above.resize(nb);
    s.above[t.top] = prior;
    p.outside.resize(nb);
    p.outside[t.top] = s.above[t.top];
    p.in_main.assign(nb, 0);
    p.in_main[t.top] = 1;
    for (int v = nb - 1; v >= 0; v--) {
        if (v != t.top) {
            if (t.up[v] < 0 or !p.in_main[t.up[v]]) {
                continue;
            }
            p.in_main[v] = 1;
            transmit_up(edge_matrix(model, P,unit*flat.lengths[v], v, T), S, product, s.above[v], p.outside[v]);
        }
        for (int c : t.children[v]) {
            Msg a = p.outside[v];
            for (int d : t.children[v]) {
                if (d != c) {
                    push_up(edge_matrix(model, P,unit*flat.lengths[d], d, T), S, product, p.msg[d], a);
                }
            }
            s.above[c] = a;
        }
    }
    Msg nu_empty;
    if (query->is_sample) {
        bool missing;
        int code;
        if (forced_missing != nullptr) {
            missing = (*forced_missing)[query->index];
            code = model.branch_product ? base : 1 << base;
        } else {
            missing = any_missing and query->has_missing() and query->missing_at(Node::site_index(pos), pos);
            code = (int) query->get_state(pos);
        }
        s.nu = missing ? ones : leaf_message(code);
        nu_empty = s.nu;
    } else {
        s.nu = p.msg[query->flat_index];
        nu_empty = p.empty[query->flat_index];
    }
    double e = 0, z = 0, nu_sum = 0;
    for (int q = 0; q < S; q++) {
        e += prior[q]*p.empty[t.top][q]*nu_empty[q];
        z += prior[q]*p.msg[t.top][q];
        nu_sum += s.nu[q];
    }
    s.empty_term = (1 - penalty)*e;
    s.scale = z*nu_sum;
    s.z = z;
    s.in.swap(p.msg);
}

void ARG::cell_sum_site(const Flat_tree &flat, const Tree_order &t, double unit, const Genotype_likelihood &g, Node *leaf, Node *query, Peel &p, Site_messages &s) {
    int j = g.leaves[0] == leaf ? 0 : 1;
    Node *partner = g.leaves[1 - j];
    int S = model.states;
    Msg prior = {};
    root_prior(prior.data());
    double scale = 0;
    int A = g.alleles, sets = A;
    s.alt.resize(sets - 1);
    auto cell_tip = [&](int h) {
        Msg tip = {};
        for (int q = 0; q < A; q++) {
            tip[count_index(cell_code(g, q))] = g.L[j == 0 ? q + A*h : h + A*q];
        }
        return tip;
    };
    for (int h = 0; h < sets; h++) {
        Site_messages &x = h == 0 ? s : s.alt[h - 1];
        emission_site(flat, t, unit, g.pos, query, p, x, -1, nullptr, partner, cell_code(g, h), leaf, cell_tip(h));
        int k = query->flat_index;
        x.nu = x.in[k];
        Msg nu_empty = p.empty[k];
        if (sets > 1 and !p.in_main[leaf->flat_index] and !p.in_main[partner->flat_index]) {
            for (int other = 1; other < sets; other++) {
                peel_site(flat, t, unit, g.pos, p, -1, nullptr, partner, cell_code(g, other), leaf, cell_tip(other));
                for (int q = 0; q < S; q++) {
                    x.nu[q] += p.msg[k][q];
                    nu_empty[q] += p.empty[k][q];
                }
            }
            sets = 1;
            s.alt.clear();
        }
        double e = 0, z = 0, nu_sum = 0;
        for (int q = 0; q < S; q++) {
            e += prior[q]*p.empty[t.top][q]*nu_empty[q];
            z += prior[q]*x.in[t.top][q];
            nu_sum += x.nu[q];
        }
        x.empty_term = (1 - penalty)*e;
        scale += z*nu_sum;
    }
    s.scale = scale;
}

static int rank_of(const Flat_tree &flat, Node *n) {
    auto key_less = [](const pair<Node *, Node *> &e, Node *m) { return compare_node()(e.first, m); };
    return (int) (lower_bound(flat.parents.begin(), flat.parents.end(), n, key_less) - flat.parents.begin());
}

void ARG::sparse_site(const Flat_tree &flat, const Tree_order &t, double unit, double pos, Node *query, Node *removed, Node *joined, double cut, Peel &p, Site_messages &s, const vector<Msg> *full, const double *empty) {
    int K = (int) model.rates.size();
    sparse_single(flat, t, unit*model.rates[0], pos, query, removed, joined, cut, p, s, full[0], empty[0]);
    s.parts.resize(K - 1);
    for (int k = 1; k < K; k++) {
        sparse_single(flat, t, unit*model.rates[k], pos, query, removed, joined, cut, p, s.parts[k - 1], full[k], empty[k]);
    }
}

void ARG::sparse_single(const Flat_tree &flat, const Tree_order &t, double unit, double pos, Node *query, Node *removed, Node *joined, double cut, Peel &p, Site_messages &s, const vector<Msg> &full, double empty) {
    int nb = (int) flat.parents.size(), S = model.states, r = rank_of(flat, removed);
    s.parts.clear();
    Msg prior = {};
    root_prior(prior.data());
    double T[max_states*max_states];
    bool product = model.branch_product;
    const double *P = product ? nullptr : edge_transitions(model, flat, unit, p);
    s.in.resize(nb);
    copy(full.begin(), full.begin() + r, s.in.begin());
    copy(full.begin() + r + 1, full.end(), s.in.begin() + r);
    for (int k = joined == root.get() ? -1 : joined->flat_index; k >= 0; k = t.up[k]) {
        Msg v = ones;
        for (int c : t.children[k]) {
            push_up(edge_matrix(model, P, unit*flat.lengths[c], c, T), S, product, s.in[c], v);
        }
        s.in[k] = v;
    }
    s.unit = unit;
    s.top = t.top;
    s.above.resize(nb);
    s.above[t.top] = prior;
    p.outside.resize(nb);
    p.outside[t.top] = prior;
    for (int v = nb - 1; v >= 0 and t.times[v] > cut; v--) {
        if (v != t.top) {
            transmit_up(edge_matrix(model, P, unit*flat.lengths[v], v, T), S, product, s.above[v], p.outside[v]);
        }
        for (int c : t.children[v]) {
            Msg a = p.outside[v];
            for (int d : t.children[v]) {
                if (d != c) {
                    push_up(edge_matrix(model, P, unit*flat.lengths[d], d, T), S, product, s.in[d], a);
                }
            }
            s.above[c] = a;
        }
    }
    if (query->is_sample) {
        bool missing = any_missing and query->has_missing() and query->missing_at(Node::site_index(pos), pos);
        s.nu = missing ? ones : leaf_message((int) query->get_state(pos));
    } else {
        s.nu = s.in[query->flat_index];
    }
    double z = 0, nu_sum = 0;
    for (int q = 0; q < S; q++) {
        z += prior[q]*s.in[t.top][q];
        nu_sum += s.nu[q];
    }
    s.empty_term = empty;
    s.scale = z*nu_sum;
    s.z = z;
}

void ARG::graft_single(const Flat_tree &flat, const Tree_order &t, double unit, const vector<Msg> &in, const Branch &added, const Branch &joined, vector<Msg> &out) const {
    int nb = (int) flat.parents.size(), S = model.states;
    Node *n = added.upper_node;
    int r = rank_of(flat, n);
    bool product = model.branch_product;
    double T[max_states*max_states];
    out.resize(nb + 1);
    copy(in.begin(), in.begin() + r, out.begin());
    copy(in.begin() + r, in.end(), out.begin() + r + 1);
    Msg v = ones;
    for (Node *c : {added.lower_node, joined.lower_node}) {
        model.transition(unit*(n->time - c->time), T);
        push_up(T, S, product, in[c->flat_index], v);
    }
    out[r] = v;
    int from = joined.lower_node->flat_index;
    for (int k = joined.upper_node == root.get() ? -1 : joined.upper_node->flat_index; k >= 0; k = t.up[k]) {
        Msg u = ones;
        for (int c : t.children[k]) {
            if (c == from) {
                model.transition(unit*(flat.parents[k].first->time - n->time), T);
                push_up(T, S, product, out[r], u);
            } else {
                model.transition(unit*flat.lengths[c], T);
                push_up(T, S, product, out[c + (c >= r)], u);
            }
        }
        out[k + 1] = u;
        from = -1;
    }
}

static void path_peel(const Site_model &model, const Flat_tree &flat, const Tree_order &t, double unit, Peel &p, vector<Msg> &out) {
    int S = model.states;
    bool product = model.branch_product;
    double T[max_states*max_states];
    const double *P = product ? nullptr : edge_transitions(model, flat, unit, p);
    for (int q : p.path) {
        Msg m = ones;
        for (int k : t.children[q]) {
            const Msg &s = p.in_path[k] ? out[k] : p.msg[k];
            push_up(edge_matrix(model, P,unit*flat.lengths[k], k, T), S, product, s, m);
        }
        out[q] = m;
    }
}

void ARG::entry_weights(const Flat_tree &flat, const Tree_order &t, double unit, double pos, const Genotype_likelihood &g, Peel &p, double *w) {
    int nc = cell_count(g);
    p.leaf[0] = t.index_of(flat, g.leaves[0]);
    p.leaf[1] = t.index_of(flat, g.leaves[1]);
    p.in_path.assign(flat.parents.size(), 0);
    p.path.clear();
    int other[max_states];
    copy(p.count, p.count + max_states, other);
    for (int j = 0; j < 2; j++) {
        int k = p.leaf[j];
        if (!p.missing[k]) {
            other[count_index((int) g.leaves[j]->get_state(pos))] -= 1;
        }
        size_t below = p.path.size();
        p.in_path[k] = 1;
        for (k = t.up[k]; k >= 0 and !p.in_path[k]; k = t.up[k]) {
            p.in_path[k] = 1;
            p.path.push_back(k);
        }
        rotate(p.path.begin(), p.path.begin() + below, p.path.end());
    }
    p.alt.resize(flat.parents.size());
    for (int c = 0; c < nc; c++) {
        if (g.L[c] == 0) {
            w[c] = 0;
            continue;
        }
        bool seen[max_states];
        for (int b = 0; b < max_states; b++) {
            seen[b] = other[b] > 0;
        }
        for (int j = 0; j < 2; j++) {
            int code = cell_code(g, cell_allele_of(g, c, j));
            p.alt[p.leaf[j]] = p.missing[p.leaf[j]] ? p.msg[p.leaf[j]] : leaf_message(code);
            seen[count_index(code)] = seen[count_index(code)] or !p.missing[p.leaf[j]];
        }
        path_peel(model, flat, t, unit, p, p.alt);
        const Msg &top = p.in_path[t.top] ? p.alt[t.top] : p.msg[t.top];
        w[c] = g.L[c]*root_value(top, seen[0], seen[1]);
    }
}

void ARG::set_entry(const Flat_tree &flat, const Tree_order &t, double unit, double pos, const Genotype_likelihood &g, int c, Peel &p) {
    for (int j = 0; j < 2; j++) {
        int code = cell_code(g, cell_allele_of(g, c, j));
        int k = p.leaf[j];
        if (!p.missing[k]) {
            p.count[count_index((int) g.leaves[j]->get_state(pos))] -= 1;
            p.count[count_index(code)] += 1;
            p.msg[k] = leaf_message(code);
        }
        g.leaves[j]->write_state(pos, code);
    }
    path_peel(model, flat, t, unit, p, p.msg);
}

double ARG::collapsed_site_value(const Flat_tree &flat, const Tree_order &t, double unit, double pos, const Genotype_likelihood &g, Peel &p) {
    int nc = cell_count(g);
    peel_site(flat, t, unit, pos, p);
    double w[16];
    entry_weights(flat, t, unit, pos, g, p, w);
    double total = 0;
    for (int c = 0; c < nc; c++) {
        if (g.L[c] > 0) {
            total += w[c];
        }
    }
    return total;
}

void ARG::resample_genotypes() {
    Flat_tree flat;
    Tree_order t;
    Peel p;
    auto r_it = recombinations.begin();
    bool stale = true;
    size_t e = 0;
    while (e < genotype_likelihoods.size()) {
        double pos = genotype_likelihoods[e].pos;
        size_t f = e;
        while (f < genotype_likelihoods.size() and genotype_likelihoods[f].pos == pos) {
            f++;
        }
        while (r_it != recombinations.end() and r_it->first <= pos) {
            flat.forward_update(r_it->second);
            r_it++;
            stale = true;
        }
        if (stale) {
            t.assign(flat, root.get());
            stale = false;
        }
        resample_site(flat, t, get_index(pos), pos, e, f, nullptr, p);
        e = f;
    }
}

void ARG::resample_entries(Node *leaf, double x, double y) {
    auto [lo, hi] = entries_in(leaf, x, y);
    if (lo == hi) {
        return;
    }
    Flat_tree flat;
    flat.assign(get_tree_at(x));
    auto r_it = recombinations.upper_bound(x);
    Tree_order t;
    Peel p;
    bool stale = true;
    for (; lo != hi; ++lo) {
        double pos = genotype_likelihoods[*lo].pos;
        while (r_it != recombinations.end() and r_it->first <= pos) {
            flat.forward_update(r_it->second);
            r_it++;
            stale = true;
        }
        if (stale) {
            t.assign(flat, root.get());
            stale = false;
        }
        size_t e = *lo, f = *lo + 1;
        while (e > 0 and genotype_likelihoods[e - 1].pos == pos) {
            e--;
        }
        while (f < genotype_likelihoods.size() and genotype_likelihoods[f].pos == pos) {
            f++;
        }
        resample_site(flat, t, get_index(pos), pos, e, f, leaf, p);
    }
}

void ARG::set_lengths(Flat_tree &flat, const function<double(Node *)> *time_of) {
    if (time_of == nullptr) {
        return;
    }
    for (int k = 0; k < (int) flat.parents.size(); k++) {
        flat.lengths[k] = (*time_of)(flat.parents[k].second) - (*time_of)(flat.parents[k].first);
    }
    flat.touch();
}

void ARG::draw_mutations(const function<double(Node *)> *time_of, map<double, vector<Mutation_row>> &out, bool chain_state) {
    out.clear();
    if (chain_state) {
        exception_sites.assign(bin_num, {});
        exception_journaled.assign(bin_num, 0);
    }
    stored_counts.clear();
    stored_time = time_of;
    counts_stored = !chain_state;
    Flat_tree flat;
    Tree_order t;
    Peel p;
    vector<int> state, data;
    vector<Msg> above;
    vector<double> differs;
    vector<char> informed_msg, informed_tip;
    vector<pair<double, int>> path;
    auto time_at = [&](Node *n) { return time_of == nullptr ? n->time : (*time_of)(n); };
    auto r_it = recombinations.begin();
    bool stale = true;
    int bin = 0;
    for (auto it = mutation_sites.lower_bound(0); it != mutation_sites.end() and *it < sequence_length; ++it) {
        double pos = *it;
        while (r_it != recombinations.end() and r_it->first <= pos) {
            flat.forward_update(r_it->second);
            r_it++;
            stale = true;
        }
        if (stale) {
            set_lengths(flat, time_of);
            t.assign(flat, root.get());
            stale = false;
        }
        while (coordinates[bin + 1] <= pos) {
            bin++;
        }
        double unit = penalty*thetas[bin]/(coordinates[bin + 1] - coordinates[bin]);
        int category = 0;
        if (chain_state) {
            peel_site(flat, t, unit, pos, p);
            draw_states(flat, t, unit, p, state);
            column_below(flat, t, pos, nullptr, data);
        } else if (model.rates.size() == 1) {
            peel_site(flat, t, unit, pos, p);
            draw_states(flat, t, unit, p, state);
            outside_messages(flat, t, unit, p, above);
            site_counts(flat, t, unit, p, above, differs, informed_msg, informed_tip);
        } else {
            mixture_counts(flat, t, unit, pos, p, above, differs, informed_msg, informed_tip);
            draw_site_states(flat, t, unit, pos, p, state, category);
        }
        if (!chain_state) {
            stored_counts[pos] = {differs, informed_tip};
        }
        double u = unit*model.rates[category];
        int S = model.states;
        const double *P = model.branch_product ? nullptr : edge_transitions(model, flat, u, p);
        vector<Mutation_row> &rows = out[pos];
        for (int k = 0; k < (int) flat.parents.size(); k++) {
            if (chain_state ? data[k] == 0 : p.missing[k]) {
                continue;
            }
            Node *lower = flat.parents[k].first, *upper = flat.parents[k].second;
            if (chain_state and !lower->is_sample) {
                lower->set_site(pos, 1 << state[k]);
            }
            if (k == t.top) {
                if (!model.branch_product) {
                    rows.push_back({Branch(lower, upper), state[k], 1, time_at(lower)});
                }
                continue;
            }
            model.sample_path(state[t.up[k]], state[k], u*flat.lengths[k], P == nullptr ? 0.0 : P[S*S*k + S*state[t.up[k]] + state[k]], path);
            double top_time = time_at(upper);
            for (auto &[tau, s] : path) {
                rows.push_back({Branch(lower, upper), s, chain_state ? (char) 0 : informed_tip[k], top_time - tau/u});
            }
        }
        if (chain_state and rows.empty()) {
            out.erase(pos);
        }
    }
    if (model.branch_product) {
        return;
    }
    Flat_tree flat2;
    Tree_order t2;
    Peel p2;
    vector<char> forced(forced_size(), 0);
    vector<int> below;
    auto r2 = recombinations.begin();
    bool stale2 = true;
    int K = (int) model.rates.size(), S = model.states;
    bool unknown = unknown_base();
    for (int b2 = 0; b2 < bin_num and coordinates[b2] < sequence_length; b2++) {
        double x0 = coordinates[b2], x1 = coordinates[b2 + 1];
        while (r2 != recombinations.end() and r2->first <= x0) {
            flat2.forward_update(r2->second);
            r2++;
            stale2 = true;
        }
        if (stale2) {
            set_lengths(flat2, time_of);
            t2.assign(flat2, root.get());
            stale2 = false;
        }
        const Bin_gaps &g = gaps_of(b2);
        double unit = penalty*thetas[b2]/(x1 - x0);
        int nb = (int) flat2.parents.size();
        auto mut_it = mutation_sites.lower_bound(x0);
        auto una_it = lower_bound(unassayed_sites.begin(), unassayed_sites.end(), x0);
        auto draw_segment = [&](double s, double t) {
            below.assign(nb, 0);
            for (int k = 0; k < nb; k++) {
                Node *l = flat2.parents[k].first;
                if (l->is_sample and !forced[l->index]) {
                    below[k] += 1;
                }
                if (t2.up[k] >= 0) {
                    below[t2.up[k]] += below[k];
                }
            }
            int total = below[t2.top];
            array<double, max_states> weight = {};
            double weight_total = 0;
            bool have_weight = false;
            vector<vector<Peel>> seg_peel(S, vector<Peel>(K));
            vector<vector<double>> seg_z(S, vector<double>(K));
            vector<char> seg_have(S, 0);
            for (double x = ceil(s); x < t; x += 1) {
                while (mut_it != mutation_sites.end() and *mut_it < x) {
                    ++mut_it;
                }
                if (mut_it != mutation_sites.end() and *mut_it == x) {
                    continue;
                }
                while (una_it != unassayed_sites.end() and *una_it < x) {
                    ++una_it;
                }
                if (una_it != unassayed_sites.end() and *una_it == x) {
                    continue;
                }
                auto m = upper_bound(masked.begin(), masked.end(), make_pair(x, numeric_limits<double>::infinity()));
                if (m != masked.begin() and prev(m)->second > x) {
                    continue;
                }
                int base;
                if (unknown) {
                    if (!have_weight) {
                        for (int b = 0; b < S; b++) {
                            double v = 0;
                            for (int k = 0; k < K; k++) {
                                peel_site(flat2, t2, unit*model.rates[k], 0.0, p2, b, &forced);
                                v += root_value(p2.msg[t2.top], p2.count[0] > 0, p2.count[1] > 0);
                            }
                            weight[b] = v;
                            weight_total += v;
                        }
                        have_weight = true;
                    }
                    double w = uniform_random()*weight_total;
                    base = 0;
                    while (base < S - 1 and w >= weight[base]) {
                        w -= weight[base];
                        base++;
                    }
                } else {
                    base = column_base.empty() ? 0 : column_base[(size_t) x];
                    if (base < 0) {
                        continue;
                    }
                }
                if (!seg_have[base]) {
                    for (int k = 0; k < K; k++) {
                        Peel &q = seg_peel[base][k];
                        peel_site(flat2, t2, unit*model.rates[k], 0.0, q, base, &forced);
                        seg_z[base][k] = root_value(q.msg[t2.top], q.count[0] > 0, q.count[1] > 0);
                    }
                    seg_have[base] = 1;
                }
                double z_total = 0;
                for (int k = 0; k < K; k++) {
                    z_total += seg_z[base][k];
                }
                double draw = uniform_random()*z_total;
                int category = 0;
                while (category < K - 1 and draw >= seg_z[base][category]) {
                    draw -= seg_z[base][category];
                    category++;
                }
                Peel &pk = seg_peel[base][category];
                draw_states(flat2, t2, unit*model.rates[category], pk, state);
                double u = unit*model.rates[category];
                const double *P = edge_transitions(model, flat2, u, pk);
                vector<Mutation_row> *rows = nullptr;
                for (int k = 0; k < nb; k++) {
                    if (k == t2.top or (chain_state ? below[k] == 0 : pk.missing[k])) {
                        continue;
                    }
                    model.sample_path(state[t2.up[k]], state[k], u*flat2.lengths[k], P[S*S*k + S*state[t2.up[k]] + state[k]], path);
                    if (path.empty()) {
                        continue;
                    }
                    if (rows == nullptr) {
                        rows = &out[x];
                        Node *top_node = flat2.parents[t2.top].first;
                        rows->push_back({Branch(top_node, flat2.parents[t2.top].second), state[t2.top], 1, time_at(top_node)});
                    }
                    Node *lower = flat2.parents[k].first, *upper = flat2.parents[k].second;
                    double top_time = time_at(upper);
                    for (auto &[tau, st] : path) {
                        rows->push_back({Branch(lower, upper), st, chain_state ? (char) 0 : (char) (below[k] > 0 and below[k] < total), top_time - tau/u});
                    }
                }
                if (chain_state and rows != nullptr) {
                    for (int k = 0; k < nb; k++) {
                        Node *n = flat2.parents[k].first;
                        if (below[k] > 0 and !n->is_sample) {
                            n->set_site(x, 1 << state[k]);
                        }
                    }
                    exception_sites[b2].push_back({x, base});
                }
            }
        };
        fill(forced.begin(), forced.end(), 0);
        double prev_x = x0;
        for (size_t j = 0; j < g.sample.size(); j++) {
            if (g.at[j] > prev_x) {
                draw_segment(prev_x, g.at[j]);
                prev_x = g.at[j];
            }
            forced[g.sample[j]] = g.d[j] < 0;
        }
        if (x1 > prev_x) {
            draw_segment(prev_x, x1);
        }
    }
    if (chain_state and model.continuous_gamma()) {
        site_rate.clear();
        for (auto &x : out) {
            site_rate[x.first] = 1.0;
        }
    }
}

void ARG::outside_messages(const Flat_tree &flat, const Tree_order &t, double unit, const Peel &p, vector<Msg> &above) {
    int nb = (int) flat.parents.size(), S = model.states;
    bool product = model.branch_product;
    Msg prior = {};
    root_prior(prior.data());
    double T[max_states*max_states];
    const double *P = product ? nullptr : edge_transitions(model, flat, unit, p);
    above.assign(nb, Msg{});
    above[t.top] = prior;
    vector<Msg> outside(nb);
    outside[t.top] = above[t.top];
    for (int v = nb - 1; v >= 0; v--) {
        if (v != t.top) {
            transmit_up(edge_matrix(model, P,unit*flat.lengths[v], v, T), S, product, above[v], outside[v]);
        }
        for (int c : t.children[v]) {
            Msg a = outside[v];
            for (int d : t.children[v]) {
                if (d != c) {
                    push_up(edge_matrix(model, P,unit*flat.lengths[d], d, T), S, product, p.msg[d], a);
                }
            }
            above[c] = a;
        }
    }
}

void ARG::site_counts(const Flat_tree &flat, const Tree_order &t, double unit, const Peel &p, const vector<Msg> &above, vector<double> &differs, vector<char> &informed_msg, vector<char> &informed_tip) {
    int nb = (int) flat.parents.size(), S = model.states;
    double prior[max_states] = {};
    root_prior(prior);
    double Z = 0;
    for (int s = 0; s < S; s++) {
        Z += prior[s]*p.msg[t.top][s];
    }
    double factor = 1.0;
    if (model.branch_product) {
        int observed = p.count[0] + p.count[1];
        int same = observed == 0 ? -1 : p.count[1] == 0 ? 0 : p.count[0] == 0 ? 1 : -2;
        factor = same >= 0 ? Z/(Z - prior[same]*(1 - penalty)) : 1.0;
    }
    vector<int> below(nb, 0);
    for (int k = 0; k < nb; k++) {
        Node *l = flat.parents[k].first;
        if (l->is_sample and !p.missing[k]) {
            below[k] += 1;
        }
        if (t.up[k] >= 0) {
            below[t.up[k]] += below[k];
        }
    }
    int total = below[t.top];
    double flat_tol = 2*(S + 1)*nb*numeric_limits<double>::epsilon();
    auto flat_msg = [S, flat_tol](const Msg &m) {
        double lo = m[0], hi = m[0];
        for (int s = 1; s < S; s++) {
            lo = min(lo, m[s]);
            hi = max(hi, m[s]);
        }
        return hi - lo <= flat_tol*hi;
    };
    double T[max_states*max_states];
    differs.assign(nb, 0.0);
    informed_msg.assign(nb, 0);
    informed_tip.assign(nb, 0);
    for (int k = 0; k < nb; k++) {
        if (k == t.top) {
            continue;
        }
        model.count_matrix(unit*flat.lengths[k], T);
        double j = 0;
        for (int s = 0; s < S; s++) {
            for (int u = 0; u < S; u++) {
                j += above[k][s]*T[S*s + u]*p.msg[k][u];
            }
        }
        differs[k] = factor*j/Z;
        informed_msg[k] = !(flat_msg(p.msg[k]) or flat_msg(above[k]));
        informed_tip[k] = below[k] > 0 and below[k] < total;
    }
}

static void merge_sorted(vector<pair<double, double>> &v) {
    sort(v.begin(), v.end());
    vector<pair<double, double>> out;
    for (auto &iv : v) {
        if (!out.empty() and iv.first <= out.back().second) {
            out.back().second = max(out.back().second, iv.second);
        } else {
            out.push_back(iv);
        }
    }
    v.swap(out);
}

static vector<pair<double, double>> intersect_sorted(const vector<pair<double, double>> &a, const vector<pair<double, double>> &b) {
    vector<pair<double, double>> out;
    size_t i = 0, j = 0;
    while (i < a.size() and j < b.size()) {
        double lo = max(a[i].first, b[j].first), hi = min(a[i].second, b[j].second);
        if (lo < hi) {
            out.push_back({lo, hi});
        }
        if (a[i].second < b[j].second) {
            i++;
        } else {
            j++;
        }
    }
    return out;
}

void ARG::informed_edges(const function<void(Node *, Node *, double, double)> &add) {
    Flat_tree flat;
    Tree_order t;
    bool any_mask = any_missing or !masked.empty() or !unassayed_sites.empty();
    vector<pair<double, double>> global;
    for (auto &m : masked) {
        global.push_back(m);
    }
    for (double x : unassayed_sites) {
        global.push_back({x, x + 1});
    }
    merge_sorted(global);
    auto r_it = recombinations.begin();
    while (r_it != recombinations.end() and r_it->first < sequence_length) {
        flat.forward_update(r_it->second);
        double x0 = r_it->first;
        r_it++;
        double x1 = r_it == recombinations.end() ? sequence_length : min(sequence_length, r_it->first);
        t.assign(flat, root.get());
        int nb = (int) flat.parents.size();
        if (!any_mask) {
            for (int k = 0; k < nb; k++) {
                if (k != t.top) {
                    add(flat.parents[k].first, flat.parents[k].second, x0, x1);
                }
            }
            continue;
        }
        auto clip = [&](const vector<pair<double, double>> &v, vector<pair<double, double>> &out) {
            auto it = upper_bound(v.begin(), v.end(), make_pair(x0, numeric_limits<double>::infinity()));
            if (it != v.begin()) {
                --it;
            }
            for (; it != v.end() and it->first < x1; ++it) {
                double a = max(it->first, x0), b = min(it->second, x1);
                if (a < b) {
                    out.push_back({a, b});
                }
            }
        };
        vector<vector<pair<double, double>>> all_masked(nb), all_out(nb);
        for (int k = 0; k < nb; k++) {
            Node *l = flat.parents[k].first;
            if (l->is_sample) {
                vector<pair<double, double>> v;
                clip(global, v);
                clip(l->masked_intervals, v);
                auto lo = lower_bound(l->missing_sites.begin(), l->missing_sites.end(), x0);
                for (; lo != l->missing_sites.end() and *lo < x1; ++lo) {
                    v.push_back({*lo, min(x1, *lo + 1)});
                }
                merge_sorted(v);
                all_masked[k] = v;
            } else {
                bool first = true;
                for (int c : t.children[k]) {
                    all_masked[k] = first ? all_masked[c] : intersect_sorted(all_masked[k], all_masked[c]);
                    first = false;
                }
            }
        }
        all_out[t.top] = {{x0, x1}};
        for (int v = nb - 1; v >= 0; v--) {
            for (int c : t.children[v]) {
                vector<pair<double, double>> o = all_out[v];
                for (int d : t.children[v]) {
                    if (d != c) {
                        o = intersect_sorted(o, all_masked[d]);
                    }
                }
                all_out[c] = o;
            }
        }
        for (int k = 0; k < nb; k++) {
            if (k == t.top) {
                continue;
            }
            vector<pair<double, double>> u = all_masked[k];
            u.insert(u.end(), all_out[k].begin(), all_out[k].end());
            merge_sorted(u);
            double a = x0;
            for (auto &iv : u) {
                if (iv.first > a) {
                    add(flat.parents[k].first, flat.parents[k].second, a, iv.first);
                }
                a = max(a, iv.second);
            }
            if (a < x1) {
                add(flat.parents[k].first, flat.parents[k].second, a, x1);
            }
        }
    }
}

void ARG::mapping_counts(const function<double(Node *)> *time_of, vector<double> &expected, vector<double> &informed_bases) {
    vector<tuple<int, int, double, double>> rows = branch_rows();
    expected.assign(rows.size(), 0.0);
    informed_bases.assign(rows.size(), 0.0);
    map<pair<int, int>, vector<pair<double, int>>> row_index;
    for (int i = 0; i < (int) rows.size(); i++) {
        auto [k1, k2, x, l] = rows[i];
        row_index[{k1, k2}].push_back({x, i});
    }
    informed_edges([&](Node *child, Node *parent, double x0, double x1) {
        auto it = row_index.find({parent->index, child->index});
        if (it == row_index.end()) {
            return;
        }
        auto &v = it->second;
        auto jt = upper_bound(v.begin(), v.end(), make_pair(x0, numeric_limits<int>::max()));
        if (jt != v.begin()) {
            informed_bases[(jt - 1)->second] += x1 - x0;
        }
    });
    if (!augment) {
        expected_counts(time_of, [](Node *, Node *, double) {}, &expected, &rows);
        return;
    }
    for (auto &[pos, state] : mutations) {
        for (const Mutation_row &r : state) {
            if (r.branch.upper_node == root.get()) {
                continue;
            }
            auto &v = row_index.at({r.branch.upper_node->index, r.branch.lower_node->index});
            expected[(upper_bound(v.begin(), v.end(), make_pair(pos, numeric_limits<int>::max())) - 1)->second] += 1;
        }
    }
}

void ARG::expected_counts(const function<double(Node *)> *time_of, const function<void(Node *, Node *, double)> &add, vector<double> *expected, const vector<tuple<int, int, double, double>> *rows) {
    map<pair<int, int>, vector<pair<double, int>>> row_index;
    if (rows != nullptr) {
        for (int i = 0; i < (int) rows->size(); i++) {
            auto [k1, k2, x, l] = (*rows)[i];
            row_index[{k1, k2}].push_back({x, i});
        }
    }
    auto row_of = [&](Node *upper, Node *lower, double pos) {
        auto it = row_index.find({upper->index, lower->index});
        if (it == row_index.end()) {
            return -1;
        }
        auto &v = it->second;
        auto jt = upper_bound(v.begin(), v.end(), make_pair(pos, numeric_limits<int>::max()));
        if (jt == v.begin()) {
            return -1;
        }
        return (jt - 1)->second;
    };
    Flat_tree flat;
    Tree_order t;
    Peel p;
    vector<Msg> above;
    vector<double> differs;
    vector<char> informed_msg, informed_tip;
    bool reuse = counts_stored and stored_time == time_of;
    counts_stored = false;
    auto r_it = recombinations.begin();
    bool stale = true;
    int bin = 0;
    for (auto it = mutation_sites.lower_bound(0); it != mutation_sites.end() and *it < sequence_length; ++it) {
        double pos = *it;
        while (r_it != recombinations.end() and r_it->first <= pos) {
            flat.forward_update(r_it->second);
            r_it++;
            stale = true;
        }
        if (stale) {
            set_lengths(flat, time_of);
            t.assign(flat, root.get());
            stale = false;
        }
        while (coordinates[bin + 1] <= pos) {
            bin++;
        }
        double unit = penalty*thetas[bin]/(coordinates[bin + 1] - coordinates[bin]);
        if (reuse) {
            const auto &c = stored_counts.at(pos);
            differs = c.first;
            informed_tip = c.second;
        } else if (model.rates.size() == 1) {
            peel_site(flat, t, unit, pos, p);
            outside_messages(flat, t, unit, p, above);
            site_counts(flat, t, unit, p, above, differs, informed_msg, informed_tip);
        } else {
            mixture_counts(flat, t, unit, pos, p, above, differs, informed_msg, informed_tip);
        }
        for (int k = 0; k < (int) flat.parents.size(); k++) {
            if (k == t.top or !informed_tip[k]) {
                continue;
            }
            Node *lower = flat.parents[k].first, *upper = flat.parents[k].second;
            add(lower, upper, differs[k]);
            if (expected != nullptr) {
                int r = row_of(upper, lower, pos);
                if (r >= 0) {
                    (*expected)[r] += differs[k];
                }
            }
        }
    }
    if (model.branch_product) {
        return;
    }
    Flat_tree flat2;
    Tree_order t2;
    Peel p2;
    vector<Msg> above2;
    vector<double> differs2;
    vector<char> informed_msg2, informed_tip2;
    vector<char> forced(sample_nodes.size(), 0);
    int memo_stamp = -1, forced_count = 0;
    double memo_unit = -1;
    map<pair<vector<char>, int>, double> memo_weight;
    map<pair<vector<char>, int>, pair<vector<double>, vector<char>>> memo_counts;
    array<char, max_states> have_weight0 = {}, have_counts0 = {};
    array<double, max_states> weight0 = {};
    array<pair<vector<double>, vector<char>>, max_states> counts0;
    auto memo_check = [&](double unit) {
        if (memo_stamp != flat2.stamp or memo_unit != unit) {
            memo_stamp = flat2.stamp;
            memo_unit = unit;
            memo_weight.clear();
            memo_counts.clear();
            have_weight0.fill(0);
            have_counts0.fill(0);
        }
    };
    auto r2 = recombinations.begin();
    bool stale2 = true;
    for (int b2 = 0; b2 < bin_num and coordinates[b2] < sequence_length; b2++) {
        double x0 = coordinates[b2];
        while (r2 != recombinations.end() and r2->first <= x0) {
            flat2.forward_update(r2->second);
            r2++;
            stale2 = true;
        }
        if (stale2) {
            set_lengths(flat2, time_of);
            t2.assign(flat2, root.get());
            stale2 = false;
        }
        const Bin_gaps &g = gaps_of(b2);
        double unit = penalty*thetas[b2]/(coordinates[b2 + 1] - coordinates[b2]);
        bool unknown = unknown_base();
        int K = (int) model.rates.size(), S = model.states;
        auto add_counts = [&](double weight) {
            for (int k = 0; k < (int) flat2.parents.size(); k++) {
                if (k == t2.top or !informed_tip2[k]) {
                    continue;
                }
                Node *lower = flat2.parents[k].first, *upper = flat2.parents[k].second;
                double v = weight*differs2[k];
                add(lower, upper, v);
                if (expected != nullptr) {
                    int r = row_of(upper, lower, x0);
                    if (r >= 0) {
                        (*expected)[r] += v;
                    }
                }
            }
        };
        auto base_counts = [&](int base) {
            memo_check(unit);
            base = model.base_symmetric() ? 0 : base;
            if (forced_count == 0) {
                if (!have_counts0[base]) {
                    mixture_counts(flat2, t2, unit, 0.0, p2, above2, differs2, informed_msg2, informed_tip2, base, &forced);
                    counts0[base] = {differs2, informed_tip2};
                    have_counts0[base] = 1;
                    return;
                }
                differs2 = counts0[base].first;
                informed_tip2 = counts0[base].second;
                return;
            }
            auto key = make_pair(forced, base);
            auto it = memo_counts.find(key);
            if (it != memo_counts.end()) {
                differs2 = it->second.first;
                informed_tip2 = it->second.second;
                return;
            }
            mixture_counts(flat2, t2, unit, 0.0, p2, above2, differs2, informed_msg2, informed_tip2, base, &forced);
            memo_counts.emplace(key, make_pair(differs2, informed_tip2));
        };
        auto base_weight = [&](int base) {
            double v = 0;
            for (int k = 0; k < K; k++) {
                peel_site(flat2, t2, unit*model.rates[k], 0.0, p2, base, &forced);
                v += root_value(p2.msg[t2.top], p2.count[0] > 0, p2.count[1] > 0);
            }
            return v;
        };
        auto score = [&](const array<double, max_states> &n, double count) {
            if (unknown) {
                if (count == 0) {
                    return;
                }
                array<double, max_states> weight = {};
                double total = 0;
                for (int base = 0; base < S; base++) {
                    memo_check(unit);
                    int key_base = model.base_symmetric() ? 0 : base;
                    if (forced_count == 0) {
                        if (!have_weight0[key_base]) {
                            weight0[key_base] = base_weight(key_base);
                            have_weight0[key_base] = 1;
                        }
                        weight[base] = weight0[key_base];
                    } else {
                        auto key = make_pair(forced, key_base);
                        auto it = memo_weight.find(key);
                        if (it == memo_weight.end()) {
                            it = memo_weight.emplace(key, base_weight(key_base)).first;
                        }
                        weight[base] = it->second;
                    }
                    total += weight[base];
                }
                for (int base = 0; base < S; base++) {
                    base_counts(base);
                    add_counts(count*weight[base]/total);
                }
                return;
            }
            for (int base = 0; base < S; base++) {
                if (n[base] == 0) {
                    continue;
                }
                base_counts(base);
                add_counts(n[base]);
            }
        };
        fill(forced.begin(), forced.end(), 0);
        forced_count = 0;
        array<double, max_states> rest = g.all_bases;
        double rest_unknown = g.all_count;
        for (size_t j = 0; j < g.sample.size(); j++) {
            if (g.before[j] > 0) {
                score(g.bases[j], g.before[j]);
                for (int base = 0; base < S; base++) {
                    rest[base] -= g.bases[j][base];
                }
                rest_unknown -= g.before[j];
            }
            forced_count += (g.d[j] < 0) - forced[g.sample[j]];
            forced[g.sample[j]] = g.d[j] < 0;
        }
        if (g.tail > 0) {
            score(g.tail_bases, g.tail);
            for (int base = 0; base < S; base++) {
                rest[base] -= g.tail_bases[base];
            }
            rest_unknown -= g.tail;
        }
        fill(forced.begin(), forced.end(), 0);
        forced_count = 0;
        score(rest, rest_unknown);
    }
}

void ARG::mixture_counts(const Flat_tree &flat, const Tree_order &t, double unit, double pos, Peel &p, vector<Msg> &above, vector<double> &differs, vector<char> &informed_msg, vector<char> &informed_tip, int base, const vector<char> *forced_missing) {
    int K = (int) model.rates.size(), nb = (int) flat.parents.size();
    vector<double> part;
    vector<char> msg_k, tip_k;
    differs.assign(nb, 0.0);
    double total = 0;
    for (int k = 0; k < K; k++) {
        double u = unit*model.rates[k];
        peel_site(flat, t, u, pos, p, base, forced_missing);
        outside_messages(flat, t, u, p, above);
        site_counts(flat, t, u, p, above, part, msg_k, tip_k);
        double z = root_value(p.msg[t.top], p.count[0] > 0, p.count[1] > 0);
        total += z;
        for (int e = 0; e < nb; e++) {
            differs[e] += z*part[e];
        }
        if (k == 0) {
            informed_msg = msg_k;
            informed_tip = tip_k;
        }
    }
    for (double &d : differs) {
        d /= total;
    }
}

void ARG::draw_site_states(const Flat_tree &flat, const Tree_order &t, double unit, double pos, Peel &p, vector<int> &state, int &category, int base, const vector<char> *forced_missing) {
    int K = (int) model.rates.size();
    vector<double> z(K);
    double total = 0;
    for (int k = 0; k < K; k++) {
        peel_site(flat, t, unit*model.rates[k], pos, p, base, forced_missing);
        z[k] = root_value(p.msg[t.top], p.count[0] > 0, p.count[1] > 0);
        total += z[k];
    }
    double u = uniform_random()*total;
    int k = 0;
    while (k < K - 1 and u >= z[k]) {
        u -= z[k];
        k++;
    }
    peel_site(flat, t, unit*model.rates[k], pos, p, base, forced_missing);
    draw_states(flat, t, unit*model.rates[k], p, state);
    category = k;
}

void ARG::draw_states(const Flat_tree &flat, const Tree_order &t, double unit, const Peel &p, vector<int> &state) {
    int nb = (int) flat.parents.size();
    double prior[max_states] = {};
    root_prior(prior);
    if (!model.branch_product) {
        int S = model.states;
        double T[max_states*max_states], w[max_states];
        const double *P = edge_transitions(model, flat, unit, p);
        state.assign(nb, 0);
        auto draw = [&](const double *weights) {
            double total = 0;
            for (int s = 0; s < S; s++) {
                total += weights[s];
            }
            double u = uniform_random()*total;
            int s = 0;
            while (s < S - 1 and u >= weights[s]) {
                u -= weights[s];
                s++;
            }
            return s;
        };
        for (int s = 0; s < S; s++) {
            w[s] = prior[s]*p.msg[t.top][s];
        }
        state[t.top] = draw(w);
        for (int k = nb - 1; k >= 0; k--) {
            if (k == t.top) {
                continue;
            }
            int parent = state[t.up[k]];
            const double *Tk = edge_matrix(model, P,unit*flat.lengths[k], k, T);
            for (int s = 0; s < S; s++) {
                w[s] = Tk[S*parent + s]*p.msg[k][s];
            }
            state[k] = draw(w);
        }
        return;
    }
    int same = p.count[0] + p.count[1] == 0 ? -1 : p.count[1] == 0 ? 0 : p.count[0] == 0 ? 1 : -2;
    auto completion = [&](int k) { return p.msg[k][same] + unit*flat.lengths[k]*p.msg[k][1 - same]; };
    state.assign(nb, 0);
    bool restricted = false;
    if (same >= 0) {
        double w_same = prior[same]*penalty;
        double w_rest = prior[same]*(p.msg[t.top][same] - 1);
        double w_other = prior[1 - same]*p.msg[t.top][1 - same];
        double u = uniform_random()*(w_same + w_rest + w_other);
        if (u < w_same) {
            fill(state.begin(), state.end(), same);
            return;
        } else if (u < w_same + w_rest) {
            state[t.top] = same;
            restricted = true;
        } else {
            state[t.top] = 1 - same;
        }
    } else {
        state[t.top] = uniform_random()*(prior[0]*p.msg[t.top][0] + prior[1]*p.msg[t.top][1]) < prior[0]*p.msg[t.top][0] ? 0 : 1;
    }
    double rest = 1;
    if (restricted) {
        for (int c : t.children[t.top]) {
            rest *= completion(c);
        }
    }
    for (int k = nb - 1; k >= 0; k--) {
        if (k == t.top) {
            continue;
        }
        int s = state[t.up[k]];
        double len = unit*flat.lengths[k];
        double a0 = (s == 0 ? 1.0 : len)*p.msg[k][0];
        double a1 = (s == 1 ? 1.0 : len)*p.msg[k][1];
        if (!restricted) {
            state[k] = uniform_random()*(a0 + a1) < a0 ? 0 : 1;
            continue;
        }
        double others = rest/(a0 + a1);
        double a_same = p.msg[k][same]*others - 1;
        double a_diff = len*p.msg[k][1 - same]*others;
        if (uniform_random()*(a_same + a_diff) < a_same) {
            state[k] = same;
            rest = others;
            for (int c : t.children[k]) {
                rest *= completion(c);
            }
        } else {
            state[k] = 1 - same;
            restricted = false;
        }
    }
}

void ARG::resample_site(const Flat_tree &flat, const Tree_order &t, int bin, double pos, size_t e, size_t f, Node *only, Peel &p) {
    int nb = (int) flat.parents.size();
    double unit = penalty*thetas[bin]/(coordinates[bin + 1] - coordinates[bin])*(augment ? column_rate(pos) : 1.0);
    double prior[max_states];
    root_prior(prior);
    peel_site(flat, t, unit, pos, p);
    vector<size_t> active;
    for (size_t i = e; i < f; i++) {
        const Genotype_likelihood &g = genotype_likelihoods[i];
        if (only == nullptr or g.leaves[0] == only or g.leaves[1] == only) {
            active.push_back(i);
        }
    }
    for (size_t i : active) {
        Genotype_likelihood &g = genotype_likelihoods[i];
        int nc = cell_count(g);
        double w[16];
        entry_weights(flat, t, unit, pos, g, p, w);
        double total = 0;
        for (int c = 0; c < nc; c++) {
            total += w[c];
        }
        double u = uniform_random()*total;
        int c = 0;
        while (c < nc - 1 and u >= w[c]) {
            u -= w[c];
            c++;
        }
        set_entry(flat, t, unit, pos, g, c, p);
    }
    vector<int> state;
    draw_states(flat, t, unit, p, state);
    int mismatches = 0;
    for (int k = 0; k < nb; k++) {
        mismatches += k != t.top and !p.missing[k] and state[k] != state[t.up[k]];
    }
    if (mismatches == 1 and model.branch_product) {
        // one mutation: redraw its branch and the root state together, since single-genotype updates cannot move it
        vector<bool> free(nb, false);
        vector<array<int, 2>> pairs;
        vector<const double *> factor;
        vector<vector<char>> under(nb);
        for (size_t i : active) {
            Genotype_likelihood &g = genotype_likelihoods[i];
            int a = t.index_of(flat, g.leaves[0]);
            int b = t.index_of(flat, g.leaves[1]);
            pairs.push_back({a, b});
            factor.push_back(g.L);
            for (int k : {a, b}) {
                free[k] = true;
                under[k].assign(nb, 0);
                for (int q = k; q >= 0; q = t.up[q]) {
                    under[k][q] = 1;
                }
            }
        }
        vector<array<int, 2>> fixed(nb, {0, 0});
        for (int k = 0; k < nb; k++) {
            if (flat.parents[k].first->is_sample and !p.missing[k] and !free[k]) {
                fixed[k][state[k]] += 1;
            }
            if (t.up[k] >= 0) {
                fixed[t.up[k]][0] += fixed[k][0];
                fixed[t.up[k]][1] += fixed[k][1];
            }
        }
        vector<double> w(2*nb, 0.0);
        double total = 0;
        for (int b = 0; b < nb; b++) {
            if (b == t.top or p.missing[b]) {
                continue;
            }
            for (int r = 0; r < 2; r++) {
                if (fixed[b][r] > 0 or fixed[t.top][1 - r] > fixed[b][1 - r]) {
                    continue;
                }
                auto s = [&](int k) { return under[k][b] ? 1 - r : r; };
                double x = prior[r]*unit*flat.lengths[b];
                for (size_t i = 0; i < pairs.size(); i++) {
                    x *= factor[i][s(pairs[i][0]) + 2*s(pairs[i][1])];
                }
                w[2*b + r] = x;
                total += x;
            }
        }
        int last = 2*nb - 1;
        while (w[last] == 0) {
            last--;
        }
        double u = uniform_random()*total;
        int j = 0;
        while (j < last and (w[j] == 0 or u >= w[j])) {
            u -= w[j];
            j++;
        }
        int b = j/2, r = j%2;
        vector<char> inside(nb, 0);
        for (int k = nb - 1; k >= 0; k--) {
            inside[k] = k == b or (t.up[k] >= 0 and inside[t.up[k]]);
            state[k] = inside[k] ? 1 - r : r;
        }
    }
    for (size_t i : active) {
        for (Node *l : genotype_likelihoods[i].leaves) {
            int k = t.index_of(flat, l);
            int code = model.branch_product ? state[k] : 1 << state[k];
            if (!p.missing[k] and l->get_state(pos) != code) {
                l->write_state(pos, code);
            }
        }
    }
}

void ARG::reference_peel(const Flat_tree &flat, const Tree_order &t, double unit, vector<Msg> &msg, int base) const {
    int S = model.states;
    bool product = model.branch_product;
    double T[max_states*max_states];
    Msg leaf = leaf_message(product ? base : 1 << base);
    int nb = (int) flat.parents.size();
    msg.assign(nb, ones);
    for (int k = 0; k < nb; k++) {
        if (flat.parents[k].first->is_sample) {
            msg[k] = leaf;
        }
        if (t.up[k] >= 0) {
            model.transition(unit*flat.lengths[k], T);
            push_up(T, S, product, msg[k], msg[t.up[k]]);
        }
    }
}

void ARG::repeel_path(const Flat_tree &flat, const Tree_order &t, double unit, int k, vector<Msg> &msg) const {
    int S = model.states;
    bool product = model.branch_product;
    double T[max_states*max_states];
    for (int q = t.up[k]; q >= 0; q = t.up[q]) {
        Msg m = ones;
        for (int c : t.children[q]) {
            model.transition(unit*flat.lengths[c], T);
            push_up(T, S, product, msg[c], m);
        }
        msg[q] = m;
    }
}

double ARG::mutation_log_likelihood(map<double, Branch> &lineage, double x, double y, double pos_p, const Tree &tree_p) {
    Flat_tree &tree = likelihood_tree;
    tree.assign(tree_p);
    for (auto it = recombinations.lower_bound(pos_p); it != recombinations.end() and it->first <= x; ++it) {
        tree.forward_update(it->second);
    }
    auto recomb_it = recombinations.upper_bound(x);
    auto mut_it = mutation_sites.lower_bound(x);
    auto [qi, qe] = entries_in(lineage.begin()->second.lower_node, x, y);
    const vector<Genotype_likelihood> &gl = genotype_likelihoods;
    Tree_order &t = likelihood_order;
    bool order_stale = true;
    int S = model.states, nbase = S == 2 ? 1 : S, K = (int) model.rates.size();
    bool product = model.branch_product;
    reference_msg.resize(nbase*K);
    pattern_msg.resize(nbase*K);
    double ref_unit = -1;
    array<double, max_states> log_ref = {};
    double log_ref_u = 0, log_pattern_u = 0;
    bool unknown = unknown_base();
    double ll = 0;
    double crho = -1;
    double p = 1.0;
    double log_p_of = numeric_limits<double>::quiet_NaN();
    double log_p = 0;
    int since_full = 0;
    int samples = (int) sample_nodes.size();
    vector<char> missing(samples, 0), target(samples, 0), seen(samples, 0);
    vector<int> missing_list, touched;
    bool pattern_valid = false;
    array<double, max_states> log_pattern = {};
    int observed = samples;
    auto apply_pattern = [&](double c) {
        bool changed = false;
        if (!pattern_valid) {
            for (int i = 0; i < nbase*K; i++) {
                pattern_msg[i] = reference_msg[i];
                for (int s : missing_list) {
                    int k = t.leaf[s];
                    pattern_msg[i][k] = ones;
                    repeel_path(tree, t, c*model.rates[i % K], k, pattern_msg[i]);
                }
            }
            pattern_valid = true;
            changed = true;
        }
        for (int s : touched) {
            if (target[s] != missing[s]) {
                missing[s] = target[s];
                int k = t.leaf[s];
                for (int i = 0; i < nbase*K; i++) {
                    pattern_msg[i][k] = missing[s] ? ones : leaf_message(product ? 0 : 1 << (i/K));
                    repeel_path(tree, t, c*model.rates[i % K], k, pattern_msg[i]);
                }
                observed += missing[s] ? -1 : 1;
                changed = true;
            }
        }
        if (changed) {
            double mix = 0;
            for (int b = 0; b < nbase; b++) {
                double v = 0;
                for (int k = 0; k < K; k++) {
                    v += root_value(pattern_msg[b*K + k][t.top], observed > 0, false);
                }
                log_pattern[b] = log(v/K);
                mix += v;
            }
            if (unknown) {
                log_pattern_u = log(mix/K);
            }
        }
    };
    int i_end = get_index(y);
    for (int i = get_index(x); i < i_end; i++) {
        double w = coordinates[i + 1] - coordinates[i];
        double c = penalty*thetas[i]/w;
        if (coordinates[i] == recomb_it->first) {
            Recombination &r = recomb_it->second;
            tree.forward_update(r);
            recomb_it++;
            order_stale = true;
            if (product and c == crho and since_full < 256) {
                for (const Branch &b : r.deleted_branches) {
                    if (b.upper_node != root.get()) p /= 1 + crho*(b.upper_node->time - b.lower_node->time);
                }
                for (const Branch &b : r.inserted_branches) {
                    if (b.upper_node != root.get()) p *= 1 + crho*(b.upper_node->time - b.lower_node->time);
                }
                since_full += 1;
            } else {
                crho = -1;
            }
        }
        if (product) {
            if (c != crho) {
                crho = c;
                p = 1.0;
                for (int k = 0; k < (int) tree.parents.size(); k++) {
                    if (tree.parents[k].second != root.get()) p *= 1 + crho*tree.lengths[k];
                }
                since_full = 0;
            }
            if (p != log_p_of) {
                log_p_of = p;
                log_p = log1p((p - 1)/penalty);
            }
            ll -= assayed[i]*log_p;
        }
        if (order_stale) {
            t.assign(tree, root.get());
            order_stale = false;
            ref_unit = -1;
        }
        if (c != ref_unit) {
            double mix = 0;
            for (int b = 0; b < nbase; b++) {
                double v = 0;
                for (int k = 0; k < K; k++) {
                    reference_peel(tree, t, c*model.rates[k], reference_msg[b*K + k], b);
                    v += root_value(reference_msg[b*K + k][t.top], true, false);
                }
                log_ref[b] = log(v/K);
                mix += v;
            }
            if (unknown) {
                log_ref_u = log(mix/K);
            }
            ref_unit = c;
            pattern_valid = false;
        }
        double rest = assayed[i];
        array<double, max_states> rest_b = {};
        const Bin_gaps *gp = (any_missing or S != 2) ? &gaps_of(i) : nullptr;
        if (S != 2) {
            rest_b = gp->all_bases;
        }
        if (any_missing) {
            const Bin_gaps &g = *gp;
            if (!g.sample.empty()) {
                touched = missing_list;
                for (int s : touched) {
                    target[s] = 0;
                    seen[s] = 1;
                }
                auto score = [&](double count, const array<double, max_states> &bases) {
                    apply_pattern(c);
                    if (S == 2) {
                        ll += count*log_pattern[0];
                        rest -= count;
                    } else if (unknown) {
                        ll += count*log_pattern_u;
                        rest -= count;
                    } else {
                        for (int b = 0; b < S; b++) {
                            ll += bases[b]*log_pattern[b];
                            rest_b[b] -= bases[b];
                        }
                    }
                };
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
            }
        }
        while (*mut_it < coordinates[i + 1]) {
            while (qi != qe and gl[*qi].pos < *mut_it) {
                qi++;
            }
            const Genotype_likelihood *g = qi != qe and gl[*qi].pos == *mut_it ? &gl[*qi] : nullptr;
            ll += log(g != nullptr ? collapsed_site_value(tree, t, c, *mut_it, *g, likelihood_peel) : site_value(tree, t, c, *mut_it, likelihood_peel));
            rest -= 1;
            mut_it++;
        }
        if (S == 2) {
            ll += rest*log_ref[0];
        } else if (unknown) {
            ll += rest*log_ref_u;
        } else {
            for (int b = 0; b < S; b++) {
                ll += rest_b[b]*log_ref[b];
            }
        }
    }
    return ll;
}

const Bin_gaps &ARG::gaps_of(int bin) const {
    if (bin_gaps.size() != coordinates.size()) {
        bin_gaps.assign(coordinates.size(), Bin_gaps());
    }
    Bin_gaps &g = bin_gaps[bin];
    if (g.built) {
        return g;
    }
    g.built = true;
    double x0 = coordinates[bin], x1 = coordinates[bin + 1];
    if (!column_base.empty()) {
        base_counts(x0, x1, g.all_bases);
    }
    auto invariant_in = [&](double s, double t) {
        double count = t - s - (double) distance(mutation_sites.lower_bound(s), mutation_sites.lower_bound(t));
        count -= (double) (lower_bound(unassayed_sites.begin(), unassayed_sites.end(), t) - lower_bound(unassayed_sites.begin(), unassayed_sites.end(), s));
        auto m = upper_bound(masked.begin(), masked.end(), s, [](double x, const pair<double, double> &v) { return x < v.second; });
        for (; m != masked.end() and m->first < t; ++m) {
            count -= max(0.0, min(m->second, t) - max(m->first, s));
        }
        return count;
    };
    g.all_count = invariant_in(x0, x1);
    if (model.states == 2) {
        g.all_bases[0] = g.all_count;
    }
    vector<tuple<double, int, Node *>> events;
    for (Node *s : sample_nodes) {
        vector<pair<double, double>> segs;
        for (auto it = lower_bound(s->missing_sites.begin(), s->missing_sites.end(), x0); it != s->missing_sites.end() and *it < x1; ++it) {
            segs.push_back({*it, *it + 1});
        }
        vector<pair<double, double>> &v = s->masked_intervals;
        auto it = upper_bound(v.begin(), v.end(), make_pair(x0, numeric_limits<double>::infinity()));
        if (it != v.begin()) {
            --it;
        }
        for (; it != v.end() and it->first < x1; ++it) {
            if (it->second > x0) {
                segs.push_back({max(it->first, x0), min(it->second, x1)});
            }
        }
        sort(segs.begin(), segs.end());
        double lo = 0, hi = -1;
        for (auto &g : segs) {
            if (g.first > hi) {
                if (hi > lo) {
                    events.push_back({lo, -1, s});
                    events.push_back({hi, 1, s});
                }
                lo = g.first;
                hi = g.second;
            } else {
                hi = max(hi, g.second);
            }
        }
        if (hi > lo) {
            events.push_back({lo, -1, s});
            events.push_back({hi, 1, s});
        }
    }
    if (events.empty()) {
        return g;
    }
    sort(events.begin(), events.end());
    int gaps = 0;
    double prev = x0;
    auto count_of = [&](double s, double t, array<double, max_states> &bases) {
        if (gaps == 0) {
            return 0.0;
        }
        double n = invariant_in(s, t);
        if (!column_base.empty()) {
            base_counts(s, t, bases);
        } else if (model.states == 2) {
            bases[0] = n;
        }
        return n;
    };
    for (auto &e : events) {
        double x = get<0>(e);
        double before = 0;
        array<double, max_states> bases = {};
        if (x > prev) {
            before = count_of(prev, x, bases);
            prev = x;
        }
        g.before.push_back(before);
        g.bases.push_back(bases);
        g.at.push_back(x);
        g.sample.push_back(get<2>(e)->index);
        g.d.push_back(get<1>(e));
        gaps -= get<1>(e);
    }
    g.tail = x1 > prev ? count_of(prev, x1, g.tail_bases) : 0.0;
    for (int b = 0; b < model.states; b++) {
        g.count_bases[b] = g.tail_bases[b];
        for (auto &v : g.bases) {
            g.count_bases[b] += v[b];
        }
    }
    g.uniform = true;
    for (auto &e : events) {
        double x = get<0>(e);
        if (x == x0 and get<1>(e) < 0) {
            g.full.push_back(get<2>(e)->index);
        } else if (x != x1 or get<1>(e) < 0) {
            g.uniform = false;
        }
    }
    if (g.uniform) {
        sort(g.full.begin(), g.full.end());
        g.count = accumulate(g.before.begin(), g.before.end(), g.tail);
    } else {
        g.full.clear();
    }
    return g;
}

double ARG::corrected_smc_prior(map<double, Branch> &lineage, int lo, int hi, double p, const Tree &tree_p) {
    Flat_tree &tree = likelihood_tree;
    tree.assign(tree_p);
    for (auto it = recombinations.lower_bound(p); it != recombinations.end() and it->first <= coordinates[lo]; ++it) {
        tree.forward_update(it->second);
    }
    double log_likelihood = 0.0;
    if (lo == 0) {
        Tree full_tree = tree_p;
        for (auto it = recombinations.lower_bound(p); it != recombinations.end() and it->first <= coordinates[lo]; ++it) {
            full_tree.forward_update(it->second);
        }
        log_likelihood = full_tree.prior_likelihood();
    }
    RSP_smc rsp = RSP_smc();
    rsp.set_tree(tree);
    double visible_length = rsp.visible_length(tree);
    double stay_rho = numeric_limits<double>::quiet_NaN(), stay_length = 0, stay_log = 0;
    auto recomb_it = recombinations.upper_bound(coordinates[lo]);
    for (int i = lo; i < hi; i++) {
        double rho = rhos[i];
        if (coordinates[i+1] == recomb_it->first) {
            Recombination &rec = recomb_it->second;
            recomb_it++;
            log_likelihood += log(rho);
            log_likelihood += (rec.start_time > 0) ? rsp.log_start_density(rec) : rsp.log_start_marginal(rec, cut_time, lineage_branch_before(lineage, rec.pos));
            tree.forward_update(rec);
            rsp.update_tree(rec);
            visible_length = rsp.visible_length(tree);
        } else {
            if (rho*visible_length >= 1) {
                cerr << "bin " << i << " is too wide for one record per bin: rho*visible length = " << rho*visible_length << endl;
                exit(1);
            }
            if (rho != stay_rho or visible_length != stay_length) {
                stay_rho = rho;
                stay_length = visible_length;
                stay_log = log1p(-rho*visible_length);
            }
            log_likelihood += stay_log;
        }
    }
    return log_likelihood;
}

set<double> ARG::get_check_points() {
    double end_pos = removed_branches.rbegin()->first;
    auto recomb_it = recombinations.lower_bound(removed_branches.begin()->first);
    map<Node *, double> deleted_nodes = {};
    vector<tuple<Node *, double, double>> node_span = {};
    while (recomb_it->first <= end_pos) {
        Recombination &r = recomb_it->second;
        deleted_nodes[r.deleted_node] = r.pos;
        Node *inserted_node = r.inserted_node;
        if (deleted_nodes.count(inserted_node) > 0 and inserted_node != root.get()) {
            node_span.push_back({inserted_node, deleted_nodes[inserted_node], r.pos});
            deleted_nodes.erase(inserted_node);
        }
        recomb_it++;
    }
    double x;
    double y;
    set<double> check_points = {};
    for (auto ns : node_span) {
        tie(ignore, x, y) = ns;
        if (!check_disjoint_nodes(x, y)) {
            check_points.insert(y);
        }
    }
    return check_points;
}

bool ARG::check_disjoint_nodes(double x, double y) {
    auto recomb_it = recombinations.lower_bound(x);
    double t = recomb_it->second.deleted_node->time;
    Branch b = recomb_it->second.merging_branch;
    while (recomb_it->first < y) {
        b = recomb_it->second.trace_forward(t, b);
        if (b == Branch()) {
            return false;
        }
        recomb_it++;
    }
    if (b != recomb_it->second.target_branch) {
        return false;
    }
    return true;
}

void ARG::new_recombination(double pos, Branch prev_added_branch, Branch prev_joining_branch, Branch next_added_branch, Branch next_joining_branch) {
    set<Branch> deleted_branches;
    set<Branch> inserted_branches;
    deleted_branches.insert(prev_added_branch);
    deleted_branches.insert(Branch(prev_joining_branch.lower_node, prev_added_branch.upper_node));
    deleted_branches.insert(Branch(prev_added_branch.upper_node, prev_joining_branch.upper_node));
    deleted_branches.insert(next_joining_branch);
    inserted_branches.insert(next_added_branch);
    inserted_branches.insert(Branch(next_joining_branch.lower_node, next_added_branch.upper_node));
    inserted_branches.insert(Branch(next_added_branch.upper_node, next_joining_branch.upper_node));
    inserted_branches.insert(prev_joining_branch);
    Recombination r = Recombination(deleted_branches, inserted_branches);
    r.set_pos(pos);
    recombinations[pos] = r;
    return;
}

void ARG::remove_empty_recombinations() {
    auto recomb_it = recombinations.lower_bound(start);
    while (recomb_it->first <= end) {
        Recombination &r = recomb_it->second;
        if (r.deleted_branches.size() == 0 and r.inserted_branches.size() == 0 and r.pos < sequence_length) {
            recomb_it = recombinations.erase(recomb_it);
        } else {
            ++recomb_it;
        }
    }
}

void ARG::release_dead_nodes() {
    unordered_set<Node *> live = {cut_node};
    auto keep_branch = [&](const Branch &b) {
        live.insert(b.lower_node);
        live.insert(b.upper_node);
    };
    auto keep_tree = [&](const Tree &t) {
        for (auto &x : t.parents) {
            live.insert(x.first);
            live.insert(x.second);
        }
    };
    for (auto &x : recombinations) {
        const Recombination &r = x.second;
        for (const Branch *b : {&r.source_branch, &r.target_branch, &r.source_sister_branch, &r.source_parent_branch,
                                &r.recombined_branch, &r.merging_branch, &r.lower_transfer_branch, &r.upper_transfer_branch}) {
            keep_branch(*b);
        }
        for (const Branch &b : r.deleted_branches) {
            keep_branch(b);
        }
        for (const Branch &b : r.inserted_branches) {
            keep_branch(b);
        }
        live.insert(r.deleted_node);
        live.insert(r.inserted_node);
    }
    for (Node *n : sample_nodes) {
        live.insert(n);
    }
    for (auto *m : {&joining_branches, &removed_branches}) {
        for (auto &x : *m) {
            keep_branch(x.second);
        }
    }
    for (auto &x : anchors) {
        keep_tree(x.second);
    }
    keep_tree(cut_tree);
    keep_tree(start_tree);
    auto first_dead = partition(node_owner.begin(), node_owner.end(), [&](const Node_ptr &p) { return live.count(p.get()) > 0; });
    dead_nodes.assign(make_move_iterator(first_dead), make_move_iterator(node_owner.end()));
    node_owner.erase(first_dead, node_owner.end());
}

void ARG::create_node_set() {
    node_set.clear();
    for (auto &x : recombinations) {
        for (const Branch &b : x.second.inserted_branches) {
            add_node(b.upper_node);
        }
    }
    for (Node *n : sample_nodes) {
        add_node(n);
    }
    assert(cut_node == nullptr or node_set.count(cut_node) > 0);
}

void ARG::number_nodes() {
    anchors_changed(0, INT_MAX);
    node_set.clear();
    vector<Node *> inner;
    for (const Branch &b : recombinations.begin()->second.inserted_branches) {
        if (!b.lower_node->is_sample) {
            inner.push_back(b.lower_node);
        }
    }
    sort(inner.begin(), inner.end(), compare_node());
    int index = (int) sample_nodes.size();
    for (Node *n : inner) {
        n->set_index(index++);
    }
    for (auto &x : recombinations) {
        if (x.first > 0 and x.first < sequence_length) {
            x.second.inserted_node->set_index(index++);
        }
    }
}

vector<tuple<int, int, double, double>> ARG::branch_rows() {
    map<Branch, double> branch_map;
    vector<tuple<int, int, double, double>> branch_info;
    double pos;
    for (auto x : recombinations) {
        if (x.first < sequence_length) {
            pos = x.first;
            Recombination &r = x.second;
            for (Branch b : r.inserted_branches) {
                branch_map[b] = pos;
            }
            for (Branch b : r.deleted_branches) {
                branch_info.push_back({b.upper_node->index, b.lower_node->index, branch_map.at(b), pos});
                branch_map.erase(b);
            }
        }
    }
    for (auto x : branch_map) {
        branch_info.push_back({x.first.upper_node->index, x.first.lower_node->index, x.second, sequence_length});
    }
    sort(branch_info.begin(), branch_info.end(), compare_edge);
    return branch_info;
}

void ARG::write_sample(string filename, const vector<Cell_row> &cells, const vector<double> &rescaled, const map<double, vector<Mutation_row>> &draws, const vector<double> &expected, const vector<double> &informed_bases) {
    const set<Branch> &first = recombinations.begin()->second.inserted_branches;
    vector<int32_t> parents(first.size());
    vector<Node *> nodes(first.size());
    for (const Branch &b : first) {
        parents[b.lower_node->index] = b.upper_node == root.get() ? -1 : b.upper_node->index;
        nodes[b.lower_node->index] = b.lower_node;
    }
    for (auto &x : recombinations) {
        if (x.first > 0 and x.first < sequence_length) {
            nodes.push_back(x.second.inserted_node);
        }
    }
    ofstream f(filename, ios::binary);
    for (int64_t h : {(int64_t) sample_nodes.size(), (int64_t) first.size(), (int64_t) nodes.size(), (int64_t) (nodes.size() - first.size()), (int64_t) !rescaled.empty(), (int64_t) 1}) {
        put(f, h);
    }
    put(f, sequence_length);
    for (int32_t p : parents) {
        put(f, p);
    }
    for (Node *n : nodes) {
        put(f, (n->time + time_offset)*Ne);
    }
    for (double t : rescaled) {
        put(f, (t + time_offset)*Ne);
    }
    for (auto &x : recombinations) {
        if (x.first > 0 and x.first < sequence_length) {
            const Recombination &r = x.second;
            Node *s = r.source_branch.lower_node, *g = nullptr;
            for (const Branch &b : r.inserted_branches) {
                if (b.upper_node == r.inserted_node and b.lower_node != s) {
                    g = b.lower_node;
                }
            }
            put(f, x.first);
            put(f, (int32_t) s->index);
            put(f, Ne*(r.start_time + time_offset));
            put(f, (int32_t) g->index);
        }
    }
    int64_t m = 0;
    for (auto &x : draws) {
        m += x.second.size();
    }
    put(f, m);
    for (auto &x : draws) {
        for (auto &r : x.second) {
            put(f, x.first);
            put(f, (int32_t) r.branch.lower_node->index);
            put(f, (int32_t) r.branch.upper_node->index);
            put(f, (int8_t) r.state);
            put(f, (int8_t) r.informed);
            put(f, (r.time + time_offset)*Ne);
        }
    }
    vector<tuple<int, int, double, double>> rows = branch_rows();
    vector<int> order;
    for (int i = 0; i < (int) rows.size(); i++) {
        if (get<0>(rows[i]) >= 0) {
            order.push_back(i);
        }
    }
    sort(order.begin(), order.end(), [&](int a, int b) { return make_pair(get<1>(rows[a]), get<2>(rows[a])) < make_pair(get<1>(rows[b]), get<2>(rows[b])); });
    put(f, (int64_t) order.size());
    for (int i : order) {
        put(f, expected[i]);
        put(f, informed_bases[i]);
    }
    put(f, (int64_t) cells.size());
    for (const Cell_row &r : cells) {
        put(f, r.pos);
        for (int h = 0; h < 2; h++) {
            put(f, (int32_t) r.leaf[h]);
            put(f, (int8_t) r.state[h]);
        }
    }
    vector<double> values = model.values();
    put(f, (int64_t) values.size());
    for (double x : values) {
        put(f, x);
    }
    put(f, (int64_t) site_rate.size());
    for (auto &[x, rate] : site_rate) {
        put(f, x);
        put(f, rate);
    }
}

void ARG::read_nodes(const vector<double> &times) {
    root->set_index(-1);
    node_set.clear();
    double youngest = *min_element(times.begin(), times.begin() + num_samples);
    time_offset = youngest/Ne;
    for (int i = 0; i < (int) times.size(); i++) {
        add_new_node((times[i] - youngest)/Ne, i < num_samples);
    }
}

void ARG::read_branches(const vector<double> &v) {
    double p;
    Node *parent_node;
    Branch b;
    map<double, set<Branch>> deleted_branches = {{0, {}}};
    map<double, set<Branch>> inserted_branches = {};
    for (int i = 0; i + 3 < (int) v.size(); i += 4) {
        p = v[i + 2];
        if (p < 0) {
            parent_node = root.get();
        } else {
            parent_node = node_list[int(p)];
        }
        b = Branch(node_list[int(v[i + 3])], parent_node);
        deleted_branches[v[i + 1]].insert(b);
        inserted_branches[v[i]].insert(b);
    }
    deleted_branches.erase(sequence_length);
    for (auto x : deleted_branches) {
        double pos = x.first;
        Recombination r = Recombination(x.second, inserted_branches.at(pos));
        r.set_pos(pos);
        recombinations[pos] = r;
    }
}

void ARG::read_recombs(const vector<double> &v) {
    create_node_set();
    map<double, Branch> source_branches = {};
    map<double, double> start_times = {};
    double pos;
    int n2;
    Node *un;
    for (int i = 0; i + 3 < (int) v.size(); i += 4) {
        pos = v[i];
        n2 = (int) v[i + 2];
        if (n2 == -1) {
            un = root.get();
        } else {
            un = node_list[n2];
        }
        source_branches[pos] = Branch(node_list[(int) v[i + 1]], un);
        start_times[pos] = v[i + 3];
    }
    for (auto &x : recombinations) {
        pos = x.first;
        if (pos > 0 and pos < sequence_length) {
            x.second.start_time = start_times.at(pos)/Ne - time_offset;
            x.second.source_branch = source_branches.at(pos);
            x.second.find_nodes();
            x.second.find_target_branch();
            x.second.find_recomb_info();
            assert(x.second.start_time <= x.second.deleted_node->time);
            assert(x.second.start_time <= x.second.inserted_node->time);
        }
    }
    node_set.clear();
}


double ARG::get_arg_length() {
    Tree tree = get_tree_at(0);
    auto recomb_it = recombinations.upper_bound(0);
    double l = 0, span = 0;
    double tree_length = tree.length();
    double prev_pos = 0;
    double next_pos = 0;
    while (next_pos <= sequence_length) {
        next_pos = recomb_it->first;
        span = min(sequence_length, next_pos) - prev_pos;
        l += tree_length*span;
        Recombination &r = recomb_it->second;
        recomb_it++;
        tree.forward_update(r);
        tree_length = tree.length();
        prev_pos = next_pos;
    }
    return l;
}

tuple<double, Branch, double> ARG::sample_uniform_cut() {
    cut_pos = uniform_random()*sequence_length;
    cut_tree = get_tree_at(cut_pos);
    Branch b;
    double t;
    tie(b, t) = cut_tree.sample_uniform_cut_point();
    while (t == b.lower_node->time or t == b.upper_node->time) {
        tie(b, t) = cut_tree.sample_uniform_cut_point();
    }
    return {cut_pos, b, t};
}

bool compare_edge(const tuple<int, int, double, double>& edge1, const tuple<int, int, double, double>& edge2) {
    if (get<0>(edge1) < get<0>(edge2)) {
        return true;
    } else if (get<0>(edge1) > get<0>(edge2)) {
        return false;
    }
    if (get<1>(edge1) < get<1>(edge2)) {
        return true;
    } else if (get<1>(edge1) > get<1>(edge2)) {
        return false;
    }
    return get<2>(edge1) < get<2>(edge2);
}
