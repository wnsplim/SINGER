//
//  Sampler.cpp
//  SINGER
//
//  Created by Yun Deng on 3/31/23.
//

#include "Sampler.hpp"
#include "TSP.hpp"

Sampler::Sampler() {}

void Sampler::set_precision(double c, double q) {
    bsp_c = c;
    tsp_q = q;
}

void Sampler::set_input_file_prefix(string f) {
    data.input = f;
}

void Sampler::set_output_file_prefix(string f) {
    output_prefix = f;
}

Node_ptr Sampler::new_sample(int i) {
    Node_ptr n = new_node(tip_times.empty() ? 0.0 : tip_times[i]);
    n->is_sample = true;
    n->set_index(i);
    return n;
}

void Sampler::read_tip_ages(string filename, double g) {
    data.ploidy = ploidy;
    tip_times = data.read_tip_ages(filename);
    tip_offset = *min_element(tip_times.begin(), tip_times.end())/(g*Ne);
    for (double &x : tip_times) {
        x = x/(g*Ne) - tip_offset;
    }
    approx_BSP::exact_calculator = *max_element(tip_times.begin(), tip_times.end()) > 0;
}

void Sampler::load_data(double start_pos, double end_pos) {
    data.ploidy = ploidy;
    data.read(start_pos, end_pos);
    set_model();
    vector<Node *> leaves;
    for (int i = 0; i < (int) data.derived_sites.size(); i++) {
        Node_ptr n = new_sample(i);
        sample_nodes.insert(n);
        leaves.push_back(n.get());
    }
    load_states(leaves);
    order_samples();
    sequence_length = end_pos - start_pos;
    set_missing(leaves);
}

void Sampler::set_model() {
    model.set(model_name, model_name == "binary" ? vector<double>{} : data.base_frequencies(), {}, 1.0);
    model.set_gamma(gamma_k, 1.0);
    model.branch_product = model_name == "binary";
}

static double log_dirichlet(const vector<double> &x, const vector<double> &a) {
    double v = 0, total = 0;
    for (size_t i = 0; i < x.size(); i++) {
        v += (a[i] - 1)*log(x[i]) - lgamma(a[i]);
        total += a[i];
    }
    return v + lgamma(total);
}

static vector<double> dirichlet_draw(const vector<double> &a) {
    vector<double> x(a.size());
    double total = 0;
    for (size_t i = 0; i < a.size(); i++) {
        gamma_distribution<double> g(a[i], 1.0);
        x[i] = g(random_engine);
        total += x[i];
    }
    for (double &v : x) {
        v /= total;
    }
    return x;
}

void Sampler::update_model(const function<double()> &log_likelihood, int repeats, bool substitution, bool alpha) {
    normal_distribution<double> normal(0.0, 1.0);
    double step = 0.2;
    double concentration_pi = max(1000.0, arg.column_base.empty() ? (double) arg.mutation_sites.size() : sequence_length), concentration_r = max(1000.0, (double) arg.mutation_sites.size());
    double current = log_likelihood();
    auto decide = [&](double log_ratio) {
        double proposed = log_likelihood();
        if (log(uniform_random()) < proposed - current + log_ratio) {
            current = proposed;
            model = arg.model;
        } else {
            arg.model = model;
        }
    };
    for (int n = 0; n < repeats and substitution and model.has_kappa(); n++) {
        double k = model.kappa, k2 = k*exp(step*normal(random_engine));
        arg.model.kappa = k2;
        arg.model.refresh();
        decide(2*log1p(k) - 2*log1p(k2) + log(k2/k));
    }
    for (int n = 0; n < repeats and substitution and model.has_frequencies(); n++) {
        int S = model.states;
        vector<double> a(S), b(S);
        for (int i = 0; i < S; i++) {
            a[i] = concentration_pi*model.pi[i];
        }
        vector<double> p2 = dirichlet_draw(a);
        for (int i = 0; i < S; i++) {
            b[i] = concentration_pi*p2[i];
        }
        arg.model.pi = p2;
        arg.model.refresh();
        decide(log_dirichlet(model.pi, b) - log_dirichlet(p2, a));
    }
    for (int n = 0; n < repeats and substitution and model.has_exchangeabilities(); n++) {
        vector<int> cls = model.exchangeability_classes();
        int m = *max_element(cls.begin(), cls.end()) + 1;
        vector<double> s(m), a(m), b(m);
        for (int p = 0; p < (int) cls.size(); p++) {
            s[cls[p]] = model.exchangeabilities[p]/m;
        }
        for (int i = 0; i < m; i++) {
            a[i] = concentration_r*s[i];
        }
        vector<double> s2 = dirichlet_draw(a);
        for (int i = 0; i < m; i++) {
            b[i] = concentration_r*s2[i];
        }
        for (int p = 0; p < (int) cls.size(); p++) {
            arg.model.exchangeabilities[p] = m*s2[cls[p]];
        }
        arg.model.refresh();
        decide(log_dirichlet(s, b) - log_dirichlet(s2, a));
    }
    for (int n = 0; n < repeats and alpha; n++) {
        double al = model.alpha, al2 = al*exp(step*normal(random_engine));
        arg.model.alpha = al2;
        arg.model.refresh();
        decide(-(al2 - al) + log(al2/al));
    }
}

void Sampler::update_model() {
    if (model.branch_product) {
        return;
    }
    if (arg.augment) {
        History_statistics s;
        arg.history_statistics(s);
        update_model([&]() { return arg.statistics_log_density(s); }, 10, true, false);
        if (model.continuous_gamma()) {
            update_model([&]() { return arg.alpha_log_density(s); }, 10, false, true);
            arg.redraw_rates(s);
        }
        return;
    }
    map<double, Branch> lineage;
    lineage[0] = Branch(*arg.sample_nodes.begin(), arg.root.get());
    Tree empty;
    update_model([&]() { return arg.mutation_log_likelihood(lineage, 0, sequence_length, 0, empty); }, 1, true, model.categories > 1);
}

void Sampler::set_augment() {
    arg.augment = augment and !Threader_smc::no_data;
}

void Sampler::start_model(bool resume) {
    if (model.branch_product) {
        return;
    }
    string filename = output_prefix + "_subst_model.txt";
    vector<string> kept;
    ifstream in(filename);
    string line;
    while (resume and getline(in, line)) {
        if (stoi(line) < sample_index) {
            kept.push_back(line);
        }
    }
    in.close();
    ofstream out(filename, ios::out|ios::trunc);
    for (const string &k : kept) {
        out << k << "\n";
    }
}

void Sampler::write_model() {
    if (model.branch_product) {
        return;
    }
    ofstream file(output_prefix + "_subst_model.txt", ios::out|ios::app);
    file << setprecision(numeric_limits<double>::max_digits10) << sample_index << " " << model.kappa;
    for (double p : model.pi) {
        file << " " << p;
    }
    for (double r : model.exchangeabilities) {
        file << " " << r;
    }
    file << " " << model.alpha << "\n";
}

void Sampler::load_states(vector<Node *> &leaves) {
    for (int i = 0; i < (int) leaves.size(); i++) {
        if (model.branch_product) {
            for (double x : data.derived_sites[i]) {
                leaves[i]->add_mutation(x);
            }
        } else {
            for (auto &q : data.site_states[i]) {
                leaves[i]->set_site(q.first, q.second);
            }
        }
    }
}

void Sampler::set_missing(vector<Node *> &leaves) {
    for (int i = 0; i < (int) leaves.size(); i++) {
        leaves[i]->missing_sites = data.missing_sites[i];
        leaves[i]->masked_intervals = data.masked_intervals[i];
    }
}

void Sampler::order_samples() {
    ordered_sample_nodes = vector<Node_ptr>(sample_nodes.begin(), sample_nodes.end());
    random_engine.seed(random_seed);
    shuffle(ordered_sample_nodes.begin(), ordered_sample_nodes.end(), random_engine);
}

void Sampler::build_singleton_arg() {
    arg = ARG(Ne, sequence_length);
    arg.model = model;
    set_augment();
    arg.column_base = data.column_base;
    arg.time_offset = tip_offset;
    arg.any_missing = data.any_missing;
    arg.unassayed_sites = data.unassayed_sites;
    if (recomb_map.coordinates.empty() and mut_map.coordinates.empty()) {
        arg.discretize(min(max(1.0, round(rho_unit/recomb_rate)), 100.0));
    } else {
        arg.discretize(recomb_map, mut_map, start, rho_unit/Ne, recomb_rate/Ne);
    }
    arg.build_singleton_arg(*ordered_sample_nodes.begin());
    arg.compute_rhos_thetas(recomb_rate, mut_rate, recomb_map, mut_map, start);
    for (const Node_ptr &s : sample_nodes) {
        for (auto &x : s->mutation_sites) {
            if (x.first >= 0 and x.first < sequence_length and arg.thetas[arg.get_index(x.first)] == 0) {
                cerr << "Error: the input has a variable site at position " << (long long) (start + x.first) << ", where the mutation rate is 0. " << endl;
                exit(1);
            }
        }
    }
    arg.masked = data.masked;
    arg.compute_assayed();
    vector<Node *> leaves(sample_nodes.size());
    for (const Node_ptr &s : sample_nodes) {
        leaves[s->index] = s.get();
    }
    set_entries(leaves);
}

void Sampler::set_entries(vector<Node *> &leaves) {
    arg.genotype_likelihoods.clear();
    for (const Genotype_entry &e : data.entries) {
        Genotype_likelihood g;
        g.pos = e.pos;
        g.leaves[0] = leaves[e.haplotypes[0]];
        g.leaves[1] = leaves[e.haplotypes[1]];
        g.alleles = e.alleles;
        copy(e.L, e.L + 16, g.L);
        copy(e.base, e.base + 4, g.base);
        for (Node *l : g.leaves) {
            if (!model.branch_product and l->get_state(g.pos) == 0) {
                l->set_site(g.pos, g.base[0]);
            }
        }
        arg.genotype_likelihoods.push_back(g);
    }
    arg.index_genotype_likelihoods();
    for (double x : data.entry_sites) {
        arg.mutation_sites.insert(x);
    }
    arg.index_missing(leaves);
    arg.fill_sites(leaves);
}

void Sampler::iterative_start() {
    start_log();
    start_model(false);
    build_singleton_arg();
    arg.augment = false;
    auto it = ordered_sample_nodes.begin();
    it++;
    Threader_smc threader = Threader_smc(bsp_c, tsp_q);
    while (it != ordered_sample_nodes.end()) {
        random_engine.seed(random_seed);
        threader.reset();
        arg.penalty = penalty;
        arg.ancestral_prob = polar;
        threader.thread(arg, *it);
        it++;
        random_seed = random_engine();
        write_log((int) arg.sample_nodes.size(), "initial_thread");
        int placed = (int) arg.sample_nodes.size();
        if ((placed & (placed - 1)) == 0 or it == ordered_sample_nodes.end()) {
            sweep_samples();
        }
    }
    arg.resample_genotypes();
    set_augment();
    if (arg.augment) {
        map<double, vector<Mutation_row>> drawn;
        arg.draw_mutations(nullptr, drawn, true);
        arg.redraw_histories();
    }
    cout << "orignal ARG length: " << arg.get_arg_length() << endl;
    arg.write_coordinates(output_prefix + "_coordinates.txt");
    write_output(output_prefix + "_start_" + to_string(sample_index) + ".bin");
}

void Sampler::sweep_samples() {
    Threader_smc threader = Threader_smc(bsp_c, tsp_q);
    vector<Node *> nodes(arg.sample_nodes.begin(), arg.sample_nodes.end());
    for (Node *n : nodes) {
        random_engine.seed(random_seed);
        threader.reset();
        threader.rethread_sample(arg, n);
        random_seed = random_engine();
    }
    arg.release_dead_nodes();
    write_log((int) arg.sample_nodes.size(), "sweep");
}

template <class T> static void put(ofstream &f, T x) {
    f.write(reinterpret_cast<const char *>(&x), sizeof(T));
}

static double quantile(const vector<double> &v, double q) {
    double h = q*(v.size() - 1);
    int lo = (int) floor(h);
    int hi = min(lo + 1, (int) v.size() - 1);
    return v[lo] + (h - lo)*(v[hi] - v[lo]);
}

static void summarize(const Tree &tree, int n, double Ne, double offset, double *stats, vector<int> &history) {
    vector<Node *> inner;
    vector<pair<Node *, Node *>> edges;
    double tbl = 0;
    for (auto &p : tree.parents) {
        if (p.second->index != -1) {
            tbl += (p.second->time - p.first->time)*Ne;
            edges.push_back({p.second, p.first});
        }
        if (!p.first->is_sample) {
            inner.push_back(p.first);
        }
    }
    sort(inner.begin(), inner.end(), compare_node());
    sort(edges.begin(), edges.end());
    vector<double> ages(inner.size());
    for (int i = 0; i < (int) inner.size(); i++) {
        ages[i] = (inner[i]->time + offset)*Ne;
    }
    stats[0] = tbl;
    stats[1] = quantile(ages, 0.25);
    stats[2] = quantile(ages, 0.5);
    stats[3] = quantile(ages, 0.75);
    vector<Node *> active(n);
    for (auto &p : tree.parents) {
        if (p.first->is_sample) {
            active[p.first->index] = p.first;
        }
    }
    history.clear();
    for (Node *u : inner) {
        auto e = lower_bound(edges.begin(), edges.end(), make_pair(u, (Node *) nullptr));
        int a = (int) (find(active.begin(), active.end(), e->second) - active.begin());
        int b = (int) (find(active.begin(), active.end(), (e + 1)->second) - active.begin());
        if (a > b) {
            swap(a, b);
        }
        history.push_back(b*(b - 1)/2 + a);
        active.erase(active.begin() + b);
        active.erase(active.begin() + a);
        active.push_back(u);
    }
}

void Sampler::refresh_summary() {
    int n = (int) arg.sample_nodes.size();
    Tree tree;
    int at = -2;
    map<double, Recombination>::iterator it;
    for (int j = 0; j < (int) log_positions.size(); j++) {
        if (!log_dirty[j]) {
            continue;
        }
        if (at == j - 1 and parts.empty()) {
            while (it->first <= log_positions[j]) {
                tree.forward_update(it->second);
                it++;
            }
        } else {
            tree = tree_at(log_positions[j]);
            it = arg.recombinations.upper_bound(log_positions[j]);
        }
        at = j;
        summarize(tree, n, arg.Ne, arg.time_offset, &log_stats[4*j], log_histories[j]);
        log_dirty[j] = 0;
        log_changed[j] = 1;
    }
}

static void append_number(string &line, double v) {
    char buffer[32];
    auto r = to_chars(buffer, buffer + 32, v);
    line.append(buffer, r.ptr);
}

void Sampler::write_summary_row() {
    string line = to_string(moves_done) + "\t" + to_string(record_count());
    for (double v : log_stats) {
        line += '\t';
        append_number(line, v);
    }
    summary_file << line << '\n';
}

void Sampler::write_trees_row() {
    put(trees_file, (int64_t) moves_done);
    put(trees_file, (int32_t) count(log_changed.begin(), log_changed.end(), 1));
    for (int j = 0; j < (int) log_positions.size(); j++) {
        if (log_changed[j]) {
            put(trees_file, (int32_t) j);
            for (int c : log_histories[j]) {
                if (code_width == 2) {
                    put(trees_file, (uint16_t) c);
                } else {
                    put(trees_file, (uint32_t) c);
                }
            }
            log_changed[j] = 0;
        }
    }
}

void Sampler::start_summary(bool resume) {
    if (thin_log == 0) {
        return;
    }
    int n = (int) arg.sample_nodes.size();
    code_width = n*(n - 1)/2 - 1 < 65536 ? 2 : 4;
    log_positions.clear();
    for (int j = 0; j < thin_log_pos; j++) {
        log_positions.push_back((j + 0.5)*arg.sequence_length/thin_log_pos);
    }
    log_stats.assign(4*thin_log_pos, 0);
    log_histories.assign(thin_log_pos, {});
    log_dirty.assign(thin_log_pos, 1);
    log_changed.assign(thin_log_pos, 0);
    refresh_summary();
    string summary_name = output_prefix + "_summary.log", trees_name = output_prefix + "_summary_trees.bin";
    if (resume) {
        ifstream text(summary_name);
        string line;
        long long offset = 0;
        while (getline(text, line) and (line[0] == '#' or line[0] == 's' or stoll(line) <= moves_done)) {
            offset += line.size() + 1;
        }
        text.close();
        filesystem::resize_file(summary_name, offset);
        ifstream in(trees_name, ios::binary);
        offset = 4*sizeof(int64_t) + (1 + thin_log_pos)*sizeof(double);
        long long entry = sizeof(int32_t) + (n - 1)*code_width;
        in.seekg(offset);
        int64_t iteration;
        while (in.read(reinterpret_cast<char *>(&iteration), sizeof(int64_t)) and iteration <= moves_done) {
            int32_t m;
            in.read(reinterpret_cast<char *>(&m), sizeof(int32_t));
            offset += sizeof(int64_t) + sizeof(int32_t) + m*entry;
            in.seekg(offset);
        }
        in.close();
        filesystem::resize_file(trees_name, offset);
        summary_file.open(summary_name, ios::app);
        trees_file.open(trees_name, ios::binary | ios::app);
        fill(log_changed.begin(), log_changed.end(), 0);
    } else {
        summary_file.open(summary_name, ios::trunc);
        string line = "# positions:";
        for (double x : log_positions) {
            line += ' ';
            append_number(line, x);
        }
        line += "\nstate\trecombinations";
        for (int j = 0; j < thin_log_pos; j++) {
            for (string s : {"tbl_", "q25_", "q50_", "q75_"}) {
                line += "\t" + s + to_string(j);
            }
        }
        summary_file << line << '\n';
        write_summary_row();
        summary_file.flush();
        trees_file.open(trees_name, ios::binary | ios::trunc);
        for (int64_t h : {(int64_t) thin_log_pos, (int64_t) n, (int64_t) thin_log, (int64_t) code_width}) {
            put(trees_file, h);
        }
        put(trees_file, arg.sequence_length);
        for (double x : log_positions) {
            put(trees_file, x);
        }
        write_trees_row();
        trees_file.flush();
    }
}

static uint64_t mix(uint64_t z) {
    z += 0x9E3779B97F4A7C15ULL;
    z = (z ^ (z >> 30))*0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27))*0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

struct Stream_seed {
    using result_type = uint32_t;
    uint64_t state;

    template <class It> void generate(It b, It e) {
        for (; b != e; ++b, state += 0x9E3779B97F4A7C15ULL) {
            *b = (uint32_t) mix(state);
        }
    }
};

static uint64_t draw64() {
    uint64_t hi = random_engine();
    return hi << 32 | random_engine();
}

static Recombination edge_record(const Tree &tree) {
    set<Branch> branches;
    for (auto &p : tree.parents) {
        branches.insert(Branch(p.first, p.second));
    }
    Recombination r(set<Branch>(), branches);
    // position 0 marks the first record of a map, which builds a whole tree (Tree::forward_update asserts it)
    r.set_pos(0);
    return r;
}

static Recombination end_record() {
    Recombination r({}, {});
    r.set_pos(INT_MAX);
    return r;
}

template <class M> static void append_map(M &left, M &right) {
    if (left.size() < right.size()) {
        auto hint = right.begin();
        for (auto it = left.begin(); it != left.end();) {
            right.insert(hint, left.extract(it++));
        }
        left.swap(right);
    } else {
        for (auto it = right.begin(); it != right.end();) {
            left.insert(left.end(), right.extract(it++));
        }
    }
}

static const int anchor_gap = 16;

thread_local vector<map<double, Recombination>::node_type> spare_records;

static void put_record(map<double, Recombination> &w, double x, const Recombination &r) {
    if (spare_records.empty()) {
        w.emplace_hint(w.end(), x, r);
        return;
    }
    auto nh = move(spare_records.back());
    spare_records.pop_back();
    nh.key() = x;
    nh.mapped() = r;
    w.insert(w.end(), move(nh));
}

static void spare_all(map<double, Recombination> &w) {
    while (!w.empty() and spare_records.size() < 4096) {
        spare_records.push_back(w.extract(w.begin()));
    }
    w.clear();
}

static Tree tree_of(const Version &v, double x) {
    auto a = prev(upper_bound(v.anchors.begin(), v.anchors.end(), x, [](double y, const pair<double, shared_ptr<Tree>> &e) { return y < e.first; }));
    Tree tree = *a->second;
    auto it = upper_bound(v.records.begin(), v.records.end(), a->first, [](double y, const pair<double, shared_ptr<Recombination>> &e) { return y < e.first; });
    for (; it != v.records.end() and it->first <= x; ++it) {
        tree.forward_update(*it->second);
    }
    return tree;
}

int Sampler::part_of(double x) {
    return (int) (upper_bound(parts.begin(), parts.end(), x, [](double v, const Window &w) { return v < w.lo; }) - parts.begin()) - 1;
}

void Sampler::make_parts() {
    double L = arg.sequence_length;
    vector<double> cuts;
    for (double x = part_length; x < L; x += part_length) {
        double c = arg.coordinates[arg.get_index(x)];
        if (c > 0 and (cuts.empty() or c > cuts.back())) {
            cuts.push_back(c);
        }
    }
    parts.assign(cuts.size() + 1, Window());
    for (size_t q = 0; q < parts.size(); q++) {
        parts[q].lo = q == 0 ? 0 : cuts[q - 1];
        parts[q].hi = q < cuts.size() ? cuts[q] : L;
    }
    part_state.assign(parts.size(), Part_state());
    arg.get_tree_at(0);
    vector<map<double, Recombination>::iterator> from(parts.size() + 1);
    for (size_t q = 0; q < parts.size(); q++) {
        from[q] = q == 0 ? arg.recombinations.begin() : arg.recombinations.upper_bound(parts[q].lo);
    }
    from[parts.size()] = arg.recombinations.end();
    vector<shared_ptr<Version>> made(parts.size());
    parallel((int) parts.size(), [&](int, int q) {
        made[q] = make_shared<Version>();
        double lo = parts[q].lo;
        Tree tree = arg.get_tree_at(lo);
        made[q]->anchors.push_back({lo, make_shared<Tree>(tree)});
        int count = 0;
        for (auto it = from[q]; it != from[q + 1]; ++it) {
            if (it->first > lo) {
                tree.forward_update(it->second);
                if (++count % anchor_gap == 0 and it->first < L) {
                    made[q]->anchors.push_back({it->first, make_shared<Tree>(tree)});
                }
            }
        }
    });
    parallel((int) parts.size(), [&](int, int q) {
        for (auto it = from[q]; it != from[q + 1]; ++it) {
            made[q]->records.push_back({it->first, make_shared<Recombination>(move(it->second))});
        }
        part_state[q].current = move(made[q]);
    });
    arg.recombinations.clear();
    arg.anchors.clear();
}

void Sampler::assemble() {
    for (Window &w : parts) {
        append_map(arg.recombinations, w.records);
    }
    arg.anchors_changed(0, INT_MAX);
}

Tree Sampler::tree_at(double x) {
    if (parts.empty()) {
        return arg.get_tree_at(x);
    }
    return tree_of(*part_state[part_of(x)].current, x);
}

long long Sampler::record_count() {
    long long n = (long long) arg.recombinations.size() - 2;
    for (Part_state &p : part_state) {
        n += (long long) p.current->records.size();
    }
    return n;
}

void Sampler::parallel(int n, const function<void(int, int)> &f) {
    if (threads <= 1) {
        mt19937 engine = random_engine;
        int counter = TSP::counter;
        random_engine = mt19937();
        TSP::counter = 0;
        for (int k = 0; k < n; k++) {
            f(0, k);
        }
        random_engine = engine;
        TSP::counter = counter;
        return;
    }
    unique_lock<mutex> call(pool_call, try_to_lock);
    if (!call.owns_lock()) {
        atomic<int> next(0);
        vector<thread> own;
        for (int t = 0; t < threads; t++) {
            own.emplace_back([&, t]() {
                for (int k = next++; k < n; k = next++) {
                    f(t, k);
                }
            });
        }
        for (thread &p : own) {
            p.join();
        }
        return;
    }
    if (pool.empty()) {
        pool_threads = vector<Pool_thread>(threads);
        for (int t = 0; t < threads; t++) {
            pool.emplace_back([this, t]() {
                Pool_thread &p = pool_threads[t];
                long long seen = 0;
                while (true) {
                    {
                        unique_lock<mutex> lock(p.lock);
                        p.start.wait(lock, [&]() { return p.round != seen; });
                        seen = p.round;
                        if (pool_stop) {
                            return;
                        }
                    }
                    const function<void(int, int)> &task = *pool_task;
                    int count = pool_n;
                    random_engine = mt19937();
                    TSP::counter = 0;
                    for (int k = pool_next++; k < count; k = pool_next++) {
                        task(t, k);
                    }
                    if (--pool_active == 0) {
                        lock_guard<mutex> lock(pool_lock);
                        pool_done.notify_one();
                    }
                }
            });
        }
    }
    pool_task = &f;
    pool_n = n;
    pool_next = 0;
    pool_active = min(n, threads);
    wake(pool_active);
    unique_lock<mutex> lock(pool_lock);
    pool_done.wait(lock, [&]() { return pool_active == 0; });
}

void Sampler::wake(int count) {
    pool_round++;
    for (int t = 0; t < count; t++) {
        {
            lock_guard<mutex> lock(pool_threads[t].lock);
            pool_threads[t].round = pool_round;
        }
        pool_threads[t].start.notify_one();
    }
}

void Sampler::attempt(Threader_smc &threader, ARG &a, Round_log &out) {
    threader.reset();
    a.penalty = penalty;
    a.ancestral_prob = polar;
    threader.exact_internal_rethread(a, a.sample_uniform_cut());
    a.clear_remove_info();
    if (log_moves) {
        out.moves.push_back({threader.log_cut, threader.log_rest, threader.accepted});
    }
    if (threader.accepted) {
        out.changed.push_back({a.start, a.end});
    }
}

void Sampler::write_round(Round_log &out) {
    for (auto &[log_cut, log_rest, accepted] : out.moves) {
        if (!moves_file.is_open()) {
            moves_file.open(output_prefix + "_moves.bin", ios::binary | ios::app);
        }
        moves_file.write(reinterpret_cast<const char *>(&log_cut), sizeof(double));
        moves_file.write(reinterpret_cast<const char *>(&log_rest), sizeof(double));
        moves_file.write(&accepted, 1);
    }
    for (auto &[lo, hi] : out.changed) {
        for (auto j = lower_bound(log_positions.begin(), log_positions.end(), lo); j != log_positions.end() and *j <= hi; j++) {
            log_dirty[j - log_positions.begin()] = 1;
        }
    }
    out.moves.clear();
    out.changed.clear();
}

void Sampler::keep(Update &u, ARG &a) {
    Site_copy c;
    Site_table &st = *a.site_table;
    if (a.augment or !a.genotype_likelihoods.empty()) {
        vector<double> &ts = Node::table_sites;
        for (int i = (int) (lower_bound(ts.begin(), ts.end(), u.s) - ts.begin()); i < (int) ts.size() and ts[i] < u.e; i++) {
            c.sites.push_back({i, st.sites[i]});
        }
        for (int b = a.get_index(u.s), last = a.get_index(u.e); b < last; b++) {
            c.bins.push_back({b, st.bins[b]});
            if (a.augment) {
                c.exceptions.push_back({b, st.exception_sites[b]});
            }
        }
    }
    if (!a.augment and !Threader_smc::no_data) {
        int K = (int) a.model.rates.size(), hi = (int) (a.site_at(u.e) - a.site_list.begin());
        c.full_lo = (int) (a.site_at(u.s) - a.site_list.begin());
        for (int i = c.full_lo; i < hi; i++) {
            c.full_stamp.push_back(st.full_stamp[i]);
            for (int k = 0; k < K; k++) {
                c.full_in.push_back(st.full_stamp[i] == a.model.stamp ? st.full_in[i*K + k] : vector<Msg>());
                c.full_empty.push_back(st.full_empty[i*K + k]);
            }
        }
    }
    u.sites = move(c);
    u.times.clear();
}

void Sampler::restore(Update &u) {
    for (auto it = u.times.rbegin(); it != u.times.rend(); ++it) {
        it->first->time = it->second;
    }
    Site_table &st = *arg.site_table;
    Site_copy &c = u.sites;
    for (auto &[i, site] : c.sites) {
        st.sites[i] = move(site);
    }
    for (auto &[b, sites] : c.bins) {
        st.bins[b] = move(sites);
    }
    for (auto &[b, list] : c.exceptions) {
        st.exception_sites[b] = move(list);
    }
    int K = (int) arg.model.rates.size();
    for (int j = 0; j < (int) c.full_stamp.size(); j++) {
        int i = c.full_lo + j;
        st.full_stamp[i] = c.full_stamp[j];
        for (int k = 0; k < K; k++) {
            if (c.full_stamp[j] == arg.model.stamp) {
                st.full_in[i*K + k] = move(c.full_in[j*K + k]);
            }
            st.full_empty[i*K + k] = c.full_empty[j*K + k];
        }
    }
    u.sites = Site_copy();
    u.times.clear();
}

uint64_t Sampler::fingerprint(int p) {
    uint64_t h = 1469598103934665603ULL;
    auto add = [&](const void *x, size_t n) {
        const unsigned char *b = (const unsigned char *) x;
        for (size_t i = 0; i < n; i++) {
            h = (h ^ b[i])*1099511628211ULL;
        }
    };
    auto add_branch = [&](const Branch &b) {
        add(&b.lower_node, sizeof(Node *));
        add(&b.upper_node, sizeof(Node *));
    };
    auto add_site = [&](const Site &s) {
        add(s.leaf.data(), s.leaf.size());
        for (auto &e : s.inner) {
            add(&e.first, sizeof(Node *));
            add(&e.second, 1);
        }
        for (const Mutation_row &m : s.rows) {
            add_branch(m.branch);
            add(&m.state, sizeof(int));
            add(&m.informed, 1);
            add(&m.time, sizeof(double));
        }
        add(&s.rate, sizeof(double));
    };
    Window &w = parts[p];
    for (auto &[x, shared] : part_state[p].current->records) {
        const Recombination &r = *shared;
        add(&x, sizeof(double));
        add(&r.pos, sizeof(double));
        add(&r.start_time, sizeof(double));
        add(&r.deleted_node, sizeof(Node *));
        add(&r.inserted_node, sizeof(Node *));
        for (const Branch *b : {&r.source_branch, &r.target_branch, &r.source_sister_branch, &r.source_parent_branch, &r.recombined_branch, &r.merging_branch, &r.lower_transfer_branch, &r.upper_transfer_branch}) {
            add_branch(*b);
        }
        for (const Branch &b : r.deleted_branches) {
            add_branch(b);
        }
        for (const Branch &b : r.inserted_branches) {
            add_branch(b);
        }
        if (r.inserted_node != nullptr) {
            add(&r.inserted_node->time, sizeof(double));
        }
    }
    Site_table &st = *arg.site_table;
    vector<double> &ts = Node::table_sites;
    for (size_t i = lower_bound(ts.begin(), ts.end(), w.lo) - ts.begin(); i < ts.size() and ts[i] < w.hi; i++) {
        add_site(st.sites[i]);
    }
    for (int b = arg.get_index(w.lo); b < arg.get_index(w.hi); b++) {
        for (auto &[x, s] : st.bins[b]) {
            add(&x, sizeof(double));
            add_site(s);
        }
        if (!st.exception_sites.empty()) {
            for (auto &e : st.exception_sites[b]) {
                add(&e.first, sizeof(double));
                add(&e.second, sizeof(int));
            }
        }
    }
    if (!st.full_stamp.empty()) {
        int K = (int) arg.model.rates.size();
        int lo = (int) (arg.site_at(w.lo) - arg.site_list.begin()), hi = (int) (arg.site_at(w.hi) - arg.site_list.begin());
        for (int i = lo; i < hi; i++) {
            add(&st.full_stamp[i], sizeof(int));
            for (int k = 0; k < K and st.full_stamp[i] == arg.model.stamp; k++) {
                for (const Msg &m : st.full_in[i*K + k]) {
                    add(m.data(), sizeof(Msg));
                }
                add(&st.full_empty[i*K + k], sizeof(double));
            }
        }
    }
    return h;
}

void Sampler::push_ready(int u) {
    if (!at(u).queued) {
        at(u).queued = true;
        ready.push(u);
    }
}

void Sampler::reserve(int u) {
    Update &U = at(u);
    unreserve(u);
    for (int q = U.first; q <= U.last; q++) {
        part_state[q].reserved.push_back(u);
    }
    U.reserved_first = U.first;
    U.reserved_last = U.last;
}

void Sampler::unreserve(int u) {
    Update &U = at(u);
    for (int q = U.reserved_first; q >= 0 and q <= U.reserved_last; q++) {
        vector<int> &v = part_state[q].reserved;
        v.erase(find(v.begin(), v.end(), u));
    }
    U.reserved_first = U.reserved_last = -1;
}

static thread_local vector<int> to_wake, to_unblock;

bool Sampler::new_allowed() {
    return low < block_size and next_new < block_size and waiting < waiting_per_core*threads;
}

int Sampler::pick() {
    int u;
    if (!ready.empty()) {
        u = ready.top();
        ready.pop();
        at(u).queued = false;
        waiting--;
    } else {
        u = next_new++;
    }
    at(u).state = RUNNING;
    return u;
}

void Sampler::hand_out(bool new_numbers) {
    while (!idle_workers.empty() and (!ready.empty() or (new_numbers and new_allowed()))) {
        int t = idle_workers.back();
        idle_workers.pop_back();
        {
            lock_guard<mutex> l(work_lock[t]);
            given[t] = pick();
        }
        to_wake.push_back(t);
    }
}

void Sampler::unblock(Update &U) {
    to_unblock.insert(to_unblock.end(), U.blocked.begin(), U.blocked.end());
    U.blocked.clear();
}

void Sampler::wake_up() {
    for (int t : to_wake) {
        work_ready[t].notify_one();
    }
    for (int b : to_unblock) {
        parts_changed[b].notify_one();
    }
    to_wake.clear();
    to_unblock.clear();
}

void Sampler::give_back(int t, int u, int dep) {
    Update &U = at(u);
    for (int q = U.first; q <= U.last and part_state[q].holder == u; q++) {
        part_state[q].holder = -1;
    }
    U.seen.clear();
    reserve(u);
    U.state = WAITING;
    U.stop = false;
    U.dep = dep;
    waiting++;
    if (at(dep).state == WRITTEN) {
        push_ready(u);
    } else {
        at(dep).waiters.push_back(u);
    }
    unblock(U);
    if (!ready.empty() or new_allowed()) {
        given[t] = pick();
    }
    hand_out(false);
}

void Sampler::walk(int u) {
    Update &U = at(u);
    vector<shared_ptr<Version>> &seen = U.seen;
    double L = arg.sequence_length;
    double x = uniform_random()*L;
    int p = part_of(x);
    long long epoch = takebacks.load();
    seen.assign(1, atomic_load(&part_state[p].current));
    U.first = U.last = p;
    auto part = [&](int q) -> vector<pair<double, shared_ptr<Recombination>>> & {
        if (q < U.first) {
            seen.insert(seen.begin(), atomic_load(&part_state[q].current));
            U.first = q;
        } else if (q > U.last) {
            seen.push_back(atomic_load(&part_state[q].current));
            U.last = q;
        }
        if (takebacks.load() != epoch) {
            throw Walk_again();
        }
        return seen[q - U.first]->records;
    };
    auto after = [](double y, const pair<double, shared_ptr<Recombination>> &e) { return y < e.first; };
    Tree tree = tree_of(*seen[0], x);
    Branch b;
    double t;
    tie(b, t) = tree.sample_uniform_cut_point();
    while (t == b.lower_node->time or t == b.upper_node->time) {
        tie(b, t) = tree.sample_uniform_cut_point();
    }
    Node *root = arg.root.get();
    int k = p, n = 0;
    long i = upper_bound(part(k).begin(), part(k).end(), x, after) - part(k).begin() - 1;
    Branch right = b;
    while (true) {
        if (i < 0) {
            k--;
            i = (long) part(k).size() - 1;
            continue;
        }
        U.s = part(k)[i].first;
        Recombination &r = *part(k)[i].second;
        Branch left = r.trace_backward(t, right);
        if (left == Branch() or left.upper_node == root) {
            break;
        }
        if (left.upper_node == r.deleted_node and right.upper_node == r.inserted_node) {
            if (uniform_random() < ARG::stop_prob(n)) {
                break;
            }
        } else {
            n++;
        }
        right = left;
        --i;
    }
    k = p;
    n = 0;
    i = upper_bound(part(k).begin(), part(k).end(), x, after) - part(k).begin();
    Branch left = b;
    while (true) {
        if (i == (long) part(k).size()) {
            k++;
            i = 0;
            continue;
        }
        U.e_key = part(k)[i].first;
        U.e = min(U.e_key, L);
        Recombination &r = *part(k)[i].second;
        right = r.trace_forward(t, left);
        if (right == Branch() or right.upper_node == root) {
            break;
        }
        if (left.upper_node == r.deleted_node and right.upper_node == r.inserted_node) {
            if (uniform_random() < ARG::stop_prob(n)) {
                break;
            }
        } else {
            n++;
        }
        left = right;
        ++i;
    }
}

Take_result Sampler::take(int t, int u) {
    Update &U = at(u);
    unique_lock<mutex> g(lock);
    Take_result result = TAKEN;
    while (true) {
        int j = -1;
        for (int q = U.first; q <= U.last; q++) {
            Part_state &P = part_state[q];
            if (P.holder >= 0 and P.holder < u) {
                j = max(j, P.holder);
            }
            for (int r : P.reserved) {
                if (r < u) {
                    j = max(j, r);
                }
            }
        }
        if (j >= 0) {
            give_back(t, u, j);
            result = WAITS;
            break;
        }
        vector<int> members;
        auto add = [&](int m) {
            if (find(members.begin(), members.end(), m) == members.end()) {
                members.push_back(m);
            }
        };
        for (int q = U.first; q <= U.last; q++) {
            Part_state &P = part_state[q];
            if (P.holder > u) {
                add(P.holder);
            }
            for (auto &e : P.touched) {
                if (e.first > u) {
                    add(e.first);
                }
            }
        }
        for (size_t i = 0; i < members.size(); i++) {
            Update &M = at(members[i]);
            for (int q = M.first; M.state == WRITTEN and q <= M.last; q++) {
                Part_state &Q = part_state[q];
                if (Q.holder > members[i]) {
                    add(Q.holder);
                }
                for (auto &e : Q.touched) {
                    if (e.first > members[i]) {
                        add(e.first);
                    }
                }
            }
        }
        bool busy = false;
        for (int m : members) {
            Update &M = at(m);
            if (M.state == RUNNING) {
                busy = true;
                M.blocked.push_back(t);
                if (!M.stop) {
                    M.stop = true;
                    M.stopper = u;
                } else if (M.stopper > u) {
                    M.stopper = u;
                }
            }
        }
        if (busy) {
            reserve(u);
            parts_changed[t].wait(g);
            continue;
        }
        if (!members.empty()) {
            sort(members.rbegin(), members.rend());
            for (int m : members) {
                Update &M = at(m);
                for (int q = M.first; q <= M.last; q++) {
                    Part_state &Q = part_state[q];
                    assert(Q.touched.back().first == m);
                    atomic_store(&Q.current, Q.touched.back().second);
                    Q.touched.pop_back();
                }
                restore(M);
#ifndef NDEBUG
                for (int q = M.first; q <= M.last; q++) {
                    if (fingerprint(q) != M.prints[q - M.first]) {
                        cerr << "Error: part " << q << " differs after taking back update " << block_begin + m << endl;
                        exit(1);
                    }
                }
#endif
                M.state = WAITING;
                M.dep = u;
                U.waiters.push_back(m);
                reserve(m);
                waiting++;
                dropped.insert(dropped.end(), make_move_iterator(M.nodes.begin()), make_move_iterator(M.nodes.end()));
                M.nodes.clear();
                M.log = Round_log();
                M.made = 0;
            }
            takebacks++;
            continue;
        }
        bool changed = false;
        for (int q = U.first; q <= U.last; q++) {
            changed = changed or part_state[q].current != U.seen[q - U.first];
        }
        if (changed) {
            reserve(u);
            result = WALK_AGAIN;
            break;
        }
        unreserve(u);
        for (int q = U.first; q <= U.last; q++) {
            part_state[q].holder = u;
        }
        U.lowest = u == low;
        break;
    }
    g.unlock();
    wake_up();
    return result;
}

void Sampler::run_update(int t, int u) {
    Update &U = at(u);
    ARG &a = thread_args[t];
    Threader_smc &threader = *thread_threaders[t];
    uint64_t key = mix(stream_key + (uint64_t) (block_begin + u));
    auto seed = [&]() {
        Stream_seed s = {key};
        random_engine.seed(s);
    };
    Take_result r = WALK_AGAIN;
    while (r == WALK_AGAIN) {
        seed();
        try {
            walk(u);
        } catch (Walk_again &) {
            continue;
        }
        r = take(t, u);
    }
    if (r == WAITS) {
        return;
    }
#ifndef NDEBUG
    U.prints.clear();
    for (int q = U.first; q <= U.last; q++) {
        U.prints.push_back(fingerprint(q));
    }
#endif
    auto after = [](double y, const pair<double, shared_ptr<Recombination>> &e) { return y < e.first; };
    map<double, Recombination> &w = a.recombinations;
    double from = -1;
    if (U.s > 0) {
        double pos_lo = arg.coordinates[arg.get_index(U.s) - 1];
        const vector<pair<double, shared_ptr<Tree>>> &an = U.seen[0]->anchors;
        auto it = prev(upper_bound(an.begin(), an.end(), pos_lo, [](double y, const pair<double, shared_ptr<Tree>> &e) { return y < e.first; }));
        from = it->first;
        w.emplace_hint(w.end(), from, edge_record(*it->second));
    }
    for (shared_ptr<Version> &v : U.seen) {
        for (auto it = upper_bound(v->records.begin(), v->records.end(), from, after); it != v->records.end() and it->first <= U.e_key; ++it) {
            put_record(w, it->first, *it->second);
        }
    }
    if (U.e_key < INT_MAX) {
        w.emplace_hint(w.end(), INT_MAX, end_record());
    }
    a.window_lo = max(from, 0.0);
    a.window_hi = a.sequence_length;
    if (!U.lowest) {
        keep(U, a);
    }
    seed();
    size_t owned = a.node_owner.size();
    TSP::counter = block_base;
    U.log = Round_log();
    stop_flag = &U.stop;
    time_journal = U.lowest ? nullptr : &U.times;
    bool stopped = false;
    try {
        attempt(threader, a, U.log);
    } catch (Stopped &) {
        stopped = true;
    }
    stop_flag = nullptr;
    time_journal = nullptr;
    U.made = TSP::counter - block_base;
    U.nodes.assign(make_move_iterator(a.node_owner.begin() + owned), make_move_iterator(a.node_owner.end()));
    a.node_owner.resize(owned);
    if (stopped) {
        U.nodes.insert(U.nodes.end(), threader.tsp.node_owner.begin(), threader.tsp.node_owner.end());
        threader.tsp.node_owner.clear();
        a.clear_remove_info();
        a.keep_histories();
        spare_all(a.recombinations);
        a.anchors.clear();
        a.anchor_dirty.clear();
        restore(U);
        unique_lock<mutex> g(lock);
        dropped.insert(dropped.end(), make_move_iterator(U.nodes.begin()), make_move_iterator(U.nodes.end()));
        U.nodes.clear();
#ifndef NDEBUG
        for (int q = U.first; q <= U.last; q++) {
            if (fingerprint(q) != U.prints[q - U.first]) {
                cerr << "Error: part " << q << " differs after stopping update " << block_begin + u << endl;
                exit(1);
            }
        }
#endif
        give_back(t, u, U.stopper);
        g.unlock();
        wake_up();
        return;
    }
    assert(a.edge == 0 and a.stretch == U.e - U.s);
    if (!a.anchor_dirty.empty()) {
        a.rebuild_anchors();
        vector<shared_ptr<Tree>> lo_trees;
        for (int q = U.first; q <= U.last; q++) {
            lo_trees.push_back(U.s <= parts[q].lo and parts[q].lo < U.e ? make_shared<Tree>(a.get_tree_at(parts[q].lo)) : nullptr);
        }
        auto work_record = w.lower_bound(U.s);
        for (int q = U.first; q <= U.last; q++) {
            const Version &old = *U.seen[q - U.first];
            auto v = make_shared<Version>();
            double lo = parts[q].lo, hi = q + 1 < (int) parts.size() ? parts[q].hi : numeric_limits<double>::infinity();
            auto it = old.records.begin();
            for (; it != old.records.end() and it->first < U.s; ++it) {
                v->records.push_back(*it);
            }
            for (; work_record != w.end() and work_record->first <= U.e_key and work_record->first <= hi; ++work_record) {
                v->records.push_back({work_record->first, make_shared<Recombination>(move(work_record->second))});
            }
            for (it = upper_bound(it, old.records.end(), U.e_key, after); it != old.records.end(); ++it) {
                v->records.push_back(*it);
            }
            auto an = old.anchors.begin();
            for (; an != old.anchors.end() and an->first < U.s; ++an) {
                v->anchors.push_back(*an);
            }
            if (lo_trees[q - U.first] != nullptr) {
                v->anchors.push_back({lo, move(lo_trees[q - U.first])});
            }
            for (auto wa = a.anchors.lower_bound(U.s); wa != a.anchors.end() and wa->first < U.e; ++wa) {
                if (wa->first > lo and wa->first <= hi) {
                    v->anchors.push_back({wa->first, make_shared<Tree>(move(wa->second))});
                }
            }
            for (; an != old.anchors.end(); ++an) {
                if (an->first >= U.e) {
                    v->anchors.push_back(*an);
                }
            }
            U.seen[q - U.first] = move(v);
        }
    }
    spare_all(w);
    a.anchors.clear();
    write_update(u);
}

void Sampler::write_update(int u) {
    Update &U = at(u);
    vector<shared_ptr<Version>> fresh;
    fresh.swap(U.seen);
    vector<shared_ptr<Version>> trash;
    vector<Site_copy> freed;
    unique_lock<mutex> g(lock);
    U.stop = false;
    for (int q = U.first; q <= U.last; q++) {
        Part_state &P = part_state[q];
        P.holder = -1;
        P.touched.push_back({u, atomic_exchange(&P.current, fresh[q - U.first])});
    }
    fresh.clear();
    U.state = WRITTEN;
    for (int w : U.waiters) {
        if (at(w).state == WAITING and at(w).dep == u) {
            push_ready(w);
        }
    }
    U.waiters.clear();
    while (low < block_size and at(low).state == WRITTEN) {
        Update &F = at(low);
        for (int q = F.first; q <= F.last; q++) {
            vector<pair<int, shared_ptr<Version>>> &v = part_state[q].touched;
            trash.push_back(move(v.front().second));
            v.erase(v.begin());
        }
        freed.push_back(move(F.sites));
        F.times.clear();
        F.prints.clear();
        low++;
    }
    unblock(U);
    hand_out(false);
    if (low == block_size) {
        block_done.notify_all();
    }
    g.unlock();
    wake_up();
    trash.clear();
    freed.clear();
}

void Sampler::work(int t) {
    int u = -1;
    while (true) {
        if (u < 0) {
            unique_lock<mutex> g(lock);
            if (!ready.empty() or new_allowed()) {
                u = pick();
                hand_out(false);
                g.unlock();
                wake_up();
            } else {
                idle_workers.push_back(t);
                if (low == block_size and (int) idle_workers.size() == threads) {
                    block_done.notify_all();
                }
                g.unlock();
                unique_lock<mutex> l(work_lock[t]);
                work_ready[t].wait(l, [&]() { return given[t] >= 0 or shutdown; });
                if (given[t] < 0) {
                    return;
                }
                u = given[t];
                given[t] = -1;
            }
        }
        run_update(t, u);
        u = given[t];
        given[t] = -1;
    }
}

void Sampler::run_block(long long from, int n) {
    if (parts.empty()) {
        make_parts();
    }
    if (thread_args.empty()) {
        arg.site_at(0);
        ARG held;
        auto set_aside = [&]() {
            held.node_owner.swap(arg.node_owner);
            held.dead_nodes.swap(arg.dead_nodes);
            held.node_set.swap(arg.node_set);
            held.read_rows.swap(arg.read_rows);
            held.read_rates.swap(arg.read_rates);
            held.joint_cache.swap(arg.joint_cache);
        };
        set_aside();
        thread_args.resize(threads);
        parallel(threads, [&](int, int k) { thread_args[k] = arg; });
        set_aside();
        for (ARG &a : thread_args) {
            a.anchor_step = anchor_gap;
            a.anchor_dirty.clear();
        }
        for (int t = 0; t < threads; t++) {
            thread_threaders.push_back(make_unique<Threader_smc>(bsp_c, tsp_q));
        }
        work_ready = vector<condition_variable>(threads);
        parts_changed = vector<condition_variable>(threads);
        work_lock = vector<mutex>(threads);
        given.assign(threads, -1);
        for (int t = 0; t < threads; t++) {
            workers.emplace_back([this, t]() { work(t); });
        }
    }
    if (!arg.augment and !Threader_smc::no_data) {
        arg.size_messages();
    }
    for (ARG &a : thread_args) {
        a.model = arg.model;
    }
    {
        unique_lock<mutex> g(lock);
        block_done.wait(g, [&]() { return (int) idle_workers.size() == threads; });
        updates.clear();
        for (int u = 0; u < n; u++) {
            updates.push_back(make_unique<Update>());
        }
        block_begin = from;
        block_base = TSP::counter;
        next_new = low = waiting = 0;
        block_size = n;
        hand_out(true);
        g.unlock();
        wake_up();
        g.lock();
        block_done.wait(g, [&]() { return low == block_size and (int) idle_workers.size() == threads; });
        block_size = 0;
    }
    int made = 0;
    for (int u = 0; u < n; u++) {
        Update &U = at(u);
        write_round(U.log);
        arg.node_owner.insert(arg.node_owner.end(), make_move_iterator(U.nodes.begin()), make_move_iterator(U.nodes.end()));
        made += U.made;
    }
    arg.node_owner.insert(arg.node_owner.end(), make_move_iterator(dropped.begin()), make_move_iterator(dropped.end()));
    dropped.clear();
    arg.start = at(n - 1).s;
    arg.end = at(n - 1).e;
    updates.clear();
    TSP::counter = block_base + made;
}

Sampler::~Sampler() {
    {
        lock_guard<mutex> g(lock);
        shutdown = true;
    }
    for (int t = 0; t < (int) workers.size(); t++) {
        lock_guard<mutex> l(work_lock[t]);
        work_ready[t].notify_one();
    }
    for (thread &w : workers) {
        w.join();
    }
    pool_stop = true;
    wake((int) pool.size());
    for (thread &p : pool) {
        p.join();
    }
}

void Sampler::run_moves(Threader_smc &threader, int num_moves) {
    arg.threads = max(threads, 1);
    arg.parallel = [this](int n, const function<void(int, int)> &f) { parallel(n, f); };
    if (threads == 0) {
        Round_log log;
        for (int moves = 0; moves < num_moves; moves++) {
            attempt(threader, arg, log);
            moves_done += 1;
            write_round(log);
            if (thin_log > 0 and moves_done % thin_log == 0) {
                refresh_summary();
                write_summary_row();
                write_trees_row();
            }
        }
        arg.release_dead_nodes();
        if (arg.augment) {
            arg.redraw_histories();
        }
        update_model();
        return;
    }
    if (!parts.empty()) {
        parallel((int) parts.size(), [&](int, int q) {
            vector<pair<double, shared_ptr<Recombination>>> &records = part_state[q].current->records;
            if (records.empty()) {
                return;
            }
            auto it = arg.recombinations.find(records.front().first);
            for (auto &x : records) {
                *x.second = move((it++)->second);
            }
        });
        arg.recombinations.clear();
        arg.anchors.clear();
        parallel((int) parts.size(), [&](int, int q) {
            for (auto &an : part_state[q].current->anchors) {
                Tree fresh;
                for (auto &x : an.second->parents) {
                    fresh.insert_branch(Branch(x.first, x.second));
                }
                an.second = make_shared<Tree>(move(fresh));
            }
        });
    }
    stream_key = draw64();
    for (long long moves = 0; moves < num_moves;) {
        int k = (int) min(round_updates - moves_done % round_updates, num_moves - moves);
        run_block(moves_done, k);
        moves += k;
        moves_done += k;
        if (thin_log > 0 and moves_done % thin_log == 0) {
            refresh_summary();
            write_summary_row();
            write_trees_row();
        }
    }
    vector<unordered_set<Node *>> live(threads);
    parallel((int) parts.size(), [&](int t, int q) {
        map<double, Recombination> &records = parts[q].records;
        for (auto &[x, r] : part_state[q].current->records) {
            records.emplace_hint(records.end(), x, move(*r));
        }
        ARG::keep_records(records, {}, live[t]);
    });
    arg.release_dead_nodes(live);
    assemble();
    if (arg.augment) {
        arg.redraw_histories();
    }
    update_model();
}

void Sampler::burn_in(int num_moves, int spacing) {
    if (num_moves == 0) {
        return;
    }
    Threader_smc threader = Threader_smc(bsp_c, tsp_q);
    random_engine.seed(random_seed);
    for (int done = 0; done < num_moves;) {
        int k = min(spacing, num_moves - done);
        run_moves(threader, k);
        done += k;
        write_log(moves_done, "burn_in");
    }
    random_seed = random_engine();
}

void Sampler::internal_sample(int num_iters, int spacing) {
    Threader_smc threader = Threader_smc(bsp_c, tsp_q);
    // starts empty, as the messages did when each Threader_smc held its own
    arg.site_table->full_stamp.clear();
    while (sample_index < num_iters) {
        int seed = random_seed;
        random_engine.seed(random_seed);
        run_moves(threader, spacing);
        write_output(output_prefix + "_" + to_string(sample_index) + ".bin");
        write_model();
        if (thin_log > 0) {
            summary_file.flush();
            trees_file.flush();
        }
        random_seed = random_engine();
        write_log(moves_done, "main_run");
        cout << get_time() << " Sample: " << sample_index << ", Iteration: " << moves_done << ", Random seed: " << seed << ", Start: " << arg.start << ", End: " << arg.end << ", Number of recombinations: " << arg.recombinations.size() - 2 << endl;
        sample_index += 1;
    }
}

void Sampler::resume_internal_sample(int num_iters, int spacing, int burn) {
    vector<string> words;
    ifstream log(output_prefix + ".log");
    string line;
    while (getline(log, line)) {
        istringstream iss(line);
        vector<string> row;
        string w;
        while (iss >> w) {
            row.push_back(w);
        }
        if (row.size() > 2 and (row[2] == "main_run" or row[2] == "sweep")) {
            words = row;
        }
    }
    if (words.empty()) {
        cerr << "Error: " << output_prefix << ".log has no sweep or main_run row to resume from; start the run again without -resume. " << endl;
        exit(1);
    }
    bool sampled = words[2] == "main_run";
    moves_done = sampled ? stoll(words[1]) : 0;
    int done_samples = (int) ((moves_done - burn)/spacing);
    read_resume_point(words, output_prefix + (sampled ? "_" + to_string(done_samples - 1) : "_start_0") + ".bin");
    if (!seed_given) {
        random_seed = stoi(words[words.size() - 2]);
    }
    arg.penalty = penalty;
    arg.ancestral_prob = polar;
    cout << "Number of recombinations: " << arg.recombinations.size() - 2 << endl;
    start_summary(true);
    sample_index = sampled ? done_samples : 0;
    start_model(true);
    if (!sampled) {
        burn_in(burn, spacing);
    }
    internal_sample(num_iters, spacing);
}


vector<double> Sampler::rescale() {
    vector<double> times;
    if (scaling_rep == 0) {
        return times;
    }
    Scaler scaler = Scaler();
    scaler.num_windows = scaling_bin;
    scaler.compute_deltas(arg, mut_map, start, mut_rate/Ne);
    for (int i = 0; i < scaling_rep; i++) {
        scaler.reset();
        scaler.rescale(arg, mut_rate);
    }
    times.resize(scaler.times.size());
    for (int i = 0; i < (int) times.size(); i++) {
        times[scaler.sorted_nodes[i]->index] = scaler.times[i];
    }
    return times;
}

void Sampler::write_output(string filename) {
    arg.threads = max(threads, 1);
    arg.parallel = [this](int n, const function<void(int, int)> &f) { parallel(n, f); };
    arg.number_nodes();
    vector<tuple<int, int, double, double>> branches = arg.branch_rows();
    vector<Cell_row> cells = arg.cell_rows();
    vector<double> rescaled = rescale();
    function<double(Node *)> time_of = [&](Node *n) { return n == arg.root.get() ? n->time : rescaled[n->index]; };
    const function<double(Node *)> *tp = rescaled.empty() ? nullptr : &time_of;
    map<double, vector<Mutation_row>> rows;
    if (!arg.augment) {
        arg.draw_mutations(tp, rows, false);
        for (auto &x : rows) {
            for (Mutation_row &r : x.second) {
                Node *l = r.branch.lower_node, *u = r.branch.upper_node;
                if (tp != nullptr and u != arg.root.get()) {
                    r.time = l->time + (r.time - rescaled[l->index])/(rescaled[u->index] - rescaled[l->index])*(u->time - l->time);
                }
            }
        }
    }
    if (arg.augment) {
        rows = arg.history_rows();
    }
    vector<double> expected, informed_bases;
    arg.mapping_counts(tp, branches, rows, expected, informed_bases);
    if (arg.augment) {
        arg.mark_informed(rows);
    }
    arg.write_sample(filename, cells, rescaled, rows, branches, expected, informed_bases);
}

void Sampler::start_log() {
    string filename = output_prefix + ".log";
    ofstream file(filename, ios::out|ios::trunc);
    if (!file) {
        cerr << "Error opening the file: " << filename << endl;
        return;
    }
    file << "Time" << "\t"
    << "Iteration:" << "\t"
    << "Threading_type" << "\t"
    << "#Recombinations" << "\t"
    << "Last_updated_pos" << "\t"
    << "Random_seed" << "\t"
    << "Counter" << endl;
    file.close();
}

void Sampler::write_log(long long iteration, string type) {
    string filename = output_prefix + ".log";
    ofstream file(filename, ios::out|ios::app);
    if (!file) {
        cerr << "Error opening the file: " << filename << endl;
        return;
    }
    file << get_time() << "\t"
    << iteration << "\t"
    << type << "\t"
    << arg.recombinations.size() - 2 << "\t"
    << setprecision(numeric_limits<double>::max_digits10)
    << arg.end << "\t"
    << random_seed << "\t"
    << TSP::counter << endl;
}

void Sampler::load_resume_arg(string filename) {
    arg = ARG(Ne, sequence_length);
    arg.num_samples = ploidy*(int) data.sample_names().size();
    arg.read_sample(filename);
    arg.read_coordinates(output_prefix + "_coordinates.txt");
    vector<Node *> leaves(arg.sample_nodes.size());
    for (Node *n : arg.sample_nodes) {
        leaves[n->index] = n;
    }
    data.ploidy = ploidy;
    data.read(start, end);
    set_model();
    model.set_values(arg.read_model_values);
    arg.model = model;
    set_augment();
    arg.column_base = data.column_base;
    load_states(leaves);
    for (Node *n : leaves) {
        for (auto &x : n->mutation_sites) {
            arg.mutation_sites.insert(x.first);
        }
    }
    set_missing(leaves);
    arg.any_missing = data.any_missing;
    arg.unassayed_sites = data.unassayed_sites;
    arg.compute_rhos_thetas(recomb_rate, mut_rate, recomb_map, mut_map, start);
    arg.masked = data.masked;
    arg.compute_assayed();
    set_entries(leaves);
    if (!arg.genotype_likelihoods.empty()) {
        arg.read_cells(filename);
    }
    if (arg.augment) {
        arg.load_histories();
    }
}

void Sampler::read_resume_point(const vector<string> &words, string filename) {
    int log_length = (int) words.size();
    TSP::counter = stoi(words[log_length - 1]);
    load_resume_arg(filename);
}
