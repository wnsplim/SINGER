//
//  Data_reader.cpp
//  SINGER
//

#include "Data_reader.hpp"
#include <algorithm>
#include <cassert>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <sys/stat.h>
#include <zlib.h>
#include <htslib/vcf.h>

using namespace std;

class Vcf_reader {

public:

    static void fail(const string &message) {
        cerr << "Error: " << message << ". " << endl;
        exit(1);
    }

    static bool is_bcf(const string &p) {
        return p.size() > 4 and p.compare(p.size() - 4, 4, ".bcf") == 0;
    }

    Vcf_reader(const string &input, const string &chrom = "") : path(input), chrom(chrom) {
        struct stat st;
        if (stat(path.c_str(), &st) != 0 or !S_ISREG(st.st_mode)) {
            fail("file " + path + " not found");
        }
        if (is_bcf(path)) {
            hts_set_log_level(HTS_LOG_OFF);
            bcf = hts_open(path.c_str(), "r");
            header = bcf == nullptr ? nullptr : bcf_hdr_read(bcf);
            if (header != nullptr) {
                bcf_hdr_format(header, 0, &text);
                record = bcf_init();
            }
        } else {
            file = gzopen(path.c_str(), "rb");
        }
        if (file == nullptr and header == nullptr) {
            fail("cannot read " + path);
        }
    }

    ~Vcf_reader() {
        if (file != nullptr) {
            gzclose(file);
        }
        if (record != nullptr) {
            bcf_destroy(record);
        }
        if (header != nullptr) {
            bcf_hdr_destroy(header);
        }
        if (bcf != nullptr) {
            hts_close(bcf);
        }
        free(text.s);
        free(buffer.s);
    }

    bool next(string &line) {
        if (has_pending) {
            line = move(pending);
            has_pending = false;
            return true;
        }
        return read(line);
    }

    bool peek(string &line) {
        if (!has_pending) {
            has_pending = read(pending);
        }
        if (has_pending) {
            line = pending;
        }
        return has_pending;
    }

    void seek(long offset) {
        gzseek(file, offset, SEEK_SET);
        has_pending = false;
    }

    string path;

private:

    string chrom;
    bool seen = false;
    bool done = false;
    gzFile file = nullptr;
    htsFile *bcf = nullptr;
    bcf_hdr_t *header = nullptr;
    bcf1_t *record = nullptr;
    kstring_t text = {0, 0, nullptr};
    kstring_t buffer = {0, 0, nullptr};
    size_t at = 0;
    string pending;
    bool has_pending = false;

    bool read(string &line) {
        while (!done and read_line(line)) {
            if (chrom.empty() or line[0] == '#') {
                return true;
            }
            if (line.compare(0, chrom.size() + 1, chrom + '\t') == 0) {
                seen = true;
                return true;
            }
            done = seen;
        }
        if (!chrom.empty() and !seen) {
            fail("no record of chromosome " + chrom + " in " + path);
        }
        return false;
    }

    bool read_line(string &line) {
        line.clear();
        if (header != nullptr) {
            if (at < text.l) {
                const char *s = text.s + at;
                const char *e = (const char *) memchr(s, '\n', text.l - at);
                size_t n = e == nullptr ? text.l - at : e - s;
                line.assign(s, n);
                at += n + 1;
                return true;
            }
            int status = bcf_read(bcf, header, record);
            if (status == -1) {
                return false;
            }
            buffer.l = 0;
            if (status < -1 or vcf_format(header, record, &buffer) < 0) {
                fail("cannot read " + path);
            }
            line.assign(buffer.s, buffer.l);
            if (!line.empty() and line.back() == '\n') {
                line.pop_back();
            }
            return true;
        }
        char chunk[65536];
        while (gzgets(file, chunk, sizeof(chunk)) != nullptr) {
            line += chunk;
            if (!line.empty() and line.back() == '\n') {
                line.pop_back();
                if (line.empty()) {
                    continue;
                }
                return true;
            }
        }
        int status = Z_OK;
        gzerror(file, &status);
        if (status != Z_OK) {
            fail("cannot read " + path);
        }
        return !line.empty();
    }
};

static vector<string> split(const string &s, char sep) {
    vector<string> out;
    string part;
    istringstream ss(s);
    while (getline(ss, part, sep)) {
        out.push_back(part);
    }
    return out;
}

static int parse_likelihood(const string &s, bool gl, int count, double *G) {
    vector<string> v = split(s, ',');
    if ((int) v.size() != count) {
        return -1;
    }
    for (int k = 0; k < count; k++) {
        char *e = nullptr;
        double x = strtod(v[k].c_str(), &e);
        if (e == v[k].c_str() or *e != '\0' or !isfinite(x)) {
            return -1;
        }
        G[k] = gl ? pow(10, x) : pow(10, -x/10);
    }
    return *max_element(G, G + count) > *min_element(G, G + count) ? 1 : 0;
}

static int iupac_mask(const string &allele) {
    const string seq_nt16_str = "=ACMGRSVTWYHKDBN";
    size_t mask = allele.size() == 1 ? seq_nt16_str.find(toupper(allele[0])) : 0;
    return mask == string::npos ? 0 : (int) mask;
}

static void merge_intervals(vector<pair<double, double>> &v) {
    sort(v.begin(), v.end());
    vector<pair<double, double>> merged;
    for (auto &x : v) {
        if (!merged.empty() and x.first <= merged.back().second) {
            merged.back().second = max(merged.back().second, x.second);
        } else {
            merged.push_back(x);
        }
    }
    v = merged;
}

static bool is_unambiguous(const string &allele) {
    int mask = iupac_mask(allele);
    return mask == 1 or mask == 2 or mask == 4 or mask == 8;
}

static bool padding_first(const string &ref, const string &alt) {
    istringstream as(alt);
    string a;
    while (getline(as, a, ',')) {
        if (a.empty() or a[0] != ref[0]) {
            return false;
        }
    }
    return true;
}

static bool padding_last(const string &ref, const string &alt) {
    istringstream as(alt);
    string a;
    while (getline(as, a, ',')) {
        if (a.empty() or a.back() != ref.back()) {
            return false;
        }
    }
    return true;
}

static bool next_at(Vcf_reader &file, const string &chrom, long long pos) {
    string next_line;
    if (!file.peek(next_line)) {
        return false;
    }
    istringstream next_iss(next_line);
    string next_chrom;
    long long next_pos;
    next_iss >> next_chrom >> next_pos;
    return next_pos == pos and next_chrom == chrom;
}

static string first_chrom(const string &prefix) {
    Vcf_reader file(prefix);
    string line;
    while (file.next(line)) {
        if (line[0] != '#') {
            return line.substr(0, line.find('\t'));
        }
    }
    return "";
}

static int base_mask(char c) {
    static const string seq_nt16_str = "=ACMGRSVTWYHKDBN";
    char u = toupper((unsigned char) c);
    if (u == 'U') {
        return 8;
    }
    size_t mask = seq_nt16_str.find(u);
    return mask == string::npos or mask == 0 ? 15 : (int) mask;
}

static string take_label(const string &s, size_t &pos) {
    while (pos < s.size() and isspace((unsigned char) s[pos])) {
        pos++;
    }
    string label;
    if (pos < s.size() and s[pos] == '\'') {
        pos++;
        while (pos < s.size()) {
            if (s[pos] == '\'') {
                if (pos + 1 < s.size() and s[pos + 1] == '\'') {
                    label += '\'';
                    pos += 2;
                } else {
                    pos++;
                    break;
                }
            } else {
                label += s[pos++];
            }
        }
    } else {
        while (pos < s.size() and !isspace((unsigned char) s[pos])) {
            label += s[pos++];
        }
    }
    return label;
}

static void append_sequence(string &dest, const string &s, size_t from) {
    for (size_t i = from; i < s.size(); i++) {
        if (!isspace((unsigned char) s[i])) {
            dest += s[i];
        }
    }
}

bool Data_reader::is_alignment() {
    if (!alignment_checked) {
        alignment_checked = true;
        ifstream f(input, ios::binary);
        char c = 0;
        while (f.get(c) and isspace((unsigned char) c)) {}
        if (c == '#') {
            string word;
            for (int k = 0; k < 5 and f.get(c); k++) {
                word += toupper((unsigned char) c);
            }
            alignment_input = word == "NEXUS";
        } else {
            alignment_input = c == '>' or isdigit((unsigned char) c);
        }
    }
    return alignment_input;
}

void Data_reader::load_alignment() {
    if (!taxa.empty()) {
        return;
    }
    ifstream f(input);
    if (!f.good()) {
        Vcf_reader::fail("file " + input + " not found");
    }
    int c = f.peek();
    while (c == ' ' or c == '\t' or c == '\n' or c == '\r') {
        f.get();
        c = f.peek();
    }
    if (c == '>') {
        read_fasta(f);
    } else if (c == '#') {
        read_nexus(f);
    } else {
        read_phylip(f);
    }
    if (taxa.empty()) {
        Vcf_reader::fail("no sequences in " + input);
    }
    set<string> seen;
    for (const string &t : taxa) {
        if (!seen.insert(t).second) {
            Vcf_reader::fail("the sequence name " + t + " appears twice in " + input);
        }
    }
    for (const string &s : sequences) {
        if (s.size() != sequences[0].size()) {
            Vcf_reader::fail("the sequences in " + input + " have unequal lengths");
        }
    }
}

void Data_reader::read_fasta(istream &f) {
    string line, name, seq;
    auto flush = [&]() {
        if (!name.empty()) {
            taxa.push_back(name);
            sequences.push_back(seq);
            seq.clear();
        }
    };
    while (getline(f, line)) {
        if (line.empty()) {
            continue;
        }
        if (line[0] == '>') {
            flush();
            name = line.substr(1);
            size_t sp = name.find_first_of(" \t\r");
            if (sp != string::npos) {
                name = name.substr(0, sp);
            }
        } else {
            append_sequence(seq, line, 0);
        }
    }
    flush();
}

void Data_reader::read_phylip(istream &f) {
    int ntax = 0, nsite = 0;
    string line;
    while (getline(f, line)) {
        stringstream hs(line);
        if (hs >> ntax >> nsite) {
            break;
        }
        for (char c : line) {
            if (!isspace((unsigned char) c)) {
                Vcf_reader::fail("invalid PHYLIP header in " + input + ", expected '<ntax> <nsite>'");
            }
        }
    }
    if (ntax <= 0 or nsite <= 0) {
        Vcf_reader::fail("invalid PHYLIP header in " + input + ", expected '<ntax> <nsite>'");
    }
    vector<string> lines;
    while (getline(f, line)) {
        size_t p = 0;
        while (p < line.size() and isspace((unsigned char) line[p])) {
            p++;
        }
        if (p < line.size()) {
            lines.push_back(line);
        }
    }
    bool sequential = (int) lines.size() == ntax;
    if (!sequential) {
        bool block = (int) lines.size() >= ntax and (int) lines.size() % ntax == 0;
        bool uniform = true;
        int frag0 = -1;
        if (block) {
            for (int i = 0; i < ntax; i++) {
                size_t pos = 0;
                take_label(lines[i], pos);
                int len = 0;
                for (size_t k = pos; k < lines[i].size(); k++) {
                    len += !isspace((unsigned char) lines[i][k]);
                }
                if (i == 0) {
                    frag0 = len;
                } else if (len != frag0) {
                    uniform = false;
                    break;
                }
            }
        }
        sequential = !(block and uniform and frag0 < nsite);
    }
    taxa.assign(ntax, "");
    sequences.assign(ntax, "");
    if (sequential) {
        int id = 0;
        for (const string &l : lines) {
            if (id >= ntax) {
                Vcf_reader::fail("the PHYLIP file " + input + " has more sequence data than " + to_string(ntax) + " taxa");
            }
            size_t pos = 0;
            if (sequences[id].empty()) {
                taxa[id] = take_label(l, pos);
            }
            append_sequence(sequences[id], l, pos);
            if ((int) sequences[id].size() >= nsite) {
                id++;
            }
        }
    } else {
        int nblock = (int) lines.size()/ntax;
        for (int b = 0; b < nblock; b++) {
            for (int i = 0; i < ntax; i++) {
                const string &l = lines[b*ntax + i];
                size_t pos = 0;
                if (b == 0) {
                    taxa[i] = take_label(l, pos);
                }
                append_sequence(sequences[i], l, pos);
            }
        }
    }
    for (int i = 0; i < ntax; i++) {
        if ((int) sequences[i].size() != nsite) {
            Vcf_reader::fail("the PHYLIP sequence " + taxa[i] + " has length " + to_string(sequences[i].size()) + ", expected " + to_string(nsite));
        }
    }
}

void Data_reader::read_nexus(istream &f) {
    stringstream ss;
    ss << f.rdbuf();
    string text = ss.str(), clean;
    clean.reserve(text.size());
    int depth = 0;
    for (char c : text) {
        if (c == '[') {
            depth++;
        } else if (c == ']') {
            depth -= depth > 0;
        } else if (depth == 0) {
            clean += c;
        }
    }
    string low = clean;
    for (char &c : low) {
        c = tolower((unsigned char) c);
    }
    int nchar = 0;
    size_t dpos = low.find("nchar");
    if (dpos != string::npos) {
        size_t eq = clean.find('=', dpos);
        if (eq != string::npos) {
            nchar = atoi(clean.c_str() + eq + 1);
        }
    }
    char match_char = 0;
    bool interleave = false;
    size_t fpos = low.find("format");
    if (fpos != string::npos) {
        size_t fend = low.find(';', fpos);
        string fseg = clean.substr(fpos, (fend == string::npos ? clean.size() : fend) - fpos);
        string flow = fseg;
        for (char &c : flow) {
            c = tolower((unsigned char) c);
        }
        size_t mc = flow.find("matchchar");
        if (mc != string::npos) {
            size_t eq = fseg.find('=', mc);
            if (eq != string::npos) {
                size_t p = eq + 1;
                while (p < fseg.size() and isspace((unsigned char) fseg[p])) {
                    p++;
                }
                if (p < fseg.size()) {
                    match_char = (fseg[p] == '\'' and p + 1 < fseg.size()) ? fseg[p + 1] : fseg[p];
                }
            }
        }
        size_t ip = flow.find("interleave");
        if (ip != string::npos) {
            interleave = true;
            size_t eq = flow.find('=', ip);
            if (eq != string::npos) {
                size_t p = eq + 1;
                while (p < flow.size() and isspace((unsigned char) flow[p])) {
                    p++;
                }
                if (flow.compare(p, 2, "no") == 0) {
                    interleave = false;
                }
            }
        }
    }
    size_t mpos = low.find("matrix");
    if (mpos == string::npos) {
        Vcf_reader::fail("the NEXUS file " + input + " has no matrix block");
    }
    size_t mstart = mpos + 6;
    size_t mend = clean.find(';', mstart);
    if (mend == string::npos) {
        Vcf_reader::fail("the matrix block of " + input + " is not terminated");
    }
    string block = clean.substr(mstart, mend - mstart);
    map<string, string> seqs;
    vector<string> order;
    if (!interleave and nchar > 0) {
        size_t pos = 0;
        while (true) {
            string name = take_label(block, pos);
            if (name.empty()) {
                break;
            }
            string chunk;
            while ((int) chunk.size() < nchar and pos < block.size()) {
                if (!isspace((unsigned char) block[pos])) {
                    chunk += block[pos];
                }
                pos++;
            }
            order.push_back(name);
            seqs[name] = chunk;
        }
    } else {
        stringstream bs(block);
        string line;
        while (getline(bs, line)) {
            size_t pos = 0;
            string name = take_label(line, pos);
            if (name.empty()) {
                continue;
            }
            string chunk;
            append_sequence(chunk, line, pos);
            if (chunk.empty()) {
                continue;
            }
            if (seqs.find(name) == seqs.end()) {
                order.push_back(name);
            }
            seqs[name] += chunk;
        }
    }
    if (match_char != 0 and !order.empty()) {
        const string first = seqs[order[0]];
        for (size_t k = 1; k < order.size(); k++) {
            string &s = seqs[order[k]];
            for (size_t j = 0; j < s.size() and j < first.size(); j++) {
                if (s[j] == match_char) {
                    s[j] = first[j];
                }
            }
        }
    }
    for (const string &nm : order) {
        taxa.push_back(nm);
        sequences.push_back(seqs[nm]);
    }
}

void Data_reader::read_alignment(double start_pos, double end_pos) {
    load_alignment();
    int n = (int) taxa.size();
    long long length = (long long) sequences[0].size();
    if (start_pos < 0 or end_pos > length or start_pos >= end_pos) {
        Vcf_reader::fail("-start and -end must lie within the " + to_string(length) + " columns of " + input);
    }
    derived_sites.assign(n, {});
    missing_sites.assign(n, {});
    masked_intervals.assign(n, {});
    site_states.assign(n, {});
    unassayed_sites.clear();
    column_base.assign((size_t) (end_pos - start_pos), -1);
    vector<double> run_start(n, -1);
    vector<int> m(n);
    int variable = 0, invariant = 0, no_data = 0, multiple = 0, ambiguous = 0;
    for (long long c = (long long) start_pos; c < (long long) end_pos; c++) {
        double x = c - start_pos;
        int n_missing = 0, bases = 0, partial = 0;
        for (int i = 0; i < n; i++) {
            m[i] = base_mask(sequences[i][c]);
            if (m[i] == 15) {
                n_missing++;
                if (run_start[i] < 0) {
                    run_start[i] = x;
                }
                continue;
            }
            if (run_start[i] >= 0) {
                masked_intervals[i].push_back({run_start[i], x});
                run_start[i] = -1;
            }
            if ((m[i] & (m[i] - 1)) == 0) {
                bases |= m[i];
                base_totals[__builtin_ctz(m[i])] += 1;
            } else {
                partial++;
            }
        }
        if (n_missing == n) {
            no_data++;
            unassayed_sites.push_back(x);
            continue;
        }
        int n_bases = __builtin_popcount(bases);
        if (n_bases == 1 and partial == 0) {
            column_base[(size_t) x] = (char) __builtin_ctz(bases);
            invariant++;
            continue;
        }
        variable++;
        multiple += n_bases > 2;
        ambiguous += partial > 0;
        for (int i = 0; i < n; i++) {
            if (m[i] != 15) {
                site_states[i].push_back({x, m[i]});
            }
        }
    }
    for (int i = 0; i < n; i++) {
        if (run_start[i] >= 0) {
            masked_intervals[i].push_back({run_start[i], end_pos - start_pos});
        }
    }
    for (int i = 0; i < n; i++) {
        any_missing = any_missing or !masked_intervals[i].empty();
    }
    cout << "alignment: " << n << " sequences, " << length << " sites, " << variable << " variable sites, " << invariant
         << " invariant sites, " << no_data << " sites without data, " << multiple
         << " sites with more than two bases, " << ambiguous << " sites with ambiguity codes" << endl;
}

vector<double> Data_reader::base_frequencies() {
    double total = 0;
    for (long long n : base_totals) {
        total += n;
    }
    vector<double> f(4, 0.25);
    if (total > 0) {
        for (int b = 0; b < 4; b++) {
            f[b] = base_totals[b]/total;
        }
    }
    return f;
}

vector<string> Data_reader::sample_names() {
    if (is_alignment()) {
        load_alignment();
        return taxa;
    }
    Vcf_reader file(input);
    string line;
    vector<string> names;
    while (file.next(line)) {
        if (line.substr(0, 6) == "#CHROM") {
            istringstream iss(line);
            string field;
            int i = 0;
            while (iss >> field) {
                if (i >= 9) {
                    names.push_back(field);
                }
                i += 1;
            }
            return names;
        }
    }
    cerr << "Error: " << input << " has no #CHROM header line. " << endl;
    exit(1);
}

vector<double> Data_reader::read_tip_ages(const string &filename) {
    ifstream fin(filename);
    if (!fin.good()) {
        cerr << "tip ages file not found: " << filename << endl;
        exit(1);
    }
    vector<string> names = sample_names();
    int n = ploidy*(int) names.size();
    map<string, double> by_name;
    string line;
    while (getline(fin, line)) {
        istringstream iss(line);
        vector<string> parts;
        string tok;
        while (iss >> tok) {
            parts.push_back(tok);
        }
        if (parts.empty() or parts[0][0] == '#') {
            continue;
        }
        if (parts.size() != 2) {
            cerr << "tip ages file: expected 2 columns (name age)" << endl;
            exit(1);
        }
        if (by_name.count(parts[0]) > 0) {
            cerr << "tip ages file: duplicate name " << parts[0] << endl;
            exit(1);
        }
        by_name[parts[0]] = stod(parts[1]);
    }
    if (by_name.size() != names.size()) {
        cerr << "tip ages file has " << by_name.size() << " rows for " << names.size() << " samples in the VCF" << endl;
        exit(1);
    }
    vector<double> ages(n, 0.0);
    for (int i = 0; i < n; i++) {
        auto it = by_name.find(names[i/ploidy]);
        if (it == by_name.end()) {
            cerr << "tip ages file has no row for " << names[i/ploidy] << endl;
            exit(1);
        }
        ages[i] = it->second;
    }
    return ages;
}

vector<double> Data_reader::read_numbers(const string &filename, const string &missing_message) {
    ifstream fin(filename);
    if (!fin.good()) {
        cerr << missing_message << ": " << filename << endl;
        exit(1);
    }
    vector<double> v;
    double x;
    while (fin >> x) {
        v.push_back(x);
    }
    if (!fin.eof()) {
        cerr << "Error: " << filename << " holds a value that is not a number after its " << v.size() << "th number. " << endl;
        exit(1);
    }
    return v;
}


string Data_reader::selected_chrom() {
    if (chrom_name.empty()) {
        chrom_name = first_chrom(input);
    }
    return chrom_name;
}

int Data_reader::parse_genotype(const string &field, int expected_ploidy, int *calls, bool &unphased, int k) {
    size_t stop = field.find(':');
    if (stop == string::npos) {
        stop = field.size();
    }
    int n = 0;
    size_t i = 0;
    char separator = '|';
    while (i < stop and n < expected_ploidy) {
        size_t j = i;
        while (j < stop and field[j] != '|' and field[j] != '/') {
            j++;
        }
        if (n == 0 and j < stop) {
            separator = field[j];
        }
        if (j == i + 1 and field[i] >= '0' and field[i] < '0' + k) {
            calls[n] = field[i] - '0';
        } else {
            calls[n] = -1;
        }
        n++;
        i = j + 1;
    }
    unphased = n == 2 and separator == '/' and calls[0] != calls[1];
    return i < stop ? -1 : n;
}

void Data_reader::read_calls(double start_pos, double end_pos) {
    call_records.clear();
    call_column.clear();
    if (!genotype_lik or calls.empty()) {
        return;
    }
    vector<string> names = sample_names();
    Vcf_reader file(calls, selected_chrom());
    string line;
    while (file.next(line)) {
        if (line.rfind("#CHROM", 0) == 0) {
            vector<string> w = split(line, '\t');
            map<string, int> column;
            for (int i = 9; i < (int) w.size(); i++) {
                column[w[i]] = i - 9;
            }
            if (column.empty()) {
                Vcf_reader::fail("-genotype_calls file " + calls + " has no sample columns");
            }
            vector<string> absent;
            for (const string &s : names) {
                auto c = column.find(s);
                call_column.push_back(c == column.end() ? -1 : c->second);
                if (c == column.end()) {
                    absent.push_back(s);
                }
            }
            calls_absent = (int) absent.size();
            if (calls_absent == (int) names.size()) {
                Vcf_reader::fail("no sample of the input is a sample of -genotype_calls " + calls);
            }
            if (calls_absent > 0) {
                cerr << "Warning: " << calls_absent << " input samples have no column in -genotype_calls (";
                for (int i = 0; i < calls_absent and i < 10; i++) {
                    cerr << (i > 0 ? ", " : "") << absent[i];
                }
                cerr << (calls_absent > 10 ? ", ..." : "") << "): their genotypes are read as written. " << endl;
            }
            continue;
        }
        if (line[0] == '#') {
            continue;
        }
        vector<string> w = split(line, '\t');
        if (w.size() < 10) {
            Vcf_reader::fail("-genotype_calls file " + calls + " has a record with fewer than 10 columns");
        }
        long long pos = stoll(w[1]);
        if (pos < start_pos) {
            continue;
        }
        if (pos >= end_pos) {
            break;
        }
        vector<string> keys = split(w[8], ':');
        int gi = (int) (find(keys.begin(), keys.end(), "GL") - keys.begin());
        int pi = (int) (find(keys.begin(), keys.end(), "PL") - keys.begin());
        int fi = gi < (int) keys.size() ? gi : pi;
        if (fi == (int) keys.size()) {
            continue;
        }
        Call_record r = {w[3], split(w[4], ','), gi < (int) keys.size(), {}};
        for (int i = 9; i < (int) w.size(); i++) {
            vector<string> parts = split(w[i], ':');
            r.values.push_back(fi < (int) parts.size() ? parts[fi] : "");
        }
        call_records[pos].push_back(r);
    }
}

static int genotype_index(int a, int b) {
    return a > b ? a*(a + 1)/2 + b : b*(b + 1)/2 + a;
}

Genotype_entry Data_reader::genotype_entry(double x, int individual, int k, const double *L, const vector<string> &alleles) {
    Genotype_entry e = {x, {2*individual, 2*individual + 1}, k, {}, {}};
    copy(L, L + 16, e.L);
    for (int a = 0; a < k; a++) {
        e.base[a] = base_mask(alleles[a][0]);
    }
    return e;
}

Data_reader::Record_likelihood Data_reader::record_likelihood(long long pos, const vector<string> &alleles, const string &format) {
    Record_likelihood r;
    vector<string> keys = split(format, ':');
    int gi = (int) (find(keys.begin(), keys.end(), "GL") - keys.begin());
    int pi = (int) (find(keys.begin(), keys.end(), "PL") - keys.begin());
    r.gl = gi < (int) keys.size();
    r.field = r.gl ? gi : pi < (int) keys.size() ? pi : -1;
    auto it = call_records.find(pos);
    if (it == call_records.end()) {
        return r;
    }
    int k = (int) alleles.size();
    for (const Call_record &c : it->second) {
        vector<string> own = {c.ref};
        own.insert(own.end(), c.alts.begin(), c.alts.end());
        vector<int> index(k);
        bool mapped = true;
        for (int a = 0; a < k and mapped; a++) {
            index[a] = (int) (find(own.begin(), own.end(), alleles[a]) - own.begin());
            mapped = index[a] < (int) own.size();
        }
        if (!mapped) {
            continue;
        }
        int m = (int) own.size();
        r.swapped = !four_state and index[0] != 0;
        r.call_gl = c.gl;
        r.call_values.assign(call_column.size(), "");
        for (int i = 0; i < (int) call_column.size(); i++) {
            if (call_column[i] < 0 or call_column[i] >= (int) c.values.size()) {
                continue;
            }
            vector<string> v = split(c.values[call_column[i]], ',');
            string out;
            if ((int) v.size() == m*(m + 1)/2) {
                for (int b = 0; b < k; b++) {
                    for (int a = 0; a <= b; a++) {
                        out += (out.empty() ? "" : ",") + v[genotype_index(index[a], index[b])];
                    }
                }
            }
            r.call_values[i] = out;
        }
        break;
    }
    return r;
}

bool Data_reader::sample_likelihood(const Record_likelihood &r, int sample, const string &field, double *G, bool &from_calls, bool &flat, int k) {
    int count = k*(k + 1)/2;
    from_calls = false;
    flat = false;
    if (r.field >= 0) {
        vector<string> parts = split(field, ':');
        int p = r.field < (int) parts.size() ? parse_likelihood(parts[r.field], r.gl, count, G) : -1;
        if (p == 1) {
            likelihood_seen = true;
            return true;
        }
        flat = p == 0;
    }
    if (sample < (int) r.call_values.size() and !r.call_values[sample].empty()) {
        int p = parse_likelihood(r.call_values[sample], r.call_gl, count, G);
        if (p == 1) {
            from_calls = true;
            likelihood_seen = true;
            return true;
        }
        flat = flat or p == 0;
    }
    return false;
}

bool Data_reader::state_likelihoods(int n, int *calls, bool unphased, bool het, const double *G, double *L, int &alleles, int k) {
    int nc = k*k;
    int start = 0;
    fill(L, L + 16, 0.0);
    for (int b = 0; b < k; b++) {
        for (int a = 0; a < k; a++) {
            L[a + k*b] = G[genotype_index(a, b)];
        }
    }
    if (n == 2 and calls[0] >= 0 and calls[1] >= 0 and !unphased and !het) {
        if (!four_state and calls[0] != calls[1]) {
            L[calls[1] + k*calls[0]] = 0;
        }
        start = calls[0] + k*calls[1];
    } else if (het or (unphased and calls[0] >= 0 and calls[1] >= 0)) {
        start = het ? calls[0] + k*calls[1] : min(calls[0], calls[1]) + k*max(calls[0], calls[1]);
    } else {
        int best = 0;
        for (int i = 1; i < k*(k + 1)/2; i++) {
            best = G[i] > G[best] ? i : best;
        }
        int b = 0;
        while ((b + 1)*(b + 2)/2 <= best) {
            b++;
        }
        start = best - b*(b + 1)/2 + k*b;
    }
    if (L[start] == 0) {
        start = (int) (max_element(L, L + nc) - L);
    }
    double top = *max_element(L, L + nc);
    bool other = false;
    alleles = 0;
    for (int c = 0; c < nc; c++) {
        L[c] /= top;
        other = other or (c != start and L[c] > 0);
        if (L[c] > 0) {
            alleles |= (1 << (c % k)) | (1 << (c / k));
        }
    }
    calls[0] = start % k;
    calls[1] = start / k;
    return other;
}

bool Data_reader::variant_site(int nonref_count, int haplotypes, int called, int alleles) {
    if (four_state) {
        return (called | alleles) != 0;
    }
    return (nonref_count >= 1 and nonref_count < haplotypes) or __builtin_popcount(called | alleles) >= 2;
}

vector<string> Data_reader::snp_alleles(const string &ref, const string &alt) {
    vector<string> alleles = {ref};
    vector<string> alts = split(alt, ',');
    alleles.insert(alleles.end(), alts.begin(), alts.end());
    if (ref.size() != 1 or (!four_state and alts.size() != 1)) {
        return {};
    }
    for (const string &a : alts) {
        if (a.size() != 1) {
            return {};
        }
    }
    return alleles;
}

Data_reader::Genotype_read Data_reader::read_genotype(const string &field, int individual, double x, long long pos, const Record_likelihood *r, int k, bool known) {
    Genotype_read g;
    bool unphased;
    g.n = parse_genotype(field, ploidy, g.calls, unphased, k);
    check_ploidy(field, g.n, ploidy, g.calls, pos, individual);
    if (sample_masked(individual, x)) {
        g.calls[0] = g.calls[1] = -1;
        return g;
    }
    g.het = phase and known and g.n == 2 and g.calls[0] >= 0 and g.calls[1] >= 0 and g.calls[0] != g.calls[1];
    double G[10];
    bool flat = false;
    if (r != nullptr and sample_likelihood(*r, individual, field, G, g.from_calls, flat, k)) {
        g.likelihood = true;
        g.entry = state_likelihoods(g.n, g.calls, unphased, g.het, G, g.L, g.alleles, k);
        g.n = ploidy;
    } else if (flat) {
        g.calls[0] = g.calls[1] = -1;
    } else if (g.het) {
        double G_het[10] = {};
        G_het[genotype_index(g.calls[0], g.calls[1])] = 1;
        g.entry = state_likelihoods(g.n, g.calls, unphased, true, G_het, g.L, g.alleles, k);
    } else if (unphased) {
        g.calls[0] = g.calls[1] = -1;
        g.unphased_missing = true;
    }
    return g;
}

bool Data_reader::sample_masked(int sample, double x) {
    if (sample >= (int) mask_of_sample.size() or mask_of_sample[sample] == nullptr) {
        return false;
    }
    const vector<pair<double, double>> *v = mask_of_sample[sample];
    auto it = upper_bound(v->begin(), v->end(), make_pair(x, numeric_limits<double>::infinity()));
    return it != v->begin() and prev(it)->second > x;
}

void Data_reader::check_ploidy(const string &field, int n, int expected_ploidy, const int *calls, long long pos, int column) {
    if (n >= 0 and (n == expected_ploidy or calls[0] < 0)) {
        return;
    }
    vector<string> names = sample_names();
    cerr << "Error: genotype " << field.substr(0, field.find(':')) << " of sample " << (column < (int) names.size() ? names[column] : to_string(column))
         << " at position " << pos << " has " << (n < 0 ? "more" : "fewer") << " alleles than -ploidy " << expected_ploidy << ". " << endl;
    exit(1);
}

void Data_reader::read_mask(string filename, double start) {
    ifstream fin(filename);
    if (!fin.good()) {
        cerr << "mask file not found: " << filename << endl;
        exit(1);
    }
    string line, chrom, name;
    string mask_name = chrom_n.empty() ? selected_chrom() : chrom_n;
    double lo, hi;
    bool found = false;
    while (getline(fin, line)) {
        istringstream iss(line);
        if (!(iss >> chrom >> lo >> hi) or chrom != mask_name) {
            continue;
        }
        found = true;
        if (iss >> name) {
            sample_masks[name].push_back({lo + 1 - start, hi + 1 - start});
        } else {
            masked.push_back({lo + 1 - start, hi + 1 - start});
        }
    }
    if (!found) {
        cerr << "Error: the -mask_n file " << filename << " has no row for chromosome " << mask_name << ". " << endl;
        exit(1);
    }
    merge_intervals(masked);
    for (auto &m : sample_masks) {
        merge_intervals(m.second);
    }
}

void Data_reader::read_positive_mask(string filename, double start, double end) {
    ifstream fin(filename);
    if (!fin.good()) {
        cerr << "mask file not found: " << filename << endl;
        exit(1);
    }
    string line, chrom, mask_name = chrom_p.empty() ? selected_chrom() : chrom_p;
    double lo, hi;
    vector<pair<double, double>> accessible;
    while (getline(fin, line)) {
        istringstream iss(line);
        if ((iss >> chrom) and chrom == mask_name and (iss >> lo >> hi)) {
            accessible.push_back({lo + 1 - start, hi + 1 - start});
        }
    }
    if (accessible.empty()) {
        cerr << "Error: the -mask_p file " << filename << " has no row for chromosome " << mask_name << ". " << endl;
        exit(1);
    }
    merge_intervals(accessible);
    double gap_start = 0, length = end - start;
    for (auto &a : accessible) {
        if (a.first > gap_start and gap_start < length) {
            masked.push_back({gap_start, min(a.first, length)});
        }
        gap_start = max(gap_start, a.second);
    }
    if (gap_start < length) {
        masked.push_back({gap_start, length});
    }
    merge_intervals(masked);
}

bool Data_reader::in_mask(double x) {
    auto it = upper_bound(masked.begin(), masked.end(), make_pair(x, numeric_limits<double>::infinity()));
    return it != masked.begin() and prev(it)->second > x;
}

void Data_reader::read(double start_pos, double end_pos) {
    entries.clear();
    entry_sites.clear();
    if (is_alignment()) {
        read_alignment(start_pos, end_pos);
        return;
    }
    likelihood_genotypes = het_entries = call_likelihoods = swapped_records = calls_absent = sites_without_likelihood = call_sites = 0;
    mask_of_sample.clear();
    for (const string &s : sample_names()) {
        auto m = sample_masks.find(s);
        mask_of_sample.push_back(m == sample_masks.end() ? nullptr : &m->second);
    }
    read_calls(start_pos, end_pos);
    mask_deletions(start_pos, end_pos);
    ifstream index(input + ".index");
    if (ploidy == 2 and index.is_open() and !Vcf_reader::is_bcf(input)) {
        guide_read_sites(start_pos, end_pos);
    } else {
        naive_read_sites(start_pos, end_pos);
    }
    scan_missing(start_pos, end_pos);
    add_call_sites(start_pos);
    print_missing_summary();
    if (genotype_lik and !likelihood_seen) {
        cerr << "Warning: -genotype_lik is set but no usable GL or PL was found in the input"
             << (calls.empty() ? " and no -genotype_calls is given" : " or in -genotype_calls " + calls)
             << ": genotypes are read as written. " << endl;
    }
}

void Data_reader::add_call_sites(double start_pos) {
    if (call_records.empty()) {
        return;
    }
    int haplotypes = ploidy*(int) call_column.size();
    if ((int) derived_sites.size() < haplotypes) {
        derived_sites.resize(haplotypes);
    }
    bool added = false;
    for (auto &p : call_records) {
        long long pos = p.first;
        double x = pos - start_pos;
        if (input_positions.count(pos) > 0 or in_mask(x)) {
            continue;
        }
        const Call_record &c = p.second.front();
        vector<string> site_alleles = {c.ref};
        for (const string &a : c.alts) {
            if (a != "<*>" and a != "<NON_REF>") {
                site_alleles.push_back(a);
            }
        }
        bool snp = c.ref.size() == 1 and (four_state or site_alleles.size() == 2);
        for (const string &a : site_alleles) {
            snp = snp and a.size() == 1;
        }
        if (!snp or p.second.size() > 1) {
            unassayed_sites.push_back(x);
            continue;
        }
        int k = (int) site_alleles.size();
        Record_likelihood r = record_likelihood(pos, site_alleles, "");
        vector<int> state(haplotypes, -1);
        vector<Genotype_entry> found;
        int from_file = 0, nonref = 0, called = 0, alleles = 0;
        for (int i = 0; i < (int) call_column.size(); i++) {
            Genotype_read g = read_genotype("", i, x, pos, &r, k);
            if (!g.likelihood) {
                continue;
            }
            from_file += 1;
            alleles |= g.alleles;
            if (g.entry) {
                found.push_back(genotype_entry(x, i, k, g.L, site_alleles));
            }
            for (int h = 0; h < ploidy; h++) {
                state[ploidy*i + h] = g.calls[h];
                nonref += g.calls[h] >= 1;
                called |= 1 << g.calls[h];
            }
        }
        if (!variant_site(nonref, haplotypes, called, alleles)) {
            continue;
        }
        added = true;
        call_sites += 1;
        call_likelihoods += from_file;
        likelihood_genotypes += (int) found.size();
        entries.insert(entries.end(), found.begin(), found.end());
        entry_sites.push_back(x);
        for (int h = 0; h < haplotypes; h++) {
            if (state[h] >= 1) {
                derived_sites[h].push_back(x);
            } else if (state[h] < 0 and !sample_masked(h/ploidy, x)) {
                missing_sites[h].push_back(x);
                any_missing = true;
            }
        }
    }
    if (!added) {
        return;
    }
    merge_intervals(masked);
    for (auto &v : derived_sites) {
        sort(v.begin(), v.end());
    }
    for (auto &v : missing_sites) {
        sort(v.begin(), v.end());
    }
    stable_sort(entries.begin(), entries.end(), [](const Genotype_entry &a, const Genotype_entry &b) { return a.pos < b.pos; });
    sort(entry_sites.begin(), entry_sites.end());
}

void Data_reader::print_missing_summary() {
    cout << "missing data: " << deleted_bases << " bases removed by deletions, "
         << unphased_masked << " unphased heterozygous genotypes treated as missing, " << multiallelic_skipped << " multiallelic sites skipped";
    if (genotype_lik) {
        cout << "; genotype likelihoods: " << likelihood_genotypes << " genotypes with a likelihood, " << call_likelihoods << " taken from -genotype_calls, "
             << swapped_records << " records with REF and ALT swapped, " << calls_absent << " samples absent from -genotype_calls, "
             << sites_without_likelihood << " sites without genotype likelihoods taken as true, "
             << call_sites << " positions added from -genotype_calls";
    }
    if (phase) {
        cout << "; phase: " << het_entries << " heterozygous genotypes read as entries";
    }
    cout << endl;
}

void Data_reader::mask_deletions(double start_pos, double end_pos) {
    Vcf_reader file(input, selected_chrom());
    string line;
    deleted_bases = 0;
    while (file.next(line)) {
        if (line[0] == '#') {
            continue;
        }
        istringstream iss(line);
        string chrom, id, ref, alt;
        long long pos;
        iss >> chrom >> pos >> id >> ref >> alt;
        if (pos < start_pos) {continue;}
        if (pos >= end_pos) {break;}
        input_positions.insert(pos);
        double x = pos - start_pos;
        if (ref.size() > 1) {
            bool first = padding_first(ref, alt);
            double lo = first ? x + 1 : x;
            double hi = !first and pos == 1 and padding_last(ref, alt) ? x + ref.size() - 1 : x + ref.size();
            if (hi > lo) {
                masked.push_back({lo, hi});
                deleted_bases += hi - lo;
            }
        }
    }
    merge_intervals(masked);
}

void Data_reader::add_called_site(const vector<int> &calls, const vector<string> &alleles, double x, int &valid_mutation) {
    int nonref = 0, called = 0;
    for (int c : calls) {
        nonref += c >= 1;
        called |= c >= 0 ? 1 << c : 0;
    }
    if (!variant_site(nonref, (int) calls.size(), called, 0)) {
        return;
    }
    valid_mutation += 1;
    for (int i = 0; i < (int) calls.size(); i++) {
        if (calls[i] >= 1) {
            derived_sites[i].push_back(x);
        }
        if (calls[i] >= 0) {
            site_states[i].push_back({x, base_mask(alleles[calls[i]][0])});
        }
    }
}

void Data_reader::naive_read_sites(double start_pos, double end_pos) {
    Vcf_reader file(input, selected_chrom());
    string line;
    int num_individuals = 0;
    long long prev_pos = -1;
    int valid_mutation = 0;
    int removed_mutation = 0;
    vector<int> calls = {};
    while (file.next(line)) {
        if (line.substr(0, 6) == "#CHROM") {
            istringstream iss(line);
            vector<string> fields;
            string field;
            while (iss >> field) {
                fields.push_back(field);
            }
            num_individuals = (int) fields.size() - 9;
            derived_sites.assign(ploidy*num_individuals, {});
            site_states.assign(ploidy*num_individuals, {});
            calls.assign(ploidy*num_individuals, -1);
            continue;
        } else if (line[0] == '#') {
            continue;
        }
        istringstream iss(line);
        string chrom, id, ref, alt, qual, filter, info, format, genotype;
        long long pos;
        iss >> chrom >> pos >> id >> ref >> alt >> qual >> filter >> info >> format;
        if (pos < start_pos) {continue;}
        if (pos >= end_pos) {break;}
        if (pos == prev_pos) {continue;}
        if (in_mask(pos - start_pos)) {
            prev_pos = pos;
            continue;
        }
        vector<string> alleles = snp_alleles(ref, alt);
        if (alleles.empty()) {
            removed_mutation += 1;
            prev_pos = pos;
            continue;
        }
        if (next_at(file, chrom, pos)) {
            removed_mutation += 1;
            prev_pos = pos;
            continue;
        }
        Record_likelihood r;
        if (genotype_lik) {
            r = record_likelihood(pos, alleles, format);
        }
        int individual_index = 0;
        while (iss >> genotype) {
            Genotype_read g = read_genotype(genotype, individual_index, pos - start_pos, pos, genotype_lik ? &r : nullptr, (int) alleles.size());
            for (int k = 0; k < ploidy; k++) {
                calls[ploidy*individual_index + k] = k < g.n ? g.calls[k] : -1;
            }
            individual_index += 1;
        }
        add_called_site(calls, alleles, pos - start_pos, valid_mutation);
    }
    cout << "valid mutations: " << valid_mutation << endl;
    cout << "removed mutations: " << removed_mutation << endl;
}

void Data_reader::guide_read_sites(double start, double end) {
    string index_file = input + ".index";
    ifstream idx_stream(index_file);
    string line;
    long byte_offset = -1;
    while (getline(idx_stream, line)) {
        istringstream iss(line);
        vector<string> w;
        string field;
        while (iss >> field) {
            w.push_back(field);
        }
        if (w.size() < 2) {
            continue;
        }
        if (w.size() >= 3 and w[0] != selected_chrom()) {
            continue;
        }
        if (stod(w[w.size() - 2]) == start) {
            byte_offset = stol(w.back());
            break;
        }
    }
    if (byte_offset == -1) {
        cerr << "Start position not found in index file: " + index_file << endl;
        exit(1);
    }
    Vcf_reader vcf_stream(input, selected_chrom());
    vcf_stream.seek(byte_offset);
    long long prev_pos = -1;
    int valid_mutation = 0;
    int removed_mutation = 0;
    vector<int> calls = {};
    while (vcf_stream.next(line)) {
        istringstream iss(line);
        string chrom, id, ref, alt, qual, filter, info, format, genotype;
        long long pos;
        iss >> chrom >> pos >> id >> ref >> alt >> qual >> filter >> info >> format;
        if (pos == prev_pos) {continue;}
        if (pos >= end) {break;}
        if (in_mask(pos - start)) {
            prev_pos = pos;
            continue;
        }
        vector<string> alleles = snp_alleles(ref, alt);
        if (alleles.empty()) {
            removed_mutation += 1;
            prev_pos = pos;
            continue;
        }
        if (next_at(vcf_stream, chrom, pos)) {
            removed_mutation += 1;
            prev_pos = pos;
            continue;
        }
        Record_likelihood r;
        if (genotype_lik) {
            r = record_likelihood(pos, alleles, format);
        }
        int individual_index = 0;
        while (iss >> genotype) {
            if (calls.size() < 2*individual_index + 2) {
                calls.resize(2*individual_index + 2, -1);
            }
            Genotype_read g = read_genotype(genotype, individual_index, pos - start, pos, genotype_lik ? &r : nullptr, (int) alleles.size());
            for (int k = 0; k < 2; k++) {
                calls[2*individual_index + k] = k < g.n ? g.calls[k] : -1;
            }
            individual_index += 1;
        }
        if (derived_sites.size() == 0) {
            derived_sites.assign(calls.size(), {});
        } else {
            assert(derived_sites.size() == calls.size());
        }
        if (site_states.size() != calls.size()) {
            site_states.assign(calls.size(), {});
        }
        add_called_site(calls, alleles, pos - start, valid_mutation);
    }
    if (valid_mutation < 3) {
        cerr << "there are too few variants in this region, algorithm not run" << endl;
    }
    cout << "valid mutations: " << valid_mutation << endl;
    cout << "removed mutations: " << removed_mutation << endl;
}

void Data_reader::scan_missing(double start_pos, double end_pos) {
    Vcf_reader file(input, selected_chrom());
    string line;
    long long prev_pos = -1;
    unphased_masked = 0;
    multiallelic_skipped = 0;
    vector<string> names;
    while (file.next(line)) {
        if (line[0] == '#') {
            if (line.rfind("#CHROM", 0) == 0) {
                istringstream hs(line);
                string w;
                for (int k = 0; hs >> w; k++) {
                    if (k >= 9) {
                        names.push_back(w);
                    }
                }
                missing_sites.assign(ploidy*names.size(), {});
                masked_intervals.assign(ploidy*names.size(), {});
            }
            continue;
        }
        istringstream iss(line);
        string chrom, id, ref, alt, qual, filter, info, format, genotype;
        long long pos;
        iss >> chrom >> pos >> id >> ref >> alt >> qual >> filter >> info >> format;
        if (pos < start_pos) {continue;}
        if (pos >= end_pos) {break;}
        if (pos == prev_pos) {continue;}
        if (in_mask(pos - start_pos)) {
            prev_pos = pos;
            continue;
        }
        vector<string> site_alleles = snp_alleles(ref, alt);
        if (site_alleles.empty()) {
            if (!padding_first(ref, alt) or next_at(file, chrom, pos)) {
                unassayed_sites.push_back(pos - start_pos);
            }
            multiallelic_skipped += alt.find(',') != string::npos;
            prev_pos = pos;
            continue;
        }
        if (next_at(file, chrom, pos)) {
            unassayed_sites.push_back(pos - start_pos);
            prev_pos = pos;
            continue;
        }
        int individual = 0, k = (int) site_alleles.size();
        vector<int> missing_haplotypes;
        bool known = all_of(site_alleles.begin(), site_alleles.end(), is_unambiguous);
        bool use_likelihood = genotype_lik and known;
        Record_likelihood r;
        if (use_likelihood) {
            r = record_likelihood(pos, site_alleles, format);
            swapped_records += r.swapped;
        }
        vector<Genotype_entry> found;
        double x = pos - start_pos;
        bool any_likelihood = false;
        int nonref = 0, called = 0, alleles = 0, with_likelihood = 0, hets = 0;
        while (iss >> genotype) {
            Genotype_read g = read_genotype(genotype, individual, x, pos, use_likelihood ? &r : nullptr, k, known);
            if (g.entry) {
                found.push_back(genotype_entry(x, individual, k, g.L, site_alleles));
                with_likelihood += g.likelihood;
                hets += g.het;
            }
            call_likelihoods += g.from_calls;
            any_likelihood = any_likelihood or g.likelihood;
            alleles |= g.alleles;
            unphased_masked += g.unphased_missing;
            for (int h = 0; h < ploidy; h++) {
                int c = h < g.n ? g.calls[h] : -1;
                if (c < 0) {
                    missing_haplotypes.push_back(ploidy*individual + h);
                }
                nonref += c >= 1;
                called |= c >= 0 ? 1 << c : 0;
            }
            individual += 1;
        }
        bool entry_site = !found.empty() and variant_site(nonref, ploidy*individual, called, alleles);
        if (entry_site) {
            entries.insert(entries.end(), found.begin(), found.end());
            entry_sites.push_back(x);
            likelihood_genotypes += with_likelihood;
            het_entries += hets;
        }
        sites_without_likelihood += use_likelihood and !any_likelihood and missing_haplotypes.size() < missing_sites.size();
        if (missing_haplotypes.size() == missing_sites.size() and !entry_site) {
            unassayed_sites.push_back(x);
        } else if (missing_haplotypes.size() > 0) {
            any_missing = true;
            for (int h : missing_haplotypes) {
                missing_sites[h].push_back(x);
            }
        }
    }
    sort(unassayed_sites.begin(), unassayed_sites.end());
    for (auto &m : sample_masks) {
        auto it = find(names.begin(), names.end(), m.first);
        if (it == names.end()) {
            Vcf_reader::fail("the mask file names sample " + m.first + ", which is not in " + input);
        }
        any_missing = true;
        int i = (int) (it - names.begin());
        for (int k = 0; k < ploidy; k++) {
            int h = ploidy*i + k;
            masked_intervals[h] = m.second;
            vector<double> kept;
            for (double x : missing_sites[h]) {
                auto g = upper_bound(masked_intervals[h].begin(), masked_intervals[h].end(), make_pair(x, numeric_limits<double>::infinity()));
                if (g == masked_intervals[h].begin() or prev(g)->second <= x) {
                    kept.push_back(x);
                }
            }
            missing_sites[h] = kept;
        }
    }
}
