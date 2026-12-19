//
//  Demography.hpp
//  SINGER
//

#ifndef Demography_hpp
#define Demography_hpp

#include <vector>
#include <algorithm>
#include <math.h>

using namespace std;

struct Demography {

    struct Range {
        double decay = 1, back = 0, forth = 0;
    };

    vector<double> times = {0};
    vector<double> rates = {1};
    vector<double> log_rates = {0};
    vector<double> cumulative = {0};
    vector<vector<Range>> trees = {};
    int width = 1;

    bool constant() const { return times.size() == 1; }

    int epoch(double t) const { return (int) (upper_bound(times.begin(), times.end(), t) - times.begin()) - 1; }

    double rate(double t) const { return rates[epoch(t)]; }

    double log_rate(double t) const { return log_rates[epoch(t)]; }

    double integral(double t) const {
        int e = epoch(t);
        return cumulative[e] + rates[e]*(t - times[e]);
    }

    double inverse(double u) const {
        int e = (int) (upper_bound(cumulative.begin(), cumulative.end(), u) - cumulative.begin()) - 1;
        return times[e] + (u - cumulative[e])/rates[e];
    }

    bool same_epoch(double a, double b) const {
        int e = epoch(a);
        return e + 1 == (int) times.size() or b <= times[e + 1];
    }

    static Range join(const Range &l, const Range &r) {
        return {l.decay*r.decay, l.back*r.decay + r.back, l.forth + l.decay*r.forth};
    }

    Range piece(double c, int e, double a, double b) const {
        double h = c*rates[e], x = h*(b - a);
        double v = -expm1(-x)/h;
        return {exp(-x), v, v};
    }

    Range whole(double c, int first, int last) const {
        const vector<Range> &tree = trees[(int) c];
        Range left, right;
        for (int l = first + width, r = last + width + 1; l < r; l /= 2, r /= 2) {
            if (l & 1) {
                left = join(left, tree[l++]);
            }
            if (r & 1) {
                right = join(tree[--r], right);
            }
        }
        return join(left, right);
    }

    Range range(double c, double a, double b) const {
        int ea = epoch(a);
        if (ea + 1 == (int) times.size() or b <= times[ea + 1]) {
            return piece(c, ea, a, b);
        }
        int eb = epoch(b);
        if (times[eb] == b) {
            eb -= 1;
        }
        Range r = piece(c, ea, a, times[ea + 1]);
        if (eb > ea + 1) {
            r = join(r, whole(c, ea + 1, eb - 1));
        }
        return join(r, piece(c, eb, times[eb], b));
    }

    double back(double c, double a, double b) const { return range(c, a, b).back; }

    double forth(double c, double a, double b) const { return range(c, a, b).forth; }

    double solve_back(double c, double a, double b, double w) const {
        int lo = epoch(a) + 1, hi = epoch(b);
        if (times[hi] == b) {
            hi -= 1;
        }
        while (lo <= hi) {
            int mid = (lo + hi)/2;
            if (back(c, times[mid], b) >= w) {
                lo = mid + 1;
            } else {
                hi = mid - 1;
            }
        }
        int e = lo - 1;
        double s0 = max(a, times[e]);
        double top = e + 1 < (int) times.size() ? min(b, times[e + 1]) : b;
        Range above = range(c, top, b);
        double v = (w - above.back)/above.decay, h = c*rates[e];
        return min(max(top + log1p(-min(1.0, v*h))/h, s0), top);
    }

    double moment(double a, double b) const {
        double m = 0, x = a;
        for (int e = epoch(a); x < b; e++) {
            double y = e + 1 < (int) times.size() ? min(b, times[e + 1]) : b;
            m += rates[e]*0.5*((y - a)*(y - a) - (x - a)*(x - a));
            x = y;
        }
        return m;
    }

    void set(const vector<double> &starts, const vector<double> &sizes) {
        times = starts;
        rates.clear();
        log_rates.clear();
        for (double n : sizes) {
            rates.push_back(sizes[0]/n);
            log_rates.push_back(log(rates.back()));
        }
        cumulative.assign(1, 0);
        for (size_t e = 1; e < times.size(); e++) {
            cumulative.push_back(cumulative[e-1] + rates[e-1]*(times[e] - times[e-1]));
        }
    }

    void prepare(int largest) {
        int n = (int) times.size();
        width = 1;
        while (width < n) {
            width *= 2;
        }
        trees.assign(largest + 1, {});
        for (int c = 1; c <= largest; c++) {
            vector<Range> &tree = trees[c];
            tree.assign(2*width, Range());
            for (int e = 0; e < n; e++) {
                double end = e + 1 < n ? times[e + 1] : numeric_limits<double>::infinity();
                tree[width + e] = piece(c, e, times[e], end);
            }
            for (int i = width - 1; i >= 1; i--) {
                tree[i] = join(tree[2*i], tree[2*i + 1]);
            }
        }
    }
};

inline Demography demography;

#endif /* Demography_hpp */
