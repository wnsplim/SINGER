//
//  coalescent_calculator.cpp
//  SINGER
//
//  Created by Yun Deng on 6/25/23.
//

#include "coalescent_calculator.hpp"

coalescent_calculator::coalescent_calculator(double x) {
    cut_time = x;
    t.push_back(cut_time);
    sgn.push_back(0);
}

coalescent_calculator::~coalescent_calculator() {}

void coalescent_calculator::set_events(vector<pair<double, int>> &events) {
    sort(events.begin(), events.end());
    t.assign(1, cut_time);
    sgn.assign(1, 0);
    for (auto &e : events) {
        t.push_back(e.first);
        sgn.push_back(e.second);
    }
    rebuild_from = 0;
    memo_n = memo_next = 0;
}

void coalescent_calculator::start(set<Branch> &branches) {
    vector<pair<double, int>> events;
    for (const Branch &b : branches) {
        if (b.lower_node->time > cut_time) {
            events.push_back({b.lower_node->time, b.lower_node->is_sample ? 1 : -1});
        }
    }
    set_events(events);
}

void coalescent_calculator::start(Tree &tree) {
    vector<pair<double, int>> events;
    for (auto &x : tree.parents) {
        if (x.second->time > cut_time and x.first->time > cut_time) {
            events.push_back({x.first->time, x.first->is_sample ? 1 : -1});
        }
    }
    set_events(events);
}

void coalescent_calculator::update(Recombination &r) {
    update(r.deleted_node->time, r.inserted_node->time);
}

void coalescent_calculator::update(double t_old, double t_new) {
    memo_n = memo_next = 0;
    if (t_old > cut_time) {
        auto it = lower_bound(t.begin(), t.end(), t_old);
        if (it != t.end() and *it == t_old) {
            rebuild_from = min(rebuild_from, (int) (it - t.begin()) - 1);
            sgn.erase(sgn.begin() + (it - t.begin()));
            t.erase(it);
        }
    }
    if (t_new > cut_time) {
        auto it = lower_bound(t.begin(), t.end(), t_new);
        rebuild_from = min(rebuild_from, (int) (it - t.begin()) - 1);
        sgn.insert(sgn.begin() + (it - t.begin()), -1);
        t.insert(it, t_new);
    }
}

void coalescent_calculator::refresh() {
    int m = (int) t.size();
    if (rebuild_from >= m - 1 and (int) Lam.size() == m) {
        return;
    }
    int j0 = rebuild_from;
    if ((int) Lam.size() != m) {
        Lam.resize(m);
        E.resize(m);
        T.resize(m);
        W.resize(m);
        B.resize(m);
        kk.resize(m);
        G.resize(m);
        j0 = 0;
    }
    if (j0 == 0) {
        E[0] = exp(-Lam[0]);
        kk[0] = 1 - accumulate(sgn.begin(), sgn.end(), 0);
        G[0] = demography.integral(t[0]);
    }
    for (int j = j0; j + 1 < m; j++) {
        kk[j+1] = kk[j] + sgn[j+1];
        G[j+1] = demography.integral(t[j+1]);
        double k = kk[j] + extra;
        double dt = t[j+1] - t[j], dg = G[j+1] - G[j];
        if (k == 0) {
            E[j+1] = E[j];
            Lam[j+1] = Lam[j];
            B[j+1] = demography.same_epoch(t[j], t[j+1]) ? B[j] + demography.rate(t[j])*W[j]*dt + demography.rate(t[j])*0.5*dt*dt : B[j] + W[j]*dg + demography.moment(t[j], t[j+1]);
            W[j+1] = W[j] + dt;
            continue;
        }
        E[j+1] = exp(-(Lam[j] + k*dg));
        Lam[j+1] = Lam[j] + k*dg;
        double e = -expm1(-k*dg);
        double b = demography.back(k, t[j], t[j+1]);
        B[j+1] = B[j] + W[j]*e/k + dt/k - b/k;
        W[j+1] = W[j]*(1 - e) + b;
    }
    T[m-1] = E[m-1]/(kk[m-1] + extra);
    for (int j = m - 2; j >= 0; j--) {
        double k = kk[j] + extra;
        T[j] = T[j+1] + (k == 0 ? 0 : E[j]*(-expm1(-k*(G[j+1] - G[j])))/k);
    }
    rebuild_from = m;
}

double coalescent_calculator::tail_at(double x) {
    if (isinf(x)) {
        return 0;
    }
    int m = (int) t.size();
    int j = (int) (upper_bound(t.begin(), t.end(), x) - t.begin()) - 1;
    double k = kk[j] + extra;
    double above = j + 1 < m ? T[j+1] : 0;
    if (k == 0) {
        return above;
    }
    double g = demography.integral(x);
    double ex = exp(-(Lam[j] + k*(g - G[j])));
    if (j + 1 == m) {
        return ex/k;
    }
    return above + ex*(-expm1(-k*(G[j+1] - g)))/k;
}

double coalescent_calculator::tail(double x) {
    refresh();
    for (int k = 0; k < memo_n; k++) {
        if (memo_x[k] == x) {
            return memo_t[k];
        }
    }
    double v = tail_at(x);
    memo_x[memo_next] = x;
    memo_t[memo_next] = v;
    memo_next = (memo_next + 1) % 4;
    memo_n = min(memo_n + 1, 4);
    return v;
}

double coalescent_calculator::prob(double x, double y) {
    return max(tail(x) - tail(y), 0.0);
}

double coalescent_calculator::rel_prob(double x, double y) {
    refresh();
    int m = (int) t.size();
    int j = (int) (upper_bound(t.begin(), t.end(), x) - t.begin()) - 1;
    double p = 0, dl = 0, a = x, ga = demography.integral(x);
    for (; a < y and j < m; j++) {
        double k = kk[j] + extra;
        bool node = j + 1 < m and t[j+1] <= y;
        double b = node ? t[j+1] : y, gb = node ? G[j+1] : demography.integral(y);
        if (k > 0) {
            p += exp(-dl)*(-expm1(-k*(gb - ga)))/k;
            dl += k*(gb - ga);
        }
        a = b;
        ga = gb;
    }
    return p;
}

double coalescent_calculator::prob_inv(double x, double y, double u) {
    refresh();
    int m = (int) t.size();
    int j = (int) (upper_bound(t.begin(), t.end(), x) - t.begin()) - 1;
    double k0 = kk[j] + extra;
    double gx = demography.integral(x);
    if (k0 > 0 and (j + 1 >= m or y <= t[j+1])) {
        return min(y, demography.inverse(gx - log1p(-min(1.0, u*((-expm1(-k0*(demography.integral(y) - gx)))/k0)*k0))/k0));
    }
    double target = u*rel_prob(x, y);
    double dl = 0, a = x, ga = gx;
    for (; j < m; j++) {
        double k = kk[j] + extra;
        bool node = j + 1 < m and t[j+1] <= y;
        double b = node ? t[j+1] : y, gb = node ? G[j+1] : demography.integral(y);
        if (k > 0) {
            double ea = exp(-dl);
            double seg = ea*(-expm1(-k*(gb - ga)))/k;
            if (target <= seg or b >= y) {
                return min(y, demography.inverse(ga - log1p(-min(1.0, target*k/ea))/k));
            }
            target -= seg;
            dl += k*(gb - ga);
        }
        a = b;
        ga = gb;
    }
    return y;
}

double coalescent_calculator::log_density(double x, double y, double s) {
    double p = rel_prob(x, y);
    int jx = (int) (upper_bound(t.begin(), t.end(), x) - t.begin()) - 1;
    int js = (int) (upper_bound(t.begin(), t.end(), s) - t.begin()) - 1;
    double kx = kk[jx] + extra, ks = kk[js] + extra;
    return p > 0 ? log(demography.rate(s)) + Lam[jx] + kx*(demography.integral(x) - G[jx]) - (Lam[js] + ks*(demography.integral(s) - G[js])) - log(p) : -numeric_limits<double>::infinity();
}

double coalescent_calculator::surv(double x) {
    if (isinf(x)) {
        return 0;
    }
    refresh();
    int j = (int) (upper_bound(t.begin(), t.end(), x) - t.begin()) - 1;
    return exp(-(Lam[j] + (kk[j] + extra)*(demography.integral(x) - G[j])));
}

double coalescent_calculator::surv_inv(double p) {
    if (p <= 0) {
        return numeric_limits<double>::infinity();
    }
    refresh();
    double l = -log(p);
    int j = (int) (upper_bound(Lam.begin(), Lam.end(), l) - Lam.begin()) - 1;
    j = max(j, 0);
    return demography.inverse(G[j] + (l - Lam[j])/(kk[j] + extra));
}

double coalescent_calculator::recomb_mass(double s, double v) {
    refresh();
    double x = min(s, v);
    int jx = (int) (upper_bound(t.begin(), t.end(), x) - t.begin()) - 1;
    double kx = kk[jx] + extra;
    double dx = x - t[jx], gx = demography.integral(x) - G[jx];
    double ex = -expm1(-kx*gx);
    double bx = demography.back(kx, t[jx], x);
    double b2 = B[jx] + W[jx]*ex/kx + dx/kx - bx/kx;
    if (s > v) {
        return b2;
    }
    return b2 + (W[jx]*(1 - ex) + bx)*(tail(x) - tail(v))*exp(Lam[jx] + kx*gx);
}

int coalescent_calculator::locate(double x) {
    return (int) (upper_bound(t.begin(), t.end(), x) - t.begin()) - 1;
}

int coalescent_calculator::advance(double x, int j) {
    assert(t[j] <= x);
    while (j + 1 < (int) t.size() and t[j+1] <= x) {
        j++;
    }
    return j;
}

double coalescent_calculator::tail(double x, int j, double &s) {
    if (isinf(x)) {
        s = 0;
        return 0;
    }
    refresh();
    int m = (int) t.size();
    double k = kk[j] + extra;
    double above = j + 1 < m ? T[j+1] : 0;
    double g = demography.integral(x);
    s = exp(-(Lam[j] + k*(g - G[j])));
    if (k == 0) {
        return above;
    }
    if (j + 1 == m) {
        return s/k;
    }
    return above + s*(-expm1(-k*(G[j+1] - g)))/k;
}

double coalescent_calculator::recomb_mass(double x, int j, double d, double &m) {
    refresh();
    double kx = kk[j] + extra;
    double dx = x - t[j], gx = demography.integral(x) - G[j];
    double ex = -expm1(-kx*gx);
    double bx = demography.back(kx, t[j], x);
    double b2 = B[j] + W[j]*ex/kx + dx/kx - bx/kx;
    if (d > 0) {
        m = b2 + (W[j]*(1 - ex) + bx)*d*exp(Lam[j] + kx*gx);
    }
    return b2;
}

double coalescent_calculator::recomb_density(double x) {
    refresh();
    int j = locate(x);
    double k = kk[j] + extra, e = -expm1(-k*(demography.integral(x) - G[j]));
    return W[j]*(1 - e) + demography.back(k, t[j], x);
}

double coalescent_calculator::find_median(double x, double y) {
    if (x == y) {
        return x;
    }
    if (y - x < 0.001) {
        return 0.5*(x + y);
    }
    refresh();
    int m = (int) t.size();
    int j = (int) (upper_bound(t.begin(), t.end(), x) - t.begin()) - 1;
    double dl = 0; // referenced to x so the exponential factors out and cannot underflow
    double P = 0, Q1 = 0;
    double a = x, ga = demography.integral(x);
    while (a < y and j < m) {
        double k = kk[j] + extra;
        bool node = j + 1 < m and t[j+1] <= y;
        double b = node ? t[j+1] : y, gb = node ? G[j+1] : demography.integral(y);
        double ea = exp(-dl);
        bool one = demography.same_epoch(a, b);
        if (isinf(b)) {
            P += ea/k;
            Q1 += ((a - x)*ea)/k + (one ? ea/k/(k*demography.rate(a)) : ea*demography.forth(k, a, b)/k);
            break;
        }
        double eb = exp(-(dl + k*(gb - ga)));
        P += (ea - eb)/k;
        Q1 += ((a - x)*ea - (b - x)*eb)/k + (one ? (ea - eb)/k/(k*demography.rate(a)) : ea*demography.forth(k, a, b)/k);
        dl += k*(gb - ga);
        a = b;
        ga = gb;
        j += 1;
    }
    return x + Q1/P;
}
