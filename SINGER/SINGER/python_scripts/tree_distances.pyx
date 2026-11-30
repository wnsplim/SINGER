# cython: language_level=3, boundscheck=False, wraparound=False, cdivision=True, initializedcheck=False

import numpy as np
from libc.math cimport sqrt, log, log10, floor, isnan, NAN, INFINITY
from libc.stdint cimport uint32_t, uint64_t


def decode(const long long[:, ::1] histories, int n):
    cdef Py_ssize_t m = histories.shape[0], W = (n + 63) // 64
    kids_array = np.empty((m, n - 1, 2), dtype=np.int32)
    words_array = np.zeros((m, 2*n - 1, W), dtype=np.uint64)
    cdef int[:, :, ::1] kids = kids_array
    cdef uint64_t[:, :, ::1] words = words_array
    cdef int[::1] active = np.empty(n, dtype=np.int32)
    cdef Py_ssize_t t, i, s, a, b, size
    cdef long long c
    for t in range(m):
        for i in range(n):
            active[i] = i
            words[t, i, i >> 6] = (<uint64_t>1) << (i & 63)
        size = n
        for i in range(n - 1):
            c = histories[t, i]
            b = <Py_ssize_t>((1 + sqrt(1 + 8.0*c))/2)
            while b*(b - 1)//2 > c:
                b -= 1
            while (b + 1)*b//2 <= c:
                b += 1
            a = c - b*(b - 1)//2
            kids[t, i, 0] = active[a]
            kids[t, i, 1] = active[b]
            for s in range(W):
                words[t, n + i, s] = words[t, active[a], s] | words[t, active[b], s]
            for s in range(b, size - 1):
                active[s] = active[s + 1]
            for s in range(a, size - 2):
                active[s] = active[s + 1]
            active[size - 2] = n + i
            size -= 1
    return kids_array, words_array


cdef long long findpath(const int[:, ::1] kt, const uint64_t[:, ::1] wt, const int[:, ::1] kr, const uint64_t[:, ::1] wr,
                        int n, int[:, ::1] kids, uint64_t[:, ::1] words, int[::1] parent, int[::1] node_at,
                        int[::1] rank_of) noexcept nogil:
    cdef Py_ssize_t W = wt.shape[1], i, s
    cdef int k, r, x, y, u, v, w, z, other
    cdef bint hit
    cdef long long moves = 0
    for i in range(2*n - 1):
        for s in range(W):
            words[i, s] = wt[i, s]
    for i in range(n):
        rank_of[i] = -1
    for i in range(n - 1):
        kids[i, 0] = kt[i, 0]
        kids[i, 1] = kt[i, 1]
        parent[kt[i, 0]] = n + i
        parent[kt[i, 1]] = n + i
        node_at[i] = n + i
        rank_of[n + i] = i
    for k in range(n - 2):
        x = kr[k, 0]
        y = kr[k, 1]
        if x >= n:
            x = node_at[x - n]
        if y >= n:
            y = node_at[y - n]
        while x != y:
            if rank_of[x] < rank_of[y]:
                x = parent[x]
            else:
                y = parent[y]
        r = rank_of[x]
        while r > k:
            u = node_at[r - 1]
            v = node_at[r]
            if parent[u] == v:
                w = kids[v - n, 0] if kids[v - n, 1] == u else kids[v - n, 1]
                z = kids[u - n, 0]
                other = kids[u - n, 1]
                hit = False
                for s in range(W):
                    if words[z, s] & wr[n + k, s]:
                        hit = True
                        break
                if not hit:
                    z, other = other, z
                kids[u - n, 0] = z
                kids[u - n, 1] = w
                parent[w] = u
                kids[v - n, 0] = u
                kids[v - n, 1] = other
                parent[other] = v
                for s in range(W):
                    words[u, s] = words[z, s] | words[w, s]
            else:
                node_at[r - 1] = v
                node_at[r] = u
                rank_of[v] = r - 1
                rank_of[u] = r
            r -= 1
            moves += 1
    return moves


cdef long long triplet(const int[:, ::1] ka, const int[:, ::1] kb, int n, int[:, ::1] inter, int[::1] sa,
                       int[::1] sb) noexcept nogil:
    cdef Py_ssize_t x, y, i, j
    cdef int a0, a1, b0, b1
    cdef long long p, agree = 0
    for x in range(n):
        sa[x] = 1
        sb[x] = 1
    for i in range(n - 1):
        sa[n + i] = sa[ka[i, 0]] + sa[ka[i, 1]]
        sb[n + i] = sb[kb[i, 0]] + sb[kb[i, 1]]
    for x in range(n):
        for y in range(n):
            inter[x, y] = 0
        inter[x, x] = 1
        for j in range(n - 1):
            inter[x, n + j] = inter[x, kb[j, 0]] + inter[x, kb[j, 1]]
    for i in range(n - 1):
        a0 = ka[i, 0]
        a1 = ka[i, 1]
        for y in range(2*n - 1):
            inter[n + i, y] = inter[a0, y] + inter[a1, y]
    for i in range(n - 1):
        a0 = ka[i, 0]
        a1 = ka[i, 1]
        for j in range(n - 1):
            b0 = kb[j, 0]
            b1 = kb[j, 1]
            p = <long long>inter[a0, b0]*inter[a1, b1] + <long long>inter[a0, b1]*inter[a1, b0]
            if p:
                agree += p*(n - sa[n + i] - sb[n + j] + inter[n + i, n + j])
    return <long long>n*(n - 1)*(n - 2)//6 - agree


def padded(shape, dtype):
    """An array with 128 free bytes on each side, so that no other thread's array shares its cache lines."""
    size, pad = int(np.prod(shape)), 128//np.dtype(dtype).itemsize
    return np.empty(size + 2*pad, dtype=dtype)[pad:pad + size].reshape(shape)


cdef class Distance:
    """RF on rooted clades; RNNI by FindPath, Collienne & Gavryushkin 2021; triplet, Brodal et al. 2013."""
    cdef int kind, n
    cdef long long[:, ::1] clades
    cdef int[:, :, ::1] kids
    cdef uint64_t[:, :, ::1] words
    cdef int[:, ::1] work_kids, inter
    cdef uint64_t[:, ::1] work_words
    cdef int[::1] parent, node_at, rank_of, sa, sb

    def __init__(self, str name, const long long[:, ::1] histories, int n):
        self.kind = {"rf": 0, "rnni": 1, "triplet": 2}[name]
        self.n = n
        self.kids, self.words = decode(histories, n)
        if self.kind == 0:
            words = np.asarray(self.words)
            _, ids = np.unique(words[:, n:2*n - 2].reshape(-1, words.shape[2]), axis=0, return_inverse=True)
            self.clades = np.sort(ids.reshape(len(words), n - 2), axis=1).astype(np.int64)

    def worker(self):
        cdef Distance w = Distance.__new__(Distance)
        w.kind, w.n = self.kind, self.n
        w.kids, w.words = np.asarray(self.kids), np.asarray(self.words)
        if self.kind == 0:
            w.clades = np.asarray(self.clades)
        w.work_kids = padded((self.n - 1, 2), np.int32)
        w.work_words = padded((2*self.n - 1, self.words.shape[2]), np.uint64)
        w.parent = padded((2*self.n - 1,), np.int32)
        w.node_at = padded((self.n - 1,), np.int32)
        w.rank_of = padded((2*self.n - 1,), np.int32)
        w.inter = padded((2*self.n - 1, 2*self.n - 1), np.int32)
        w.sa = padded((2*self.n - 1,), np.int32)
        w.sb = padded((2*self.n - 1,), np.int32)
        return w

    cdef long long pair(self, Py_ssize_t i, Py_ssize_t j) noexcept nogil:
        cdef Py_ssize_t p = 0, q = 0, k, shared = 0
        if self.kind == 0:
            k = self.clades.shape[1]
            while p < k and q < k:
                if self.clades[i, p] == self.clades[j, q]:
                    shared += 1
                    p += 1
                    q += 1
                elif self.clades[i, p] < self.clades[j, q]:
                    p += 1
                else:
                    q += 1
            return 2*(k - shared)
        if self.kind == 1:
            return findpath(self.kids[i], self.words[i], self.kids[j], self.words[j], self.n, self.work_kids,
                            self.work_words, self.parent, self.node_at, self.rank_of)
        return triplet(self.kids[i], self.kids[j], self.n, self.inter, self.sa, self.sb)


def fill_rows(Distance d, uint32_t[:, ::1] D, Py_ssize_t start, Py_ssize_t step):
    """D[i, j] for j > i, rows i = start, start + step, ..."""
    cdef Py_ssize_t m = D.shape[0], i, j
    with nogil:
        i = start
        while i < m:
            D[i, i] = 0
            for j in range(i + 1, m):
                D[i, j] = <uint32_t>d.pair(i, j)
            i += step


def gr_sums(Distance d, const double[:, ::1] counts, Py_ssize_t start, Py_ssize_t step, double[:, ::1] var):
    """var[c, u] += sum over v of counts[c, v] d(u, v)^2, each unordered pair once, rows u = start, start + step, ..."""
    cdef Py_ssize_t C = counts.shape[0], m = counts.shape[1], i, j, c
    cdef double x
    with nogil:
        i = start
        while i < m:
            for j in range(i + 1, m):
                x = <double>d.pair(i, j)
                x = x*x
                for c in range(C):
                    var[c, i] += counts[c, j]*x
                    var[c, j] += counts[c, i]*x
            i += step


def pseudo_ess(const uint32_t[:, ::1] D, const long long[::1] ids, const double[::1] counts, Py_ssize_t start,
               Py_ssize_t step, double[::1] ess, double[::1] quad):
    """effectiveSize of the R package coda on the series D[r, ids] for rows r = start, start + step, ...;
    quad[r] = counts[r] * sum over v of counts[v] D[r, v]^2."""
    cdef Py_ssize_t m = D.shape[0], n = ids.shape[0], r, i, k, j, order
    cdef Py_ssize_t p = min(n - 1, <Py_ssize_t>floor(10*log10(<double>n)))
    cdef double[::1] y = padded((n,), np.float64)
    cdef double[::1] rk = padded((p + 1,), np.float64)
    cdef double[::1] a = padded((p + 1,), np.float64)
    cdef double[::1] b = padded((p + 1,), np.float64)
    cdef double[::1] v = padded((p + 1,), np.float64)
    cdef double[::1] s = padded((p + 1,), np.float64)
    cdef double mean, acc, phi, best, aic, spec, x
    with nogil:
        r = start
        while r < m:
            acc = 0
            for j in range(m):
                x = D[r, j]
                acc += counts[j]*x*x
            quad[r] = counts[r]*acc
            mean = 0
            for i in range(n):
                y[i] = D[r, ids[i]]
                mean += y[i]
            mean /= n
            for i in range(n):
                y[i] -= mean
            for k in range(p + 1):
                acc = 0
                for i in range(n - k):
                    acc += y[i]*y[i + k]
                rk[k] = acc/n
            if rk[0] == 0:
                ess[r] = NAN
                r += step
                continue
            v[0] = rk[0]
            s[0] = 0
            for k in range(1, p + 1):
                acc = rk[k]
                for j in range(k - 1):
                    acc -= a[j]*rk[k - 1 - j]
                phi = acc/v[k - 1]
                for j in range(k - 1):
                    b[j] = a[j] - phi*a[k - 2 - j]
                b[k - 1] = phi
                acc = 0
                for j in range(k):
                    a[j] = b[j]
                    acc += a[j]
                v[k] = v[k - 1]*(1 - phi*phi)
                s[k] = acc
            order = 0
            best = n*log(v[0])
            for k in range(1, p + 1):
                aic = n*log(v[k]) + 2*k
                if aic < best:
                    best = aic
                    order = k
            spec = v[order]*n/(n - order - 1)/((1 - s[order])*(1 - s[order]))
            ess[r] = n*(rk[0]*n/(n - 1))/spec
            r += step


cdef double row_dot(const uint32_t[:, ::1] D, Py_ssize_t r, const double[::1] counts) noexcept nogil:
    cdef Py_ssize_t j
    cdef double acc = 0, x
    for j in range(D.shape[1]):
        x = D[r, j]
        acc += counts[j]*x*x
    return acc


def frechet_ess(const uint32_t[:, ::1] D, const long long[::1] ids, counts, double total):
    """frechetCorrelationESS, Magee et al. 2024, Eqs. 8-9: rho_s from the Frechet variances of the first and of the
    last n - s draws (total = sum over ordered pairs of draws of D^2), pairs P_k = rho_2k + rho_2k+1 summed with the
    running minimum until the first P_k that is not positive."""
    cdef Py_ssize_t n = ids.shape[0], K = (n - 1)//2, k, s, t, cur = 0, L
    cdef double[::1] cf = np.array(counts, dtype=np.float64)
    cdef double[::1] cl = np.array(counts, dtype=np.float64)
    cdef double first = total, last = total, lag, vf, vl, x, pair, low = INFINITY, tau = -1
    cdef double r[2]
    with nogil:
        for k in range(K):
            for s in range(2*k, 2*k + 2):
                while cur < s:
                    L = n - cur
                    cf[ids[L - 1]] -= 1
                    first -= 2*row_dot(D, ids[L - 1], cf)
                    cl[ids[n - L]] -= 1
                    last -= 2*row_dot(D, ids[n - L], cl)
                    cur += 1
                if s == 0:
                    r[0] = 1
                    continue
                L = n - s
                lag = 0
                for t in range(n - s):
                    x = D[ids[t], ids[t + s]]
                    lag += x*x
                vf = first/(2.0*L*(L - 1))
                vl = last/(2.0*L*(L - 1))
                r[s - 2*k] = NAN if vf*vl == 0 else 0.5*(vf + vl - lag/L)/sqrt(vf*vl)
            pair = r[0] + r[1]
            if not pair > 0:
                if isnan(pair):
                    tau = NAN
                break
            low = min(low, pair)
            tau += 2*low
    return n/tau if tau > 0 else NAN
