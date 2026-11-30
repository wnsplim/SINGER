#!/usr/bin/env python3

import argparse
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np


def scalar_ess(x):
    x = np.asarray(x, dtype=float)
    n = len(x)
    d = x - x.mean()
    f = np.fft.rfft(d, 2*n)
    lags = n - 1
    gamma = np.fft.irfft(f*np.conj(f))[:lags]/(n - np.arange(lags))
    if gamma[0] == 0:
        return 1.0
    pairs = gamma[1:lags - 1:2] + gamma[2:lags:2]
    return n*gamma[0]/(gamma[0] + 2*(pairs*np.cumprod(pairs > 0)).sum())


def read_summary(path):
    with open(path) as f:
        positions = np.array(f.readline().split()[2:], dtype=float)
        names = f.readline().split()
        data = np.loadtxt(f, ndmin=2)
    return positions, names, data


class Trees:
    """The summary trees file: the state of each row and, for each position, the rows that wrote it and their trees."""

    def __init__(self, path):
        b = np.fromfile(path, dtype=np.uint8)
        k, self.n, _, width = b[:32].view("<i8").tolist()
        self.code = np.dtype("<u2" if width == 2 else "<u4")
        size = 4 + (self.n - 1)*self.code.itemsize
        o, starts, counts = 40 + 8*k, [], []
        while o < len(b):
            m = int(b[o + 8:o + 12].view("<i4")[0])
            starts.append(o)
            counts.append(m)
            o += 12 + size*m
        starts = np.array(starts)
        self.states = b[starts[:, None] + np.arange(8)].view("<i8").ravel()
        entries = np.concatenate([b[s + 12:s + 12 + size*m] for s, m in zip(starts, counts)])
        del b
        entries = entries.view(np.dtype([("index", "<i4"), ("history", self.code, self.n - 1)]))
        rows = np.repeat(np.arange(len(starts)), counts)
        order = np.argsort(entries["index"], kind="stable")
        self.bounds = np.searchsorted(entries["index"][order], np.arange(k + 1))
        self.rows = rows[order]
        self.histories = entries["history"][order]

    def draws(self, j, states):
        """For position j and each state in the sorted array states, the row of its tree among the unique trees drawn."""
        lo, hi = self.bounds[j], self.bounds[j + 1]
        entry = np.searchsorted(self.states[self.rows[lo:hi]], states, side="right") - 1
        drawn, at = np.unique(entry, return_inverse=True)
        trees, of = np.unique(self.histories[lo + drawn], axis=0, return_inverse=True)
        return trees.astype(np.int64), of.ravel()[at]


POOLS = {}


def run(threads, job):
    if threads == 1:
        job(0, 1)
        return
    if threads not in POOLS:
        POOLS[threads] = ThreadPoolExecutor(threads)
    list(POOLS[threads].map(lambda t: job(t, threads), range(threads)))


def distance_matrix(name, trees, n, threads):
    import tree_distances
    d = tree_distances.Distance(name, trees, n)
    D = np.empty((len(trees), len(trees)), dtype=np.uint32)
    run(threads, lambda t, step: tree_distances.fill_rows(d.worker(), D, t, step))
    for i in range(0, len(D), 1024):
        D[i:i + 1024, :i] = D[:i, i:i + 1024].T
        block = D[i:i + 1024, i:i + 1024]
        block[np.tril_indices(len(block), -1)] = block.T[np.tril_indices(len(block), -1)]
    return D


def tree_ess(trees, ids, n, distances, threads):
    """minPseudoESS, medianPseudoESS and frechetCorrelationESS, Magee et al. 2024."""
    import tree_distances
    if len(trees) == 1:
        return np.full((len(distances), 3), np.nan)
    counts = np.bincount(ids, minlength=len(trees)).astype(float)
    out = []
    for name in distances:
        D = distance_matrix(name, trees, n, threads)
        e, quad = np.empty(len(trees)), np.empty(len(trees))
        run(threads, lambda t, step: tree_distances.pseudo_ess(D, ids, counts, t, step, e, quad))
        out.append((e.min(), np.median(np.repeat(e, counts.astype(np.int64))), tree_distances.frechet_ess(D, ids, counts, quad.sum())))
    return np.array(out)


def main():
    parser = argparse.ArgumentParser(description="ESS of a SINGER run.")
    parser.add_argument("-input", type=str, required=True, help="The _summary.log file of the run.")
    parser.add_argument("-output", type=str, required=True, help="Output file prefix.")
    parser.add_argument("-burnin", type=int, help="MCMC iterations to leave out. Default: -burnin of the run.")
    parser.add_argument("-tree_ess", nargs="+", default=["rf"], choices=["0", "rf", "rnni", "triplet"], help="Tree distances, or 0 for none. Default: rf.")
    parser.add_argument("-num_cores", type=int, default=1, help="Number of cores for the tree ESS. Default: 1.")
    args = parser.parse_args()
    np.seterr(divide="ignore", invalid="ignore")
    distances = [] if "0" in args.tree_ess else args.tree_ess
    if not args.input.endswith("_summary.log"):
        sys.exit(f"-input {args.input}: give the _summary.log file of the run.")
    if args.num_cores < 1:
        sys.exit("-num_cores must be at least 1")
    prefix = args.input[:-len("_summary.log")]

    burnin = args.burnin
    if burnin is None:
        with open(f"{prefix}.ckp") as f:
            for line in f:
                w = line.split()
                if w and w[0] == "-burnin":
                    burnin = int(w[1])
    positions, names, data = read_summary(args.input)
    keep = data[:, 0] > burnin
    data = data[keep]
    column_ess = [scalar_ess(data[:, c]) for c in range(1, data.shape[1])]
    measures = ("minPseudoESS", "medianPseudoESS", "frechetCorrelationESS")
    if distances:
        import pyximport
        pyximport.install(language_level=3)
        trees = Trees(f"{prefix}_summary_trees.bin")
        states = trees.states[trees.states > burnin]
        tree = np.array([tree_ess(*trees.draws(j, states), trees.n, distances, args.num_cores) for j in range(len(positions))])

    k = len(positions)
    per_position = np.array(column_ess[1:]).reshape(k, 4)
    print(f"rows after the burn-in (state > {burnin}): {len(data)}; positions: {k}")
    print(f"ESS of recombinations: {column_ess[0]:.0f}")
    print("%-34s %s" % ("quantiles over positions", "     min      25%      50%      75%      max"))
    rows = [("tbl", per_position[:, 0]), ("q25", per_position[:, 1]), ("q50", per_position[:, 2]), ("q75", per_position[:, 3])]
    rows += [(f"{m} ({d})", tree[:, c, i]) for c, d in enumerate(distances) for i, m in enumerate(measures)]
    for label, v in rows:
        print("%-34s %s" % (label, " ".join("%8.0f" % t for t in np.nanquantile(v, [0, 0.25, 0.5, 0.75, 1]))))
    unchanged = int(np.isnan(tree[:, 0, 0]).sum()) if distances else 0
    if unchanged:
        print(f"{unchanged} of the {k} positions keep one tree after the burn-in and have no tree ESS")
    with open(f"{args.output}_ess.tsv", "w") as f:
        f.write("column\tESS\n")
        for name, e in zip(names[1:], column_ess):
            f.write(f"{name}\t{e}\n")
        for c, d in enumerate(distances):
            for j in range(k):
                for i, m in enumerate(measures):
                    f.write(f"{m}_{d}_{j}\t{tree[j, c, i]}\n")


if __name__ == "__main__":
    main()
