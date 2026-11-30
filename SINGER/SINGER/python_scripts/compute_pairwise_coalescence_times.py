import tskit
import numpy as np
import argparse

def compute_all_pairwise_coalescence_times(ts, leaf_index, s):
    windows = np.append(np.arange(0, ts.sequence_length, s), ts.sequence_length)
    others = np.array([i for i in range(ts.num_samples) if i != leaf_index])
    branch = ts.divergence(sample_sets=[[leaf_index]] + [[i] for i in others], indexes=[(0, k) for k in range(1, len(others) + 1)],
                           windows=windows, mode='branch')
    time = ts.tables.nodes.time
    return branch/2 + (time[leaf_index] + time[others])/2

def main():
    parser = argparse.ArgumentParser(description="Calculate pairwise coalescence times for a given leaf node.")
    parser.add_argument("-input", type=str, required=True, help="Path to the tree sequence file.")
    parser.add_argument("-leaf_index", type=int, required=True, help="Index of the leaf node.")
    parser.add_argument("-interval_size", type=int, required=True, help="Size of the interval.")
    parser.add_argument("-output", type=str, required=True, help="Output file prefix.")

    args = parser.parse_args()

    ts = tskit.load(args.input)
    all_coalescence_times = compute_all_pairwise_coalescence_times(ts, args.leaf_index, args.interval_size)
    np.savetxt(f"{args.output}_pairwise_coalescence_times.csv", all_coalescence_times, delimiter=",")
    
 
if __name__ == "__main__":
    main()
