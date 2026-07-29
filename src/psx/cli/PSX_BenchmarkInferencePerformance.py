#!/usr/bin/env python3

import argparse # To transform command line inputs into python variables.
from pathlib import Path
from psx.modules.benchmark.core_benchmark import run_benchmark



def parser():
    parser = argparse.ArgumentParser(description="This program computes a benchmark of the performances of the tool PSX_AncestralNetworkInference.py. (1) First, it uses PSX_NetworkEvolutionSimulator.py to simulate the evolution of protein interaction networks along a tree. (2) Then it uses PSX_AncestralNetworkInference.py to infer ancestral networks based on 'leaf' networks. (3) Finally, it compares inferred networks to simulated ones and compute recall and precision of the method. Those computations can be parallelized for more iterations. All results are summarized in a single output file.")
    parser.add_argument("-o", "--output-directory",
                        type=Path,
                        required=True,
                        help="Path to the output directory.")
    parser.add_argument("-n", "--n-iterations",
                        type=int,
                        required=True,
                        help="Number of simulation/inference iterations to compute.")
    parser.add_argument("-t", "--n-threads",
                        type=int,
                        default=1,
                        help="Number of threads you want to allocate to computation.")

    # Initial network parameters
    parser.add_argument("--evol-type",
                        type=str,
                        choices=['uniform', 'clustered'],
                        default='clustered',
                        help="Mode of evolution: either 'uniform' or 'clustered' (default: clustered).")
    
    # Tree parameters
    parser.add_argument("--n-leaves",
                        type=int,
                        default=16,
                        help="Number of leaves in the tree.")
    parser.add_argument("--topology",
                        type=str,
                        default="symetrical",
                        help="Either 'symetrical' or 'asymetrical', indicating the topology of the tree.")
    parser.add_argument("--total-length",
                        type=float,
                        default=240.0,
                        help="Total branch length used to renormalize trees.")
    parser.add_argument("--expansion-factors",
                        nargs='*',
                        type=int,
                        help="Multiplicative factors used to expand the initial tree (do not indicate 1, already included).")

    # Evolution parameters
    parser.add_argument("--theta-nodes",
                        type=float,
                        default=0.01,
                        help="")
    parser.add_argument("--mu-nodes",
                        type=int,
                        default=500,
                        help="Target number of network nodes/vertices (average).")
    parser.add_argument("--sigma-nodes",
                        type=float,
                        default=10,
                        help="Multiplicative factor of random variation (nodes/vertices).")
    parser.add_argument("--theta-density",
                        type=float,
                        default=0.01,
                        help="")
    parser.add_argument("--mu-density",
                        type=float,
                        default=0.02,
                        help="Target network density (average).")
    parser.add_argument("--sigma-density",
                        type=float,
                        default=0.01,
                        help="Multiplicative factor of random variation (density)")
    parser.add_argument("--mu-relative-range",
                        type=float,
                        default=0.2,
                        help="")
    parser.add_argument("--auto-sigma-adjustment",
                        action=argparse.BooleanOptionalAction,
                        default=True,
                        help="Setting sigma from the values of theta and mu to control random variations (default:enabled).")
    parser.add_argument("--p-missed-homology",
                        type=float,
                        default=0,
                        help="Probability to 'miss' a node belonging to an homology group, represented by the probability not to inherit the hierarchic name of the parent node for the new one.")
    parser.add_argument("--p-edge-noise",
                        type=float,
                        default=0,
                        help="Proportion of either 'false negative' edges (modelling incomplete knowledge) or 'false positive' edges (modelling experimental biases) among leaf 'real networks'. Represents the sparsity and unreliability of the data. The direction of the effect is determined by the argument 'edge_noise_type'.")
    parser.add_argument("--edge-noise-type",
                        type=str,
                        default="edge_loss",
                        help="Type of edge noise. Either 'edge_gain' (to add false positive edges) or 'edge_loss' (to remove real edges).")
    
    args = parser.parse_args()

    return args



def main():
    args = parser()
    run_benchmark(args)



if __name__ == '__main__':
    main()