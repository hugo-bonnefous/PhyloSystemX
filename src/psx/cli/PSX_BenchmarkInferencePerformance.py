#!/usr/bin/env python3

# Standard library imports
import argparse # To transform command line inputs into python variables.
from pathlib import Path

# Local imports
from psx.modules.benchmark.core_benchmark import run_benchmark



def parser():
    parser = argparse.ArgumentParser(description="This program computes a benchmark of the performances of "
                                     "the tool PSX_AncestralNetworkInference.py. "
                                     "(1) First, it uses PSX_NetworkEvolutionSimulator.py to simulate the evolution "
                                     "of protein interaction networks along a tree. "
                                     "(2) Then it uses PSX_AncestralNetworkInference.py to infer ancestral networks "
                                     "based on 'leaf' networks. "
                                     "(3) Finally, it compares inferred networks to simulated ones and compute "
                                     "recall and precision of the method. "
                                     "Those computations can be parallelized for more iterations. "
                                     "All results are summarized in a single output file.")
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
                        help="Multiplicative factors used to expand the initial tree "
                        "(do not indicate 1, already included).")

    # Evolution parameters
    parser.add_argument("--theta-nodes",
                        type=float,
                        default=0.01,
                        help="Ornstein-Uhlenbeck process parameter (evolution of network vertices). "
                        "Elastic force pulling the number of vertices back towards the mean value.")
    parser.add_argument("--mu-nodes",
                        type=int,
                        default=500,
                        help="Ornstein-Uhlenbeck process parameter (evolution of network vertices). "
                        "Mean number of vertices in the network.")
    parser.add_argument("--sigma-nodes",
                        type=float,
                        default=10,
                        help="Ornstein-Uhlenbeck process parameter (evolution of network vertices). "
                        "Multiplicator of random fluctuations.")
    parser.add_argument("--theta-density",
                        type=float,
                        default=0.01,
                        help="Ornstein-Uhlenbeck process parameter (evolution of network density). "
                        "Elastic force pulling the density back towards the mean value.")
    parser.add_argument("--mu-density",
                        type=float,
                        default=0.02,
                        help="Ornstein-Uhlenbeck process parameter (evolution of network density). "
                        "Mean density of the network.")
    parser.add_argument("--sigma-density",
                        type=float,
                        default=0.01,
                        help="Ornstein-Uhlenbeck process parameter (evolution of network density). "
                        "Multiplicator of random fluctuations.")
    parser.add_argument("--mu-relative-range",
                        type=float,
                        default=0.2,
                        help="Range of Ornstein-Uhlenbeck fluctuations around the mean, relatively to mean value "
                        "(2 standard deviations of all reached values will belong to "
                        "the interval [ µ ± mu-relative-range ]). "
                        "Needs to be used with the flag --auto-sigma-adjustment.")
    parser.add_argument("--auto-sigma-adjustment",
                        action=argparse.BooleanOptionalAction,
                        default=True,
                        help="Optional flag. Using the values of theta, mu and mu-relative-range "
                        "to set/constrain the value of sigma.")
    parser.add_argument("--p-missed-homology",
                        type=float,
                        default=0,
                        help="Probability to 'miss' a node belonging to an homology group, represented by "
                        "the probability not to inherit the hierarchic name of the parent node for the new one.")
    parser.add_argument("--p-edge-noise",
                        type=float,
                        default=0,
                        help="Proportion of either 'false negative' edges (modelling incomplete knowledge) or "
                        "'false positive' edges (modelling experimental biases) among leaf 'real networks'. "
                        "Represents the sparsity and unreliability of the data. "
                        "The direction of the effect is determined by the argument 'edge_noise_type'.")
    parser.add_argument("--edge-noise-type",
                        type=str,
                        default="edge_loss",
                        help="Type of edge noise. Either 'edge_gain' (to add false positive edges) "
                        "or 'edge_loss' (to remove real edges).")

    # Paralogy parameters
    parser.add_argument("--with-paralogy",
                        action=argparse.BooleanOptionalAction,
                        default=False,
                        help="Optional flag. Whether to enable node duplication/paralogy during network evolution.")
    parser.add_argument("--probability-duplication",
                        type=float,
                        default=0.0,
                        help="Probability that a vertex-addition event triggers the paralogy mechanism. "
                        "0 = never triggered (equivalent to disabling paralogy); "
                        "1 = always triggered.")
    parser.add_argument("--paralogy-edge-retention",
                        type=float,
                        default=0.0,
                        help="Probability that each edge of the parent node is retained by the new paralog node. "
                        "0 = no edges inherited; 0.5 = each edge retained with 50%% probability; 1 = all edges inherited.")
    
    args = parser.parse_args()

    return args



def main():
    args = parser()
    run_benchmark(args)



if __name__ == '__main__':
    main()