#!/usr/bin/env python3

# Standard library imports
import argparse # To transform command line inputs into python variables.
from pathlib import Path

# Local imports
from psx.modules.simulation.core_simulation import run_simulation



def parser():
    # This function converts commandline arguments to Python variables.
    parser = argparse.ArgumentParser(description="This program simulates the evolution of "
                                     "biological interaction networks along a phylogenetic tree. "
                                     "Evolutionary process involves node duplication (with partial edge conservation), "
                                     "node deletion and edge rewiring. Networks are undirected and unweighted.")
    parser.add_argument("-o", "--output-directory",
                        type=Path,
                        required=True,
                        help="Path to the output directory.")

    # Initial network parameters
    parser.add_argument("--evol-type",
                        type=str,
                        choices=["uniform", "clustered"],
                        default="clustered",
                        help="Mode of evolution: either 'uniform' or 'clustered' (default: clustered).")
    parser.add_argument("--network-model",
                        type=str,
                        choices=['ER', 'WS', 'BA'],
                        default="ER",
                        help="Model of initial ancestral network used in the simulation. "
                        "Either 'ER' (Erdös-Renyi), 'WS' (Watts-Strogatz) or 'BA' (Barabasi-Albert). "
                        "See NetworkX documentation for further precision.")
    parser.add_argument("--network-model-parameters",
                        nargs=3,
                        type=float,
                        help="Model parameters used to compute initial graph: n,k,p. "
                        "ER uses n 0 p; WS uses n k p; BA uses n k 0. "
                        "If no preference, write 0 0 0 and default parameters will be used. "
                        "See NetworkX documentation for further precision.")
    parser.add_argument("--n-maturation-steps",
                        type=int,
                        default=500,
                        help="Number of evolutionary steps to apply on seed network, "
                        "to obtain initial network of the simulation.")

    # Tree parameters
    parser.add_argument("--n-leaves",
                        type=int,
                        default=16,
                        help="Number of leaves in the tree.")
    parser.add_argument("--topology",
                        type=str,
                        choices=["symetrical", "asymetrical"],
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
                        default=0.2,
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
                        "(2 standard deviations of all reached values will belong to the interval "
                        "the interval [ µ ± mu-relative-range ]).\n"
                        "Needs to be used with the flag --auto-sigma-adjustment.")
    parser.add_argument("--auto-sigma-adjustment",
                        action=argparse.BooleanOptionalAction,
                        default=True,
                        help="Optional flag. Using the values of theta, mu and mu-relative-range "
                        "to set/constrain the value of sigma.")
    parser.add_argument("--p-missed-homology",
                        type=float,
                        default=0,
                        help="Probability to 'miss' a node belonging to an homology group, "
                        "represented by the probability not to inherit the hierarchic name "
                        "of the parent node for the new one.")
    parser.add_argument("--p-edge-noise",
                        type=float,
                        default=0,
                        help="Proportion of either 'false negative' edges (modelling incomplete knowledge) "
                        "or 'false positive' edges (modelling experimental biases) among leaf 'real networks'. "
                        "Represents the sparsity and unreliability of the data. "
                        "The direction of the effect is determined by the argument 'edge_noise_type'.")
    parser.add_argument("--edge-noise-type",
                        type=str,
                        default="edge_loss",
                        help="Type of edge noise. Either 'edge_gain' (to add false positive edges) "
                        "or 'edge_loss' (to remove real edges).")

    # Evolution parameters (paralogy)
    parser.add_argument("--with-paralogy",
                        action=argparse.BooleanOptionalAction,
                        default=False,
                        help="Master switch: whether to enable the paralogy mechanism during network evolution.")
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
    

    parser.add_argument("-v", "--verbose",
                        action=argparse.BooleanOptionalAction,
                        default=True,
                        help="Optional flag. Activate self-description of ongoing process.")

    args = parser.parse_args()

    return args



def main():
    args = parser()

    # Unpacking args as variables
    outdir = args.output_directory
    evol_type = args.evol_type
    network_model = args.network_model
    network_model_parameters = args.network_model_parameters
    n_maturation_steps = args.n_maturation_steps
    n_leaves = args.n_leaves
    topology = args.topology
    total_length = args.total_length
    expansion_factors = args.expansion_factors
    theta_nodes = args.theta_nodes
    mu_nodes = args.mu_nodes
    sigma_nodes = args.sigma_nodes
    theta_density = args.theta_density
    mu_density = args.mu_density
    sigma_density = args.sigma_density
    mu_relative_range = args.mu_relative_range
    auto_sigma_adjustment = args.auto_sigma_adjustment
    p_missed_homology = args.p_missed_homology
    p_edge_noise = args.p_edge_noise
    edge_noise_type = args.edge_noise_type
    with_paralogy = args.with_paralogy
    probability_duplication = args.probability_duplication
    paralogy_edge_retention = args.paralogy_edge_retention
    verbose = args.verbose

    # run_simulation() receives all args variables
    run_simulation(outdir,
                   evol_type,
                   network_model,
                   network_model_parameters,
                   n_maturation_steps,
                   n_leaves,
                   topology,
                   total_length,
                   expansion_factors,
                   theta_nodes,
                   mu_nodes,
                   sigma_nodes,
                   theta_density,
                   mu_density,
                   sigma_density,
                   mu_relative_range,
                   auto_sigma_adjustment,
                   p_missed_homology,
                   p_edge_noise,
                   edge_noise_type,
                   with_paralogy,
                   probability_duplication,
                   paralogy_edge_retention,
                   verbose)



if __name__ == '__main__':
    main()


