#!/usr/bin/env python3

# Author: Hugo Bonnefous
# Name of the project: PhyloSystemX (PSX)

import argparse # To transform command line inputs into python variables.
from psx.modules.simulation.core_simulation import run_simulation



def parser():
    "This function converts commandline arguments to Python variables."
    parser = argparse.ArgumentParser(description="This program simulates the evolution of biological interaction networks along a phylogenetic tree. Evolutionary process involves node duplication (with partial edge conservation), node deletion and edge rewiring. Networks are undirected and unweighted.")
    parser.add_argument("-output_directory", type=str, help="Path to the output directory.")

    # Initial network parameters
    parser.add_argument("-evol_type", type=str, help="Mode of evolution: either 'random' or 'clustered'.")
    parser.add_argument("-network_model", type=str, help="Model of initial ancestral network used in the simulation. Either 'ER' (Erdös-Renyi), 'WS' (Watts-Strogatz) or 'BA' (Barabasi-Albert). See NetworkX documentation for further precision.")
    parser.add_argument("-network_model_parameters", nargs=3, type=float, help="Model parameters used to compute initial graph: n,k,p. ER uses n 0 p; WS uses n k p; BA uses n k 0. If no preference, write 0 0 0 and default parameters will be used.")
    parser.add_argument("-n_maturation_steps", type=int, default=500, help="Number of evolutionary steps to apply on seed network, to obtain initial network of the simulation.")

    # Tree parameters
    parser.add_argument("-n_leaves", type=int, default=16, help="Number of leaves in the tree.")
    parser.add_argument("-topology", type=str, default="symetrical", help="Either 'symetrical' or 'asymetrical', indicating the topology of the tree.")
    parser.add_argument("-total_length", type=float, default=240.0, help="Total branch length used to renormalize trees.")
    parser.add_argument("-expansion_factors", nargs='*', type=int, help="Multiplicative factors used to expand the initial tree (do not indicate 1, already included).")

    # Evolution parameters
    parser.add_argument("-theta_nodes", type=float, default=0.01, help="")
    parser.add_argument("-mu_nodes", type=int, default=500, help="")
    parser.add_argument("-sigma_nodes", type=float, default=10, help="")
    parser.add_argument("-theta_density", type=float, default=0.01, help="")
    parser.add_argument("-mu_density", type=float, default=0.2, help="")
    parser.add_argument("-sigma_density", type=float, default=0.01, help="")
    parser.add_argument("-mu_relative_range", type=float, default=0.2, help="")
    parser.add_argument("-auto_sigma_adjustment", type=bool, default=True, help="")
    parser.add_argument("-p_missed_homology", type=float, default=0, help="Probability to 'miss' a node belonging to an homology group, represented by the probability not to inherit the hierarchic name of the parent node for the new one.")
    parser.add_argument("-p_edge_noise", type=float, default=0, help="Proportion of either 'false negative' edges (modelling incomplete knowledge) or 'false positive' edges (modelling experimental biases) among leaf 'real networks'. Represents the sparsity and unreliability of the data. The direction of the effect is determined by the argument 'edge_noise_type'.")
    parser.add_argument("-edge_noise_type", type=str, default="edge_loss", help="Type of edge noise. Either 'edge_gain' (to add false positive edges) or 'edge_loss' (to remove real edges).")

    parser.add_argument("-verbose", type=bool, default=True, help="Optional. Activate self-description of ongoing process? True (default) / False.")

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
    verbose = args.verbose

    # run_simulation() receives all args variables
    run_simulation(outdir, evol_type, network_model, network_model_parameters, n_maturation_steps, n_leaves, topology, total_length, expansion_factors, theta_nodes, mu_nodes, sigma_nodes, theta_density, mu_density, sigma_density, mu_relative_range, auto_sigma_adjustment, p_missed_homology, p_edge_noise, edge_noise_type, verbose)



if __name__ == '__main__':
    main()


