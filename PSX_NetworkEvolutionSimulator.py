#!/usr/bin/env python3

# Author: Hugo Bonnefous
# Name of the project: PhyloSystemX (PSX)

import argparse # To transform command line inputs into python variables.
import os # To create files and directories.
from math import sqrt # Useful numeric function.
import time as time # Useful from time to time :) (to quantify time).

import simulation.tree_manager as tm
import simulation.network_evolution as ne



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



def make_output_directory(outdir, expansion_factors):
    if outdir[-1] != "/":
        outdir = outdir + "/"
    if not os.path.exists(outdir):
        os.makedirs(outdir)

    list_EF = [1] # The expansion factor "1" corresponding to initial tree is not among the expansion_factors variable.
    if expansion_factors:
        for exp_factor in expansion_factors:
            list_EF.append(exp_factor)
    for EF in list_EF:
        subdir = str(outdir) + "Tree_EF_" + str(EF) + "/"
        os.makedirs(subdir)
        os.makedirs(subdir + "Raw_networks/")
        os.makedirs(subdir + "Filtered_networks/")

    return outdir, list_EF



def run():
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

    # main() receives all args variables
    main(outdir, evol_type, network_model, network_model_parameters, n_maturation_steps, n_leaves, topology, total_length, expansion_factors, theta_nodes, mu_nodes, sigma_nodes, theta_density, mu_density, sigma_density, mu_relative_range, auto_sigma_adjustment, p_missed_homology, p_edge_noise, edge_noise_type, verbose)



def main(outdir, evol_type, network_model, network_model_parameters, n_maturation_steps, n_leaves, topology, total_length, expansion_factors, theta_nodes, mu_nodes, sigma_nodes, theta_density, mu_density, sigma_density, mu_relative_range, auto_sigma_adjustment, p_missed_homology, p_edge_noise, edge_noise_type, verbose):

    if auto_sigma_adjustment:
        sigma_nodes = mu_nodes*mu_relative_range*sqrt(theta_nodes/2)
        sigma_density = mu_density*mu_relative_range*sqrt(theta_density/2)
    
    t0 = time.time()
    # Making output directory.
    outdir, list_EF = make_output_directory(outdir, expansion_factors)

    # Building a phylogenetic tree.
    if verbose:
        print("\n")
        print("Building phylogenetic tree...")
    list_treefile_path = list()
    simulated_tree, path_tree_outfile = tm.build_tree(n_leaves, topology, total_length, outdir)
    list_treefile_path.append(path_tree_outfile)
    if verbose:
        simulated_tree.print_plot()
        print(simulated_tree.as_string(schema="newick"))
        print("   Phylogenetic tree: OK")
        print("\n")

    # Building expanded versions of the tree
    if verbose:
        print("Building expanded versions of phylogenetic tree...")
    if expansion_factors:
        for exp_factor in expansion_factors:
            new_path_tree_outfile = tm.expand_tree(path_tree_outfile, exp_factor, outdir)
            list_treefile_path.append(new_path_tree_outfile)
    if verbose:
        print("   Expanding trees: OK.")
        print("\n")

    # Generating an initial random ancestral network.
    if verbose:
        print("Building initial network...")
    initial_network = ne.initial_network_generator(network_model, network_model_parameters)
    initial_network = ne.initial_network_maturation(evol_type, mu_nodes, mu_density, mu_relative_range, theta_nodes, theta_density, initial_network, n_maturation_steps, verbose)
    if verbose:
        print("\n")

    # Simulating networks evolution along the phylogenetic trees.
    if verbose:
        print("Simulating network evolution along the phylogenetic tree...")
        print("\n")
    # For every version of the tree:
    mapping_EF_to_result_files = dict()
    for EF in list_EF:
        if verbose:
            print("   Simulation for EF", EF, ":")
        subdir = str(outdir) + "Tree_EF_" + str(EF) + "/"

        mapping_EF_to_result_files[EF] = dict()
        
        mapping_EF_to_result_files = ne.evolution_network_along_a_tree(subdir, initial_network, theta_nodes, mu_nodes, sigma_nodes, theta_density, mu_density, sigma_density, p_missed_homology, p_edge_noise, edge_noise_type, verbose, mapping_EF_to_result_files, EF, evol_type)
        if verbose:
            print("   Simulation for EF", EF, ": OK")
            print("\n")
    
    # Saving simulation parameters.
    path_command_line_reminder = str(outdir) + "simulation_parameters.txt"
    reminder = open(path_command_line_reminder, "w")
    reminder.write("_____Parameters used for the simulation_____\n\n*****Seed_network*****\nSeed network model and parameters: " + str(network_model) + " " + str(network_model_parameters) + "\n\n*****Network evolution*****\ntheta_nodes: " + str(theta_nodes) + "\nmu_nodes: " + str(mu_nodes) + "\nsigma_nodes: " + str(sigma_nodes) + "\ntheta_density: " + str(theta_density) + "\nmu_density: " + str(mu_density) + "\nsigma_density: " + str(sigma_density) + "\np_missed_homology: " + str(p_missed_homology) + "\np_edge_noise: " + str(p_edge_noise) + "(" + str(edge_noise_type) + ")" + "\n\n*****Tree parameters*****\nn_leaves: " + str(n_leaves) + "\ntopology: " + str(topology) + "\nExpansion factors: " + str(expansion_factors) + "\n")
    reminder.close()

    computational_time = time.time() - t0
    if verbose:
        print("Time: ", computational_time)
        print("End of computation.")
    return mapping_EF_to_result_files



if __name__ == '__main__':
    run()


