#!/usr/bin/env python3

# Author: Hugo Bonnefous
# Name of the project: PhyloSystemX (PSX)


import argparse # To transform command line inputs into python variables.
import os # To list files in a directory.
import multiprocessing # To allow computation to occur on several threads / parallel computing <3
import time # Useful from time to time :) (to quantify time).

import benchmark.analysis_tools as tool



def parser():
    parser = argparse.ArgumentParser(description="This program computes a benchmark of the performances of the tool PSX_AncestralNetworkInference.py. (1) First, it uses PSX_NetworkEvolutionSimulator.py to simulate the evolution of protein interaction networks along a tree. (2) Then it uses PSX_AncestralNetworkInference.py to infer ancestral networks based on 'leaf' networks. (3) Finally, it compares inferred networks to simulated ones and compute recall and precision of the method. Those computations can be parallelized for more iterations. All results are summarized in a single output file.")
    parser.add_argument("-output_directory", type=str, help="Path to the output directory.")
    parser.add_argument("-n_iterations", type=int, help="Number of simulation/inference iterations to compute.")
    parser.add_argument("-n_threads", type=int, help="Number of threads you want to allocate to computation.")

    # Initial network parameters
    parser.add_argument("-evol_type", type=str, help="Mode of evolution: either 'random' or 'clustered'.")
    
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
    parser.add_argument("-mu_density", type=float, default=0.02, help="")
    parser.add_argument("-sigma_density", type=float, default=0.01, help="")
    parser.add_argument("-mu_relative_range", type=float, default=0.2, help="")
    parser.add_argument("-auto_sigma_adjustment", type=bool, default=True, help="")
    parser.add_argument("-p_missed_homology", type=float, default=0, help="Probability to 'miss' a node belonging to an homology group, represented by the probability not to inherit the hierarchic name of the parent node for the new one.")
    parser.add_argument("-p_edge_noise", type=float, default=0, help="Proportion of either 'false negative' edges (modelling incomplete knowledge) or 'false positive' edges (modelling experimental biases) among leaf 'real networks'. Represents the sparsity and unreliability of the data. The direction of the effect is determined by the argument 'edge_noise_type'.")
    parser.add_argument("-edge_noise_type", type=str, default="edge_loss", help="Type of edge noise. Either 'edge_gain' (to add false positive edges) or 'edge_loss' (to remove real edges).")
    
    args = parser.parse_args()

    return args



def main(args):

    output_directory = args.output_directory
    n_iterations = args.n_iterations
    n_threads = args.n_threads
    evol_type = args.evol_type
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

    outdir_path = tool.make_output_directory(output_directory)

    dir_benchmark_results = tool.make_output_directory(str(outdir_path) + "Results_of_analysis/")

    start_time = time.time()

    list_parameters = [evol_type, n_leaves, topology, total_length, expansion_factors, theta_nodes, mu_nodes, sigma_nodes, theta_density, mu_density, sigma_density, mu_relative_range, auto_sigma_adjustment, p_missed_homology, p_edge_noise, edge_noise_type]
    list_arguments = [ [outdir_path, dir_benchmark_results, list_parameters, i] for i in range(1,n_iterations+1) ]
    
    pool = multiprocessing.Pool(n_threads)
    pool.map(tool.iteration_benchmark_analysis, list_arguments)
    pool.close()

    outfile = open(outdir_path + str("results_analysis_all_rounds.csv"), "w")
    outfile.write("Depth;Evol_time;N_child_leaves;Age;Conservation_nodes;Conservation_edges;Recall_nodes;Precision_nodes;Recall_edges;Precision_edges;Inference_model;Topology;EF;N_leaves;Evolution_model;Evol_type;Theta_nodes;p_missed_homology;p_edge_noise;edge_noise_type\n")
    for file_path in os.listdir(dir_benchmark_results):
        infile = open(str(dir_benchmark_results) + str(file_path), "r")
        for line in infile:
            outfile.write(line)
        infile.close()
    outfile.close()

    elapsed_time = time.time() - start_time
    print("Elapsed time:", elapsed_time)
    print("End of computation.")


def run():
    args = parser()
    main(args)


if __name__ == '__main__':
    run()