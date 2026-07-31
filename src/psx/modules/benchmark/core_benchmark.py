# Standard library imports
import multiprocessing # To allow computation to occur on several threads / parallel computing <3
from pathlib import Path # To manage paths in a more elegant way than with strings.
import time # Useful from time to time :) (to quantify time).

# Local imports
import psx.modules.benchmark.analysis_tools as tool



def run_benchmark(args):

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

    output_directory.mkdir(parents=True, exist_ok=True)

    dir_benchmark_results = output_directory / "Results_of_analysis"
    dir_benchmark_results.mkdir(parents=True, exist_ok=True)

    start_time = time.time()

    list_parameters = [evol_type, n_leaves, topology, total_length, expansion_factors, 
                       theta_nodes, mu_nodes, sigma_nodes, 
                       theta_density, mu_density, sigma_density, 
                       mu_relative_range, auto_sigma_adjustment, p_missed_homology, p_edge_noise, edge_noise_type]
    list_arguments = [ [output_directory, dir_benchmark_results, list_parameters, i] for i in range(1,n_iterations+1) ]
    
    pool = multiprocessing.Pool(n_threads)
    pool.map(tool.iteration_benchmark_analysis, list_arguments)
    pool.close()

    file_path = output_directory / "results_analysis_all_rounds.csv"
    with file_path.open("w") as outfile:
        outfile.write("Depth;Evol_time;N_child_leaves;Age;Conservation_nodes;Conservation_edges;"
                      "Recall_nodes;Precision_nodes;Recall_edges;Precision_edges;Inference_model;"
                      "Topology;EF;N_leaves;Evolution_model;Evol_type;"
                      "Theta_nodes;p_missed_homology;p_edge_noise;edge_noise_type\n")
        for file_path in dir_benchmark_results.iterdir():
            with file_path.open("r") as infile:
                for line in infile:
                    outfile.write(line)

    elapsed_time = time.time() - start_time
    print("Elapsed time:", elapsed_time)
    print("End of computation.")