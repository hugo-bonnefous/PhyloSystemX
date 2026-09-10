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

    output_directory.mkdir(parents=True, exist_ok=True)

    dir_benchmark_results = output_directory / "Results_of_analysis"
    dir_benchmark_results.mkdir(parents=True, exist_ok=True)

    start_time = time.time()

    list_parameters = [args.evol_type, args.n_leaves, args.topology, args.total_length, args.expansion_factors, 
                       args.theta_nodes, args.mu_nodes, args.sigma_nodes, 
                       args.theta_density, args.mu_density, args.sigma_density, 
                       args.mu_relative_range, args.auto_sigma_adjustment,
                       args.p_missed_homology, args.p_edge_noise, args.edge_noise_type,
                       args.with_paralogy, args.probability_duplication, args.paralogy_edge_retention]
    list_arguments = [ [output_directory, dir_benchmark_results, list_parameters, i] for i in range(1,n_iterations+1) ]
    
    pool = multiprocessing.Pool(n_threads)
    pool.map(tool.iteration_benchmark_analysis, list_arguments)
    pool.close()

    file_path = output_directory / "results_analysis_all_rounds.csv"
    with file_path.open("w") as outfile:
        if args.with_paralogy:
            outfile.write("Depth;Evol_time;N_child_leaves;Age;Conservation_nodes;Conservation_edges;"
                          "Recall_nodes;Precision_nodes;Recall_edges;Precision_edges;Inference_model;"
                          "Topology;EF;N_leaves;Evolution_model;Evol_type;"
                          "Theta_nodes;p_missed_homology;p_edge_noise;edge_noise_type;"
                          "Recall_nodes_paralog;Precision_nodes_paralog;Recall_edges_plain;Precision_edges_plain;"
                          "Recall_edges_paralog;Precision_edges_paralog;"
                            "N_simul_nodes_total;N_simul_nodes_plain;N_simul_nodes_paralog;"
                            "N_simul_edges_total;N_simul_edges_plain;N_simul_edges_paralog\n")
        else:
            outfile.write("Depth;Evol_time;N_child_leaves;Age;Conservation_nodes;Conservation_edges;"
                        "Recall_nodes;Precision_nodes;Recall_edges;Precision_edges;Inference_model;"
                        "Topology;EF;N_leaves;Evolution_model;Evol_type;"
                        "Theta_nodes;p_missed_homology;p_edge_noise;edge_noise_type\n")
        for result_file_path in dir_benchmark_results.iterdir():
            with result_file_path.open("r") as infile:
                for line in infile:
                    outfile.write(line)

    elapsed_time = time.time() - start_time
    print("Elapsed time:", elapsed_time)
    print("End of computation.")