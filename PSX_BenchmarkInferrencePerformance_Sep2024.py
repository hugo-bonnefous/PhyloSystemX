#!/usr/bin/env python3

#################### VERSION OF THE SCRIPT ####################

# Author: Hugo Bonnefous
# Date of release / version of the script: 04/09/2024
# Name of the project: PhyloSystemX (PSX)



#################### DESCRIPTION OF THE SCRIPT ####################

# STRUCTURE:

    # Version of the script
    # Description of the script (you are currently here, congratulations)
    # Module importation
    # Definition of functions
    # Script
        # Actual succession of operations, using previously defined functions.



#################### MODULE IMPORTATION ####################

import argparse # To transform command line inputs into python variables.
import os # To create files and directories.
import dendropy as ddp # To manage tree structures.
import math # Why not?
import multiprocessing # To allow computation to occur on several threads / parallel computing <3
import PSX_AncestralNetworksInference_Sep2024 as psx_infer # The inference tool we want to benchmark!
import PSX_NetworkEvolutionSimulator_Sep2024 as psx_simul # The evolution simulator that will create the reference datasets for the benchmark!
import time # Useful from time to time :) (to quantify time).



#################### DEFINITION OF FUNCTIONS ####################



def make_output_directory(outdir):
# This function creates a directory for output files, if the directory does not exist yet.
    if outdir[-1] != "/":
        outdir = outdir + "/"
    if not os.path.exists(outdir):
        os.makedirs(outdir)
    return(outdir)



def compute_internal_node_topological_depth_and_evol_time(tree):

    mapping_treenode_to_values = dict()
    for treenode in tree.preorder_internal_node_iter():
        mapping_treenode_to_values[treenode] = dict()
        evol_time = treenode.distance_from_root()
        mapping_treenode_to_values[treenode]["evol_time"] = evol_time
        depth = str(treenode.label).split("_")[0]
        mapping_treenode_to_values[treenode]["depth"] = depth

        list_leaves = list(treenode.leaf_nodes())
        n_leaves = len(list_leaves)
        mapping_treenode_to_values[treenode]["n_leaves"] = n_leaves
        list_leaf_names = [ str(leaf.taxon).translate({ord(i): None for i in "'"}) for leaf in list_leaves ]
        mapping_treenode_to_values[treenode]["list_leaves"] = list_leaf_names
        age = treenode.distance_from_tip()
        mapping_treenode_to_values[treenode]["age"] = age

    return(mapping_treenode_to_values)



def name_tree_nodes(node, node_id, level_from_root, rename_internal_treenodes): # This function is mainly based on a script provided by Charles Bernard. Thanks a lot to him.
    if not node.is_leaf():
        if rename_internal_treenodes: #delete
            node.label = str(level_from_root) + "_" + str(node_id) #backtab
            node_id += 1 # backtab
        for child_node in node.child_node_iter():
            node_id = name_tree_nodes(child_node, node_id, level_from_root + 1, rename_internal_treenodes)
    else:
        node_label =  str(node.taxon)
        node_label = node_label.translate({ord(i): None for i in "'"}) # Get rid of supplementary "'" added by "str(node.taxon)".
        node.label = node_label
        #print("   Taxon:", node.taxon, len(str(node.taxon)), "Label:", node_label, len(node_label))
    return(node_id)



def obtain_set_edges(path_network, header):
    set_edges = set()
    network = open(path_network, "r")
    if header:
        next(network)
    for line in network:
        line = str(line.rstrip())
        if len(line) > 0:
            fields = line.split(";")
            protein1, protein2 = str(fields[0]), str(fields[1])
            if protein1 < protein2:
                edge = ";".join([protein1, protein2])
            else:
                edge = ";".join([protein2, protein1])
            set_edges.add(edge)
    network.close()
    return(set_edges)



def obtain_set_edges_with_threshold(path_network, threshold, header):
    set_edges = set()
    network = open(path_network, "r")
    if header:
        next(network)
    for line in network:
        line = str(line.rstrip())
        if len(line) > 0:
            fields = line.split(";")
            protein1, protein2, score = str(fields[0]), str(fields[1]), float(fields[2])
            if protein1 < protein2:
                edge = ";".join([protein1, protein2])
            else:
                edge = ";".join([protein2, protein1])
            if score>=threshold:
                set_edges.add(edge)
    network.close()
    return(set_edges)



def obtain_set_edges_with_threshold_SandO(path_network, threshold, header):
    set_edges = set()
    network = open(path_network, "r")
    if header:
        next(network)
    for line in network:
        line = str(line.rstrip())
        if len(line) > 0:
            fields = line.split(";")
            protein1, protein2, score_Sankoff, score_IAO = str(fields[0]), str(fields[1]), float(fields[2]), float(fields[3])
            score = score_Sankoff + score_IAO
            if protein1 < protein2:
                edge = ";".join([protein1, protein2])
            else:
                edge = ";".join([protein2, protein1])
            if score>=threshold+1:
                set_edges.add(edge)
    network.close()
    return(set_edges)



def map_treenode_to_network_file(path_table_treenode_to_filepath):
    mapping_nodename_to_networkfile = dict()
    infile = open(path_table_treenode_to_filepath, "r")
    for line in infile:
        line = line.rstrip()
        if len(line) > 0:
            fields = line.split(";")
            nodename, networkfile = str(fields[0]), str(fields[1])
            mapping_nodename_to_networkfile[nodename] = networkfile
    infile.close()
    return(mapping_nodename_to_networkfile)



def compute_networks_similarity(treenode_label, path_simulated_network, path_inferred_network, mapping_network_to_orthogroups, list_leaves, mapping_leafname_to_content, inference_model, threshold=0):

    set_simulated_orthogroups = mapping_network_to_orthogroups["simul"][treenode_label]
    set_inferred_orthogroups = mapping_network_to_orthogroups["infer"][treenode_label]
    true_positive_orthogroups = set_inferred_orthogroups.intersection(set_simulated_orthogroups)

    # Compute recall and precision
    if len(set_simulated_orthogroups)>0:
        recall_nodes = len(true_positive_orthogroups) / len(set_simulated_orthogroups)
    else:
        recall_nodes = 0

    if len(set_inferred_orthogroups) > 0:
        precision_nodes = len(true_positive_orthogroups) / len(set_inferred_orthogroups)
    else:
        precision_nodes = 0

    set_simulated_edges = obtain_set_edges(path_simulated_network, header=False)
    if inference_model in [ "S_0.5", "S_1" ]:
        set_inferred_edges = obtain_set_edges_with_threshold(path_inferred_network, threshold, header=True)
    elif inference_model == "S_and_O":
        set_inferred_edges = obtain_set_edges_with_threshold_SandO(path_inferred_network, threshold, header=True)
    else:
        set_inferred_edges = obtain_set_edges(path_inferred_network, header=True)
    true_positive_edges = set_inferred_edges.intersection(set_simulated_edges)

    if len(set_simulated_edges)>0:
        recall_edges = len(true_positive_edges) / len(set_simulated_edges)
    else:
        recal_edges = 0

    if len(set_inferred_edges) > 0:
        precision_edges = len(true_positive_edges) / len(set_inferred_edges)
    else:
        precision_edges = 0

    # Compute average conservation between treenode and leaves.
    conservation_orthogroups, conservation_edges = 0, 0

    for leaf_name in list_leaves:
        set_orthogroups_leaf = mapping_leafname_to_content[leaf_name]["orthogroups"]
        p_orthogroups = len(set_orthogroups_leaf.intersection(set_simulated_orthogroups)) / len(set_simulated_orthogroups)
        conservation_orthogroups += p_orthogroups

        set_edges_leaf = mapping_leafname_to_content[leaf_name]["edges"]
        p_edges = len(set_edges_leaf.intersection(set_simulated_edges)) / len(set_simulated_edges)
        conservation_edges += p_edges

    conservation_orthogroups = conservation_orthogroups/len(list_leaves)
    conservation_edges = conservation_edges/len(list_leaves)

    return(recall_nodes, precision_nodes, recall_edges, precision_edges, conservation_orthogroups, conservation_edges)



def analyse_results(tree, path_table_nodename_orthogroups_simul, path_table_nodename_orthogroups_infer, mapping_internal_nodes_to_simul_networkfile, mapping_internal_nodes_to_infer_networkfile, mapping_leafname_to_content, mapping_treenode_to_values, inference_model, topology, EF, n_leaves, evol_type, theta_nodes, p_missed_homology, p_edge_noise, edge_noise_type):

    # Computing mapping_network_to_orthogroups
    mapping_network_to_orthogroups = {'simul': {}, 'infer': {}}

    file_simulated_orthogroups = open(path_table_nodename_orthogroups_simul, "r")
    for line in file_simulated_orthogroups:
        line = line.rstrip()
        if len(line) > 0: # Line format: nodelabel;group1,group2,group3
            fields = line.split(";")
            node, set_orthogroups = str(fields[0]), set(fields[1].split(","))
            mapping_network_to_orthogroups["simul"][node] = set_orthogroups
    file_simulated_orthogroups.close()

    file_inferred_orthogroups = open(path_table_nodename_orthogroups_infer, "r")
    for line in file_inferred_orthogroups:
        line = line.rstrip()
        if len(line) > 0: # Line format: nodelabel;group1,group2,group3
            fields = line.split(";")
            node, set_orthogroups = str(fields[0]), set(fields[1].split(","))
            mapping_network_to_orthogroups["infer"][node] = set_orthogroups
    file_inferred_orthogroups.close()
    
    output_text = ""
    for treenode in tree.postorder_internal_node_iter():

        depth = mapping_treenode_to_values[treenode]["depth"]
        evol_time = mapping_treenode_to_values[treenode]["evol_time"]
        n_children_leaves = mapping_treenode_to_values[treenode]["n_leaves"]
        list_leaves = mapping_treenode_to_values[treenode]["list_leaves"]
        age = mapping_treenode_to_values[treenode]["age"]

        treenode_label = str(treenode.label)
        path_simulated_network = mapping_internal_nodes_to_simul_networkfile[treenode_label]
        path_inferred_network = mapping_internal_nodes_to_infer_networkfile[treenode_label]

        if inference_model in [ "S_0.5", "S_and_O" ]:
            recall_nodes, precision_nodes, recall_edges, precision_edges, conservation_orthogroups, conservation_edges = compute_networks_similarity(treenode_label, path_simulated_network, path_inferred_network, mapping_network_to_orthogroups, list_leaves, mapping_leafname_to_content, inference_model, threshold=0.5)
        elif inference_model == "S_1":
            recall_nodes, precision_nodes, recall_edges, precision_edges, conservation_orthogroups, conservation_edges = compute_networks_similarity(treenode_label, path_simulated_network, path_inferred_network, mapping_network_to_orthogroups, list_leaves, mapping_leafname_to_content, inference_model, threshold=1)
        else:
            recall_nodes, precision_nodes, recall_edges, precision_edges, conservation_orthogroups, conservation_edges = compute_networks_similarity(treenode_label, path_simulated_network, path_inferred_network, mapping_network_to_orthogroups, list_leaves, mapping_leafname_to_content, inference_model)

        output_text = output_text + ";".join([str(depth), str(evol_time), str(n_children_leaves), str(age), str(conservation_orthogroups), str(conservation_edges), str(recall_nodes), str(precision_nodes), str(recall_edges), str(precision_edges), str(inference_model), str(topology), str(EF), str(n_leaves), str(evol_type)+"_"+str(theta_nodes), str(evol_type), str(theta_nodes), str(p_missed_homology), str(p_edge_noise), str(edge_noise_type)]) + "\n"

    return(output_text)



def load_leaf_network_content(path_table_orthogroups_in_networks_leaves_simul, path_table_nodename_filename_leaves_simul):

    mapping_leafname_to_content = dict()

    file_orthogroups = open(path_table_orthogroups_in_networks_leaves_simul, "r")
    for line in file_orthogroups:
        line = line.rstrip()
        if len(line) > 0: # Line format: nodelabel;group1,group2,group3
            fields = line.split(";")
            leafname, set_orthogroups = str(fields[0]), set(fields[1].split(","))
            mapping_leafname_to_content[leafname] = dict()
            mapping_leafname_to_content[leafname]["orthogroups"] = set_orthogroups
    file_orthogroups.close()

    file_mapping = open(path_table_nodename_filename_leaves_simul, "r")
    for line in file_mapping:
        line = line.rstrip()
        if len(line) > 0:
            fields = line.split(";")
            leafname, path_network = str(fields[0]), str(fields[1])

            set_edges = set()
            network = open(path_network, "r")
            for line in network:
                line = str(line.rstrip())
                if len(line) > 0:
                    fields = line.split(";")
                    protein1, protein2 = str(fields[0]), str(fields[1])
                    if protein1 < protein2:
                        edge = ";".join([protein1, protein2])
                    else:
                        edge = ";".join([protein2, protein1])
                    set_edges.add(edge)
            network.close()
            mapping_leafname_to_content[leafname]["edges"] = set_edges

    file_mapping.close()

    return(mapping_leafname_to_content)



def iteration_benchmark_analysis(args):

    start_time_iteration = time.time()

    outdir_path, dir_benchmark_results, list_parameters, n = args[0], args[1], args[2], args[3]
    evol_type, n_leaves, topology, total_length, expansion_factors, theta_nodes, mu_nodes, sigma_nodes, theta_density, mu_density, sigma_density, mu_relative_range, auto_sigma_adjustment, p_missed_homology, p_edge_noise, edge_noise_type = list_parameters[0], list_parameters[1], list_parameters[2], list_parameters[3], list_parameters[4], list_parameters[5], list_parameters[6], list_parameters[7], list_parameters[8], list_parameters[9], list_parameters[10], list_parameters[11], list_parameters[12], list_parameters[13], list_parameters[14], list_parameters[15]
    print("Iteration",n,"ongoing...")



    # Create output directory for this iteration
    iteration_outdir = make_output_directory(str(outdir_path) + "Round_" + str(n) + "/")

    # SIMULATION

    start_time_simul = time.time()
    mapping_EF_to_result_files = psx_simul.main(outdir = str(iteration_outdir) + "Simulated_networks/", evol_type=evol_type, network_model='ER', network_model_parameters=(mu_nodes, 0, mu_density), n_maturation_steps=1000, n_leaves=n_leaves, topology=topology, total_length=total_length, expansion_factors=expansion_factors, theta_nodes=theta_nodes, mu_nodes=mu_nodes, sigma_nodes=sigma_nodes, theta_density=theta_density, mu_density=mu_density, sigma_density=sigma_density, mu_relative_range=mu_relative_range, auto_sigma_adjustment=auto_sigma_adjustment, p_missed_homology=p_missed_homology, p_edge_noise=p_edge_noise, edge_noise_type=edge_noise_type, verbose=False)
    total_time_simul = time.time() - start_time_simul
    print("                                         Iter.", n, "Simul:", total_time_simul)


    # INFERENCES

    start_time_inference = time.time()
    mapping_inference_to_results = dict()

    for EF in mapping_EF_to_result_files:
        mapping_inference_to_results[EF] = dict()

        path_tree_file = mapping_EF_to_result_files[EF]["simul_tree"]
        path_table_nodename_filename_leaves_simul_filtered = mapping_EF_to_result_files[EF]["leaf_networks_filtered"]
        path_table_orthogroups_in_networks_leaves_simul_filtered = mapping_EF_to_result_files[EF]["leaf_orthogroups_filtered"]

        time_S = time.time()
        path_table_orthogroups_in_networks_infer, path_table_nodename_filename_all_nodes_infer = psx_infer.main(tree_file = path_tree_file, table_leafname_filename = path_table_nodename_filename_leaves_simul_filtered, output_directory = str(iteration_outdir) + "Inferred_networks_EF" + str(EF) + "_S/", directed = False, inference_method = "simple_Sankoff", cost_gain=1, cost_loss=1, table_leafname_orthogroups = path_table_orthogroups_in_networks_leaves_simul_filtered, rename_internal_treenodes=False, verbose=False)
        mapping_inference_to_results[EF]["S_0.5"] = [path_table_orthogroups_in_networks_infer, path_table_nodename_filename_all_nodes_infer]
        mapping_inference_to_results[EF]["S_1"] = [path_table_orthogroups_in_networks_infer, path_table_nodename_filename_all_nodes_infer]
        time_S = time.time() - time_S
        print("                                                                                Iter.",n, "- EF", EF, "- Time Sankoff:", time_S)

        time_O = time.time()
        path_table_orthogroups_in_networks_infer, path_table_nodename_filename_all_nodes_infer = psx_infer.main(tree_file = path_tree_file, table_leafname_filename = path_table_nodename_filename_leaves_simul_filtered, output_directory = str(iteration_outdir) + "Inferred_networks_EF" + str(EF) + "_O/", directed = False, inference_method = "simple_IAO", cost_gain=1, cost_loss=1, table_leafname_orthogroups = path_table_orthogroups_in_networks_leaves_simul_filtered, rename_internal_treenodes=False, verbose=False)
        mapping_inference_to_results[EF]["O"] = [path_table_orthogroups_in_networks_infer, path_table_nodename_filename_all_nodes_infer]
        time_O = time.time() - time_O
        print("                                                                                Iter.",n, "- EF", EF, "- Time Ortho-edges:", time_O)

    total_time_inference = time.time() - start_time_inference
    


    # ANALYSIS

    start_time_analysis = time.time()

    outfile = open(str(dir_benchmark_results) + "results_analysis_round_" + str(n) + ".csv", "w")

    for EF in mapping_EF_to_result_files:

        # Get simulated data for internal nodes
        path_table_orthogroups_in_networks_internal_nodes_simul = mapping_EF_to_result_files[EF]["internal_orthogroups"]
        path_table_nodename_filename_internal_nodes_simul = mapping_EF_to_result_files[EF]["internal_networks"]
        mapping_internal_nodes_to_simul_networkfile = map_treenode_to_network_file(path_table_nodename_filename_internal_nodes_simul)

        # Get simulated data for leaves
        path_table_orthogroups_in_networks_leaves_simul = mapping_EF_to_result_files[EF]["leaf_orthogroups"]
        path_table_nodename_filename_leaves_simul = mapping_EF_to_result_files[EF]["leaf_networks"]
        mapping_leafname_to_content = load_leaf_network_content(path_table_orthogroups_in_networks_leaves_simul, path_table_nodename_filename_leaves_simul)

        # Get simulated tree
        path_tree_file = mapping_EF_to_result_files[EF]["simul_tree"]
        tree = ddp.Tree.get(path=path_tree_file, schema="newick", rooting="default-rooted")

        # Compute topological information on treenodes distance, age...
        mapping_treenode_to_values = compute_internal_node_topological_depth_and_evol_time(tree)
        
        for inference_model in mapping_inference_to_results[EF]:

            # Get inferred data
            path_table_orthogroups_in_networks_infer = mapping_inference_to_results[EF][inference_model][0]
            path_table_nodename_filename_all_nodes_infer = mapping_inference_to_results[EF][inference_model][1]
            mapping_internal_nodes_to_infer_networkfile = map_treenode_to_network_file(path_table_nodename_filename_all_nodes_infer)

            # Write results
            output_text = analyse_results(tree, path_table_orthogroups_in_networks_internal_nodes_simul, path_table_orthogroups_in_networks_infer, mapping_internal_nodes_to_simul_networkfile, mapping_internal_nodes_to_infer_networkfile, mapping_leafname_to_content, mapping_treenode_to_values, inference_model, topology, EF, n_leaves, evol_type, theta_nodes, p_missed_homology, p_edge_noise, edge_noise_type)
            outfile.write(output_text)
    
    outfile.close()

    total_time_analysis = time.time() - start_time_analysis
    total_time_iteration = time.time() - start_time_iteration

    print("   Iteration", n, "| Total time:", total_time_iteration, "|", round(100*total_time_simul/total_time_iteration, 2),"% Simulation,", round(100*total_time_inference/total_time_iteration, 2), "% Inference,", round(100*total_time_analysis/total_time_iteration, 2), "% Analysis")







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

    return(args.output_directory, args.n_iterations, args.n_threads, args.evol_type, args.n_leaves, args.topology, args.total_length, args.expansion_factors, args.theta_nodes, args.mu_nodes, args.sigma_nodes, args.theta_density, args.mu_density, args.sigma_density, args.mu_relative_range, args.auto_sigma_adjustment, args.p_missed_homology, args.p_edge_noise, args.edge_noise_type)



def main(output_directory, n_iterations, n_threads, evol_type, n_leaves, topology, total_length, expansion_factors, theta_nodes, mu_nodes, sigma_nodes, theta_density, mu_density, sigma_density, mu_relative_range, auto_sigma_adjustment, p_missed_homology, p_edge_noise, edge_noise_type):

    outdir_path = make_output_directory(output_directory)

    dir_benchmark_results = make_output_directory(str(outdir_path) + "Results_of_analysis/")

    start_time = time.time()

    list_parameters = [evol_type, n_leaves, topology, total_length, expansion_factors, theta_nodes, mu_nodes, sigma_nodes, theta_density, mu_density, sigma_density, mu_relative_range, auto_sigma_adjustment, p_missed_homology, p_edge_noise, edge_noise_type]
    list_arguments = [ [outdir_path, dir_benchmark_results, list_parameters, i] for i in range(1,n_iterations+1) ]
    
    pool = multiprocessing.Pool(n_threads)
    pool.map(iteration_benchmark_analysis, list_arguments)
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
    output_directory, n_iterations, n_threads, evol_type, n_leaves, topology, total_length, expansion_factors, theta_nodes, mu_nodes, sigma_nodes, theta_density, mu_density, sigma_density, mu_relative_range, auto_sigma_adjustment, p_missed_homology, p_edge_noise, edge_noise_type = parser()
    main(output_directory, n_iterations, n_threads, evol_type, n_leaves, topology, total_length, expansion_factors, theta_nodes, mu_nodes, sigma_nodes, theta_density, mu_density, sigma_density, mu_relative_range, auto_sigma_adjustment, p_missed_homology, p_edge_noise, edge_noise_type)


if __name__ == '__main__':
    run()