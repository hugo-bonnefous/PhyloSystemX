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
        # [1] Generation of a random tree. Generation of a random ancestral network seed.
        # [2] Computation of the network evolution along the simulated tree: iterative random gains/losses of nodes and edges (parametric model of evolution based on Ornstein-Uhlenbeck process).
        # [3] Production of result files.
    # Script
        # Actual succession of operations, using previously defined functions.



#################### MODULE IMPORTATION ####################

import argparse # To transform command line inputs into python variables.
import os # To create files and directories.
import networkx as nx # To manage network structures.
import dendropy as ddp # To manage tree structures.
import numpy as np # To manage Ornstein-Uhlenbeck process.
import random as rd # To do random stuff (to compute random processes).
from math import floor # Useful numeric function.
from math import sqrt # Useful numeric function.
import time as time # Useful from time to time :) (to quantify time).



#################### DEFINITION OF FUNCTIONS ####################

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

    return(args.output_directory, args.evol_type, args.network_model, args.network_model_parameters, args.n_maturation_steps, args.n_leaves, args.topology, args.total_length, args.expansion_factors, args.theta_nodes, args.mu_nodes, args.sigma_nodes, args.theta_density, args.mu_density, args.sigma_density, args.mu_relative_range, args.auto_sigma_adjustment, args.p_missed_homology, args.p_edge_noise, args.edge_noise_type, args.verbose)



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
    return(outdir, list_EF)



def is_a_power_of_2(value):
    if value%2 == 0 and value !=2:
        boolean = is_a_power_of_2(value/2)
    elif value == 2:
        boolean = True
    else:
        boolean = False
    return(boolean)



def build_tree(n_leaves, topology, total_length_to_normalize, outdir):

    # Define list_taxa = [N1, N2, N3..., Nn_leaves].
    list_taxa = []
    for i in range(1, n_leaves+1):
        list_taxa.append("N"+str(i))
    
    # Define inputs for tree construction and build an empty tree (having only a root node).
    taxon_namespace = ddp.TaxonNamespace(list_taxa)
    seed = ddp.Node(label="0_0")

    simulated_tree = ddp.Tree(seed_node=seed, taxon_namespace=taxon_namespace)
    assert simulated_tree.seed_node is seed

    total_length_branches = 0

    ## Iterative process: select a speciation_node among current leaves and add a new bifurcation (with 2 child nodes) to this speciation_node (which becomes an internal node of the tree and is not a leaf anymore).
    if topology == "symetrical":
        if is_a_power_of_2(n_leaves):
            n=0
            list_current_leaves = simulated_tree.seed_node.leaf_nodes()
            current_n_leaves = len(list_current_leaves)
            while current_n_leaves < n_leaves: # while we do not have as many leaves as wanted

                for speciation_node in list_current_leaves: # all current leaves undergo speciation
                    # Label this speciation_node, which will become an internal node of the tree, as follows: "topological distance from root _ index of the internal node".
                    speciation_node.label = str(speciation_node.level()) + "_" + str(n) # Root is labeled "0_0", the second internal node will be labeled "1_1" (1 step away from root, node number 1), the next one either "1_2" (1 step away from root, node number 2) or "2_2" (2 steps away from root, node number 2), etc.
                    n+=1

                    # Branch two new nodes to the speciation_node
                    for k in range(2):
                        noise = rd.uniform(0.5,1.5)
                        total_length_branches+=noise
                        new_node = ddp.Node(edge_length=noise) # Creation of the new_node object.
                        speciation_node.add_child(new_node) # Branching new_node to speciation_node in the tree.

                list_current_leaves = simulated_tree.seed_node.leaf_nodes()
                current_n_leaves = len(list_current_leaves)
        else:
            print("Impossible to build a fully-symetrical tree: n_leaves is not a power of 2.")
            print("\n")

    elif topology == "asymetrical":
        n=0
        name_next_speciation_node = "0_0"
        for j in range(1,n_leaves): # j represents the current number of "terminal" nodes, at the beginning of the loop (including the root for j=1). The last loop starts at n_leaves-1 and reaches n_leaves terminal nodes at the end of the loop.
            list_current_leaves = simulated_tree.seed_node.leaf_nodes()

            # Choose a node to undergo speciation.
            speciation_node = simulated_tree.find_node_with_label(name_next_speciation_node)

            # Branch two new nodes to the speciation_node.edge
            for k in range(2):

                if k==0: # create a long branch that will not undergo speciation anymore

                    noise = rd.uniform(0.5,1.5)
                    branch_length = (n_leaves-j) * noise
                    total_length_branches+=branch_length
                    new_node = ddp.Node(edge_length=branch_length) # Creation of the new_node object.
                    speciation_node.add_child(new_node) # Branching new_node to speciation_node in the tree.

                if k==1: # select one of the two new leaves to become the next speciation node

                    noise = rd.uniform(0.5,1.5)
                    total_length_branches+=noise
                    new_node = ddp.Node(edge_length=noise) # Creation of the new_node object.
                    speciation_node.add_child(new_node) # Branching new_node to speciation_node in the tree.

                    if j < n_leaves-1:
                        n+=1
                        # Label this new_node, which will become an internal node of the tree, as follows: "topological distance from root _ index of the internal node".
                        new_node.label = str(new_node.level()) + "_" + str(n) # Root is labeled "0_0", the second internal node will be labeled "1_1" (1 step away from root, node number 1), the next one either "2_2" (2 steps away from root, node number 2), and so on.
                        name_next_speciation_node = new_node.label
    
    else:
        print("Unknown topology: please, choose between 'symetric' and asymetric'.")

    # Assigning taxa to leaves.
    final_list_leaves = simulated_tree.seed_node.leaf_nodes()
    for m in range(n_leaves):
        leaf = final_list_leaves[m]
        taxon = list_taxa[m]
        leaf.taxon = taxon_namespace.get_taxon(str(taxon))
        leaf_label = str(taxon)
    
    for node in simulated_tree.postorder_node_iter():
        if not node == simulated_tree.seed_node:
            node.edge_length = float(node.edge_length) * (total_length_to_normalize / total_length_branches)

    path_tree_outfile = str(outdir) + "Tree_EF_1/simulated_tree.nwk"
    tree_outfile = open(path_tree_outfile, "w")
    tree_outfile.write(simulated_tree.as_string(schema="newick"))
    tree_outfile.close()

    return(simulated_tree, path_tree_outfile)



def expand_tree(tree_file, expansion_factor, outdir):
# This function conserve the topology of an already existing tree (from newick format file), multiply the length of every branch by "expansion_factor", and store the resulting tree in a new file.

    treefile = open(tree_file, "r")
    tree_text = ""
    for line in treefile:
        tree_text = tree_text + line.rstrip()

    new_tree_text = ""
    is_branch_length = False

    for char in tree_text:

        if char == ":":
            is_branch_length = True
            value = ""
            new_tree_text = new_tree_text + char
        else:
            if not is_branch_length:
                new_tree_text = new_tree_text + char
            else:
                if char in "0123456789.":
                    value = value + char
                else:
                    is_branch_length = False
                    new_value = expansion_factor * float(value)
                    new_tree_text = new_tree_text + str(new_value) + char
    
    output_tree_file = str(outdir) + "Tree_EF_" + str(expansion_factor) + "/simulated_tree.nwk"
    outfile = open(output_tree_file, "w")
    outfile.write(new_tree_text + "\n")
    outfile.close()

    return(output_tree_file)



def initial_network_generator(network_model, network_parameters):

    n, k, p = network_parameters
    n = int(n)
    k = int(k)
    p = float(p)

    if network_model == "ER":
        if n == 0 or p == 0:
            n = 100
            p = 0.1
        initial_network = nx.erdos_renyi_graph(n, p) # Parameters are (n,p): "n" is the number of nodes, "p" is the probability for edge creation.

    elif network_model == "WS":
        if n == 0 or k == 0:
            n = 100
            k = 4
            p = 0.1
        initial_network = nx.watts_strogatz_graph(n, k, p) # Parameters are (n,k,p): "n" is the total number of nodes, "k" is the initial number of direct neighboors of each node, "p" is the probability for an edge to be randomly rewired from the initial state.

    elif network_model == "BA":
        if n == 0 or k == 0:
            n = 100
            k = 2
        initial_network = nx.barabasi_albert_graph(n, k) # Parameters are (n,k): "n" is the number of nodes, "k" is the number of edges a new node build with existing nodes when entering the network.

    else:
        print("Unknown model: please chose either ER, WS or BA.")

    mapping_relabel_nodes = {}
    for node in initial_network.nodes:
        mapping_relabel_nodes[node] = str(int(node)+1) # To have "string" node names starting at 1.
    nx.relabel_nodes(initial_network, mapping_relabel_nodes, copy=False) # Relabel nodes according to mapping_relabel_nodes, directly in initial_network.

    return(initial_network)



def initial_network_maturation(evol_type, mu_nodes, mu_density, mu_relative_range, theta_nodes, theta_density, network, n_steps, verbose):
    n=0
    sigma_n = mu_nodes*mu_relative_range*sqrt(theta_nodes/2)
    sigma_d = mu_density*mu_relative_range*sqrt(theta_density/2)
    for i in range(1, n_steps+1):
        network, n = network_evolution_Ornstein_Uhlenbeck_process(evol_type, network, n, theta_nodes, mu_nodes, sigma_n, theta_density, mu_density, sigma_d)
        if verbose:
            print("   Initial network maturation step: ", i, "/", n_steps, end="\r")
    return(network)



def try_to_build_edge(evol_type, N_modified, N, list_nodes):

    all_nodes = list_nodes.copy()

    valid_edge = False

    if evol_type == "clustered":
        n = 0
        while not valid_edge and n<100:
    
            ref_node = rd.choice(all_nodes)
            list_neighbors_refnode = list(nx.neighbors(N_modified, ref_node))

            if not list_neighbors_refnode: # If selected node is a singleton, build an edge attaching it preferentially to a high-degree node.
                list_degrees = [ len(list(nx.neighbors(N_modified, node))) for node in all_nodes ]
                neighbor = rd.sample(all_nodes, k=1, counts=list_degrees)[0]
                N_modified.add_edge(ref_node, neighbor)
                valid_edge = True

            while not valid_edge and list_neighbors_refnode: # If selected node has neighbors, try to build an edge between two of its neighbors (therefore building a triangle)
                node1 = rd.choice(list_neighbors_refnode)
                set_neighbors_of_node1 = set(nx.neighbors(N_modified, node1))

                set_candidates = set(list_neighbors_refnode)
                set_candidates.discard(node1)
                set_finalists = set_candidates.difference(set_neighbors_of_node1)
                if set_finalists:
                    list_finalists = list(set_finalists)
                    node2 = rd.choice(list_finalists)
                    N_modified.add_edge(node1, node2)
                    valid_edge = True
                else:
                    list_neighbors_refnode.remove(node1)
            n+=1

    while not valid_edge: # (Iff not valid edge, build randomly one. This does not occur within the range of published simulation parameters for the "clustered" option. In parallel, it is the basic process for "random" option.)
        pair_nodes = rd.sample(list_nodes, k=2)
        node1, node2 = pair_nodes[0], pair_nodes[1]
        if node1 not in list(nx.neighbors(N_modified, node2)):
            N_modified.add_edge(node1, node2)
            valid_edge = True
    
    return(N_modified)



def network_evolution_Ornstein_Uhlenbeck_process(evol_type, network, n, theta_nodes, mu_nodes, sigma_nodes, theta_density, mu_density, sigma_density):

    N = network.copy()
    if n == 0:
        n = max( [int(x) for x in list(N.nodes)] )
    
    n_nodes = len(list(N.nodes))
    density = nx.density(N)

    # Modify the number of nodes
    n_nodes_to_modify = int(round( theta_nodes * (mu_nodes - n_nodes) + sigma_nodes * np.random.normal(loc=0, scale=1) ))
    N_modified = N.copy()
    if n_nodes_to_modify > 0:
        for i in range(n_nodes_to_modify):
            n+=1
            new_node = str(n)
            list_nodes = list(N_modified.nodes)
            if evol_type == "clustered":
                list_degrees = [ len(list(nx.neighbors(N_modified, node))) for node in list_nodes ]
                first_neighbor = rd.sample(list_nodes, k=1, counts=list_degrees)[0]
            else:
                first_neighbor = rd.choice(list_nodes)
            N_modified.add_node(new_node)
            N_modified.add_edge(new_node, first_neighbor)
    elif n_nodes_to_modify < 0:
        list_nodes_to_iterate = list(N_modified.nodes)#
        list_nodes_to_delete = rd.sample(list_nodes_to_iterate, k=abs(n_nodes_to_modify))
        for node_to_delete in list_nodes_to_delete:
            N_modified.remove_node(node_to_delete)
    N = N_modified
    
    # Modify the number of edges
    list_nodes = list(N.nodes)
    n_nodes = len(list_nodes)
    n_edges = len(list(N.edges))
    new_density = theta_density * (mu_density - density) + sigma_density * np.random.normal(loc=0, scale=1) + density
    new_number_edges = int(round( new_density * n_nodes * (n_nodes - 1) / 2 ))
    n_edges_to_modify = new_number_edges - n_edges
    N_modified = N.copy()
    if n_edges_to_modify > 0:
        for i in range(n_edges_to_modify):
            N_modified = try_to_build_edge(evol_type, N_modified, N, list_nodes)
    elif n_edges_to_modify < 0:
        list_edges = list(N_modified.edges)
        list_edges_to_delete = rd.sample(list_edges, k=int(abs(n_edges_to_modify)))
        for edge_to_delete in list_edges_to_delete:
            N_modified.remove_edge(edge_to_delete[0], edge_to_delete[1])
    N = N_modified

    return(N, n)



def evolution_network_along_a_tree(subdir, initial_network, theta_nodes, mu_nodes, sigma_nodes, theta_density, mu_density, sigma_density, p_missed_homology, p_edge_noise, edge_noise_type, verbose, mapping_EF_to_result_files, EF, evol_type):

    mapping_treenode_to_network = dict()
    mapping_nodeID_to_annotation_depth = dict()
    n = 0

    # Loading tree
    treepath = subdir + "simulated_tree.nwk"
    tree = ddp.Tree.get(path=treepath, schema="newick", rooting="default-rooted")
    for node in tree.leaf_node_iter():
        node_label =  str(node.taxon)
        node_label = node_label.translate({ord(i): None for i in "'"}) # Get rid of supplementary "'" added by "str(node.taxon)".
        node.label = node_label

    # Path names declaration for network files.
    path_table_nodename_filename_internal_nodes = str(subdir) + "table_nodename_filename_internal_nodes.csv"
    path_table_orthogroups_in_networks_internal_nodes = str(subdir) + "table_orthogroups_in_networks_internal_nodes.csv"

    path_table_nodename_filename_leaves = str(subdir) + "table_nodename_filename_leaves.csv"
    path_table_orthogroups_in_networks_leaves = str(subdir) + "table_orthogroups_in_networks_leaves.csv"

    path_table_nodename_filename_leaves_filtered = str(subdir) + "table_nodename_filename_leaves_filtered.csv"
    path_table_orthogroups_in_networks_leaves_filtered = str(subdir) + "table_orthogroups_in_networks_leaves_filtered.csv"

    mapping_EF_to_result_files[EF]["simul_tree"] = treepath
    mapping_EF_to_result_files[EF]["internal_networks"] = path_table_nodename_filename_internal_nodes
    mapping_EF_to_result_files[EF]["internal_orthogroups"] = path_table_orthogroups_in_networks_internal_nodes
    mapping_EF_to_result_files[EF]["leaf_networks"] = path_table_nodename_filename_leaves
    mapping_EF_to_result_files[EF]["leaf_orthogroups"] = path_table_orthogroups_in_networks_leaves
    mapping_EF_to_result_files[EF]["leaf_networks_filtered"] = path_table_nodename_filename_leaves_filtered
    mapping_EF_to_result_files[EF]["leaf_orthogroups_filtered"] = path_table_orthogroups_in_networks_leaves_filtered

    # Creation of network files.
    table_nodename_filename_internal_nodes = open(path_table_nodename_filename_internal_nodes, "w")
    table_orthogroups_in_networks_internal_nodes = open(path_table_orthogroups_in_networks_internal_nodes, "w") # Useful file for the benchmark, to quantify robustness to wrong orthology assignment.
    table_nodename_filename_leaves = open(path_table_nodename_filename_leaves, "w") # Needed as an input file for PSX_ANI
    table_orthogroups_in_networks_leaves = open(path_table_orthogroups_in_networks_leaves, "w") # Useful file for the benchmark, to quantify robustness to wrong orthology assignment.
    table_nodename_filename_leaves_filtered = open(path_table_nodename_filename_leaves_filtered, "w")
    table_orthogroups_in_networks_leaves_filtered = open(path_table_orthogroups_in_networks_leaves_filtered, "w")

    for treenode in tree.preorder_node_iter():
        if verbose:
            print("      treenode= ", treenode)

        if treenode == tree.seed_node:
            associated_network = initial_network.copy()

        else:
            parental_node = treenode.parent_node
            associated_network = mapping_treenode_to_network[parental_node].copy()
            parental_edge = treenode.incident_edges()[-1]
            n_evolutionary_events = int(round(parental_edge.length))

            for i in range(1, n_evolutionary_events+1):
                if verbose:
                    if i < n_evolutionary_events:
                        print("         Iteration of evolution process n° ", i, "/", n_evolutionary_events, end="\r")
                    else:
                        print("         Iteration of evolution process n° ", i, "/", n_evolutionary_events)
                associated_network, n = network_evolution_Ornstein_Uhlenbeck_process(evol_type, associated_network, n, theta_nodes, mu_nodes, sigma_nodes, theta_density, mu_density, sigma_density)
                
        # Keeping the network in memory, linked to its treenode.
        mapping_treenode_to_network[treenode] = associated_network

        # Writing network file as an edge list.
        path_to_network = str(subdir) + "Raw_networks/" + "simulated_PPIN_" + str(treenode.label) + "_from_PSX_NES.csv"
        nx.write_edgelist(associated_network, path_to_network, delimiter=";", data=False)

        # Completing files.
        if treenode.is_leaf():

            # Orthogroups in leaves
            table_nodename_filename_leaves.write( str(treenode.label) + ";" + str(path_to_network) + "\n" )
            table_orthogroups_in_networks_leaves.write( str(treenode.label) + ";" + ",".join( [str(x) for x in list(associated_network.nodes)] ) + "\n" )

            # All operations for leaf-associated filtered networks.
            path_to_filtered_network = str(subdir) + "Filtered_networks/" + "simulated_PPIN_" + str(treenode.label) + "_from_PSX_NES_filtered.csv"
            filtered_network = associated_network.copy()
            if p_edge_noise > 0:

                n_edges = len(filtered_network.edges)
                n_edges_to_change = floor(p_edge_noise*n_edges)

                if edge_noise_type == "edge_loss":
                    filtered_network.remove_edges_from(rd.sample(list(filtered_network.edges), n_edges_to_change)) # Define a list of edges to lose in the filtering
                elif edge_noise_type == "edge_gain":
                    list_non_edges = [ e for e in nx.non_edges(filtered_network) ]
                    filtered_network.add_edges_from(rd.sample(list_non_edges, n_edges_to_change))
                else:
                    print("Unrecognized edge_noise_type: choose either 'edge_loss' or 'edge_gain'.")

            if p_missed_homology > 0:
                n_nodes = len(filtered_network.nodes)
                n_nodes_to_rename = floor(p_missed_homology*n_nodes) # We obtain nodes to rename (modelling our sparse knowledge of homology relationships: we miss some of them)
                list_nodes_to_rename = rd.sample(list(filtered_network.nodes), n_nodes_to_rename)
                new_labels = dict()
                for node in list_nodes_to_rename:
                    n += 1
                    new_labels[node] = n
                filtered_network = nx.relabel_nodes(filtered_network, new_labels, copy=False)

            nx.write_edgelist(filtered_network, path_to_filtered_network, delimiter=";", data=False)
            table_nodename_filename_leaves_filtered.write( str(treenode.label) + ";" + str(path_to_filtered_network) + "\n" )
            table_orthogroups_in_networks_leaves_filtered.write( str(treenode.label) + ";" + ",".join( [str(x) for x in list(filtered_network.nodes)] ) + "\n" ) #

        else:
            table_nodename_filename_internal_nodes.write( str(treenode.label) + ";" + str(path_to_network) + "\n" )
            table_orthogroups_in_networks_internal_nodes.write( str(treenode.label) + ";" + ",".join( [str(x) for x in list(associated_network.nodes)] ) + "\n" )

        if verbose:
            print("         n_nodes= ", len(associated_network.nodes))
            print("         n_edges= ", len(associated_network.edges))

    table_nodename_filename_leaves_filtered.close()
    table_orthogroups_in_networks_leaves_filtered.close()
    table_nodename_filename_leaves.close()
    table_orthogroups_in_networks_leaves.close()
    table_nodename_filename_internal_nodes.close()
    table_orthogroups_in_networks_internal_nodes.close()

    if verbose:
        print(tree.as_string(schema="newick"))

    return(mapping_EF_to_result_files)



#################### SCRIPT ####################


def run():
    outdir, evol_type, network_model, network_model_parameters, n_maturation_steps, n_leaves, topology, total_length, expansion_factors, theta_nodes, mu_nodes, sigma_nodes, theta_density, mu_density, sigma_density, mu_relative_range, auto_sigma_adjustment, p_missed_homology, p_edge_noise, edge_noise_type, verbose = parser()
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
    simulated_tree, path_tree_outfile = build_tree(n_leaves, topology, total_length, outdir)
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
            new_path_tree_outfile = expand_tree(path_tree_outfile, exp_factor, outdir)
            list_treefile_path.append(new_path_tree_outfile)
    if verbose:
        print("   Expanding trees: OK.")
        print("\n")

    # Generating an initial random ancestral network.
    if verbose:
        print("Building initial network...")
    initial_network = initial_network_generator(network_model, network_model_parameters)
    initial_network = initial_network_maturation(evol_type, mu_nodes, mu_density, mu_relative_range, theta_nodes, theta_density, initial_network, n_maturation_steps, verbose)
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
        
        mapping_EF_to_result_files = evolution_network_along_a_tree(subdir, initial_network, theta_nodes, mu_nodes, sigma_nodes, theta_density, mu_density, sigma_density, p_missed_homology, p_edge_noise, edge_noise_type, verbose, mapping_EF_to_result_files, EF, evol_type)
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
    return(mapping_EF_to_result_files)


if __name__ == '__main__':
    run()


