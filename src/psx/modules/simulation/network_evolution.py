# Standard library imports
from math import floor, sqrt
from pathlib import Path
import random as rd # To choose nodes randomly inside a network during its evolution.

# Third party imports
import dendropy as ddp # To manage tree structures.
import networkx as nx # To manage network structures.
import numpy as np # To manage Ornstein-Uhlenbeck process.



def initial_network_generator(network_model: str, 
                              network_parameters: list,
                              with_paralogy: bool = False) -> tuple[nx.Graph, dict[str, int]]:
    '''
    This function builds a random network.
    '''

    n, k, p = network_parameters
    n = int(n)
    k = int(k)
    p = float(p)

    if network_model == "ER":
        if n == 0 or p == 0:
            n = 100
            p = 0.1
        initial_network = nx.erdos_renyi_graph(n, p)
        # Parameters are (n,p): "n" is the number of nodes, 
        # "p" is the probability for edge creation.

    elif network_model == "WS":
        if n == 0 or k == 0:
            n = 100
            k = 4
            p = 0.1
        initial_network = nx.watts_strogatz_graph(n, k, p)
        # Parameters are (n,k,p): "n" is the total number of nodes, 
        # "k" is the initial number of direct neighboors of each node, 
        # "p" is the probability for an edge to be randomly rewired from the initial state.

    elif network_model == "BA":
        if n == 0 or k == 0:
            n = 100
            k = 2
        initial_network = nx.barabasi_albert_graph(n, k)
        # Parameters are (n,k): "n" is the number of nodes, 
        # "k" is the number of edges a new node build with existing nodes when entering the network.

    else:
        print("Unknown model: please chose either ER, WS or BA.")

    mapping_relabel_nodes = {}
    for node in initial_network.nodes:
        mapping_relabel_nodes[node] = str(int(node)+1) # To have "string" node names starting at 1.
    # Relabel nodes according to mapping_relabel_nodes, directly in initial_network.
    nx.relabel_nodes(initial_network, mapping_relabel_nodes, copy=False)

    mapping_prefix_to_last_suffix_used = {}
    if with_paralogy:
        for node in initial_network.nodes:
            mapping_prefix_to_last_suffix_used[str(node)] = 0

    return initial_network, mapping_prefix_to_last_suffix_used



def initial_network_maturation(evol_type: str, 
                               mu_nodes: float, 
                               mu_density: float, 
                               mu_relative_range: float,
                               theta_nodes: float, 
                               theta_density: float, 
                               network: nx.Graph, 
                               n_steps: int,
                               with_paralogy: bool = False,
                               probability_duplication: float = 0.0,
                               paralogy_edge_retention: float = 0.0,
                               mapping_prefix_to_last_suffix_used: dict[str, int] | None = None,
                               verbose: bool = True) -> tuple[nx.Graph, dict[str, int]]:
    '''
    This function iteratively transform a random network, following a 
    given process of evolution.
    The evolution process is the one that will be used to make the network 
    evolve along the tree. We do so to make the network topology converge, 
    from the one emerging from its initialization towards the one associated 
    to the chosen evolutionary process (those two topology are probably 
    different). We do so before simulating the evolution along the tree.
    '''

    n = 0
    sigma_n = mu_nodes * mu_relative_range * sqrt(theta_nodes/2)
    sigma_d = mu_density * mu_relative_range * sqrt(theta_density/2)
    for i in range(1, n_steps + 1):
        network, n, mapping_prefix_to_last_suffix_used = network_evolution_Ornstein_Uhlenbeck_process(
            evol_type, network, n,
            theta_nodes, mu_nodes, sigma_n,
            theta_density, mu_density, sigma_d,
            with_paralogy=with_paralogy,
            probability_duplication=probability_duplication,
            paralogy_edge_retention=paralogy_edge_retention,
            mapping_prefix_to_last_suffix_used=mapping_prefix_to_last_suffix_used)
        if verbose:
            print(f"   Initial network maturation step: {i}/{n_steps}", end="\r")

    return network, mapping_prefix_to_last_suffix_used


def try_to_build_edge(evol_type: str, 
                      N_modified: nx.Graph, 
                      list_nodes: list) -> nx.Graph :
    '''
    This function tries to build a new edge inside a network, during 
    its evolution.
    '''

    all_nodes = list_nodes.copy()

    valid_edge = False

    if evol_type == "clustered":
        n = 0
        while not valid_edge and n<100:
    
            ref_node = rd.choice(all_nodes)
            list_neighbors_refnode = list(nx.neighbors(N_modified, ref_node))

            # If selected node is a singleton, build an edge attaching it preferentially to a high-degree node.
            if not list_neighbors_refnode:
                list_degrees = [ len(list(nx.neighbors(N_modified, node))) for node in all_nodes ]
                neighbor = rd.sample(all_nodes, k=1, counts=list_degrees)[0]
                N_modified.add_edge(ref_node, neighbor)
                valid_edge = True

            # If selected node has neighbors, try to build an edge between two of its neighbors (= build a triangle).
            while not valid_edge and list_neighbors_refnode:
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

    # Iff not valid edge, build randomly one.
    # In parallel, it is the basic process for "uniform" option.
    while not valid_edge:
        pair_nodes = rd.sample(list_nodes, k=2)
        node1, node2 = pair_nodes[0], pair_nodes[1]
        if node1 not in list(nx.neighbors(N_modified, node2)):
            N_modified.add_edge(node1, node2)
            valid_edge = True
    
    return N_modified



def network_evolution_Ornstein_Uhlenbeck_process(evol_type: str, 
                                                 network: nx.Graph, 
                                                 n: int, 
                                                 theta_nodes: float, 
                                                 mu_nodes: float, 
                                                 sigma_nodes: float,
                                                 theta_density: float, 
                                                 mu_density: float, 
                                                 sigma_density: float,
                                                 with_paralogy: bool = False,
                                                 probability_duplication: float = 0.0,
                                                 paralogy_edge_retention: float = 0.0,
                                                 mapping_prefix_to_last_suffix_used: dict[str, int] | None = None) -> tuple[nx.Graph, int]:
    '''
    This function monitors a unitary step of network evolution (gain/loss of 
    nodes, gain/loss of edges), where the new number of nodes and edges is 
    determined by a Ornstein-Uhlenbeck process.
    '''

    N = network.copy()
    if n == 0:
        # n==0 indicates that it is the first step of evolution.
        # We need to initialize the variable "n" that will be used to name new nodes.
        n = max( [int(x.split('.')[0]) for x in list(N.nodes)] )
        # int(x.split('.')[0]) is equivalent to int(x) if no paralogy is involved.
    
    n_nodes = len(list(N.nodes))
    density = nx.density(N)

    # Modify the number of nodes
    n_nodes_to_modify = round( theta_nodes * (mu_nodes - n_nodes) + sigma_nodes * np.random.normal(loc=0, scale=1) )
    N_modified = N.copy()

    if n_nodes_to_modify > 0: # add nodes
        for i in range(n_nodes_to_modify):

            if with_paralogy and rd.random() < probability_duplication: # new node emerges by duplication

                parent_node = rd.choice(list(N_modified.nodes))
                parent_node_str = str(parent_node)
                last_suffix = mapping_prefix_to_last_suffix_used[parent_node_str]

                new_name_parent = f"{parent_node_str}.{last_suffix + 1}"
                name_paralog = f"{parent_node_str}.{last_suffix + 2}"
                nx.relabel_nodes(N_modified, {parent_node: new_name_parent}, copy=False)
                N_modified.add_node(name_paralog)

                mapping_prefix_to_last_suffix_used[parent_node_str] = last_suffix + 2
                mapping_prefix_to_last_suffix_used[new_name_parent] = 0
                mapping_prefix_to_last_suffix_used[name_paralog] = 0

                parent_neighbors = list(nx.neighbors(N_modified, new_name_parent))
                for neighbor in parent_neighbors:
                    if rd.random() < paralogy_edge_retention:
                        N_modified.add_edge(name_paralog, neighbor)

            else: # new node emerges de novo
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

                if with_paralogy:
                    mapping_prefix_to_last_suffix_used[new_node] = 0
        
    elif n_nodes_to_modify < 0: # remove nodes
        list_nodes_to_iterate = list(N_modified.nodes)
        list_nodes_to_delete = rd.sample(list_nodes_to_iterate, k=abs(n_nodes_to_modify))
        for node_to_delete in list_nodes_to_delete:
            N_modified.remove_node(node_to_delete)
    N = N_modified
    
    # Modify the number of edges
    list_nodes = list(N.nodes)
    n_nodes = len(list_nodes)
    n_edges = len(list(N.edges))
    new_density = theta_density * (mu_density - density) + sigma_density * np.random.normal(loc=0, scale=1) + density
    new_number_edges = round( new_density * n_nodes * (n_nodes - 1) / 2 )
    n_edges_to_modify = new_number_edges - n_edges
    N_modified = N.copy()
    if n_edges_to_modify > 0: # add edges
        for i in range(n_edges_to_modify):
            N_modified = try_to_build_edge(evol_type, N_modified, list_nodes)
    elif n_edges_to_modify < 0: # remove edges
        list_edges = list(N_modified.edges)
        list_edges_to_delete = rd.sample(list_edges, k=int(abs(n_edges_to_modify)))
        for edge_to_delete in list_edges_to_delete:
            N_modified.remove_edge(edge_to_delete[0], edge_to_delete[1])
    N = N_modified

    return N, n, mapping_prefix_to_last_suffix_used



def evolution_network_along_a_tree(subdir: Path, initial_network: nx.Graph,
                                   theta_nodes: float, mu_nodes: float, sigma_nodes: float,
                                   theta_density: float, mu_density: float, sigma_density: float,
                                   p_missed_homology: float, p_edge_noise: float, edge_noise_type: str,
                                   verbose: bool, mapping_EF_to_result_files: dict, EF: str, evol_type: str,
                                   with_paralogy: bool = False,
                                   probability_duplication: float = 0.0,
                                   paralogy_edge_retention: float = 0.0,
                                   mapping_prefix_to_last_suffix_used: dict | None = None) -> dict:
    '''
    This functions take a network and a tree as inputs, 
    and makes the network evolve along the tree.
    The length of branches indicates the number of evolutionary steps 
    the network goes through.
    At each internal node of the tree, a copy of the current state of 
    the network is conserved.
    '''

    mapping_treenode_to_network = {}
    n = 0

    # Loading tree
    treepath = subdir / "simulated_tree.nwk"
    tree = ddp.Tree.get(path=treepath, schema="newick", rooting="default-rooted")
    for node in tree.leaf_node_iter():
        node_label =  str(node.taxon)
        node_label = node_label.translate({ord(i): None for i in "'"})
            # Get rid of supplementary "'" added by "str(node.taxon)".
        node.label = node_label

    # Path names declaration for network files.
    path_table_nodename_filename_internal_nodes = subdir / "table_nodename_filename_internal_nodes.csv"
    path_table_orthogroups_in_networks_internal_nodes = subdir / "table_orthogroups_in_networks_internal_nodes.csv"

    path_table_nodename_filename_leaves = subdir / "table_nodename_filename_leaves.csv"
    path_table_orthogroups_in_networks_leaves = subdir / "table_orthogroups_in_networks_leaves.csv"

    path_table_nodename_filename_leaves_filtered = subdir / "table_nodename_filename_leaves_filtered.csv"
    path_table_orthogroups_in_networks_leaves_filtered = subdir / "table_orthogroups_in_networks_leaves_filtered.csv"

    mapping_EF_to_result_files[EF]["simul_tree"] = treepath
    mapping_EF_to_result_files[EF]["internal_networks"] = path_table_nodename_filename_internal_nodes
    mapping_EF_to_result_files[EF]["internal_orthogroups"] = path_table_orthogroups_in_networks_internal_nodes
    mapping_EF_to_result_files[EF]["leaf_networks"] = path_table_nodename_filename_leaves
    mapping_EF_to_result_files[EF]["leaf_orthogroups"] = path_table_orthogroups_in_networks_leaves
    mapping_EF_to_result_files[EF]["leaf_networks_filtered"] = path_table_nodename_filename_leaves_filtered
    mapping_EF_to_result_files[EF]["leaf_orthogroups_filtered"] = path_table_orthogroups_in_networks_leaves_filtered

    # Creation of network files.
    table_nodename_filename_internal_nodes = open(path_table_nodename_filename_internal_nodes, "w")
    table_orthogroups_in_networks_internal_nodes = open(path_table_orthogroups_in_networks_internal_nodes, "w")
        # Useful file for the benchmark, to quantify robustness to wrong orthology assignment.
    table_nodename_filename_leaves = open(path_table_nodename_filename_leaves, "w")
        # Needed as an input file for PSX_ANI
    table_orthogroups_in_networks_leaves = open(path_table_orthogroups_in_networks_leaves, "w")
        # Useful file for the benchmark, to quantify robustness to wrong orthology assignment.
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
            n_evolutionary_events = round(parental_edge.length)

            for i in range(1, n_evolutionary_events+1):
                if verbose:
                    if i < n_evolutionary_events:
                        print("         Iteration of evolution process n° ", i, "/", n_evolutionary_events, end="\r")
                    else:
                        print("         Iteration of evolution process n° ", i, "/", n_evolutionary_events)
                associated_network, n, mapping_prefix_to_last_suffix_used = network_evolution_Ornstein_Uhlenbeck_process(
                    evol_type, associated_network, n,
                    theta_nodes, mu_nodes, sigma_nodes,
                    theta_density, mu_density, sigma_density,
                    with_paralogy=with_paralogy,
                    probability_duplication=probability_duplication,
                    paralogy_edge_retention=paralogy_edge_retention,
                    mapping_prefix_to_last_suffix_used=mapping_prefix_to_last_suffix_used)
                
        # Keeping the network in memory, linked to its treenode.
        mapping_treenode_to_network[treenode] = associated_network

        # Writing network file as an edge list.
        path_to_network = subdir / "Raw_networks" / f"simulated_PPIN_{treenode.label}_from_PSX_NES.csv"
        str_path_to_network = str(path_to_network)
        nx.write_edgelist(associated_network, str_path_to_network, delimiter=";", data=False)

        # Completing files.
        if treenode.is_leaf():

            # Orthogroups in leaves
            table_nodename_filename_leaves.write( str(treenode.label) + ";" + str(path_to_network) + "\n" )
            table_orthogroups_in_networks_leaves.write( str(treenode.label) 
                                                       + ";" 
                                                       + ",".join( [str(x) for x in list(associated_network.nodes)] ) 
                                                       + "\n" )

            # All operations for leaf-associated filtered networks.
            path_to_filtered_network = (subdir / "Filtered_networks" / 
                                        f"simulated_PPIN_{treenode.label}_from_PSX_NES_filtered.csv")
            str_path_to_filtered_network = str(path_to_filtered_network)
            filtered_network = associated_network.copy()
            if p_edge_noise > 0:

                n_edges = len(filtered_network.edges)
                n_edges_to_change = floor(p_edge_noise*n_edges)

                if edge_noise_type == "edge_loss":
                    # Define a list of edges to lose in the filtering
                    filtered_network.remove_edges_from(rd.sample(list(filtered_network.edges), n_edges_to_change))
                elif edge_noise_type == "edge_gain":
                    list_non_edges = [ e for e in nx.non_edges(filtered_network) ]
                    filtered_network.add_edges_from(rd.sample(list_non_edges, n_edges_to_change))
                else:
                    print("Unrecognized edge_noise_type: choose either 'edge_loss' or 'edge_gain'.")

            if p_missed_homology > 0:
                n_nodes = len(filtered_network.nodes)
                # We obtain nodes to rename (modelling our sparse knowledge of homology relationships: we miss some)
                n_nodes_to_rename = floor(p_missed_homology*n_nodes)
                list_nodes_to_rename = rd.sample(list(filtered_network.nodes), n_nodes_to_rename)
                new_labels = {}
                for node in list_nodes_to_rename:
                    n += 1
                    new_labels[node] = n
                filtered_network = nx.relabel_nodes(filtered_network, new_labels, copy=False)

            nx.write_edgelist(filtered_network, str_path_to_filtered_network, delimiter=";", data=False)
            table_nodename_filename_leaves_filtered.write( str(treenode.label) + ";" 
                                                          + str(path_to_filtered_network) + "\n" )
            table_orthogroups_in_networks_leaves_filtered.write( str(treenode.label) + ";" 
                                                                + ",".join( [str(x) 
                                                                             for x in list(filtered_network.nodes)] ) 
                                                                + "\n" )

        else:
            table_nodename_filename_internal_nodes.write( str(treenode.label) + ";" + str(path_to_network) + "\n" )
            table_orthogroups_in_networks_internal_nodes.write( str(treenode.label) + ";" 
                                                               + ",".join( [str(x) 
                                                                            for x in list(associated_network.nodes)] ) 
                                                               + "\n" )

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

    return mapping_EF_to_result_files

