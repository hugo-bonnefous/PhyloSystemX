#!/usr/bin/env python3

#################### VERSION OF THE SCRIPT ####################

# Author: Hugo Bonnefous
# Date of release / version of the script: 29/09/2023
# Name of the project: PhyloSystemX (PSX)



#################### DESCRIPTION OF THE SCRIPT ####################

# STRUCTURE:

    # Version of the script
    # Description of the script (you are currently here, congratulations)
    # Module importation
    # Definition of functions
        # Bloc 1: functions related to input files (simple / hierarchic)
        # Bloc 2: functions related to Sankoff's algorithm inference (simple only)
        # Bloc 3: functions related to Dollo's parsimony inference (simple only)
        # Bloc 4: functions related to Neighborhood Conservation Algorithm inference (simple / hierarchic)
        # Bloc 5: functions related to writing output files (simple / hierarchic)
    # Script
        # Actual succession of operations, using previously defined functions.



#################### MODULE IMPORTATION ####################

import argparse # To transform command line inputs into python variables.
import os # To create files and directories.
import dendropy as ddp # To manage tree structures.
import math # Some useful numeric functions (infinity and combinations).
import numpy as np # To build a numpy array (cost matrix of Sankoff's algorithm).



#################### DEFINITION OF FUNCTIONS ####################




















################################################## FUNCTIONS - BLOC 1: functions related to input files ##################################################



def parser():
    # This function converts commandline arguments to Python variables.
    parser = argparse.ArgumentParser(description="This program is a tool inferring ancestral interaction networks, using input interaction networks and their phylogenetic tree. Please, read the documentation for more details.")
    
    # Necessary inputs (mostly data).
    parser.add_argument("-tree", type=str, help="File path to a rooted phylogenetic tree in newick format.")
    parser.add_argument("-table_leafname_filename", type=str, help="Path to a csv table linking network files (as file paths) to leaves of the phylogenetic tree (as leaf names). One network per line in the following format: leaf_name;network_file_path")
    parser.add_argument("-output_directory", type=str, help="Path to an output directory (empty) to store result files. The directory will be used if it already exists, created elseway.")

    # Optional inputs.
    parser.add_argument("-directed", type=bool, default=False, help="Optional. Are edges directed or not? True (directed) / False (not directed, default).")
    parser.add_argument("-inference_method", type=str, default="simple_Dollo", help="Optional. Describe the inference method you want to apply between 'simple_Sankoff', 'simple_Dollo', 'simple_neighborhood', 'simple_all' and 'hierarchic_neighborhood'. Please, refer to documentation for further details.")
    parser.add_argument("-cost_gain", type=int, default=1, help="Optional. Cost of gaining an interaction for Sankoff's computation (default to 1).")
    parser.add_argument("-cost_loss", type=int, default=1, help="Optional. Cost of losing an interaction for Sankoff's computation (default to 1).")
    parser.add_argument("-alpha", type=float, default=0.01, help="Optional. Alpha is the threshold to consider a node has a significant neighborhood conservation. H0 ('It is easy to obtain such neighborhood conservation by random for this node') is rejected if p-value < alpha. Default: alpha=0.01.")
    parser.add_argument("-table_leafname_orthogroups", type=str, default="", help="Optional. Path to a file listing orthogroups known to exist in leaves of the tree. One leaf per line, in the following format: leaf_name;group1,group2,group3...")
    parser.add_argument("-rename_internal_treenodes", type=bool, default=True, help="Optional. Allow algorithm to rename all internal nodes of the tree? True (default) / False.")
    parser.add_argument("-verbose", type=bool, default=True, help="Optional. Activate self-description of ongoing process? True (default) / False.")

    args = parser.parse_args()

    return(args.tree, args.table_leafname_filename,args.output_directory, args.directed, args.inference_method, args.cost_gain, args.cost_loss, args.alpha, args.table_leafname_orthogroups, args.rename_internal_treenodes, args.verbose)



def make_output_directory(outdir):
    # This function creates a directory for output files, if the directory does not exist yet.

    if outdir[-1] != "/":
        outdir = outdir + "/"
    if not os.path.exists(outdir):
        os.makedirs(outdir)
    return(outdir)



def name_tree_nodes(node, node_id, level_from_root, rename_internal_treenodes):
    # This function gives names to internal nodes of the phylogenetic tree as follows: x_y, where x is the minimal number of internal nodes separing the node to the root, and y is a unique integer (i.e. root="0_0", and one of its children would be "1_1". Other example: "3_12" would indicate the 12th internal node to be named, located 3 bifurcations away from the root).
    # This function is mainly based on a script provided by Charles Bernard. Thanks a lot to him.

    if not node.is_leaf():
        if rename_internal_treenodes:
            node.label = str(level_from_root) + "_" + str(node_id)
            node_id += 1
        for child_node in node.child_node_iter():
            node_id = name_tree_nodes(child_node, node_id, level_from_root + 1, rename_internal_treenodes)
    else:
        node_label =  str(node.taxon)
        node_label = node_label.translate({ord(i): None for i in "'"}) # Get rid of supplementary "'" added by "str(node.taxon)".
        node.label = node_label
    return(node_id)



def list_orthogroups_and_edges_in_leaves(table_leafname_filename, table_leafname_orthogroups, directed):
    # For each contemporary network (which correspond to the "leaf nodes" of the phylogenetic tree), this function computes the set of orthogroups/nodes and the set of edges present in the network.
    # Results are stored in two dictionaries (mapping_leafnode_to_orthogroups and mapping_leafnode_to_edges) in the following way: mapping_leafnode_to_orthogroups[node_name] = set_orthogroups.

    mapping_leafnode_to_orthogroups = dict()
    mapping_leafnode_to_edges = dict()
    mapping_edge_to_leaves = dict()

    set_orthogroups_in_leaves = set()
    set_edges_in_leaves = set()

    orthogroups_computed = False

    # If table_leafname_orthogroups is provided as an input, it is used to fill mapping_leafnode_to_orthogroups (which is virtually more exhaustive than considering only proteins involved in edges).
    if table_leafname_orthogroups != "":

        table_orthogroups = open(table_leafname_orthogroups, "r")
        for line in table_orthogroups:
            line = line.rstrip()
            if len(line)>0:

                fields = line.split(";")
                leaf_name, list_orthogroups = str(fields[0]), str(fields[1]).split(",") # See "parser()" function for format recommendation.

                set_orthogroups_in_leaf = set()
                for orthogroup in list_orthogroups:
                    set_orthogroups_in_leaf.add(str(orthogroup))
                    set_orthogroups_in_leaves.add(str(orthogroup))

                mapping_leafnode_to_orthogroups[leaf_name] = set_orthogroups_in_leaf

        table_orthogroups.close()
        orthogroups_computed = True

    # Input networks are used to fill mapping_leafnode_to_edges (and also mapping_leafnode_to_orthogroups, if not already done).
    table_file = open(table_leafname_filename, "r")
    for line in table_file:
        line = line.rstrip()
        if len(line)>0:

            fields = line.split(";")
            leaf_node_name, network_file_path = str(fields[0]), str(fields[1]) # See "parser()" function for format recommendation.

            set_edges_in_leaf = set()
            if not orthogroups_computed:
                set_orthogroups_in_leaf = set()
            network_file = open(network_file_path, "r")
            for edge in network_file:
                edge = edge.rstrip()
                if len(edge) > 0: # To avoid problems due to files ending with empty lines, for example.
                    fields = edge.split(";") 
                    orthogroup1, orthogroup2 = str(fields[0]), str(fields[1]) # See "parser()" function for format recommendation.

                    if not orthogroups_computed:
                        set_orthogroups_in_leaf.add(orthogroup1)
                        set_orthogroups_in_leaf.add(orthogroup2)
                        set_orthogroups_in_leaves.add(orthogroup1)
                        set_orthogroups_in_leaves.add(orthogroup2)

                    # If directed edges, edge_name conserves the ordering of orthogroups found in the network file.
                    # If undirected edges, edge_name sorts orthogroups by alphanumerical order (so A-B and B-A are recognized as a same entity, A_B).
                    if (not directed) and (orthogroup2 < orthogroup1):
                        edge_name = orthogroup2 + ";" + orthogroup1
                    else:
                        edge_name = orthogroup1 + ";" + orthogroup2

                    set_edges_in_leaf.add(edge_name)
                    set_edges_in_leaves.add(edge_name)

                    if edge_name not in mapping_edge_to_leaves:
                        mapping_edge_to_leaves[edge_name] = set()
                    mapping_edge_to_leaves[edge_name].add(leaf_node_name)

            network_file.close()

            if not orthogroups_computed:
                mapping_leafnode_to_orthogroups[leaf_node_name] = set_orthogroups_in_leaf
            mapping_leafnode_to_edges[leaf_node_name] = set_edges_in_leaf

    table_file.close()

    # Starting to fill mapping_orthogroups_to_nodes with leaves. This mapping will be completed later on.
    mapping_orthogroups_to_nodes = dict()
    for orthogroup in set_orthogroups_in_leaves:
        mapping_orthogroups_to_nodes[orthogroup] = set()
        for leafnode in mapping_leafnode_to_orthogroups:
            if orthogroup in mapping_leafnode_to_orthogroups[leafnode]:
                mapping_orthogroups_to_nodes[orthogroup].add(leafnode)

    return(mapping_leafnode_to_orthogroups, mapping_leafnode_to_edges, set_orthogroups_in_leaves, set_edges_in_leaves, mapping_orthogroups_to_nodes, mapping_edge_to_leaves)




















################################################## FUNCTIONS - BLOC 2: functions used for Sankoff's algorithm inference (orthogroup type: simple) ##################################################



##### PHASE 1: INFER ANCESTRAL ORTHOGROUPS


def infer_ancestral_orthogroups(tree, set_orthogroups_in_leaves, mapping_orthogroups_to_nodes):
    # This function infers orthogroups existing in internal nodes of the tree, using Dollo's parsimony. In other words, using following assumptions:
    # (1) members of an orthogroup are related by speciation through vertical descent,
    # (2) a lost orthogroup cannot be regained,
    # (3) we try to minimize the number of loss events,
    # we can conclude that a given orthogroup already existed in the LCA (last common ancestor) of all leaves having it, and that it has only been conserved or lost after this event.

    mapping_nodes_to_orthogroups = dict()
    for treenode in tree.preorder_node_iter():
        mapping_nodes_to_orthogroups[str(treenode.label)] = set()

    # Mapping leaf_name (type: str) to leaf_node (type: treenode) in mapping_leafname_to_leafnode.
    mapping_leafname_to_leafnode = dict()
    for leaf_node in tree.leaf_node_iter():
        leaf_name = str(leaf_node.label)
        mapping_leafname_to_leafnode[leaf_name] = leaf_node

    # For each orthogroup, computing internal nodes of the tree having the orthogroup.
    for orthogroup in set_orthogroups_in_leaves:

        set_leaf_names_with_orthogroup = mapping_orthogroups_to_nodes[orthogroup].copy()
        common_ancestor = str(tree.mrca(taxon_labels = list(set_leaf_names_with_orthogroup)).label) # Identify the origin of the orthogroup.

        list_already_browsed_nodes = []
        list_leaf_nodes_with_orthogroup = [ mapping_leafname_to_leafnode[leaf_name] for leaf_name in set_leaf_names_with_orthogroup ]

        for leaf_node in list_leaf_nodes_with_orthogroup:
            # From each leaf with orthogroup, browse the tree towards root; stop when reaching common_ancestor; add orthogroup to any node traversed on the way to common_ancestor (in mapping_nodes_to_orthogroups).
            recursive_orthogroup_inference(orthogroup, leaf_node, common_ancestor, list_already_browsed_nodes, mapping_orthogroups_to_nodes, mapping_nodes_to_orthogroups)

    return(mapping_orthogroups_to_nodes, mapping_nodes_to_orthogroups, mapping_leafname_to_leafnode)



def recursive_orthogroup_inference(orthogroup, current_node, common_ancestor, list_already_browsed_nodes, mapping_orthogroups_to_nodes, mapping_nodes_to_orthogroups):
    # Subfunction of infer_ancestral_orthogroups.

    node_label = str(current_node.label)
    if node_label not in list_already_browsed_nodes:

        mapping_nodes_to_orthogroups[node_label].add(orthogroup)
        mapping_orthogroups_to_nodes[orthogroup].add(node_label) # This direct modification of the dictionnary is the key part of the recursive function.

        list_already_browsed_nodes.append(node_label)

        if node_label != common_ancestor:
            parental_node = current_node.parent_node
            recursive_orthogroup_inference(orthogroup, parental_node, common_ancestor, list_already_browsed_nodes, mapping_orthogroups_to_nodes, mapping_nodes_to_orthogroups)



##### PHASE 2: INFER ANCESTRAL EDGES


def create_cost_matrix(cost_gain, cost_loss):
    # This function creates a transition cost matrix for Sankoff's algorithm.

    cost_matrix = np.zeros((2,2))
    cost_matrix[0][1] = cost_gain
    cost_matrix[1][0] = cost_loss

    # Builds a numpy array:
    #      \ TO               state0  ,  state1
    # FROM  \   state0  [[  0         , cost_gain   ]
    #           state1   [  cost_loss , 0           ]]

    return(cost_matrix)



def run_Sankoff_for_edges(set_edges_in_leaves, tree, cost_matrix, mapping_leafnode_to_edges, mapping_orthogroups_to_nodes):
    # This function computes the Sankoff's algorithm for every edge of the dataset.

    mapping_inferred_state_of_edges_on_tree_nodes = dict()

    N = len(set_edges_in_leaves)
    i=0

    for edge in set_edges_in_leaves:
        mapping_inferred_state_of_edges_on_tree_nodes = Sankoff_algorithm(edge, tree, cost_matrix, mapping_leafnode_to_edges, mapping_inferred_state_of_edges_on_tree_nodes, mapping_orthogroups_to_nodes)
        i+=1

    return(mapping_inferred_state_of_edges_on_tree_nodes)



def Sankoff_algorithm(edge, tree, cost_matrix, mapping_leafnode_to_edges, mapping_inferred_state_of_edges_on_tree_nodes, mapping_orthogroups_to_nodes):
    # This function computes the Sankoff's algorithm for one edge of the dataset.
    # Subfunction of run_Sankoff_for_edges.

    mapping_cost_of_edges_in_node = dict() # mapping_cost_of_edges_in_node[node][edge][0] = cost of local state "0" for the edge / mapping_list_cost_of_edges[node][edge][1] = cost of local state "1" for the edge

    ban_list_edges_computation = [] # When applying Sankoff algorithm to an edge, the computation should only be done on nodes which contains the two orthogroups of the edge (here is the rational: if at least one orthogroup is lost, the edge is automatically lost. Therefore, the existence of an ancestral edge should only be infered from children nodes having the two orthogroups, since the loss of a orthogroup masks the potential loss/remaining of an edge). This ban list is used to discard nodes not having the two orthogroups during this process.


    ##### Sankoff's algorithm: first phase, postorder (from leaves to root)


    for node in tree.postorder_node_iter(): # Browse all nodes of the phylogenetic tree from leaves to root, and for each node, do: [Sankoff algorithm, from leaves to root, see: "Inferring Phylogenies", Joseph Felsenstein, ISBN 0-87893-177-5, pp.13-16]
                                            # For each ancestral node of the tree, we are going to compute the costs of possible states (0 or 1, respectively presence or absence of the edge), considering states of child_nodes plus costs of needed changes.

        node_label = str(node.label)
        if node_label not in mapping_inferred_state_of_edges_on_tree_nodes: # If the tree node is not already in the result dictionary:
            mapping_inferred_state_of_edges_on_tree_nodes[node_label] = dict() # Initialization of the internal dictionary of the node: {node1:{} , node2:{}, etc.}.
        
        mapping_cost_of_edges_in_node[node_label] = dict()

        orthogroups = edge.split(";") # The name of any edge has already been modified by the function <list_orthogroups_and_edges_in_leaves> to be written as <orthogroup1_orthogroup2>.
        orthogroup1, orthogroup2 = str(orthogroups[0]), str(orthogroups[1])

        if (node_label in mapping_orthogroups_to_nodes[orthogroup1]) and (node_label in mapping_orthogroups_to_nodes[orthogroup2]): # If the current node possesses the two orthogroups involved in the edge of interest:
            
            if node.is_leaf(): # If the node is a leaf of the tree: initialization of costs, depending on the actual state (which is known).

                set_network_content = mapping_leafnode_to_edges[node_label]

                if edge in set_network_content: # Costs initialization depends on the presence/absence of the edge in the PPI network of interest.
                    mapping_cost_of_edges_in_node[node_label][0] = math.inf
                    mapping_cost_of_edges_in_node[node_label][1] = 0
                    mapping_inferred_state_of_edges_on_tree_nodes[node_label][str(edge)] = 1 # And we add the information in the result dictionary!
                else:
                    mapping_cost_of_edges_in_node[node_label][0] = 0
                    mapping_cost_of_edges_in_node[node_label][1] = math.inf
                    mapping_inferred_state_of_edges_on_tree_nodes[node_label][str(edge)] = 0

            else: # If the node is not a leaf of the tree:

                cost_local_state0, cost_local_state1 = 0,0

                #list_children_nodes = node.get_children()
                for child_node in node.child_node_iter():
                    
                    child_node_label = str(child_node.label)
                    if mapping_cost_of_edges_in_node[child_node_label][0] != "ignore": # If the child node possesses both proteins/orthogroups:

                        cost_child_node_state0 = mapping_cost_of_edges_in_node[child_node_label][0]
                        cost_child_node_state1 = mapping_cost_of_edges_in_node[child_node_label][1]

                        cost_local_state0 += min(cost_child_node_state0 + cost_matrix[0][0], cost_child_node_state1 + cost_matrix[0][1]) # The minimal cost of a given ancestral state is the sum of the minimal costs obtained to reach each child node from this ancestral state. Each one of these costs (i.e. for a given child node) is: min( cost_same_state_in_child_node + cost_no_state_change , cost_other_state_in_child_node + cost_state_change ). Here, cost_no_state_change=0, but it is not necessarily the case (if the function create_cost_matrix() is to be modified).
                        cost_local_state1 += min(cost_child_node_state1 + cost_matrix[1][1], cost_child_node_state0 + cost_matrix[1][0])

                mapping_cost_of_edges_in_node[node_label][0] = cost_local_state0
                mapping_cost_of_edges_in_node[node_label][1] = cost_local_state1


        else: # If one of the proteins is missing, the Sankoff algorithm should not be computed for the current node, for the current edge of interest.
            
            mapping_inferred_state_of_edges_on_tree_nodes[node_label][str(edge)] = 0 # (1) The edge does not exist in this node, therefore the state is 0.
            ban_list_edges_computation.append(node_label) # (2) The Sankoff algorithm will not be computed for this edge (especially the second part of the algorithm for which the ban_list has been made).
            mapping_cost_of_edges_in_node[node_label][0] = "ignore"
            mapping_cost_of_edges_in_node[node_label][1] = "ignore" # (3) But a value is needed to compute child node states. We use a neutral value which does not influenciate the computation.
            mapping_inferred_state_of_edges_on_tree_nodes[node_label][str(edge)] = 0 # (4) And we indicate that this node does not contains the edge in the result dictionary.


    # At this point, the whole tree has been traversed (all nodes have been visited), and for each node, the costs of reaching leaves of the tree from a state "0" and from the state "1" have been computed.


    ##### Sankoff's algorithm: second phase, preorder (from root to leaves, leaves exclurun_Sankoff_for_edgesded)


    for node in tree.preorder_internal_node_iter(): # Browse all nodes of the phylogenetic tree from root to leaves, and for each node, do: [Sankoff algorithm, backward propagation, see: "Inferring Phylogenies", Joseph Felsenstein, ISBN 0-87893-177-5, pp.67-69]. This is the second part of the Sankoff algorithm].
        
        node_label = str(node.label)
        if node_label not in ban_list_edges_computation: # Presence/absence of edges or orthogroups should not be computed on leaves (because the result is already known and has been annotated during the first part of the algorithm), and nodes which lack at least one orthogroup of the edge should be ignored during edge computation (they have been already treated).

            if node == tree.seed_node:

                cost_state_0 = mapping_cost_of_edges_in_node[node_label][0]
                cost_state_1 = mapping_cost_of_edges_in_node[node_label][1]
                if cost_state_0 < cost_state_1: # If the state 0 is the most parcimonious:
                    mapping_inferred_state_of_edges_on_tree_nodes[node_label][edge] = 0 # The state of the edge is 0 (the edge did not exist). Filling the dictionary {node1:{edgeA:score , edgeB:score , etc.} , node2:{edgeA:score , edgeC:score , etc.}, etc.}
                elif cost_state_0 > cost_state_1: # If the state 1 is the most parcimonious:
                    mapping_inferred_state_of_edges_on_tree_nodes[node_label][edge] = 1 # The state of the edge is 1 (the edge existed!).
                else: # If costs are the same:
                    mapping_inferred_state_of_edges_on_tree_nodes[node_label][edge] = 1/2 # The state is uncertain.

            else:

                cost_state_0 = mapping_cost_of_edges_in_node[node_label][0]
                cost_state_1 = mapping_cost_of_edges_in_node[node_label][1]

                parent_node_label = str(node.parent_node.label)
                parent_state = mapping_inferred_state_of_edges_on_tree_nodes[parent_node_label][edge]

                if parent_state != 1/2:
                    cost_state_0 = cost_state_0 + cost_matrix[parent_state][0] # Cost of the state of a given node is the already computed cost for this node + cost of the transition from parental node.
                    cost_state_1 = cost_state_1 + cost_matrix[parent_state][1]
                else:
                    cost_state_0 = cost_state_0 + min(cost_matrix[0][0], cost_matrix[1][0]) # Here, "min(cost_matrix[a][a], cost_matrix[a][b]) = 0" because "cost_matrix[a][a] = 0", but we can imagine cases where it is useful to be able to modify this term.
                    cost_state_1 = cost_state_1 + min(cost_matrix[0][1], cost_matrix[1][1])
                
                if cost_state_0 < cost_state_1: # If the state 0 is the most parcimonious:
                    mapping_inferred_state_of_edges_on_tree_nodes[node_label][edge] = 0 # The state of the edge is 0 (the edge did not exist).
                elif cost_state_0 > cost_state_1: # If the state 1 is the most parcimonious:
                    mapping_inferred_state_of_edges_on_tree_nodes[node_label][edge] = 1 # The state of the edge is 1 (the edge existed!).
                else: # If costs are the same:
                    mapping_inferred_state_of_edges_on_tree_nodes[node_label][edge] = 1/2 # The state is uncertain.

    return(mapping_inferred_state_of_edges_on_tree_nodes)




















################################################## FUNCTIONS - BLOC 3: functions used for Dollo's parsimony inference (orthogroup type: simple) ##################################################



##### PHASE 1: INFER ANCESTRAL ORTHOGROUPS


    # Use: function infer_ancestral_orthogroups (BLOC 2)
        # Use: subfunction recursive_orthogroup_inference (BLOC 2)



##### PHASE 2: INFER ANCESTRAL EDGES


def infer_ancestral_edges_as_orthologous_objects(tree, set_edges_in_leaves, mapping_edge_to_leaves, mapping_leafname_to_leafnode):
    # This function infers edges existing in internal nodes of the tree, using Dollo's parsimony (in short: same behaviour than the function infer_ancestral_orthogroups, BLOC 2, but for edges).

    mapping_treenode_to_set_edges = dict()
    for treenode in tree.preorder_node_iter():
        mapping_treenode_to_set_edges[str(treenode.label)] = set()

    # For each edge, computing internal nodes of the tree having the edge.
    for edge in set_edges_in_leaves:
        
        set_leaf_names_with_edge = mapping_edge_to_leaves[edge].copy()
        common_ancestor = str(tree.mrca(taxon_labels = list(set_leaf_names_with_edge)).label) # Identify the origin of the edge.

        list_already_browsed_nodes = []
        list_leaf_nodes_with_edge = [ mapping_leafname_to_leafnode[leaf_name] for leaf_name in set_leaf_names_with_edge ]

        for leaf_node in list_leaf_nodes_with_edge:
            recursive_edge_inference(edge, tree, leaf_node, common_ancestor, list_already_browsed_nodes, mapping_edge_to_leaves, mapping_treenode_to_set_edges)

    return(mapping_treenode_to_set_edges)



def recursive_edge_inference(edge, tree, current_node, common_ancestor, list_already_browsed_nodes, mapping_edge_to_leaves, mapping_treenode_to_set_edges):
    # Subfunction of infer_ancestral_edges_as_orthologous_objects

    node_label = str(current_node.label)
    if node_label not in list_already_browsed_nodes:

        mapping_treenode_to_set_edges[node_label].add(edge)

        list_already_browsed_nodes.append(node_label)

        if node_label != common_ancestor:
            parental_node = current_node.parent_node
            recursive_edge_inference(edge, tree, parental_node, common_ancestor, list_already_browsed_nodes, mapping_edge_to_leaves, mapping_treenode_to_set_edges)




















################################################## FUNCTIONS - BLOC 4: functions used for 'Neighborhood Conservation' inference (orthogroup type: simple OR hierarchic) ##################################################



##### PHASE 1: INFER ANCESTRAL ORTHOGROUPS


    # ORTHOGROUP TYPE: SIMPLE
        # Use: function infer_ancestral_orthogroups (BLOC 2)
            # Use: subfunction recursive_orthogroup_inference (BLOC 2)

    # ORTHOGROUP TYPE: HIERARCHIC


def infer_ancestral_hierarchic_homology_groups(tree, mapping_leafnode_to_orthogroups):
    # This function computes orthogroups existing in internal nodes of the tree, with their precise hierarchical form.

    mapping_nodes_to_orthogroups = dict()
    for node in tree.preorder_node_iter():
        mapping_nodes_to_orthogroups[str(node.label)] = set()

    ## FIRST STEP: identify the last common ancestor (treenode) of every group, whatever its hierarchical depth is (i.e. do the computation for 2, 3.7, 4.5.1, 4.5.1.12.24.7 and so on).

    mapping_group_to_leaves = dict()

    # For each leaf of the phylogenetic tree: listing exhaustively all contemporary groups present + all their successive ancestral groups. I.e. if the leaf contains [1.4.3, 8.1, 12.6.3.3], the list will be [1, 1.4, 1.4.3, 8, 8.1, 12, 12.6, 12.6.3, 12.6.3.3]. Storing results in mapping_group_to_leaves.
    for leaf in mapping_leafnode_to_orthogroups:
        set_orthogroups = mapping_leafnode_to_orthogroups[leaf]
        for orthogroup in set_orthogroups:
            mapping_nodes_to_orthogroups[leaf].add(orthogroup)
            set_ancestral_groups = obtain_all_ancestral_groups_of_a_recent_group(orthogroup)
            for group in set_ancestral_groups:
                if group not in mapping_group_to_leaves:
                    mapping_group_to_leaves[group] = set()
                mapping_group_to_leaves[group].add(leaf)

    # For every group: identify the last common ancestor of all leaves containing either this group or/(and) one of its descendent groups (such descendant groups are considered to be instantiations of the older group of interest).
    for group in mapping_group_to_leaves:
        list_leaves = list(mapping_group_to_leaves[group])
        
        if len(list_leaves)>1:
            common_ancestor = str(tree.mrca(taxon_labels = list_leaves).label)
            mapping_nodes_to_orthogroups[common_ancestor] = solve_conflicts(group, mapping_nodes_to_orthogroups[common_ancestor])


    ## SECOND STEP: from the root, propagate every annotation of presence of a group towards the leaves. For a given group, stop propagating when either (1) the current internal node has no leaf containing a version of this group (or a version of a descendent group), or (2) the current internal node possesses at least one more recent version of the group of interest, due to duplication(s) (in this second case, start propagating the most recent group instead of the previous one).

    for current_node in tree.preorder_internal_node_iter(exclude_seed_node=True):

        current_node_label = str(current_node.label)
        parent_node_label = str(current_node.parent_node.label)
        set_orthogroups_to_propagate = mapping_nodes_to_orthogroups[parent_node_label].copy()
        set_current_node_orthogroups = mapping_nodes_to_orthogroups[current_node_label]

        set_descendent_leaf_nodes = set([node.taxon.label for node in current_node.leaf_nodes()])

        set_ancestral_groups_not_to_propagate = set()
        for group in set_current_node_orthogroups:
            set_ancestral_groups_not_to_propagate = set_ancestral_groups_not_to_propagate.union(obtain_all_ancestral_groups_of_a_recent_group(group))
        for group in set_orthogroups_to_propagate.copy():
            # Check if more recent groups of the same group-lineage are already present, due to duplication. If it is the case, do not propagate the previous group belonging to this group-lineage.
            if group in set_ancestral_groups_not_to_propagate:
                set_orthogroups_to_propagate.discard(group)
            else:
                # Check if at least one descendant leaf contains the group of interest. If not, the group is not propagated.
                set_leaves_with_group = mapping_group_to_leaves[group]
                set_descendent_leaves_with_group = set_descendent_leaf_nodes.intersection(set_leaves_with_group)
                if len(set_descendent_leaves_with_group) == 0:
                    set_orthogroups_to_propagate.discard(group)

        for group in set_orthogroups_to_propagate:
            mapping_nodes_to_orthogroups[current_node_label].add(group)

    return(mapping_nodes_to_orthogroups)



def obtain_all_ancestral_groups_of_a_recent_group(orthogroup):
    # This function computes the set of all versions of a group of interest. Example: input 1.4.3 - output set(1 , 1.4 , 1.4.3)
    # Subfunction of infer_ancestral_hierarchic_homology_groups.
    
    set_ancestral_groups = set()
    fields = str(orthogroup).split(".")
    l = len(fields)
    new_string = str(fields.pop(0))
    set_ancestral_groups.add(new_string)
    while fields:
        new_string = new_string + "." + str(fields.pop(0))
        set_ancestral_groups.add(new_string)
    return(set_ancestral_groups)



def solve_conflicts(new_group, set_groups_already_inferred):
    # This function avoid coexistence of two successive groups of a same "group lineage" in the same tree node (example: 1.4 and 1.4.2, since the existence of 1.4.2 suggests a duplication already occured for 1.4).
    # Subfunction of infer_ancestral_hierarchic_homology_groups.

    len_new_group = len(str(new_group))
    add_group = True
    set_groups_corrected = set_groups_already_inferred.copy()
    for group in set_groups_already_inferred:
        len_group = len(str(group))
        min_length = min(len_new_group, len_group)
        if str(new_group)[0:min_length] == str(group)[0:min_length]: # If groups are linked by a hierarchical relationship.
            new_group_score = len(new_group.split("."))
            group_score = len(group.split("."))
            if new_group_score > group_score: # If the new group is younger:
                set_groups_corrected.discard(group) # We only keep this one (since we know that it comes at least from the last_common_ancestor currently studied. Therefore, any older node is... older, and has been inferred here because of sparse data.)
            elif new_group_score < group_score: # If at least one strictly younger node is already here:
                add_group=False
                break
    if add_group:
        set_groups_corrected.add(new_group)
    return(set_groups_corrected)



##### PHASE 2: INFER ANCESTRAL EDGES

    # ORTHOGROUP TYPE: SIMPLE or HIERARCHIC (functions have been build for 'hierarchic' type, but 'simple' type can run smoothly through them with negligible amount of useless computation)


def compute_edges_scores_along_the_tree_with_neighborhood_conservation(tree, mapping_nodes_to_orthogroups, mapping_leafnode_to_edges, alpha):
    # This function computes edge existence for every internal node of the tree, based on node's neighborhood conservation.

    mapping_treenode_to_set_edges = dict()

    mapping_treenode_to_edge_to_leaf_to_leaf_edges = dict()

    # For each internal node, from root to leaves (excluded):
    for treenode in tree.preorder_internal_node_iter():
        mapping_treenode_to_set_edges[str(treenode.label)] = set()
        mapping_treenode_to_edge_to_leaf_to_leaf_edges[str(treenode.label)] = dict()

        set_local_orthogroups = mapping_nodes_to_orthogroups[str(treenode.label)]

        # Initial determination of existing edges (p-values compared to threshold), from data available in children leaves.
        mapping_treenode_to_set_edges, mapping_treenode_to_edge_to_leaf_to_leaf_edges = compute_neighborhood_scores(mapping_treenode_to_set_edges, mapping_treenode_to_edge_to_leaf_to_leaf_edges, treenode, set_local_orthogroups, mapping_leafnode_to_edges, alpha)
        
        # Propagation of edges existing in parental node, if meaningful.
        mapping_treenode_to_set_edges = propagate_neighborhood_score(mapping_treenode_to_set_edges, mapping_treenode_to_edge_to_leaf_to_leaf_edges, tree, treenode, set_local_orthogroups)

    return(mapping_treenode_to_set_edges)



def compute_neighborhood_scores(mapping_treenode_to_set_edges, mapping_treenode_to_edge_to_leaf_to_leaf_edges, treenode, set_local_orthogroups, mapping_leafnode_to_edges, alpha):
    # This function computes the probability of existence of edges in a given internal treenode, using leaves data.
    # Subfunction of compute_edges_scores_along_the_tree_with_neighborhood_conservation.

    mapping_edge_to_pval = dict()

    mapping_local_edge_to_branches = dict()

    list_child_nodes = treenode.child_nodes()
    l = len(list_child_nodes)

    mapping_orthogroup_to_neighborhood = dict()
    mapping_orthogroup_to_edges = dict()
    for orthogroup in set_local_orthogroups:
        mapping_orthogroup_to_neighborhood[str(orthogroup)] = dict()
        mapping_orthogroup_to_edges[str(orthogroup)] = set()
        for i in range(l):
            mapping_orthogroup_to_neighborhood[str(orthogroup)][i] = set()

    # For a given branch of the bifurcation:
    for j in range(l):
        child = list_child_nodes[j]

        # For each leaf descending from this branch:
        for leaf in child.leaf_iter():
            
            # For each edge in this leaf:
            for edge in mapping_leafnode_to_edges[str(leaf.label)]:

                leaf_orthogroup1, leaf_orthogroup2 = edge.split(";")[0], edge.split(";")[1]
                local_orthogroup1 = get_local_form_of_ulterior_orthogroup(leaf_orthogroup1, set_local_orthogroups) # No effect on simple orthogroups.
                local_orthogroup2 = get_local_form_of_ulterior_orthogroup(leaf_orthogroup2, set_local_orthogroups) # No effect on simple orthogroups.

                # If the edge exists in treenode of interest (whatever its form, in case of hierarchical orthogroups):
                #       We conserve information related to this edge (in mappings / dictionaries).
                if (local_orthogroup1!="") and (local_orthogroup2!=""): # Self-edges allowed: local_orthogroup1 and local_orthogroup2 might be the same.

                    mapping_orthogroup_to_neighborhood[str(local_orthogroup1)][j].add(local_orthogroup2)
                    mapping_orthogroup_to_neighborhood[str(local_orthogroup2)][j].add(local_orthogroup1)
                    
                    local_edge = local_orthogroup1 + ";" + local_orthogroup2 # The previous directionality of the edge (if any) is conserved in the new name.
                    mapping_orthogroup_to_edges[local_orthogroup1].add(local_edge)
                    mapping_orthogroup_to_edges[local_orthogroup2].add(local_edge)

                    if local_edge not in mapping_treenode_to_edge_to_leaf_to_leaf_edges[str(treenode.label)]:
                        mapping_treenode_to_edge_to_leaf_to_leaf_edges[str(treenode.label)][local_edge] = dict()
                    if leaf not in mapping_treenode_to_edge_to_leaf_to_leaf_edges[str(treenode.label)][local_edge]:
                        mapping_treenode_to_edge_to_leaf_to_leaf_edges[str(treenode.label)][local_edge][str(leaf.label)] = set()
                    mapping_treenode_to_edge_to_leaf_to_leaf_edges[str(treenode.label)][local_edge][str(leaf.label)].add(edge)

                    if local_edge not in mapping_local_edge_to_branches:
                        mapping_local_edge_to_branches[local_edge] = set()
                    mapping_local_edge_to_branches[local_edge].add(j)


    # From here, we are going to compute the probability to obtain the observe neighborhood conservation (or better) randomly, for each node. This involves hypergeometric law (see theory elsewhere).
    N = len(set_local_orthogroups) # N is the size of the population of "potential neighbors" (with self-edges allowed).
    n_orthogroups_computed = 0

    for orthogroup in mapping_orthogroup_to_neighborhood:
        
        has_to_be_computed = False # The computation is done for an orthogroup if and only if at least one conserved edge is involved.
        for edge in mapping_orthogroup_to_edges[str(orthogroup)]:
            n_branches_where_edge_is_found = len(mapping_local_edge_to_branches[edge])
            if n_branches_where_edge_is_found>1:
                has_to_be_computed = True
                n_orthogroups_computed += 1
                break

        if has_to_be_computed:

            set_all_neighbors = set()
            set_common_neighbors = set()
            map_treeside_to_number_of_neighbors = dict()

            # For each child branch:
            for k in range(l):

                set_neighbors = mapping_orthogroup_to_neighborhood[orthogroup][k]
                n = len(set_neighbors)
                map_treeside_to_number_of_neighbors[k] = n

                if k==0: # Initialization.
                    set_common_neighbors = set_common_neighbors.union(set_neighbors)
                else:
                    set_common_neighbors = set_common_neighbors.intersection(set_neighbors)

            n, s = map_treeside_to_number_of_neighbors[0], map_treeside_to_number_of_neighbors[1] # n is the size of the sampling, s the number of 'success'. They represent the number of neighbors in the 2 child ortholog-equivalent networks.
            k = len(set_common_neighbors)
            proba_cumul_H0 = hyper_geom_cumulative_inverse(N, n, s, k)

            for edge in mapping_orthogroup_to_edges[str(orthogroup)]:
                n_branches_where_edge_is_found = len(mapping_local_edge_to_branches[edge])
                if n_branches_where_edge_is_found>1:
                    if edge in mapping_edge_to_pval:
                        current_pval = mapping_edge_to_pval[edge]
                        mapping_edge_to_pval[edge] = min(current_pval, proba_cumul_H0)
                    else:
                        mapping_edge_to_pval[edge] = proba_cumul_H0
    
    if n_orthogroups_computed > 0:
        threshold_Bonferroni = alpha/n_orthogroups_computed
        for edge in mapping_edge_to_pval:
            pval = mapping_edge_to_pval[edge]
            if pval < threshold_Bonferroni:
                mapping_treenode_to_set_edges[str(treenode.label)].add(edge)

    #threshold_Bonferonni = 0.005/n_orthogroups_computed # alpha = 1% of FP-nodes, divided by 2 for having 1% FP-edges, + Bonferonni correction on the number of protein tested.

    return(mapping_treenode_to_set_edges, mapping_treenode_to_edge_to_leaf_to_leaf_edges)



def get_local_form_of_ulterior_orthogroup(orthogroup_to_translate, set_local_orthogroups):
    # This function gets the local (ancestral) form of an ulterior (child) group, in hierarchic notation. Example: local group 1.4, as the local ancestry of leaf group 1.4.2.1 (that underwent further duplications).
    # Subfunction of compute_neighborhood_scores. Subfunction of propagate_neighborhood_score.

    orthogroup_to_translate = str(orthogroup_to_translate)
    if orthogroup_to_translate in set_local_orthogroups:
        local_orthogroup = orthogroup_to_translate
    elif "." in orthogroup_to_translate:
        orthogroup_to_translate = truncate_group_ID(orthogroup_to_translate, ".")
        local_orthogroup = get_local_form_of_ulterior_orthogroup(orthogroup_to_translate, set_local_orthogroups)
    else:
        local_orthogroup = ""
    return(local_orthogroup)

def truncate_group_ID(string, delimiter):
    # This function truncate the last part of a hierarchic index. Example: input 1.4.3 -> output 1.4
    # Subfunction of get_local_form_of_ulterior_orthogroup.

    fields = string.split(delimiter)
    l = len(fields)
    new_string = fields[0]
    for i in range(1,l-1):
        new_string = new_string + str(delimiter) + str(fields[i])
    return(new_string)



def hyper_geom_cumulative_inverse(N, n, s, k):
    # This function computes p(X >= k), X ~ H(n, p, N).
    # Subfunction of compute_neighborhood_scores.

    proba_cumul = 0
    for i in range(k, n+1):
        proba = hyper_geom(N, n, s, i)
        proba_cumul += proba
    return(proba_cumul)

def hyper_geom(N, n, s, k):
    # This function computes p(X=k), X following an hypergeometric law: X ~ H(n, p, N), where n is the number of draws, p the probability of success, and N the total size of the population.
    # s is the number of sucess, such as p = s/N.
    # Subfunction of hyper_geom_cumulative_inverse.

    proba = math.comb(s, k) * math.comb(N-s, n-k) / math.comb(N, n)
    # proba = math.comb(N*p, k) * math.comb(N*(1-p), n-k) / math.comb(N, n)
    return(proba)



def propagate_neighborhood_score(mapping_treenode_to_set_edges, mapping_treenode_to_edge_to_leaf_to_leaf_edges, tree, treenode, set_local_orthogroups):
    # This function propagates edges in a treenode to its children if: (1) orthogroups defining the edge both exist in child node AND (2) at least one descending leaf from child node possess this edge.
    # Subfunction of compute_edges_scores_along_the_tree_with_neighborhood_conservation.

    if treenode != tree.seed_node:
        parent = treenode.parent_node
        #set_orthogroups_parent = mapping_nodes_to_orthogroups[str(parent.label)]
        for edge in mapping_treenode_to_set_edges[str(parent.label)]:

            if edge not in mapping_treenode_to_set_edges[str(treenode.label)]: # If already there, no need to propagate.

                set_leaf_edges_of_interest = set() # Leaf edges descending from edge of interest, in leaves under treenode.
                for leaf in treenode.leaf_iter():
                    if str(leaf.label) in mapping_treenode_to_edge_to_leaf_to_leaf_edges[str(parent.label)][edge]:
                        set_leaf_edges_of_interest = set_leaf_edges_of_interest.union(mapping_treenode_to_edge_to_leaf_to_leaf_edges[str(parent.label)][edge][str(leaf.label)])

                if len(set_leaf_edges_of_interest)>0: # If some edges descending from the current edge (in parent) are found in leaves, they are propagated.
                    for leaf_edge_of_interest in set_leaf_edges_of_interest:

                        leaf_orthogroup1, leaf_orthogroup2 = leaf_edge_of_interest.split(";")
                        local_orthogroup1 = get_local_form_of_ulterior_orthogroup(leaf_orthogroup1, set_local_orthogroups)
                        local_orthogroup2 = get_local_form_of_ulterior_orthogroup(leaf_orthogroup2, set_local_orthogroups)

                        if (local_orthogroup1!="") and (local_orthogroup2!=""):

                            local_edge_of_interest = local_orthogroup1 + ";" + local_orthogroup2
                            mapping_treenode_to_set_edges[str(treenode.label)].add(local_edge_of_interest)

    return(mapping_treenode_to_set_edges)




















################################################## FUNCTIONS - BLOC 5: functions used for writing results ##################################################



def write_output_files_simple_Sankoff(outdir, tree, mapping_inferred_state_of_edges_on_tree_nodes_Sankoff, mapping_nodes_to_orthogroups):

    path_directory_networks = str(outdir) + "Inferred_ancestral_networks/"
    if not os.path.exists(path_directory_networks):
        os.makedirs(path_directory_networks)
    path_groups_in_networks = str(outdir) + "orthogroups_in_ancestral_networks.csv"
    path_nodename_filename = str(outdir) + "table_node_to_inferred_network.csv"

    # Write file orthogroups_in_ancestral_networks.csv
    outfile_groups = open(path_groups_in_networks, "w")
    for node_label in mapping_nodes_to_orthogroups:
        line_to_write = str(node_label) + ";"
        list_orthogroups = list(mapping_nodes_to_orthogroups[node_label])
        list_orthogroups.sort()
        line_to_write = line_to_write + ",".join(list_orthogroups) + "\n"
        outfile_groups.write(line_to_write)
    outfile_groups.close()

    # Write network files
    outfile_paths_to_networks = open(path_nodename_filename, "w")
    for treenode in tree.preorder_internal_node_iter(): # for all internal nodes
        node_label = str(treenode.label)

        network_path = str(path_directory_networks) + "inferred_network_" + str(node_label) + ".csv"
        outfile_paths_to_networks.write(str(node_label) + ";" + str(network_path) + "\n")

        network_file = open(network_path, "w")
        network_file.write("Group1;Group2;Sankoff_state\n")

        set_edges_Sankoff = set( [ edge for edge in mapping_inferred_state_of_edges_on_tree_nodes_Sankoff[node_label] if mapping_inferred_state_of_edges_on_tree_nodes_Sankoff[node_label][edge] != 0 ] )

        list_all_edges = list(set_edges_Sankoff)
        list_all_edges.sort()
        for edge in list_all_edges:
            groups = str(edge).split(";")
            group1, group2 = str(groups[0]), str(groups[1])
            edge_state_Sankoff = str(mapping_inferred_state_of_edges_on_tree_nodes_Sankoff[node_label][edge])
            
            network_file.write(";".join([group1, group2, edge_state_Sankoff]) + "\n")

        network_file.close()
    outfile_paths_to_networks.close()
    return(path_groups_in_networks, path_nodename_filename)



def write_output_files_simple_not_Sankoff(outdir, tree, mapping_treenode_to_set_edges, mapping_nodes_to_orthogroups):

    path_directory_networks = str(outdir) + "Inferred_ancestral_networks/"
    if not os.path.exists(path_directory_networks):
        os.makedirs(path_directory_networks)
    path_groups_in_networks = str(outdir) + "orthogroups_in_ancestral_networks.csv"
    path_nodename_filename = str(outdir) + "table_node_to_inferred_network.csv"

    # Write file orthogroups_in_ancestral_networks.csv
    outfile_groups = open(path_groups_in_networks, "w")
    for node_label in mapping_nodes_to_orthogroups:
        line_to_write = str(node_label) + ";"
        list_orthogroups = list(mapping_nodes_to_orthogroups[node_label])
        list_orthogroups.sort()
        line_to_write = line_to_write + ",".join(list_orthogroups) + "\n"
        outfile_groups.write(line_to_write)
    outfile_groups.close()

    # Write network files
    outfile_paths_to_networks = open(path_nodename_filename, "w")
    for treenode in tree.preorder_internal_node_iter(): # for all internal nodes
        node_label = str(treenode.label)

        network_path = str(path_directory_networks) + "inferred_network_" + str(node_label) + ".csv"
        outfile_paths_to_networks.write(str(node_label) + ";" + str(network_path) + "\n")

        network_file = open(network_path, "w")
        network_file.write("Group1;Group2\n")

        set_edges = mapping_treenode_to_set_edges[node_label]

        list_all_edges = list(set_edges)
        list_all_edges.sort()
        for edge in list_all_edges:
            groups = str(edge).split(";")
            group1, group2 = str(groups[0]), str(groups[1])
            
            network_file.write(";".join([group1, group2]) + "\n")

        network_file.close()
    outfile_paths_to_networks.close()
    return(path_groups_in_networks, path_nodename_filename)



def write_output_files_simple_all(outdir, mapping_inferred_state_of_edges_on_tree_nodes_Sankoff, mapping_treenode_to_set_edges_Dollo, mapping_treenode_to_set_edges_Neighborhood, mapping_nodes_to_orthogroups):

    path_directory_networks = str(outdir) + "Inferred_ancestral_networks/"
    if not os.path.exists(path_directory_networks):
        os.makedirs(path_directory_networks)
    path_groups_in_networks = str(outdir) + "orthogroups_in_ancestral_networks.csv"
    path_nodename_filename = str(outdir) + "table_node_to_inferred_network.csv"

    # Write file orthogroups_in_ancestral_networks.csv
    outfile_groups = open(path_groups_in_networks, "w")
    for node_label in mapping_nodes_to_orthogroups:
        line_to_write = str(node_label) + ";"
        list_orthogroups = list(mapping_nodes_to_orthogroups[node_label])
        list_orthogroups.sort()
        line_to_write = line_to_write + ",".join(list_orthogroups) + "\n"
        outfile_groups.write(line_to_write)
    outfile_groups.close()

    # Write network files
    outfile_paths_to_networks = open(path_nodename_filename, "w")
    for node_label in mapping_treenode_to_set_edges_Neighborhood: # for all internal nodes

        network_path = str(path_directory_networks) + "inferred_network_" + str(node_label) + ".csv"
        outfile_paths_to_networks.write(str(node_label) + ";" + str(network_path) + "\n")

        network_file = open(network_path, "w")
        network_file.write("Group1;Group2;Sankoff_state;Dollo_state;Neighborhood_state\n")

        set_edges_Sankoff = set( [ edge for edge in mapping_inferred_state_of_edges_on_tree_nodes_Sankoff[node_label] if mapping_inferred_state_of_edges_on_tree_nodes_Sankoff[node_label][edge] != 0 ] )
        set_edges_Dollo = mapping_treenode_to_set_edges_Dollo[node_label]
        set_edges_Neighborhood = mapping_treenode_to_set_edges_Neighborhood[node_label]
        set_all_edges = set_edges_Sankoff.union(set_edges_Dollo).union(set_edges_Neighborhood)

        list_all_edges = list(set_all_edges)
        list_all_edges.sort()
        for edge in list_all_edges:
            groups = str(edge).split(";")
            group1, group2 = str(groups[0]), str(groups[1])

            if edge in set_edges_Sankoff:
                edge_state_Sankoff = str(mapping_inferred_state_of_edges_on_tree_nodes_Sankoff[node_label][edge])
            else:
                edge_state_Sankoff = "0"
            
            if edge in set_edges_Dollo:
                edge_state_Dollo = "1"
            else:
                edge_state_Dollo = "0"
            
            if edge in set_edges_Neighborhood:
                edge_state_Neighborhood = "1"
            else:
                edge_state_Neighborhood = "0"
            
            network_file.write(";".join([group1, group2, edge_state_Sankoff, edge_state_Dollo, edge_state_Neighborhood]) + "\n")

        network_file.close()
    outfile_paths_to_networks.close()
    return(path_groups_in_networks, path_nodename_filename)



def write_output_files_hierarchic(outdir, mapping_treenode_to_set_edges_Neighborhood, mapping_nodes_to_orthogroups):

    path_directory_networks = str(outdir) + "Inferred_ancestral_networks/"
    if not os.path.exists(path_directory_networks):
        os.makedirs(path_directory_networks)
    path_groups_in_networks = str(outdir) + "orthogroups_in_ancestral_networks.csv"
    path_nodename_filename = str(outdir) + "table_node_to_inferred_network.csv"

    # Write file orthogroups_in_ancestral_networks.csv
    outfile_groups = open(path_groups_in_networks, "w")
    for node_label in mapping_nodes_to_orthogroups:
        line_to_write = str(node_label) + ";"
        list_orthogroups = list(mapping_nodes_to_orthogroups[node_label])
        list_orthogroups.sort()
        line_to_write = line_to_write + ",".join(list_orthogroups) + "\n"
        outfile_groups.write(line_to_write)
    outfile_groups.close()

    # Write network files
    outfile_paths_to_networks = open(path_nodename_filename, "w")
    for node_label in mapping_treenode_to_set_edges_Neighborhood: # for all internal nodes

        network_path = str(path_directory_networks) + "inferred_network_" + str(node_label) + ".csv"
        outfile_paths_to_networks.write(str(node_label) + ";" + str(network_path) + "\n")

        network_file = open(network_path, "w")
        network_file.write("Group1;Group2;Interaction_state\n")

        set_edges_Neighborhood = mapping_treenode_to_set_edges_Neighborhood[node_label]

        list_all_edges = list(set_edges_Neighborhood)
        list_all_edges.sort()
        for edge in list_all_edges:
            groups = str(edge).split(";")
            group1, group2 = str(groups[0]), str(groups[1])

            if edge in set_edges_Neighborhood:
                edge_state_Neighborhood = "1"
            else:
                edge_state_Neighborhood = "0"
            
            network_file.write(";".join([group1, group2, edge_state_Neighborhood]) + "\n")

        network_file.close()
    outfile_paths_to_networks.close()
    return(path_groups_in_networks, path_nodename_filename)




















#################### SCRIPT ####################



def run():
    tree_file, table_leafname_filename, output_directory, directed, inference_method, cost_gain, cost_loss, alpha, table_leafname_orthogroups, rename_internal_treenodes, verbose = parser()
    main(tree_file, table_leafname_filename, output_directory, directed, inference_method, cost_gain, cost_loss, alpha, table_leafname_orthogroups, rename_internal_treenodes, verbose)


def main(tree_file, table_leafname_filename, output_directory, directed, inference_method, cost_gain, cost_loss, alpha, table_leafname_orthogroups, rename_internal_treenodes, verbose):

    outdir = make_output_directory(output_directory)

    if verbose:
        print("Loading phylogenetic tree...")
    tree = ddp.Tree.get(path=tree_file, schema="newick", rooting="default-rooted")
    name_tree_nodes(tree.seed_node, 0, 0, rename_internal_treenodes)
    if verbose:
        tree.print_plot()
        print(tree.as_string(schema="newick"))
    tree_outfile_path = str(outdir) + "tree_with_internal_nodes.nwk"
    tree.write(path=tree_outfile_path, schema="newick")
    if verbose:
        print("     Done.\n")



    if verbose:
        print("Listing orthogroups and edges in the leaves of the phylogenetic tree...")
    mapping_leafnode_to_orthogroups, mapping_leafnode_to_edges, set_orthogroups_in_leaves, set_edges_in_leaves, mapping_orthogroups_to_nodes, mapping_edge_to_leaves = list_orthogroups_and_edges_in_leaves(table_leafname_filename, table_leafname_orthogroups, directed)
    if verbose:
        print("     Done.\n")



    if inference_method in [ "simple_Sankoff", "simple_Dollo", "simple_neighborhood", "simple_all" ]:

        if verbose:
            print("Inferring ancestral orthogroups - Method: simple...")
        mapping_orthogroups_to_nodes, mapping_nodes_to_orthogroups, mapping_leafname_to_leafnode = infer_ancestral_orthogroups(tree, set_orthogroups_in_leaves, mapping_orthogroups_to_nodes)
        if verbose:
            print("     Done.\n")
        
        if inference_method in [ "simple_Sankoff", "simple_all" ]:

            if verbose:
                print("Inferring ancestral interactions - Method: Sankoff's algorithm...")
            cost_matrix = create_cost_matrix(cost_gain, cost_loss)
            mapping_inferred_state_of_edges_on_tree_nodes_Sankoff = run_Sankoff_for_edges(set_edges_in_leaves, tree, cost_matrix, mapping_leafnode_to_edges, mapping_orthogroups_to_nodes)
            if verbose:
                print("     Done.\n")
        
        if inference_method in [ "simple_Dollo", "simple_all" ]:
        
            if verbose:
                print("Inferring ancestral interactions - Method: Dollo's parsimony...")
            mapping_treenode_to_set_edges_Dollo = infer_ancestral_edges_as_orthologous_objects(tree, set_edges_in_leaves, mapping_edge_to_leaves, mapping_leafname_to_leafnode)
            if verbose:
                print("     Done.\n")
        
        if inference_method in [ "simple_neighborhood", "simple_all" ]:

            if verbose:
                print("Inferring ancestral interactions - Method: neighborhood conservation algorithm...")
            mapping_treenode_to_set_edges_Neighborhood = compute_edges_scores_along_the_tree_with_neighborhood_conservation(tree, mapping_nodes_to_orthogroups, mapping_leafnode_to_edges, alpha)
            if verbose:
                print("     Done.\n")
        
        if verbose:
            print("Printing output files...")
        if inference_method == "simple_Sankoff":
            path_groups_in_networks, path_nodename_filename = write_output_files_simple_Sankoff(outdir, tree, mapping_inferred_state_of_edges_on_tree_nodes_Sankoff, mapping_nodes_to_orthogroups)
        elif inference_method == "simple_Dollo":
            path_groups_in_networks, path_nodename_filename = write_output_files_simple_not_Sankoff(outdir, tree, mapping_treenode_to_set_edges_Dollo, mapping_nodes_to_orthogroups)
        elif inference_method == "simple_neighborhood":
            path_groups_in_networks, path_nodename_filename = write_output_files_simple_not_Sankoff(outdir, tree, mapping_treenode_to_set_edges_Neighborhood, mapping_nodes_to_orthogroups)
        elif inference_method == "simple_all":
            path_groups_in_networks, path_nodename_filename = write_output_files_simple_all(outdir, mapping_inferred_state_of_edges_on_tree_nodes_Sankoff, mapping_treenode_to_set_edges_Dollo, mapping_treenode_to_set_edges_Neighborhood, mapping_nodes_to_orthogroups)
        else:
            print("Error: inference_method must be chosen among 'simple_Sankoff', 'simple_Dollo', 'simple_neighborhood', 'simple_all' and 'hierarchic_neighborhood'.")
        if verbose:
            print("     Done.\n")
            print("End of computation.")


    elif inference_method == "hierarchic_neighborhood":

        if verbose:
            print("Inferring ancestral orthogroups - Method: hierarchic...")
        mapping_nodes_to_orthogroups = infer_ancestral_hierarchic_homology_groups(tree, mapping_leafnode_to_orthogroups)
        if verbose:
            print("     Done.\n")

        if verbose:
            print("Inferring ancestral interactions - Method: neighborhood conservation algorithm...")
        mapping_treenode_to_set_edges_Neighborhood = compute_edges_scores_along_the_tree_with_neighborhood_conservation(tree, mapping_nodes_to_orthogroups, mapping_leafnode_to_edges, alpha)
        if verbose:
            print("     Done.\n")

        if verbose:
            print("Printing output files...")
        path_groups_in_networks, path_nodename_filename = write_output_files_hierarchic(outdir, mapping_treenode_to_set_edges_Neighborhood, mapping_nodes_to_orthogroups)
        if verbose:
            print("     Done.\n")
            print("End of computation.")
    

    else:
        print("Error: inference_method must be chosen among 'simple_Sankoff', 'simple_Dollo', 'simple_neighborhood', 'simple_all' and 'hierarchic_neighborhood'.")

    return(path_groups_in_networks, path_nodename_filename)



if __name__ == '__main__':
    run()
