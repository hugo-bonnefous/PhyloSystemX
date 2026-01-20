import os



def make_output_directory(outdir):
    '''
    This function creates a directory for output files, if the directory does not exist yet.
    '''

    if outdir[-1] != "/":
        outdir = outdir + "/"
    if not os.path.exists(outdir):
        os.makedirs(outdir)

    return outdir



def name_tree_nodes(node, node_id, level_from_root, rename_internal_treenodes):
    '''
    This function gives IDs to all internal nodes of the input phylogenetic tree.

    A given node receives a unique ID: x_y, with:
        -x being the number of internal nodes separing this node to the root (0 if root itself)
        -y being a unique integer (ranging from 0 to the number of internal nodes - 1; attributed with the order of node annotation, starting from root)

    Examples:
        -root would be named "0_0", and one of its children would be "1_1"
        -"3_12" would indicate the 12th internal node to be named, located 3 bifurcations away from the root
    
    Acknowledgments: this function is mainly based on previous work of Charles Bernard.
    '''

    if not node.is_leaf():
        if rename_internal_treenodes:
            node.label = str(level_from_root) + "_" + str(node_id)
            node_id += 1
        for child_node in node.child_node_iter():
            node_id = name_tree_nodes(child_node, node_id, level_from_root + 1, rename_internal_treenodes)
    else:
        node_label =  str(node.taxon)
        node_label = node_label.translate({ord(i): None for i in "'"}) # To get rid of supplementary "'" added by "str(node.taxon)".
        node.label = node_label
        
    return node_id



def obtain_networks_paths(table_leafname_filename):
    '''
    This function parses the input file containing network files paths.
    Format of the input file: <leaf_name_in_the_tree;network_file_path\n> (one line per species).
    '''

    mapping_leaf_name_to_network_filepath = dict()
    
    table_file = open(table_leafname_filename, "r")
    for line in table_file:
        line = line.rstrip()
        if len(line)>0:
            fields = line.split(";")
            leaf_node_name, network_file_path = str(fields[0]), str(fields[1])
            mapping_leaf_name_to_network_filepath[leaf_node_name] = network_file_path
    table_file.close()

    return mapping_leaf_name_to_network_filepath



def list_homology_groups_in_leaves(table_leafname_orthogroups):
    '''
    This function parses the input file containing orthogroups existing in species, if provided by the user (optional input).
    Format of the input file: <leaf_name;orthogroup1,orthogroup2,orthogroup3...\n> (one line per species).
    '''

    mapping_leafname_to_orthogroups = dict()
    set_orthogroups_in_leaves = set()

    # If table_leafname_orthogroups is provided as an input, it is used to fill mapping_leafname_to_orthogroups (which is virtually more exhaustive than considering only proteins involved in edges).
    if table_leafname_orthogroups != "":

        table_orthogroups = open(table_leafname_orthogroups, "r")
        for line in table_orthogroups:
            line = line.rstrip()
            if len(line)>0:

                fields = line.split(";")
                leaf_name, list_orthogroups = str(fields[0]), str(fields[1]).split(",")

                set_orthogroups_in_leaf = set()
                for orthogroup in list_orthogroups:
                    set_orthogroups_in_leaf.add(str(orthogroup))
                    set_orthogroups_in_leaves.add(str(orthogroup))

                mapping_leafname_to_orthogroups[leaf_name] = set_orthogroups_in_leaf

        table_orthogroups.close()

    return mapping_leafname_to_orthogroups, set_orthogroups_in_leaves



def list_edges_in_leaf(leaf_name, network_file_path, mapping_edge_to_leaves, directed):
    '''
    This function lists all edges and all edge-belonging orthogroups that exist in a given leaf network.
    This is a parser of the related network file, written as an edge list.
    '''
    set_edges_in_leaf = set()
    set_orthogroups_in_leaf = set()

    network_file = open(network_file_path, "r")
    for edge in network_file:
        edge = edge.rstrip()
        if len(edge) > 0: # To avoid problems due to files ending with empty lines, for example.
            fields = edge.split(";") 
            orthogroup1, orthogroup2 = str(fields[0]), str(fields[1])

            set_orthogroups_in_leaf.add(orthogroup1)
            set_orthogroups_in_leaf.add(orthogroup2)

            # If directed edges, edge_name conserves the ordering of orthogroups found in the network file.
            # If undirected edges, edge_name sorts orthogroups by alphanumerical order (so A-B and B-A are recognized as a same entity: A;B).
            if (not directed) and (str(orthogroup2) < str(orthogroup1)):
                edge_name = ";".join([orthogroup2, orthogroup1])
            else:
                edge_name = ";".join([orthogroup1, orthogroup2])

            set_edges_in_leaf.add(edge_name)

            if edge_name not in mapping_edge_to_leaves:
                mapping_edge_to_leaves[edge_name] = set()
            mapping_edge_to_leaves[edge_name].add(leaf_name)
    network_file.close()

    return set_edges_in_leaf, set_orthogroups_in_leaf
    


def list_orthogroups_and_edges_in_leaves(table_leafname_filename, table_leafname_orthogroups, directed):
    '''
    This function lists orthogroups and edges for all input networks (leaf networks) of the dataset.
    '''

    # Initialize outputs
    mapping_leafname_to_orthogroups = dict()
    mapping_leafname_to_edges = dict()
    mapping_edge_to_leaves = dict()

    set_orthogroups_in_leaves = set()
    set_edges_in_leaves = set()

    orthogroups_computed = False

    # If table_leafname_orthogroups is provided as an input, it is used to fill mapping_leafname_to_orthogroups (which is virtually more exhaustive than considering only proteins involved in edges).
    mapping_leafname_to_orthogroups, set_orthogroups_in_leaves = list_homology_groups_in_leaves(table_leafname_orthogroups)

    # Input networks are used to fill mapping_leafname_to_edges (and also mapping_leafname_to_orthogroups, if not already done).
    mapping_leaf_name_to_network_filepath = obtain_networks_paths(table_leafname_filename)

    for leaf_name in mapping_leaf_name_to_network_filepath:

        network_file_path = mapping_leaf_name_to_network_filepath[leaf_name]

        set_edges_in_leaf, set_orthogroups_in_leaf = list_edges_in_leaf(leaf_name, network_file_path, mapping_edge_to_leaves, directed)

        # Update output dictionnaries and sets that describe the data.
        if leaf_name not in mapping_leafname_to_orthogroups:
            mapping_leafname_to_orthogroups[leaf_name] = set()
        mapping_leafname_to_orthogroups[leaf_name] = set_orthogroups_in_leaf.union(mapping_leafname_to_orthogroups[leaf_name])
        mapping_leafname_to_edges[leaf_name] = set_edges_in_leaf
        set_orthogroups_in_leaves = set_orthogroups_in_leaves.union(set_orthogroups_in_leaf)
        set_edges_in_leaves = set_edges_in_leaves.union(set_edges_in_leaf)

    # Starting to fill mapping_orthogroups_to_nodes with leaves. This mapping will be completed later on for internal nodes.
    mapping_orthogroups_to_nodes = dict()
    for orthogroup in set_orthogroups_in_leaves:
        mapping_orthogroups_to_nodes[orthogroup] = set()
        for leafname in mapping_leafname_to_orthogroups:
            if orthogroup in mapping_leafname_to_orthogroups[leafname]:
                mapping_orthogroups_to_nodes[orthogroup].add(leafname)

    return mapping_leafname_to_orthogroups, mapping_leafname_to_edges, set_orthogroups_in_leaves, set_edges_in_leaves, mapping_orthogroups_to_nodes, mapping_edge_to_leaves
