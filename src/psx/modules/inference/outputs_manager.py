import os
# Precision about module importation: the 'tree' argument is a dendropy object, but dendropy is not explicitely called in this file, so not imported here.



def initialize_path_outdir_outfiles(list_subdir, main_outdir):

    for subdir in list_subdir:
        # path_directory_networks = str(outdir) + "Inferred_ancestral_networks/"
        if not os.path.exists(subdir):
            os.makedirs(subdir)

    path_groups_in_networks = str(main_outdir) + "orthogroups_in_ancestral_networks.csv"
    path_nodename_filename = str(main_outdir) + "table_node_to_inferred_network.csv"

    return path_groups_in_networks, path_nodename_filename



def write_outfile_orthogroups_in_ancestral_networks(path_groups_in_networks, mapping_nodes_to_orthogroups):

    outfile_groups = open(path_groups_in_networks, "w")
    for node_label in mapping_nodes_to_orthogroups:
        line_to_write = str(node_label) + ";"
        list_orthogroups = list(mapping_nodes_to_orthogroups[node_label])
        list_orthogroups.sort()
        line_to_write = line_to_write + ",".join(list_orthogroups) + "\n"
        outfile_groups.write(line_to_write)
    outfile_groups.close()



def write_network_files_inferred_using_Dollo(path_nodename_filename, path_directory_networks, tree, mapping_treenode_to_set_edges):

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



def write_network_files_with_third_column(path_nodename_filename, path_directory_networks, tree, mapping_inferred_state_of_edges_on_tree_nodes, network_type, third_col_name):

    outfile_paths_to_networks = open(path_nodename_filename, "w")
    for treenode in tree.preorder_internal_node_iter(): # for all internal nodes
        node_label = str(treenode.label)
        network_path = str(path_directory_networks) + "inferred_network_" + str(node_label) + ".csv"
        network_file = open(network_path, "w")

        outfile_paths_to_networks.write(str(node_label) + ";" + str(network_path) + "\n")
        if network_type == "detailed":
            network_file.write("Group1;Group2;" + str(third_col_name) + "\n")
        else:
            network_file.write("Group1;Group2\n")

        set_edges = set( [ edge for edge in mapping_inferred_state_of_edges_on_tree_nodes[node_label] if mapping_inferred_state_of_edges_on_tree_nodes[node_label][edge] != 0 ] )

        list_all_edges = list(set_edges)
        list_all_edges.sort()
        for edge in list_all_edges:
            groups = str(edge).split(";")
            group1, group2 = str(groups[0]), str(groups[1])
            edge_state = str(mapping_inferred_state_of_edges_on_tree_nodes[node_label][edge])
            
            if network_type == "detailed":
                network_file.write(";".join([group1, group2, edge_state]) + "\n")
            elif network_type == "permissive":
                network_file.write(";".join([group1, group2]) + "\n")
            else:
                if edge_state == "1":
                    network_file.write(";".join([group1, group2]) + "\n")
            
        network_file.close()
    outfile_paths_to_networks.close()



def write_networks_files_inferred_with_simple_all(path_nodename_filename, path_directory_networks, tree, mapping_inferred_state_of_edges_on_tree_nodes_SAMN, mapping_inferred_state_of_edges_on_tree_nodes_Sankoff, mapping_treenode_to_set_edges_Dollo):

    outfile_paths_to_networks = open(path_nodename_filename, "w")
    for treenode in tree.preorder_internal_node_iter(): # for all internal nodes
        node_label = str(treenode.label)

        network_path = str(path_directory_networks) + "inferred_network_" + str(node_label) + ".csv"
        outfile_paths_to_networks.write(str(node_label) + ";" + str(network_path) + "\n")

        network_file = open(network_path, "w")
        network_file.write("Group1;Group2;SAMN_state;Sankoff_state;Dollo_state\n")

        set_edges_SAMN = set( [ edge for edge in mapping_inferred_state_of_edges_on_tree_nodes_SAMN[node_label] if mapping_inferred_state_of_edges_on_tree_nodes_SAMN[node_label][edge] != 0 ] )
        set_edges_Sankoff = set( [ edge for edge in mapping_inferred_state_of_edges_on_tree_nodes_Sankoff[node_label] if mapping_inferred_state_of_edges_on_tree_nodes_Sankoff[node_label][edge] != 0 ] )
        set_edges_Dollo = mapping_treenode_to_set_edges_Dollo[node_label]
        set_all_edges = set_edges_SAMN.union(set_edges_Sankoff.union(set_edges_Dollo))

        list_all_edges = list(set_all_edges)
        list_all_edges.sort()
        for edge in list_all_edges:
            groups = str(edge).split(";")
            group1, group2 = str(groups[0]), str(groups[1])

            if edge in set_edges_SAMN:
                edge_state_SAMN = str(mapping_inferred_state_of_edges_on_tree_nodes_SAMN[node_label][edge])
            else:
                edge_state_SAMN = "0"
            
            if edge in set_edges_Sankoff:
                edge_state_Sankoff = str(mapping_inferred_state_of_edges_on_tree_nodes_Sankoff[node_label][edge])
            else:
                edge_state_Sankoff = "0"
            
            if edge in set_edges_Dollo:
                edge_state_Dollo = "1"
            else:
                edge_state_Dollo = "0"
            
            network_file.write(";".join([group1, group2, edge_state_SAMN, edge_state_Sankoff, edge_state_Dollo]) + "\n")

        network_file.close()
    outfile_paths_to_networks.close()



def write_output_files_simple_Sankoff(outdir, tree, mapping_inferred_state_of_edges_on_tree_nodes_Sankoff, mapping_nodes_to_orthogroups, algorithm):
    
    # Build directory architecture for outfiles
    path_directory_networks = str(outdir) + "Inferred_ancestral_networks/"
    path_directory_detailed = path_directory_networks + "Networks_inferred_with_" + str(algorithm) + "_detailed_scores_(full_edge_list_+_scores)/"
    path_directory_permissive = path_directory_networks + "Networks_inferred_using_" + str(algorithm) + "_permissive_(full_edge_list)/"
    path_directory_stringent = path_directory_networks + "Networks_inferred_using_" + str(algorithm) + "_stringent_(filtered_edge_list)/"

    list_subdir = [ path_directory_networks, path_directory_detailed, path_directory_permissive, path_directory_stringent ]
    path_groups_in_networks, path_nodename_filename = initialize_path_outdir_outfiles(list_subdir, outdir)

    # Write outfile orthogroups
    write_outfile_orthogroups_in_ancestral_networks(path_groups_in_networks, mapping_nodes_to_orthogroups)

    # Write network files
    third_col_name = str(algorithm) + "_state"
    write_network_files_with_third_column(path_nodename_filename, path_directory_permissive, tree, mapping_inferred_state_of_edges_on_tree_nodes_Sankoff, "permissive", third_col_name)
    write_network_files_with_third_column(path_nodename_filename, path_directory_stringent, tree, mapping_inferred_state_of_edges_on_tree_nodes_Sankoff, "stringent", third_col_name)
    write_network_files_with_third_column(path_nodename_filename, path_directory_detailed, tree, mapping_inferred_state_of_edges_on_tree_nodes_Sankoff, "detailed", third_col_name)
    # Warning: network files are written in different folders, but NOT the <path_nodename_filename> file.
    # Therefore, it will be re-written each time we call the function <write_network_files_with_third_column> and only the last one will remain.

    return path_groups_in_networks, path_nodename_filename



def write_output_files_simple_Dollo(outdir, tree, mapping_treenode_to_set_edges_Dollo, mapping_nodes_to_orthogroups):

    # Build directory architecture for outfiles
    path_directory_networks = str(outdir) + "Inferred_ancestral_networks/"
    list_subdir = [ path_directory_networks ]
    path_groups_in_networks, path_nodename_filename = initialize_path_outdir_outfiles(list_subdir, outdir)

    # Write outfile orthogroups
    write_outfile_orthogroups_in_ancestral_networks(path_groups_in_networks, mapping_nodes_to_orthogroups)

    # Write network files
    write_network_files_inferred_using_Dollo(path_nodename_filename, path_directory_networks, tree, mapping_treenode_to_set_edges_Dollo)

    return path_groups_in_networks, path_nodename_filename



def write_output_files_simple_all(outdir, tree, mapping_inferred_state_of_edges_on_tree_nodes_SAMN, mapping_inferred_state_of_edges_on_tree_nodes_Sankoff, mapping_treenode_to_set_edges_Dollo, mapping_nodes_to_orthogroups):

    # Build directory architecture for outfiles
    path_directory_networks = str(outdir) + "Inferred_ancestral_networks/"
    list_subdir = [ path_directory_networks ]
    path_groups_in_networks, path_nodename_filename = initialize_path_outdir_outfiles(list_subdir, outdir)

    # Write outfile orthogroups
    write_outfile_orthogroups_in_ancestral_networks(path_groups_in_networks, mapping_nodes_to_orthogroups)

    # Write network files
    write_networks_files_inferred_with_simple_all(path_nodename_filename, path_directory_networks, tree, mapping_inferred_state_of_edges_on_tree_nodes_SAMN, mapping_inferred_state_of_edges_on_tree_nodes_Sankoff, mapping_treenode_to_set_edges_Dollo)
    
    return path_groups_in_networks, path_nodename_filename



def write_output_files_hierarchic_Dollo(outdir, tree, mapping_inferred_state_of_edges_on_tree_nodes_Dollo, mapping_nodes_to_orthogroups):

    # Build directory architecture for outfiles
    path_directory_networks = str(outdir) + "Inferred_ancestral_networks/"

    list_subdir = [ path_directory_networks ]
    path_groups_in_networks, path_nodename_filename = initialize_path_outdir_outfiles(list_subdir, outdir)

    # Write outfile orthogroups
    write_outfile_orthogroups_in_ancestral_networks(path_groups_in_networks, mapping_nodes_to_orthogroups)

    # Write network files (using the SAMN function, because it allows to build a third columns with scores in output network files)
    write_network_files_with_third_column(path_nodename_filename, path_directory_networks, tree, mapping_inferred_state_of_edges_on_tree_nodes_Dollo, "detailed", "Edge_score")

    return path_groups_in_networks, path_nodename_filename





