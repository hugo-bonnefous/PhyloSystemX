# Standard library imports
from pathlib import Path

# Third party imports
import dendropy as ddp



def initialize_path_outdir_outfiles(list_subdir: list, 
                                    main_outdir: Path) -> tuple[Path, Path]:

    for subdir in list_subdir:
        subdir.mkdir(parents=True, exist_ok=True)

    path_groups_in_networks = main_outdir / "orthogroups_in_ancestral_networks.csv"
    path_nodename_filename = main_outdir / "table_node_to_inferred_network.csv"

    return path_groups_in_networks, path_nodename_filename



def write_outfile_orthogroups_in_ancestral_networks(path_groups_in_networks: Path, 
                                                    mapping_nodes_to_orthogroups: dict) -> None:

    with path_groups_in_networks.open("w") as outfile_groups:
        for node_label, set_orthogroups in mapping_nodes_to_orthogroups.items():
            list_orthogroups = list(set_orthogroups)
            list_orthogroups.sort()
            line_to_write = str(node_label) + ";" + ",".join(list_orthogroups) + "\n"
            outfile_groups.write(line_to_write)



def write_network_files_inferred_using_Dollo(path_nodename_filename: Path, 
                                             path_directory_networks: Path, 
                                             tree: ddp.Tree, 
                                             mapping_treenode_to_set_edges: dict) -> None:

    # Write network files
    with path_nodename_filename.open("w") as outfile_paths_to_networks:
        for treenode in tree.preorder_internal_node_iter(): # for all internal nodes
            node_label = str(treenode.label)

            network_path = path_directory_networks / f"inferred_network_{node_label}.csv"
            outfile_paths_to_networks.write(f"{node_label};{network_path}\n")

            with network_path.open("w") as network_file:
                network_file.write("Group1;Group2\n")

                set_edges = mapping_treenode_to_set_edges[node_label]

                list_all_edges = list(set_edges)
                list_all_edges.sort()
                for edge in list_all_edges:
                    groups = str(edge).split(";")
                    group1, group2 = str(groups[0]), str(groups[1])
                    network_file.write(f"{group1};{group2}\n")



def write_network_files_with_third_column(path_nodename_filename: Path, 
                                          path_directory_networks: Path, 
                                          tree: ddp.Tree, 
                                          mapping_inferred_state_of_edges_on_tree_nodes: dict, 
                                          network_type: str, 
                                          third_col_name: str) -> None:

    with path_nodename_filename.open("w") as outfile_paths_to_networks:
        for treenode in tree.preorder_internal_node_iter(): # for all internal nodes
            node_label = str(treenode.label)
            network_path = path_directory_networks / f"inferred_network_{node_label}.csv"

            with network_path.open("w") as network_file:

                outfile_paths_to_networks.write(f"{node_label};{network_path}\n")
                if network_type == "detailed":
                    network_file.write(f"Group1;Group2;{third_col_name}\n")
                else:
                    network_file.write("Group1;Group2\n")

                set_edges = { edge for edge in mapping_inferred_state_of_edges_on_tree_nodes[node_label] 
                             if mapping_inferred_state_of_edges_on_tree_nodes[node_label][edge] != 0 }

                list_all_edges = list(set_edges)
                list_all_edges.sort()
                for edge in list_all_edges:
                    groups = str(edge).split(";")
                    group1, group2 = str(groups[0]), str(groups[1])
                    edge_value = str(mapping_inferred_state_of_edges_on_tree_nodes[node_label][edge])
            
                    if network_type == "detailed": # then edge_value is a confidence score
                        network_file.write(f"{group1};{group2};{edge_value}\n")
                    elif network_type == "permissive": # then edge_value is a state (0.5 or 1)
                        network_file.write(f"{group1};{group2}\n")
                    else: # then network_type == "stringent", edge_value is a state (0.5 or 1) and we only conserve edges with state == 1
                        if edge_value == "1":
                            network_file.write(f"{group1};{group2}\n")



def write_networks_files_inferred_with_simple_all(path_nodename_filename: Path, 
                                                  path_directory_networks: Path, 
                                                  tree: ddp.Tree, 
                                                  mapping_inferred_state_of_edges_on_tree_nodes_SAMN: dict, 
                                                  mapping_inferred_state_of_edges_on_tree_nodes_Sankoff: dict, 
                                                  mapping_treenode_to_set_edges_Dollo: dict) -> None:

    with path_nodename_filename.open("w") as outfile_paths_to_networks:
        for treenode in tree.preorder_internal_node_iter(): # for all internal nodes
            node_label = str(treenode.label)
            network_path = path_directory_networks / f"inferred_network_{node_label}.csv"
            outfile_paths_to_networks.write(f"{node_label};{network_path}\n")

            with network_path.open("w") as network_file:

                network_file.write("Group1;Group2;SAMN_state;Sankoff_state;Dollo_state\n")

                set_edges_SAMN = { edge 
                                  for edge in mapping_inferred_state_of_edges_on_tree_nodes_SAMN[node_label] 
                                  if mapping_inferred_state_of_edges_on_tree_nodes_SAMN[node_label][edge] != 0 }
                set_edges_Sankoff = { edge 
                                     for edge in mapping_inferred_state_of_edges_on_tree_nodes_Sankoff[node_label] 
                                     if mapping_inferred_state_of_edges_on_tree_nodes_Sankoff[node_label][edge] != 0 }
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
            
                    network_file.write(f"{group1};{group2};{edge_state_SAMN};{edge_state_Sankoff};{edge_state_Dollo}\n")




def write_output_files_simple_Sankoff(outdir: Path, 
                                      tree: ddp.Tree, 
                                      mapping_inferred_state_of_edges_on_tree_nodes_Sankoff: dict, 
                                      mapping_nodes_to_orthogroups: dict, 
                                      algorithm: str) -> tuple[Path, Path]:
    
    # Build directory architecture for outfiles
    path_directory_networks = outdir / "Inferred_ancestral_networks"
    path_directory_detailed = path_directory_networks / f"Networks_inferred_with_{algorithm}_detailed_scores_(full_edge_list_+_scores)/"
    path_directory_permissive = path_directory_networks / f"Networks_inferred_using_{algorithm}_permissive_(full_edge_list)/"
    path_directory_stringent = path_directory_networks / f"Networks_inferred_using_{algorithm}_stringent_(filtered_edge_list)/"

    list_subdir = [ path_directory_networks, path_directory_detailed, path_directory_permissive, path_directory_stringent ]
    path_groups_in_networks, path_nodename_filename = initialize_path_outdir_outfiles(list_subdir, outdir)

    # Write outfile orthogroups
    write_outfile_orthogroups_in_ancestral_networks(path_groups_in_networks, mapping_nodes_to_orthogroups)

    # Write network files
    third_col_name = f"{algorithm}_state"
    write_network_files_with_third_column(path_nodename_filename, 
                                          path_directory_permissive, 
                                          tree, mapping_inferred_state_of_edges_on_tree_nodes_Sankoff, 
                                          "permissive", 
                                          third_col_name)
    write_network_files_with_third_column(path_nodename_filename, 
                                          path_directory_stringent, 
                                          tree, mapping_inferred_state_of_edges_on_tree_nodes_Sankoff, 
                                          "stringent", 
                                          third_col_name)
    write_network_files_with_third_column(path_nodename_filename, 
                                          path_directory_detailed, 
                                          tree, mapping_inferred_state_of_edges_on_tree_nodes_Sankoff, 
                                          "detailed", 
                                          third_col_name)
    # Warning: network files are written in different folders, but NOT the <path_nodename_filename> file.
    # Therefore, it will be re-written each time we call the function <write_network_files_with_third_column> and only the last one will remain.

    return path_groups_in_networks, path_nodename_filename



def write_output_files_simple_Dollo(outdir: Path, 
                                    tree: ddp.Tree, 
                                    mapping_treenode_to_set_edges_Dollo: dict, 
                                    mapping_nodes_to_orthogroups: dict) -> tuple[Path, Path]:

    # Build directory architecture for outfiles
    path_directory_networks = outdir / "Inferred_ancestral_networks"
    list_subdir = [ path_directory_networks ]
    path_groups_in_networks, path_nodename_filename = initialize_path_outdir_outfiles(list_subdir, outdir)

    # Write outfile orthogroups
    write_outfile_orthogroups_in_ancestral_networks(path_groups_in_networks, mapping_nodes_to_orthogroups)

    # Write network files
    write_network_files_inferred_using_Dollo(path_nodename_filename, 
                                             path_directory_networks, 
                                             tree, 
                                             mapping_treenode_to_set_edges_Dollo)

    return path_groups_in_networks, path_nodename_filename



def write_output_files_simple_all(outdir: Path, 
                                  tree: ddp.Tree, 
                                  mapping_inferred_state_of_edges_on_tree_nodes_SAMN: dict, 
                                  mapping_inferred_state_of_edges_on_tree_nodes_Sankoff: dict, 
                                  mapping_treenode_to_set_edges_Dollo: dict, 
                                  mapping_nodes_to_orthogroups: dict) -> tuple[Path, Path]:

    # Build directory architecture for outfiles
    path_directory_networks = outdir / "Inferred_ancestral_networks"
    list_subdir = [ path_directory_networks ]
    path_groups_in_networks, path_nodename_filename = initialize_path_outdir_outfiles(list_subdir, outdir)

                                          
    # Write outfile orthogroups
    write_outfile_orthogroups_in_ancestral_networks(path_groups_in_networks, mapping_nodes_to_orthogroups)

    # Write network files
    write_networks_files_inferred_with_simple_all(path_nodename_filename, 
                                                  path_directory_networks, 
                                                  tree, 
                                                  mapping_inferred_state_of_edges_on_tree_nodes_SAMN, 
                                                  mapping_inferred_state_of_edges_on_tree_nodes_Sankoff, 
                                                  mapping_treenode_to_set_edges_Dollo)
    
    return path_groups_in_networks, path_nodename_filename



def write_output_files_hierarchic_Dollo(outdir: Path, 
                                        tree: ddp.Tree, 
                                        mapping_inferred_score_of_edges_on_tree_nodes_Dollo: dict, 
                                        mapping_nodes_to_orthogroups: dict) -> tuple[Path, Path]:

    # Build directory architecture for outfiles
    path_directory_networks = outdir / "Inferred_ancestral_networks"

    list_subdir = [ path_directory_networks ]
    path_groups_in_networks, path_nodename_filename = initialize_path_outdir_outfiles(list_subdir, outdir)

    # Write outfile orthogroups
    write_outfile_orthogroups_in_ancestral_networks(path_groups_in_networks, mapping_nodes_to_orthogroups)

    # Write network files (using the SAMN function, because it allows to build a third column 
    # with scores in output network files)
    write_network_files_with_third_column(path_nodename_filename, 
                                          path_directory_networks, 
                                          tree, 
                                          mapping_inferred_score_of_edges_on_tree_nodes_Dollo, 
                                          "detailed", 
                                          "Edge_score")

    return path_groups_in_networks, path_nodename_filename





