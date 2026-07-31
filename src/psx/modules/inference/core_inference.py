# Standard library imports
from pathlib import Path

# Third party imports
import dendropy as ddp # To manage tree structures.

# Local imports
import psx.modules.inference.inputs_manager as im
import psx.modules.inference.infer_ancestral_orthogroups as og
import psx.modules.inference.SAMN_and_Sankoff_for_edges as samn # SAMN: "Sankoff's Algorithm Modified for Networks"
import psx.modules.inference.Dollo_parsimony_for_edges as dollo
import psx.modules.inference.outputs_manager as om


def run_inference(tree_file: Path, 
                  table_leafname_filename: Path, 
                  output_directory: Path, 
                  directed: bool, 
                  inference_method: str, 
                  cost_gain: int, 
                  cost_loss: int, 
                  table_leafname_orthogroups: Path, 
                  rename_internal_treenodes: bool, 
                  verbose: bool) -> tuple[Path, Path]:

    output_directory.mkdir(parents=True, exist_ok=True)

    if verbose:
        print("Loading phylogenetic tree...")
    tree = ddp.Tree.get(path=tree_file, schema="newick", rooting="default-rooted")
    im.name_tree_nodes(tree.seed_node, 0, 0, rename_internal_treenodes)
    if verbose:
        tree.print_plot()
        print(tree.as_string(schema="newick"))
    tree_outfile_path = output_directory / "tree_with_internal_nodes.nwk"
    tree.write(path=tree_outfile_path, schema="newick")
    if verbose:
        print("     Done.\n")



    if verbose:
        print("Listing orthogroups and edges in the leaves of the phylogenetic tree...")

    results_leaves = im.list_orthogroups_and_edges_in_leaves(table_leafname_filename, 
                                                             table_leafname_orthogroups,
                                                             directed)
    mapping_leafnode_to_orthogroups = results_leaves[0]
    mapping_leafnode_to_edges = results_leaves[1]
    set_orthogroups_in_leaves = results_leaves[2]
    set_edges_in_leaves = results_leaves[3]
    mapping_orthogroups_to_nodes = results_leaves[4]
    mapping_edge_to_leaves = results_leaves[5]

    if verbose:
        print("     Done.\n")



    if inference_method in [ "simple_SAMN", "simple_Sankoff", "simple_Dollo", "simple_all" ]:

        if verbose:
            print("Inferring ancestral orthogroups - Method: simple...")

        results_ancestral_og = og.infer_ancestral_orthogroups(tree,
                                                              set_orthogroups_in_leaves,
                                                              mapping_orthogroups_to_nodes)
        mapping_orthogroups_to_nodes = results_ancestral_og[0]
        mapping_nodes_to_orthogroups = results_ancestral_og[1]
        mapping_leafname_to_leafnode = results_ancestral_og[2]

        if verbose:
            print("     Done.\n")

        if inference_method in [ "simple_SAMN", "simple_all" ]:

            if verbose:
                print("Inferring ancestral interactions - Method: SAMN (Sankoff's Algorithm Modified for Networks)...")
            cost_matrix = samn.create_cost_matrix(cost_gain, cost_loss)
            mapping_inferred_state_of_edges_on_tree_nodes_SAMN = samn.run_Sankoff_for_edges(set_edges_in_leaves, 
                                                                                            tree, 
                                                                                            cost_matrix, 
                                                                                            mapping_leafnode_to_edges, 
                                                                                            mapping_orthogroups_to_nodes, 
                                                                                            "simple_SAMN")
            if verbose:
                print("     Done.\n")

        if inference_method in [ "simple_Sankoff", "simple_all" ]:

            if verbose:
                print("Inferring ancestral interactions - Method: Sankoff's algorithm...")
            cost_matrix = samn.create_cost_matrix(cost_gain, cost_loss)
            mapping_inferred_state_of_edges_on_tree_nodes_Sankoff = samn.run_Sankoff_for_edges(set_edges_in_leaves, 
                                                                                               tree, 
                                                                                               cost_matrix, 
                                                                                               mapping_leafnode_to_edges, 
                                                                                               mapping_orthogroups_to_nodes, 
                                                                                               "simple_Sankoff")
            if verbose:
                print("     Done.\n")
        
        if inference_method in [ "simple_Dollo", "simple_all" ]:
        
            if verbose:
                print("Inferring ancestral interactions - Method: Dollo parsimony...")
            mapping_treenode_to_set_edges_Dollo = dollo.infer_ancestral_edges_as_orthologous_objects(tree, 
                                                                                                     set_edges_in_leaves, 
                                                                                                     mapping_edge_to_leaves, 
                                                                                                     mapping_leafname_to_leafnode)
            if verbose:
                print("     Done.\n")
        
        if verbose:
            print("Printing output files...")
        if inference_method == "simple_SAMN":
            path_groups_in_networks, path_nodename_filename = om.write_output_files_simple_Sankoff(output_directory, 
                                                                                                   tree, 
                                                                                                   mapping_inferred_state_of_edges_on_tree_nodes_SAMN, 
                                                                                                   mapping_nodes_to_orthogroups, 
                                                                                                   "SAMN")
        elif inference_method == "simple_Sankoff":
            path_groups_in_networks, path_nodename_filename = om.write_output_files_simple_Sankoff(output_directory, 
                                                                                                   tree, 
                                                                                                   mapping_inferred_state_of_edges_on_tree_nodes_Sankoff, 
                                                                                                   mapping_nodes_to_orthogroups, 
                                                                                                   "Sankoff")
        elif inference_method == "simple_Dollo":
            path_groups_in_networks, path_nodename_filename = om.write_output_files_simple_Dollo(output_directory, 
                                                                                                 tree, 
                                                                                                 mapping_treenode_to_set_edges_Dollo, 
                                                                                                 mapping_nodes_to_orthogroups)
        elif inference_method == "simple_all":
            path_groups_in_networks, path_nodename_filename = om.write_output_files_simple_all(output_directory, 
                                                                                               tree, 
                                                                                               mapping_inferred_state_of_edges_on_tree_nodes_SAMN, 
                                                                                               mapping_inferred_state_of_edges_on_tree_nodes_Sankoff, 
                                                                                               mapping_treenode_to_set_edges_Dollo, 
                                                                                               mapping_nodes_to_orthogroups)
        else:
            print("Error: inference_method must be chosen among 'simple_SAMN', 'simple_Sankoff', 'simple_Dollo', 'simple_all'.")
        if verbose:
            print("     Done.\n")
            print("End of computation.")


    elif inference_method == "hierarchic_Dollo":

        if verbose:
            print("Inferring ancestral orthogroups - Method: hierarchic...")
        mapping_nodes_to_orthogroups = og.infer_ancestral_hierarchic_homology_groups(tree, 
                                                                                     mapping_leafnode_to_orthogroups)
        if verbose:
            print("     Done.\n")

        mapping_treenode_to_possible_edges, mapping_possible_edge_to_leaves = dollo.infer_names_possible_edges_hierarchic_Dollo(tree, set_edges_in_leaves, set_orthogroups_in_leaves, mapping_nodes_to_orthogroups)
        mapping_inferred_state_of_edges_on_tree_nodes_Dollo = dollo.inference_existing_edges_hierarchic_Dollo(tree, mapping_treenode_to_possible_edges, mapping_possible_edge_to_leaves)

        if verbose:
            print("Printing output files...")
        path_groups_in_networks, path_nodename_filename = om.write_output_files_hierarchic_Dollo(output_directory, 
                                                                                                 tree, 
                                                                                                 mapping_inferred_state_of_edges_on_tree_nodes_Dollo, 
                                                                                                 mapping_nodes_to_orthogroups)
        
        if verbose:
            print("     Done.\n")
            print("End of computation.")
    

    else:
        print("Error: inference_method must be chosen among 'simple_SAMN', 'simple_Sankoff', 'simple_Dollo', 'simple_all' and 'hierarchic_Dollo'.")

    return path_groups_in_networks, path_nodename_filename