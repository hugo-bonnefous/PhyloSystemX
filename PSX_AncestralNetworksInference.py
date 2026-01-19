#!/usr/bin/env python3

# Author: Hugo Bonnefous
# Name of the project: PhyloSystemX (PSX)

import argparse # To transform command line inputs into python variables.
import dendropy as ddp # To manage tree structures.

import inference.inputs_manager as im
import inference.infer_ancestral_orthogroups as og
import inference.SAMN_and_Sankoff_for_edges as samn # SAMN: "Sankoff's Algorithm Modified for Networks"
import inference.Dollo_parsimony_for_edges as dollo
import inference.outputs_manager as om



def parser():
    # This function converts commandline arguments to Python variables.
    parser = argparse.ArgumentParser(description="This program is a tool inferring ancestral interaction networks, using input interaction networks and their phylogenetic tree. Please, read the documentation for more details.")
    
    # Necessary inputs (mostly data).
    parser.add_argument("-tree", type=str, help="File path to a rooted phylogenetic tree in newick format.")
    parser.add_argument("-table_leafname_filename", type=str, help="Path to a csv table linking network files (as file paths) to leaves of the phylogenetic tree (as leaf names). One network per line in the following format: leaf_name;network_file_path")
    parser.add_argument("-output_directory", type=str, help="Path to an output directory (empty) to store result files. The directory will be used if it already exists, created elseway.")

    # Optional inputs.
    parser.add_argument("-directed", type=bool, default=False, help="Optional. Are edges directed or not? True (directed) / False (not directed, default).")
    parser.add_argument("-inference_method", type=str, default="simple_Dollo", help="Optional. Describe the inference method you want to apply between 'simple_SAMN', 'simple_Sankoff', 'simple_Dollo' and 'simple_all'. Default value: simple_Dollo. Please, refer to the GitHub page and related article for further details.")
    parser.add_argument("-cost_gain", type=int, default=1, help="Optional. Cost of gaining an interaction for Sankoff's computation (default to 1).")
    parser.add_argument("-cost_loss", type=int, default=1, help="Optional. Cost of losing an interaction for Sankoff's computation (default to 1).")
    parser.add_argument("-table_leafname_orthogroups", type=str, default="", help="Optional. Path to a file listing orthogroups known to exist in leaves of the tree. One leaf per line, in the following format: leaf_name;group1,group2,group3...")
    parser.add_argument("-rename_internal_treenodes", type=bool, default=True, help="Optional. Allow algorithm to rename all internal nodes of the tree? True (default) / False.")
    parser.add_argument("-verbose", type=bool, default=True, help="Optional. Activate self-description of ongoing process? True (default) / False.")

    args = parser.parse_args()

    return args



def run():
    args = parser()

    # Unpacking args as variables
    tree_file = args.tree
    table_leafname_filename = args.table_leafname_filename
    output_directory = args.output_directory
    directed = args.directed
    inference_method = args.inference_method
    cost_gain = args.cost_gain
    cost_loss = args.cost_loss
    table_leafname_orthogroups = args.table_leafname_orthogroups
    rename_internal_treenodes = args.rename_internal_treenodes
    verbose = args.verbose

    # main() receives all args variables
    main(tree_file, table_leafname_filename, output_directory, directed, inference_method, cost_gain, cost_loss, table_leafname_orthogroups, rename_internal_treenodes, verbose)



def main(tree_file, table_leafname_filename, output_directory, directed, inference_method, cost_gain, cost_loss, table_leafname_orthogroups, rename_internal_treenodes, verbose):

    outdir = im.make_output_directory(output_directory)

    if verbose:
        print("Loading phylogenetic tree...")
    tree = ddp.Tree.get(path=tree_file, schema="newick", rooting="default-rooted")
    im.name_tree_nodes(tree.seed_node, 0, 0, rename_internal_treenodes)
    if verbose:
        tree.print_plot()
        print(tree.as_string(schema="newick"))
    tree_outfile_path = str(outdir) + "tree_with_internal_nodes.nwk"
    tree.write(path=tree_outfile_path, schema="newick")
    if verbose:
        print("     Done.\n")



    if verbose:
        print("Listing orthogroups and edges in the leaves of the phylogenetic tree...")
    mapping_leafnode_to_orthogroups, mapping_leafnode_to_edges, set_orthogroups_in_leaves, set_edges_in_leaves, mapping_orthogroups_to_nodes, mapping_edge_to_leaves = im.list_orthogroups_and_edges_in_leaves(table_leafname_filename, table_leafname_orthogroups, directed)
    if verbose:
        print("     Done.\n")



    if inference_method in [ "simple_SAMN", "simple_Sankoff", "simple_Dollo", "simple_all" ]:

        if verbose:
            print("Inferring ancestral orthogroups - Method: simple...")
        mapping_orthogroups_to_nodes, mapping_nodes_to_orthogroups, mapping_leafname_to_leafnode = og.infer_ancestral_orthogroups(tree, set_orthogroups_in_leaves, mapping_orthogroups_to_nodes)
        if verbose:
            print("     Done.\n")

        if inference_method in [ "simple_SAMN", "simple_all" ]:

            if verbose:
                print("Inferring ancestral interactions - Method: SAMN (Sankoff's Algorithm Modified for Networks)...")
            cost_matrix = samn.create_cost_matrix(cost_gain, cost_loss)
            mapping_inferred_state_of_edges_on_tree_nodes_SAMN = samn.run_Sankoff_for_edges(set_edges_in_leaves, tree, cost_matrix, mapping_leafnode_to_edges, mapping_orthogroups_to_nodes, "simple_SAMN")
            if verbose:
                print("     Done.\n")

        if inference_method in [ "simple_Sankoff", "simple_all" ]:

            if verbose:
                print("Inferring ancestral interactions - Method: Sankoff's algorithm...")
            cost_matrix = samn.create_cost_matrix(cost_gain, cost_loss)
            mapping_inferred_state_of_edges_on_tree_nodes_Sankoff = samn.run_Sankoff_for_edges(set_edges_in_leaves, tree, cost_matrix, mapping_leafnode_to_edges, mapping_orthogroups_to_nodes, "simple_Sankoff")
            if verbose:
                print("     Done.\n")
        
        if inference_method in [ "simple_Dollo", "simple_all" ]:
        
            if verbose:
                print("Inferring ancestral interactions - Method: Dollo parsimony...")
            mapping_treenode_to_set_edges_Dollo = dollo.infer_ancestral_edges_as_orthologous_objects(tree, set_edges_in_leaves, mapping_edge_to_leaves, mapping_leafname_to_leafnode)
            if verbose:
                print("     Done.\n")
        
        if verbose:
            print("Printing output files...")
        if inference_method == "simple_SAMN":
            path_groups_in_networks, path_nodename_filename = om.write_output_files_simple_Sankoff(outdir, tree, mapping_inferred_state_of_edges_on_tree_nodes_SAMN, mapping_nodes_to_orthogroups, "SAMN")
        elif inference_method == "simple_Sankoff":
            path_groups_in_networks, path_nodename_filename = om.write_output_files_simple_Sankoff(outdir, tree, mapping_inferred_state_of_edges_on_tree_nodes_Sankoff, mapping_nodes_to_orthogroups, "Sankoff")
        elif inference_method == "simple_Dollo":
            path_groups_in_networks, path_nodename_filename = om.write_output_files_simple_Dollo(outdir, tree, mapping_treenode_to_set_edges_Dollo, mapping_nodes_to_orthogroups)
        elif inference_method == "simple_all":
            path_groups_in_networks, path_nodename_filename = om.write_output_files_simple_all(outdir, tree, mapping_inferred_state_of_edges_on_tree_nodes_SAMN, mapping_inferred_state_of_edges_on_tree_nodes_Sankoff, mapping_treenode_to_set_edges_Dollo, mapping_nodes_to_orthogroups)
        else:
            print("Error: inference_method must be chosen among 'simple_SAMN', 'simple_Sankoff', 'simple_Dollo', 'simple_all'.")
        if verbose:
            print("     Done.\n")
            print("End of computation.")


    elif inference_method == "hierarchic_Dollo":

        if verbose:
            print("Inferring ancestral orthogroups - Method: hierarchic...")
        mapping_nodes_to_orthogroups = og.infer_ancestral_hierarchic_homology_groups(tree, mapping_leafnode_to_orthogroups)
        if verbose:
            print("     Done.\n")

        mapping_treenode_to_possible_edges, mapping_possible_edge_to_leaves = dollo.infer_names_possible_edges_hierarchic_Dollo(tree, set_edges_in_leaves, set_orthogroups_in_leaves, mapping_nodes_to_orthogroups)
        mapping_inferred_state_of_edges_on_tree_nodes_Dollo = dollo.inference_existing_edges_hierarchic_Dollo(tree, mapping_treenode_to_possible_edges, mapping_possible_edge_to_leaves)

        if verbose:
            print("Printing output files...")
        path_groups_in_networks, path_nodename_filename = om.write_output_files_hierarchic_Dollo(outdir, tree, mapping_inferred_state_of_edges_on_tree_nodes_Dollo, mapping_nodes_to_orthogroups)
        
        if verbose:
            print("     Done.\n")
            print("End of computation.")
    

    else:
        print("Error: inference_method must be chosen among 'simple_SAMN', 'simple_Sankoff', 'simple_Dollo', 'simple_all' and 'hierarchic_Dollo'.")

    return(path_groups_in_networks, path_nodename_filename)



if __name__ == '__main__':
    run()
