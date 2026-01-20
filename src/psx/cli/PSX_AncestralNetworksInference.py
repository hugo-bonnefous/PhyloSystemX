#!/usr/bin/env python3

# Author: Hugo Bonnefous
# Name of the project: PhyloSystemX (PSX)

import argparse # To transform command line inputs into python variables.
from psx.modules.inference.core_inference import run_inference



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
    parser.add_argument("-cost_gain", type=int, default=1, help="Optional. Cost of gaining an interaction for SAMN/Sankoff computation (default to 1).")
    parser.add_argument("-cost_loss", type=int, default=1, help="Optional. Cost of losing an interaction for SAMN/Sankoff computation (default to 1).")
    parser.add_argument("-table_leafname_orthogroups", type=str, default="", help="Optional. Path to a file listing orthogroups known to exist in leaves of the tree. One leaf per line, in the following format: leaf_name;group1,group2,group3...")
    parser.add_argument("-rename_internal_treenodes", type=bool, default=True, help="Optional. Allow algorithm to rename all internal nodes of the tree? True (default) / False.")
    parser.add_argument("-verbose", type=bool, default=True, help="Optional. Activate self-description of ongoing process? True (default) / False.")

    args = parser.parse_args()

    return args



def main():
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

    # run_inference() receives all args variables
    run_inference(tree_file, table_leafname_filename, output_directory, directed, inference_method, cost_gain, cost_loss, table_leafname_orthogroups, rename_internal_treenodes, verbose)



if __name__ == '__main__':
    main()
