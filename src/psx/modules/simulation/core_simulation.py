import os # To create files and directories.
from pathlib import Path
from math import sqrt # Useful numeric function.
import time as time # Useful from time to time :) (to quantify time).

import psx.modules.simulation.tree_manager as tm
import psx.modules.simulation.network_evolution as ne



def make_output_directory(outdir: Path, expansion_factors: list) -> list:

    outdir.mkdir(parents=True, exist_ok=True)

    list_EF = [1] # The expansion factor "1" corresponding to initial tree is not among the expansion_factors variable.
    if expansion_factors:
        for exp_factor in expansion_factors:
            list_EF.append(exp_factor)
    for EF in list_EF:
        EF_subdir = outdir / f"Tree_EF_{EF}"
        for folder in [ "Raw_networks", "Filtered_networks" ]:
           (EF_subdir / folder).mkdir(parents=True, exist_ok=True)
        
    return list_EF



def run_simulation(outdir: Path, evol_type: str, network_model: str, network_model_parameters: list, 
                   n_maturation_steps: int,
                   n_leaves: int, topology: str, total_length: float, expansion_factors: list,
                   theta_nodes: float, mu_nodes: float, sigma_nodes: float,
                   theta_density: float, mu_density: float, sigma_density: float,
                   mu_relative_range: float, auto_sigma_adjustment: bool,
                   p_missed_homology: float, p_edge_noise: float, edge_noise_type: str, verbose: bool) -> dict:

    if auto_sigma_adjustment:
        sigma_nodes = mu_nodes*mu_relative_range*sqrt(theta_nodes/2)
        sigma_density = mu_density*mu_relative_range*sqrt(theta_density/2)
    
    t0 = time.time()
    # Making output directory.
    list_EF = make_output_directory(outdir, expansion_factors)

    # Building a phylogenetic tree.
    if verbose:
        print("\n")
        print("Building phylogenetic tree...")
    list_treefile_path = []
    simulated_tree, path_tree_outfile = tm.build_tree(n_leaves, topology, total_length, outdir)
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
            new_path_tree_outfile = tm.expand_tree(path_tree_outfile, exp_factor, outdir)
            list_treefile_path.append(new_path_tree_outfile)
    if verbose:
        print("   Expanding trees: OK.")
        print("\n")

    # Generating an initial random ancestral network.
    if verbose:
        print("Building initial network...")
    initial_network = ne.initial_network_generator(network_model, network_model_parameters)
    initial_network = ne.initial_network_maturation(evol_type, mu_nodes, mu_density, mu_relative_range,
                                                    theta_nodes, theta_density, initial_network,
                                                    n_maturation_steps, verbose)
    if verbose:
        print("\n")

    # Simulating networks evolution along the phylogenetic trees.
    if verbose:
        print("Simulating network evolution along the phylogenetic tree...")
        print("\n")
    # For every version of the tree:
    mapping_EF_to_result_files = {}
    for EF in list_EF:
        if verbose:
            print("   Simulation for EF", EF, ":")
        subdir = outdir / f"Tree_EF_{EF}"

        mapping_EF_to_result_files[EF] = {}
        
        mapping_EF_to_result_files = ne.evolution_network_along_a_tree(subdir, initial_network,
                                                                       theta_nodes, mu_nodes, sigma_nodes,
                                                                       theta_density, mu_density, sigma_density,
                                                                       p_missed_homology, p_edge_noise, edge_noise_type,
                                                                       verbose, mapping_EF_to_result_files, EF,
                                                                       evol_type)
        if verbose:
            print("   Simulation for EF", EF, ": OK")
            print("\n")
    
    # Saving simulation parameters.
    path_command_line_reminder = outdir / "simulation_parameters.txt"
    with path_command_line_reminder.open("w") as reminder:
        reminder.write("_____Parameters used for the simulation_____\n\n"
                       "*****Seed_network*****\n"
                       "Seed network model and parameters: " +str(network_model) +" " +str(network_model_parameters) + "\n\n"
                       "*****Network evolution*****\n"
                       "theta_nodes: " + str(theta_nodes) + "\n"
                       "mu_nodes: " + str(mu_nodes) + "\n"
                       "sigma_nodes: " + str(sigma_nodes) + "\n"
                       "theta_density: " + str(theta_density) + "\n"
                       "mu_density: " + str(mu_density) + "\n"
                       "sigma_density: " + str(sigma_density) + "\n"
                       "p_missed_homology: " + str(p_missed_homology) + "\n"
                       "p_edge_noise: " + str(p_edge_noise) + "(" + str(edge_noise_type) + ")" + "\n\n"
                       "*****Tree parameters*****\n"
                       "n_leaves: " + str(n_leaves) + "\n"
                       "topology: " + str(topology) + "\n"
                       "Expansion factors: " + str(expansion_factors) + "\n")

    computational_time = time.time() - t0
    if verbose:
        print("Time: ", computational_time)
        print("End of computation.")

    return mapping_EF_to_result_files