
# Standard library imports
from math import sqrt
from pathlib import Path
import time as time

# Local imports
import psx.modules.simulation.network_evolution as ne
import psx.modules.simulation.tree_manager as tm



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
                   p_missed_homology: float, p_edge_noise: float, edge_noise_type: str,
                   with_paralogy: bool = False,
                   probability_duplication: float = 0.0,
                   paralogy_edge_retention: float = 0.0,
                   verbose: bool = True) -> dict:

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
    initial_network, mapping_prefix_to_last_suffix_used = ne.initial_network_generator(network_model,
                                                                                       network_model_parameters,
                                                                                       with_paralogy=with_paralogy)
    
    initial_network, mapping_prefix_to_last_suffix_used = ne.initial_network_maturation(
        evol_type, mu_nodes, mu_density, mu_relative_range,
        theta_nodes, theta_density, initial_network,n_maturation_steps,
        with_paralogy=with_paralogy,
        probability_duplication=probability_duplication,
        paralogy_edge_retention=paralogy_edge_retention,
        mapping_prefix_to_last_suffix_used=mapping_prefix_to_last_suffix_used,
        verbose=verbose)
    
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
        
        mapping_EF_to_result_files = ne.evolution_network_along_a_tree(
            subdir, initial_network,
            theta_nodes, mu_nodes, sigma_nodes,
            theta_density, mu_density, sigma_density,
            p_missed_homology, p_edge_noise, edge_noise_type,
            verbose, mapping_EF_to_result_files, EF, evol_type,
            with_paralogy=with_paralogy,
            probability_duplication=probability_duplication,
            paralogy_edge_retention=paralogy_edge_retention,
            mapping_prefix_to_last_suffix_used=mapping_prefix_to_last_suffix_used)
        if verbose:
            print(f"   Simulation for EF {EF}: OK")
            print("\n")
    
    # Saving simulation parameters.
    path_command_line_reminder = outdir / "simulation_parameters.txt"
    with path_command_line_reminder.open("w") as reminder:
        reminder.write("_____Parameters used for the simulation_____\n\n"
                       "*****Seed_network*****\n"
                       f"Seed network model and parameters: {network_model} {network_model_parameters}\n\n"
                       "*****Network evolution*****\n"
                       f"theta_nodes: {theta_nodes}\n"
                       f"mu_nodes: {mu_nodes}\n"
                       f"sigma_nodes: {sigma_nodes}\n"
                       f"theta_density: {theta_density}\n"
                       f"mu_density: {mu_density}\n"
                       f"sigma_density: {sigma_density}\n"
                       f"p_missed_homology: {p_missed_homology}\n"
                       f"p_edge_noise: {p_edge_noise} ({edge_noise_type})\n\n"
                       "*****Paralogy*****\n"
                        f"with_paralogy: {with_paralogy}\n"
                        f"probability_duplication: {probability_duplication}\n"
                        f"paralogy_edge_retention: {paralogy_edge_retention}\n\n"
                       "*****Tree parameters*****\n"
                       f"n_leaves: {n_leaves}\n"
                       f"topology: {topology}\n"
                       f"Expansion factors: {expansion_factors}\n")

    computational_time = time.time() - t0
    if verbose:
        print("Time: ", computational_time)
        print("End of computation.")

    return mapping_EF_to_result_files