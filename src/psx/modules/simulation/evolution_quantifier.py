# Standard library imports
from math import sqrt
import multiprocessing
from pathlib import Path
import statistics as stat

# Third party imports
import networkx as nx # To manage network structures.
from tqdm import tqdm

# Local imports
import psx.modules.simulation.network_evolution as ne



def find_biggest_connected_component(network: nx.Graph) -> float:
    n_nodes = len(list(network.nodes))

    size_biggest_cc = 0
    for cc in nx.connected_components(network):
        size = len(cc)
        size_biggest_cc = max(size_biggest_cc, size)

    if n_nodes != 0:
        proportion_biggest_cc = size_biggest_cc / n_nodes
    else:
        proportion_biggest_cc = 0

    return proportion_biggest_cc



def check_turnover_of_nodes_and_edges(network: nx.Graph, 
                                      current_step: int, 
                                      ref_step: int, 
                                      mapping_step_to_set_nodes_edges: dict) -> tuple[float, float]:

    if current_step >= ref_step:

        ref_set_nodes = mapping_step_to_set_nodes_edges[ref_step]["nodes"]
        current_set_nodes = set(network.nodes)
        p_ref_nodes_in_network_nodes = len(current_set_nodes.intersection(ref_set_nodes)) / len(current_set_nodes)

        ref_set_edges = mapping_step_to_set_nodes_edges[ref_step]["edges"]
        current_set_edges = set(network.edges)
        p_ref_edges_in_network_edges = len(current_set_edges.intersection(ref_set_edges)) / len(current_set_edges)
    
    else:
        p_ref_nodes_in_network_nodes = "n/a"
        p_ref_edges_in_network_edges = "n/a"
    
    return p_ref_nodes_in_network_nodes, p_ref_edges_in_network_edges



def analyze_network(network: nx.Graph, 
                    step: int, 
                    mapping_step_to_set_nodes_edges: dict) -> str:

    n_nodes = len(list(network.nodes))
    n_edges = len(list(network.edges))

    p_nodes0_in_network_nodes, p_edges0_in_network_edges = check_turnover_of_nodes_and_edges(network,
                                                                                             step,
                                                                                             0,
                                                                                             mapping_step_to_set_nodes_edges)
    
    density = nx.density(network)
    avg_clust = nx.average_clustering(network)
    n_cc = nx.number_connected_components(network)
    assort = nx.degree_assortativity_coefficient(network)
    list_deg = [ nx.degree(network, node) for node in list(network.nodes) ]
    mean_deg = stat.mean(list_deg)
    median_deg = stat.median(list_deg)
    proportion_biggest_cc = find_biggest_connected_component(network)

    text = ";".join([ str(step), str(n_nodes), str(n_edges), str(density),
                     str(avg_clust), str(n_cc),str(proportion_biggest_cc),
                     str(assort), str(mean_deg), str(median_deg),
                     str(p_nodes0_in_network_nodes),
                     str(p_edges0_in_network_edges) ]) + "\n"

    return text



def monitor_network_evolution(list_args: list) -> None:

    network_model = list_args[0]
    network_model_parameters = list_args[1]
    evol_type = list_args[2]
    theta_nodes = list_args[3]
    mu_nodes = list_args[4]
    sigma_nodes = list_args[5]
    theta_density = list_args[6]
    mu_density = list_args[7]
    sigma_density = list_args[8]
    mu_relative_range = list_args[9]
    auto_sigma_adjustment = list_args[10]
    n_steps = list_args[11]
    k = list_args[12]
    output_file = list_args[13]

    with output_file.open("w") as outfile:
        outfile.write("Step;N_nodes;N_edges;Density;Avg_clust_coeff;N_connected_components;"
                      "Prop_main_CC;Degree_assortativity;Mean_degree;Median_degree;RP_nodes0;RP_edges0\n")
        print(f"Launching simulation {k}...")

        network = ne.initial_network_generator(network_model, network_model_parameters)
        n = 0

        if auto_sigma_adjustment:
            sigma_nodes = mu_nodes*mu_relative_range*sqrt(theta_nodes/2)
            sigma_density = mu_density*mu_relative_range*sqrt(theta_density/2)

        mapping_step_to_set_nodes_edges = {}

        for i in tqdm(range(n_steps)):

            if i==0:
                mapping_step_to_set_nodes_edges[i] = { "nodes":set(network.nodes), "edges":set(network.edges) }

            # Compute metrics and write results
            text = analyze_network(network, i, mapping_step_to_set_nodes_edges)

            outfile.write(text)
        
            # Compute an evolutionary step
            network, n = ne.network_evolution_Ornstein_Uhlenbeck_process(evol_type, network, n,
                                                                         theta_nodes, mu_nodes, sigma_nodes,
                                                                         theta_density, mu_density, sigma_density)
    
    print(f"   Simulation {k} done.")



def compute_trajectories_and_write_output_file(outdir: Path, network_model: str, network_model_parameters: list, evol_type: str,
                                               theta_nodes: float, mu_nodes: float, sigma_nodes: float,
                                               theta_density: float, mu_density: float, sigma_density: float,
                                               mu_relative_range: float, auto_sigma_adjustment: bool,
                                               n_steps: int, n_iterations: int, n_threads: int) -> None:

    # build trajectories n times (parallel computing) for a given set of parameters
    # analyze/combine trajectories > output_file

    # Build output directory
    outdir.mkdir(parents=True, exist_ok=True)
    

    summary_file_path = outdir / "summary_file_evol_networks.csv"
    with summary_file_path.open("w") as summary_file:
        summary_file.write("Step;N_nodes;N_edges;Density;Avg_clust_coeff;N_connected_components;"
                           "Prop_main_CC;Degree_assortativity;Mean_degree;Median_degree;RP_nodes0;RP_edges0\n")

        list_arguments = [ [network_model, network_model_parameters, evol_type,
                            theta_nodes, mu_nodes, sigma_nodes,
                            theta_density, mu_density, sigma_density,
                            mu_relative_range, auto_sigma_adjustment, n_steps, i,
                            outdir / f"network_evolution_{i}.csv"] for i in range(1,n_iterations+1) ]

        pool = multiprocessing.Pool(n_threads)
        pool.map(monitor_network_evolution, list_arguments)
        pool.close()

        for filepath in outdir.iterdir():
            if filepath.resolve() != summary_file_path.resolve(): # for every file but the summary file:
                with filepath.open("r") as result_file:
                    next(result_file) # skip header
                    for line in result_file:
                        summary_file.write(line)

