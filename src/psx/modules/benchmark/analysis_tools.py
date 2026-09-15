# Standard library imports
from pathlib import Path # To manage paths in a more elegant way than with strings.
import time # Useful from time to time :) (to quantify time).

# Third party imports
import dendropy as ddp # To load trees.

# Local imports
from psx.modules.inference.core_inference import run_inference # The inference tool/methods we want to benchmark!
from psx.modules.simulation.core_simulation import run_simulation # The evolution simulator that will create the reference datasets for the benchmark!


def _hkey(label):
    """Numeric sort key for hierarchic labels. Ensures '10.2' > '5.1' correctly."""
    try:
        return tuple(int(x) for x in str(label).split('.'))
    except ValueError:
        return (float('inf'),)


 
def _sort_pair(a, b):
    """Return canonical (smaller, larger) using numeric-aware comparison."""
    return (a, b) if _hkey(a) <= _hkey(b) else (b, a)



def obtain_set_edges(path_network: Path,
                     header: bool,
                     threshold: float = 0) -> set:

    set_edges = set()
    with path_network.open("r") as network:
        if header:
            next(network)
        for line in network:
            line = str(line.rstrip())
            if len(line) > 0:
                fields = line.split(";")
                protein1, protein2 = _sort_pair(str(fields[0]), str(fields[1]))
                edge = f"{protein1};{protein2}"

                if (threshold > 0) and (len(fields) > 2):
                    score = float(fields[2])
                    if score>=threshold:
                        set_edges.add(edge)
                else:
                    set_edges.add(edge)

    return set_edges



def _classify_edge(edge: str) -> str:
    """
    Classify an edge into one of two categories:
 
      'plain'   — both endpoints have no dot (pure original nodes, e.g. '2;4')
      'paralog' — at least one endpoint contains a dot (involves a paralog node,
                  e.g. '1.1;3', '1.1;1.2', '1.1.1;2.3')
    """
    a, b = edge.split(";")
    if "." in a or "." in b:
        return "paralog"
    else:
        return "plain"
 

 
def _split_edges_by_type(edge_set: set) -> dict:
    """Partition an edge set into plain and paralog categories."""
    result = {"plain": set(), "paralog": set()}
    for edge in edge_set:
        result[_classify_edge(edge)].add(edge)
    return result



def _recall_precision(tp: set, simul: set, infer: set) -> tuple:
    """Return (recall, precision). Returns 'NA' when denominator is zero."""
    recall    = len(tp) / len(simul) if simul else "NA"
    precision = len(tp) / len(infer) if infer else "NA"
    return recall, precision



def _transform_hog_into_local_ancestor(leaf_hog: str, set_nodes_in_treenode: set) -> str | None:
    """Return the ancestor node of leaf_hog in set_nodes_in_treenode."""
    for node in set_nodes_in_treenode:
        if str(leaf_hog).startswith(str(node) + ".") or str(leaf_hog) == str(node):
            # print("Leaf HOG", leaf_hog, "is a descendant of node", node, type(node), node in set_nodes_in_treenode)
            return node
    return None



def _map_ancestral_nodes_to_leaf_nodes(leaf_name: str, leaf_hog_set: set,
                                       set_nodes_in_treenode: set,
                                       mapping_ancestornode_to_leaf_to_leafnodes: dict) -> dict:
    """Return the ancestor vertices of leaf vertices (in a given treenode)."""

    for leaf_hog in leaf_hog_set:
        ancestor = _transform_hog_into_local_ancestor(leaf_hog, set_nodes_in_treenode)
        if ancestor is not None:
            # print(ancestor, leaf_name, leaf_hog)
            mapping_ancestornode_to_leaf_to_leafnodes[ancestor][leaf_name].add(leaf_hog)
    return mapping_ancestornode_to_leaf_to_leafnodes



def _map_ancestral_nodes_to_leaf_nodes_for_all_leaves(set_nodes_in_treenode: set,
                                                      list_leaves: list,
                                                      mapping_leafname_to_content: dict,
                                                      hierarchical: bool = False) -> dict:
    """Map ancestral nodes to their leaf descendants in each leaf."""
    mapping_ancestornode_to_leaf_to_leafnodes = {}

    # Initialization of the dictionary mapping_ancestornode_to_leaf_to_leafnodes
    for ancestral_node in set_nodes_in_treenode:
        # print(ancestral_node, type(ancestral_node))
        mapping_ancestornode_to_leaf_to_leafnodes[ancestral_node] = {}
        for leaf_name in list_leaves:
                    mapping_ancestornode_to_leaf_to_leafnodes[ancestral_node][leaf_name] = set()

    for ancestral_node in set_nodes_in_treenode:
        for leaf_name in list_leaves:
            mapping_ancestornode_to_leaf_to_leafnodes[ancestral_node][leaf_name] = set()

            leaf_hog_set = mapping_leafname_to_content[leaf_name]["orthogroups"]

            if hierarchical:
                mapping_ancestornode_to_leaf_to_leafnodes = _map_ancestral_nodes_to_leaf_nodes(
                    leaf_name,
                    leaf_hog_set,
                    set_nodes_in_treenode,
                    mapping_ancestornode_to_leaf_to_leafnodes)
            else:
                if ancestral_node in leaf_hog_set:
                    mapping_ancestornode_to_leaf_to_leafnodes[ancestral_node][leaf_name].add(ancestral_node)

    return mapping_ancestornode_to_leaf_to_leafnodes



def compute_conservation_in_leaves(set_nodes_in_treenode: set,
                                   set_edges_in_treenode: set,
                                   mapping_leafname_to_content: dict,
                                   list_leaves: list,
                                   hierarchical: bool = False) -> tuple:

    mapping_ancestornode_to_leaf_to_leafnodes = _map_ancestral_nodes_to_leaf_nodes_for_all_leaves(
        set_nodes_in_treenode=set_nodes_in_treenode,
        list_leaves=list_leaves,
        mapping_leafname_to_content=mapping_leafname_to_content,
        hierarchical=hierarchical)

    # Compute average conservation between treenode and leaves.
    conservation_orthogroups, conservation_edges = 0, 0

    for ancestral_node in mapping_ancestornode_to_leaf_to_leafnodes:
        for leaf in mapping_ancestornode_to_leaf_to_leafnodes[ancestral_node]:
            if len(mapping_ancestornode_to_leaf_to_leafnodes[ancestral_node][leaf]) > 0:
                conservation_orthogroups += 1
    conservation_orthogroups = conservation_orthogroups / (len(set_nodes_in_treenode) * len(list_leaves))

    
    for edge in set_edges_in_treenode:
        node1, node2 = edge.split(";")
        for leaf in list_leaves:
            set_node1_children = mapping_ancestornode_to_leaf_to_leafnodes[node1][leaf]
            set_node2_children = mapping_ancestornode_to_leaf_to_leafnodes[node2][leaf]

            if len(set_node1_children) > 0 and len(set_node2_children) > 0:
                set_edges_leaf = mapping_leafname_to_content[leaf]["edges"]
                found = False
                for child1 in set_node1_children:
                    for child2 in set_node2_children:
                        edge_child = _sort_pair(child1, child2)
                        if edge_child in set_edges_leaf:
                            conservation_edges += 1
                            found = True
                            break
                    if found:
                        break
    conservation_edges = conservation_edges / (len(set_edges_in_treenode) * len(list_leaves))

    return conservation_orthogroups, conservation_edges


def compute_networks_similarity(treenode_label: str, 
                                path_simulated_network: Path, 
                                path_inferred_network: Path, 
                                mapping_network_to_orthogroups: dict, 
                                list_leaves: list, 
                                mapping_leafname_to_content: dict,
                                threshold: float = 0,
                                hierarchical: bool = False) -> tuple:

    set_simulated_orthogroups = mapping_network_to_orthogroups["simul"][treenode_label]
    set_inferred_orthogroups = mapping_network_to_orthogroups["infer"][treenode_label]

    # ------------------------------------------------------------------ #
    # NODE metrics                                                       #
    # ------------------------------------------------------------------ #
    true_positive_orthogroups = set_inferred_orthogroups.intersection(set_simulated_orthogroups)

    # Compute recall and precision
    if len(set_simulated_orthogroups)>0:
        recall_nodes = len(true_positive_orthogroups) / len(set_simulated_orthogroups)
    else:
        recall_nodes = 0

    if len(set_inferred_orthogroups) > 0:
        precision_nodes = len(true_positive_orthogroups) / len(set_inferred_orthogroups)
    else:
        precision_nodes = 0

    # ------------------------------------------------------------------ #
    # NODE metrics (paralog-only: nodes with a dot)                      #
    # ------------------------------------------------------------------ #
    simul_paralog_nodes = {n for n in set_simulated_orthogroups if "." in str(n)}
    simul_plain_nodes   = {n for n in set_simulated_orthogroups if "." not in str(n)}
    infer_paralog_nodes = {n for n in set_inferred_orthogroups  if "." in str(n)}
    tp_paralog_nodes    = simul_paralog_nodes & infer_paralog_nodes

    recall_nodes_paralog, precision_nodes_paralog = _recall_precision(tp_paralog_nodes,
                                                                      simul_paralog_nodes,
                                                                      infer_paralog_nodes)
 
    n_simul_nodes_total   = len(set_simulated_orthogroups)
    n_simul_nodes_plain   = len(simul_plain_nodes)
    n_simul_nodes_paralog = len(simul_paralog_nodes)
 
    # ------------------------------------------------------------------ #
    # EDGE sets                                                            #
    # ------------------------------------------------------------------ #

    set_simulated_edges = obtain_set_edges(path_simulated_network, header=False, threshold=0)
    set_inferred_edges = obtain_set_edges(path_inferred_network, header=True, threshold=threshold)

    # ------------------------------------------------------------------ #
    # EDGE metrics (overall)                                              #
    # ------------------------------------------------------------------ #

    true_positive_edges = set_inferred_edges.intersection(set_simulated_edges)

    if len(set_simulated_edges)>0:
        recall_edges = len(true_positive_edges) / len(set_simulated_edges)
    else:
        recall_edges = 0

    if len(set_inferred_edges) > 0:
        precision_edges = len(true_positive_edges) / len(set_inferred_edges)
    else:
        precision_edges = 0

    # ------------------------------------------------------------------ #
    # EDGE metrics (per category: plain / paralog)                        #
    # ------------------------------------------------------------------ #
    simul_by_type = _split_edges_by_type(set_simulated_edges)
    infer_by_type = _split_edges_by_type(set_inferred_edges)
 
    recall_edges_plain, precision_edges_plain = _recall_precision(
        simul_by_type["plain"] & infer_by_type["plain"],
        simul_by_type["plain"], infer_by_type["plain"])
 
    recall_edges_paralog, precision_edges_paralog = _recall_precision(
        simul_by_type["paralog"] & infer_by_type["paralog"],
        simul_by_type["paralog"], infer_by_type["paralog"])

    n_simul_edges_total   = len(set_simulated_edges)
    n_simul_edges_plain   = len(simul_by_type["plain"])
    n_simul_edges_paralog = len(simul_by_type["paralog"])

    # ------------------------------------------------------------------ #
    # CONSERVATION                                                         #
    # ------------------------------------------------------------------ #

    conservation_orthogroups, conservation_edges = compute_conservation_in_leaves(
        set_nodes_in_treenode=set_simulated_orthogroups,
        set_edges_in_treenode=set_simulated_edges,
        mapping_leafname_to_content=mapping_leafname_to_content,
        list_leaves=list_leaves,
        hierarchical=hierarchical)

    results_comparison_metrics = (recall_nodes, precision_nodes,
                                  recall_edges, precision_edges,
                                  conservation_orthogroups, conservation_edges,
                                  recall_nodes_paralog, precision_nodes_paralog,
                                  recall_edges_plain, precision_edges_plain,
                                  recall_edges_paralog, precision_edges_paralog,
                                  n_simul_nodes_total, n_simul_nodes_plain, n_simul_nodes_paralog,
                                  n_simul_edges_total, n_simul_edges_plain, n_simul_edges_paralog)

    return results_comparison_metrics



def analyse_results(tree: ddp.Tree, 
                    path_table_nodename_orthogroups_simul: Path, 
                    path_table_nodename_orthogroups_infer: Path, 
                    mapping_internal_nodes_to_simul_networkfile: dict, 
                    mapping_internal_nodes_to_infer_networkfile: dict, 
                    mapping_leafname_to_content: dict, 
                    mapping_treenode_to_values: dict, 
                    inference_model: str, 
                    topology: str, 
                    EF: int, 
                    n_leaves: int, 
                    evol_type: str, 
                    theta_nodes: float, 
                    p_missed_homology: float, 
                    p_edge_noise: float, 
                    edge_noise_type: str) -> str:

    # Computing mapping_network_to_orthogroups
    mapping_network_to_orthogroups = {'simul': {}, 'infer': {}}

    with path_table_nodename_orthogroups_simul.open("r") as file_simulated_orthogroups:
        for line in file_simulated_orthogroups:
            line = line.rstrip()
            if len(line) > 0: # Line format: nodelabel;group1,group2,group3
                fields = line.split(";")
                node, set_orthogroups = str(fields[0]), set(fields[1].split(","))
                mapping_network_to_orthogroups["simul"][node] = set_orthogroups

    with path_table_nodename_orthogroups_infer.open("r") as file_inferred_orthogroups:
        for line in file_inferred_orthogroups:
            line = line.rstrip()
            if len(line) > 0: # Line format: nodelabel;group1,group2,group3
                fields = line.split(";")
                node, set_orthogroups = str(fields[0]), set(fields[1].split(","))
                mapping_network_to_orthogroups["infer"][node] = set_orthogroups
    
    output_text = ""
    for treenode in tree.postorder_internal_node_iter():

        depth = mapping_treenode_to_values[treenode]["depth"]
        evol_time = mapping_treenode_to_values[treenode]["evol_time"]
        n_children_leaves = mapping_treenode_to_values[treenode]["n_leaves"]
        list_leaves = mapping_treenode_to_values[treenode]["list_leaves"]
        age = mapping_treenode_to_values[treenode]["age"]

        treenode_label = str(treenode.label)
        path_simulated_network = mapping_internal_nodes_to_simul_networkfile[treenode_label]
        path_inferred_network = mapping_internal_nodes_to_infer_networkfile[treenode_label]

        if inference_model == "S_0.5":
            results_inference = compute_networks_similarity(treenode_label, 
                                                            path_simulated_network, 
                                                            path_inferred_network, 
                                                            mapping_network_to_orthogroups, 
                                                            list_leaves, 
                                                            mapping_leafname_to_content,
                                                            threshold=0.5,
                                                            hierarchical=False)

        elif inference_model == "S_1":
            results_inference = compute_networks_similarity(treenode_label, 
                                                            path_simulated_network, 
                                                            path_inferred_network, 
                                                            mapping_network_to_orthogroups, 
                                                            list_leaves, 
                                                            mapping_leafname_to_content, 
                                                            threshold=1,
                                                            hierarchical=False)

        elif inference_model == "hD":
            results_inference = compute_networks_similarity(treenode_label, 
                                                            path_simulated_network, 
                                                            path_inferred_network, 
                                                            mapping_network_to_orthogroups, 
                                                            list_leaves, 
                                                            mapping_leafname_to_content, 
                                                            threshold=0,
                                                            hierarchical=True)
            recall_nodes_paralog = results_inference[6]
            precision_nodes_paralog = results_inference[7]
            recall_edges_plain = results_inference[8]
            precision_edges_plain = results_inference[9]
            recall_edges_paralog = results_inference[10]
            precision_edges_paralog = results_inference[11]
            n_simul_nodes_total = results_inference[12]
            n_simul_nodes_plain = results_inference[13]
            n_simul_nodes_paralog = results_inference[14]
            n_simul_edges_total = results_inference[15]
            n_simul_edges_plain = results_inference[16]
            n_simul_edges_paralog = results_inference[17]

        else:
            results_inference = compute_networks_similarity(treenode_label, 
                                                            path_simulated_network, 
                                                            path_inferred_network, 
                                                            mapping_network_to_orthogroups, 
                                                            list_leaves, 
                                                            mapping_leafname_to_content, 
                                                            threshold=0,
                                                            hierarchical=False)

        recall_nodes = results_inference[0]
        precision_nodes = results_inference[1]
        recall_edges = results_inference[2]
        precision_edges = results_inference[3]
        conservation_orthogroups = results_inference[4]
        conservation_edges = results_inference[5]
            
        output_text = output_text + ";".join([str(depth), str(evol_time), str(n_children_leaves), str(age), 
                                              str(conservation_orthogroups), str(conservation_edges), 
                                              str(recall_nodes), str(precision_nodes), 
                                              str(recall_edges), str(precision_edges), 
                                              str(inference_model), str(topology), str(EF), str(n_leaves), 
                                              str(evol_type)+"_"+str(theta_nodes), str(evol_type), str(theta_nodes), 
                                              str(p_missed_homology), str(p_edge_noise), str(edge_noise_type)])

        if inference_model == "hD":
            output_text = output_text + ";" + ";".join([str(recall_nodes_paralog),
                                                  str(precision_nodes_paralog),
                                                  str(recall_edges_plain),
                                                  str(precision_edges_plain), 
                                                  str(recall_edges_paralog),
                                                  str(precision_edges_paralog),
                                                  str(n_simul_nodes_total),
                                                  str(n_simul_nodes_plain),
                                                  str(n_simul_nodes_paralog),
                                                  str(n_simul_edges_total),
                                                  str(n_simul_edges_plain),
                                                  str(n_simul_edges_paralog)]) + "\n"
        else:
            output_text = output_text + "\n"

    return output_text



def compute_internal_node_topological_depth_and_evol_time(tree: ddp.Tree) -> dict:
    '''
    This functions builds a dictionnary listing topological parameters of internal nodes.
    '''

    mapping_treenode_to_values = {}
    for treenode in tree.preorder_internal_node_iter():
        mapping_treenode_to_values[treenode] = {}
        evol_time = treenode.distance_from_root()
        mapping_treenode_to_values[treenode]["evol_time"] = evol_time
        depth = str(treenode.label).split("_")[0]
        mapping_treenode_to_values[treenode]["depth"] = depth

        list_leaves = list(treenode.leaf_nodes())
        n_leaves = len(list_leaves)
        mapping_treenode_to_values[treenode]["n_leaves"] = n_leaves
        list_leaf_names = [ str(leaf.taxon).translate({ord(i): None for i in "'"}) for leaf in list_leaves ]
        mapping_treenode_to_values[treenode]["list_leaves"] = list_leaf_names
        age = treenode.distance_from_tip()
        mapping_treenode_to_values[treenode]["age"] = age

    return mapping_treenode_to_values



def map_treenode_to_network_file(path_table_treenode_to_filepath: Path) -> dict:

    mapping_nodename_to_networkfile = {}
    with path_table_treenode_to_filepath.open("r") as infile:
        for line in infile:
            line = line.rstrip()
            if len(line) > 0:
                fields = line.split(";")
                nodename, networkfile = str(fields[0]), Path(fields[1])
                mapping_nodename_to_networkfile[nodename] = networkfile

    return mapping_nodename_to_networkfile



def load_leaf_network_content(path_table_orthogroups_in_networks_leaves_simul: Path, 
                              path_table_nodename_filename_leaves_simul: Path) -> dict:

    mapping_leafname_to_content = {}

    with path_table_orthogroups_in_networks_leaves_simul.open("r") as file_orthogroups:
        for line in file_orthogroups:
            line = line.rstrip()
            if len(line) > 0: # Line format: nodelabel;group1,group2,group3
                fields = line.split(";")
                leafname, set_orthogroups = str(fields[0]), set(fields[1].split(","))
                mapping_leafname_to_content[leafname] = {}
                mapping_leafname_to_content[leafname]["orthogroups"] = set_orthogroups

    with path_table_nodename_filename_leaves_simul.open("r") as file_mapping:
        for line in file_mapping:
            line = line.rstrip()
            if len(line) > 0:
                fields = line.split(";")
                leafname, path_network = str(fields[0]), Path(fields[1])

                set_edges = set()
                with path_network.open("r") as network:
                    for row in network:
                        row = str(row.rstrip())
                        if len(row) > 0:
                            fields = row.split(";")
                            protein1, protein2 = _sort_pair(str(fields[0]), str(fields[1]))
                            set_edges.add(f"{protein1};{protein2}")
                mapping_leafname_to_content[leafname]["edges"] = set_edges

    return mapping_leafname_to_content



def iteration_benchmark_analysis(args: tuple) -> None:

    start_time_iteration = time.time()

    outdir_path, dir_benchmark_results, list_parameters, n = args[0], args[1], args[2], args[3]
    evol_type = list_parameters[0]
    n_leaves = list_parameters[1]
    topology = list_parameters[2]
    total_length = list_parameters[3]
    expansion_factors = list_parameters[4]
    theta_nodes = list_parameters[5]
    mu_nodes = list_parameters[6]
    sigma_nodes = list_parameters[7]
    theta_density = list_parameters[8]
    mu_density = list_parameters[9]
    sigma_density = list_parameters[10]
    mu_relative_range = list_parameters[11]
    auto_sigma_adjustment = list_parameters[12]
    p_missed_homology = list_parameters[13]
    p_edge_noise = list_parameters[14]
    edge_noise_type = list_parameters[15]
    with_paralogy = list_parameters[16]
    probability_duplication = list_parameters[17]
    paralogy_edge_retention = list_parameters[18]

    print("Iteration",n,"ongoing...")

    # Create output directory for this iteration
    iteration_outdir = outdir_path / f"Round_{n}"
    iteration_outdir.mkdir(parents=True, exist_ok=True)

    # SIMULATION

    start_time_simul = time.time()
    outdir_simul = iteration_outdir / "Simulated_networks"
    mapping_EF_to_result_files = run_simulation(outdir = outdir_simul, 
                                                evol_type=evol_type, 
                                                network_model='ER', network_model_parameters=(mu_nodes, 0, mu_density), 
                                                n_maturation_steps=1000, 
                                                n_leaves=n_leaves, topology=topology, 
                                                total_length=total_length, expansion_factors=expansion_factors, 
                                                theta_nodes=theta_nodes, mu_nodes=mu_nodes, sigma_nodes=sigma_nodes, 
                                                theta_density=theta_density, mu_density=mu_density, 
                                                sigma_density=sigma_density, mu_relative_range=mu_relative_range, 
                                                auto_sigma_adjustment=auto_sigma_adjustment, 
                                                p_missed_homology=p_missed_homology, 
                                                p_edge_noise=p_edge_noise, 
                                                edge_noise_type=edge_noise_type,
                                                with_paralogy=with_paralogy,
                                                probability_duplication=probability_duplication,
                                                paralogy_edge_retention=paralogy_edge_retention,
                                                verbose=False)


    
    total_time_simul = time.time() - start_time_simul
    print("                                         Iter.", n, "Simul:", total_time_simul)


    # INFERENCES

    if with_paralogy:

        start_time_inference = time.time()
        mapping_inference_to_results = {}

        for EF in mapping_EF_to_result_files:
            mapping_inference_to_results[EF] = {}

            path_tree_file = mapping_EF_to_result_files[EF]["simul_tree"]
            path_table_nodename_filename_leaves_simul_filtered = mapping_EF_to_result_files[EF]["leaf_networks_filtered"]
            path_table_orthogroups_in_networks_leaves_simul_filtered = mapping_EF_to_result_files[EF]["leaf_orthogroups_filtered"]

            outdir_inference = iteration_outdir / f"Inferred_networks_EF{EF}_hD"
            time_hD = time.time()
            output_inference = run_inference(tree_file = path_tree_file,
                                            table_leafname_filename = path_table_nodename_filename_leaves_simul_filtered,
                                            output_directory = outdir_inference,
                                            directed = False,
                                            inference_method = "hierarchical_Dollo",
                                            cost_gain=1,
                                            cost_loss=1,
                                            table_leafname_orthogroups = path_table_orthogroups_in_networks_leaves_simul_filtered,
                                            rename_internal_treenodes=False,
                                            verbose=False)
            
            path_table_orthogroups_in_networks_infer = output_inference[0]
            path_table_nodename_filename_all_nodes_infer = output_inference[1]

            mapping_inference_to_results[EF]["hD"] = [path_table_orthogroups_in_networks_infer, 
                                                    path_table_nodename_filename_all_nodes_infer]
            time_hD = time.time() - time_hD
            print("                                                                                Iter.",n, "- EF", EF, "- Time hD:", time_hD)

        total_time_inference = time.time() - start_time_inference

    else:

        start_time_inference = time.time()
        mapping_inference_to_results = {}

        for EF in mapping_EF_to_result_files:
            mapping_inference_to_results[EF] = {}

            path_tree_file = mapping_EF_to_result_files[EF]["simul_tree"]
            path_table_nodename_filename_leaves_simul_filtered = mapping_EF_to_result_files[EF]["leaf_networks_filtered"]
            path_table_orthogroups_in_networks_leaves_simul_filtered = mapping_EF_to_result_files[EF]["leaf_orthogroups_filtered"]

            outdir_inference = iteration_outdir / f"Inferred_networks_EF{EF}_S"
            time_S = time.time()
            output_inference = run_inference(tree_file = path_tree_file,
                                            table_leafname_filename = path_table_nodename_filename_leaves_simul_filtered,
                                            output_directory = outdir_inference,
                                            directed = False,
                                            inference_method = "simple_SAMN",
                                            cost_gain=1,
                                            cost_loss=1,
                                            table_leafname_orthogroups = path_table_orthogroups_in_networks_leaves_simul_filtered,
                                            rename_internal_treenodes=False,
                                            verbose=False)
            
            path_table_orthogroups_in_networks_infer = output_inference[0]
            path_table_nodename_filename_all_nodes_infer = output_inference[1]

            mapping_inference_to_results[EF]["S_0.5"] = [path_table_orthogroups_in_networks_infer, 
                                                        path_table_nodename_filename_all_nodes_infer]
            mapping_inference_to_results[EF]["S_1"] = [path_table_orthogroups_in_networks_infer, 
                                                    path_table_nodename_filename_all_nodes_infer]
            time_S = time.time() - time_S
            print("                                                                                Iter.",n, "- EF", EF, "- Time SAMN:", time_S)

            outdir_inference = iteration_outdir / f"Inferred_networks_EF{EF}_D"
            time_D = time.time()
            output_inference = run_inference(tree_file = path_tree_file, 
                                            table_leafname_filename = path_table_nodename_filename_leaves_simul_filtered, 
                                            output_directory = outdir_inference, 
                                            directed = False, 
                                            inference_method = "simple_Dollo", 
                                            cost_gain=1, 
                                            cost_loss=1, 
                                            table_leafname_orthogroups = path_table_orthogroups_in_networks_leaves_simul_filtered, 
                                            rename_internal_treenodes=False, 
                                            verbose=False)
            path_table_orthogroups_in_networks_infer = output_inference[0]
            path_table_nodename_filename_all_nodes_infer = output_inference[1]

            mapping_inference_to_results[EF]["D"] = [path_table_orthogroups_in_networks_infer, 
                                                    path_table_nodename_filename_all_nodes_infer]
            time_D = time.time() - time_D
            print("                                                                                Iter.",n, "- EF", EF, "- Time Dollo:", time_D)

        total_time_inference = time.time() - start_time_inference
    


    # ANALYSIS

    start_time_analysis = time.time()

    outfile_path = dir_benchmark_results / f"results_analysis_round_{n}.csv"
    with outfile_path.open("w") as outfile:

        for EF in mapping_EF_to_result_files:

            # Get simulated data for internal nodes
            path_table_orthogroups_in_networks_internal_nodes_simul = mapping_EF_to_result_files[EF]["internal_orthogroups"]
            path_table_nodename_filename_internal_nodes_simul = mapping_EF_to_result_files[EF]["internal_networks"]
            mapping_internal_nodes_to_simul_networkfile = map_treenode_to_network_file(path_table_nodename_filename_internal_nodes_simul)

            # Get simulated data for leaves
            path_table_orthogroups_in_networks_leaves_simul = mapping_EF_to_result_files[EF]["leaf_orthogroups"]
            path_table_nodename_filename_leaves_simul = mapping_EF_to_result_files[EF]["leaf_networks"]
            mapping_leafname_to_content = load_leaf_network_content(path_table_orthogroups_in_networks_leaves_simul, 
                                                                    path_table_nodename_filename_leaves_simul)

            # Get simulated tree
            path_tree_file = mapping_EF_to_result_files[EF]["simul_tree"]
            tree = ddp.Tree.get(path=path_tree_file, schema="newick", rooting="default-rooted")

            # Compute topological information on treenodes distance, age...
            mapping_treenode_to_values = compute_internal_node_topological_depth_and_evol_time(tree)
            
            for inference_model in mapping_inference_to_results[EF]:

                # Get inferred data
                path_table_orthogroups_in_networks_infer = mapping_inference_to_results[EF][inference_model][0]
                path_table_nodename_filename_all_nodes_infer = mapping_inference_to_results[EF][inference_model][1]
                mapping_internal_nodes_to_infer_networkfile = map_treenode_to_network_file(path_table_nodename_filename_all_nodes_infer)

                # Write results
                output_text = analyse_results(tree, path_table_orthogroups_in_networks_internal_nodes_simul, 
                                              path_table_orthogroups_in_networks_infer, 
                                              mapping_internal_nodes_to_simul_networkfile, 
                                              mapping_internal_nodes_to_infer_networkfile, 
                                              mapping_leafname_to_content, 
                                              mapping_treenode_to_values, 
                                              inference_model, 
                                              topology, EF, n_leaves, evol_type, 
                                              theta_nodes, p_missed_homology, p_edge_noise, edge_noise_type)
                outfile.write(output_text)

    total_time_analysis = time.time() - start_time_analysis
    total_time_iteration = time.time() - start_time_iteration

    print("   Iteration", n, "| Total time:", total_time_iteration, "|",
           round(100*total_time_simul/total_time_iteration, 2),"% Simulation,",
           round(100*total_time_inference/total_time_iteration, 2), "% Inference,",
           round(100*total_time_analysis/total_time_iteration, 2), "% Analysis")

