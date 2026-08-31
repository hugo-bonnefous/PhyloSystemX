# Third party imports
import dendropy as ddp



#################### Functions to infer ancestral edges (orthogroup type: simple) ####################



def infer_ancestral_edges_as_orthologous_objects(tree: ddp.Tree, 
                                                 set_edges_in_leaves: set, 
                                                 mapping_edge_to_leaves: dict, 
                                                 mapping_leafname_to_leafnode: dict) -> dict:
    '''
    This function infers edges existing in internal nodes of the tree 
    (in short: Dollo parsimony with the same behaviour than the function 
    <infer_ancestral_orthogroups> from ANI_infer_ancestral_orthogroups, 
    but for edges).
    '''

    mapping_treenode_to_set_edges = {}
    for treenode in tree.preorder_node_iter():
        mapping_treenode_to_set_edges[str(treenode.label)] = set()

    # For each edge, computing internal nodes of the tree having the edge.
    for edge in set_edges_in_leaves:
        
        set_leaf_names_with_edge = mapping_edge_to_leaves[edge].copy()
        common_ancestor = str(tree.mrca(taxon_labels = list(set_leaf_names_with_edge)).label) 
        # Identify the origin of the edge.

        list_already_browsed_nodes = []
        list_leaf_nodes_with_edge = [ mapping_leafname_to_leafnode[leaf_name] 
                                     for leaf_name in set_leaf_names_with_edge ]

        for leaf_node in list_leaf_nodes_with_edge:
            recursive_edge_inference(edge, 
                                     tree, 
                                     leaf_node, 
                                     common_ancestor, 
                                     list_already_browsed_nodes, 
                                     mapping_edge_to_leaves, 
                                     mapping_treenode_to_set_edges)

    return mapping_treenode_to_set_edges



def recursive_edge_inference(edge: str, 
                             tree: ddp.Tree, 
                             current_node: ddp.Node, 
                             common_ancestor: str, 
                             list_already_browsed_nodes: list, 
                             mapping_edge_to_leaves: dict, 
                             mapping_treenode_to_set_edges: dict) -> None:

    node_label = str(current_node.label)
    if node_label not in list_already_browsed_nodes:

        mapping_treenode_to_set_edges[node_label].add(edge)

        list_already_browsed_nodes.append(node_label)

        if node_label != common_ancestor:
            parental_node = current_node.parent_node
            recursive_edge_inference(edge, 
                                     tree, 
                                     parental_node, 
                                     common_ancestor, 
                                     list_already_browsed_nodes, 
                                     mapping_edge_to_leaves, 
                                     mapping_treenode_to_set_edges)



#################### Functions to infer ancestral edges (orthogroup type: hierarchic) ####################



def get_local_form_of_ulterior_orthogroup(orthogroup_to_translate: str, 
                                          set_local_orthogroups: set) -> str:
    '''
    This function gets the local (ancestral) form of an ulterior (child) 
    orthogroup, in hierarchic notation.
    Example: returns group '1.4', as the local occurence of leaf-occurring 
    group '1.4.2.1' (because 1.4 exists locally in the node of interest).
    '''

    orthogroup_to_translate = str(orthogroup_to_translate)
    if orthogroup_to_translate in set_local_orthogroups:
        local_orthogroup = orthogroup_to_translate
    elif "." in orthogroup_to_translate:
        orthogroup_to_translate = truncate_group_ID(orthogroup_to_translate, ".")
        local_orthogroup = get_local_form_of_ulterior_orthogroup(orthogroup_to_translate, set_local_orthogroups)
    else:
        local_orthogroup = ""

    return local_orthogroup



def truncate_group_ID(string: str, 
                      delimiter: str) -> str:
    '''
    This function truncate the last part of a hierarchic index.
    Example: input '1.4.3' -> output '1.4'
    '''

    return string.rsplit(delimiter, 1)[0]



def get_internal_form_of_leaf_edge(leaf_edge: str, 
                                   node_label: str, 
                                   mapping_leaf_orthogroup_to_local_orthogroup: dict) -> str:
    '''
    This function gets the local (ancestral) form of an ulterior (child) 
    edge, in hierarchic notation.
    Example: input "2.6.3.1 ; 1.5.2" (leaf edge) -> output "2.6 ; 1" 
    (local edge if 2.6 and 1 exist locally in the internal node)
    '''
    
    orthogroup1, orthogroup2 = str(leaf_edge).split(";")
    local_group1 = mapping_leaf_orthogroup_to_local_orthogroup[str(node_label)][str(orthogroup1)]
    local_group2 = mapping_leaf_orthogroup_to_local_orthogroup[str(node_label)][str(orthogroup2)]
    if local_group1 != "" and local_group2 != "":
        local_edge = f"{local_group1};{local_group2}"
    else:
        local_edge = ""

    return local_edge



def find_possible_descendent_edges(edge_current_node: str, 
                                   set_child_node_orthogroups: set) -> set:

    orthogroup1, orthogroup2 = str(edge_current_node).split(";")
    # length1, length2 = len(orthogroup1), len(orthogroup2)
    set_descendent_orthogroup1 = set()
    set_descendent_orthogroup2 = set()

    for orthogroup in set_child_node_orthogroups:
        if orthogroup == orthogroup1 or orthogroup.startswith(orthogroup1 + "."):
            set_descendent_orthogroup1.add(orthogroup)
        if orthogroup == orthogroup2 or orthogroup.startswith(orthogroup2 + "."):
            set_descendent_orthogroup2.add(orthogroup)

    set_descendent_edges = set()
    for orthogroupA in set_descendent_orthogroup1:
        for orthogroupB in set_descendent_orthogroup2:
            set_descendent_edges.add(f"{orthogroupA};{orthogroupB}")

    return set_descendent_edges



def _all_hog_prefixes(og):
    """
    Return all hierarchical prefixes of an OG (including itself).

    Example:
        '5.1.2' → {'5', '5.1', '5.1.2'}

    This is used for reverse indexing: given an OG from a leaf (true edge),
    trace back all possible ancestor-level OGs that could support a
    corresponding possible_edge.
    """
    parts = og.split(".")
    result = set()
    current = parts[0]
    result.add(current)
    for p in parts[1:]:
        current = current + "." + p
        result.add(current)
    return result



def infer_names_possible_edges_hierarchic_Dollo(tree: ddp.Tree, 
                                                set_edges_in_leaves: set, 
                                                set_orthogroups_in_leaves: set, 
                                                mapping_nodes_to_orthogroups: dict,
                                                mapping_leafnode_to_edges: dict) -> tuple[dict, dict]:

    mapping_treenode_to_possible_edges = {}
    mapping_possible_edge_to_leaves = {}
    set_all_possible_edges = set()

    mapping_leaf_orthogroup_to_local_orthogroup = {} 
    # First browsing, to map leaf orthogroups to local ones (both leaves and internal nodes included, mapping used later).
    for node in tree.postorder_node_iter():

        node_label = str(node.label)
        mapping_leaf_orthogroup_to_local_orthogroup[node_label] = {}
        set_orthogroups_in_node = mapping_nodes_to_orthogroups[node_label]
        for leaf_orthogroup in set_orthogroups_in_leaves:
            local_orthogroup = get_local_form_of_ulterior_orthogroup(leaf_orthogroup, set_orthogroups_in_node)
            mapping_leaf_orthogroup_to_local_orthogroup[node_label][str(leaf_orthogroup)] = str(local_orthogroup)

    # From leaves to root: infer internal forms of known leaf edges.
    # translate each known leaf edge into its
    # local form at every node (these become the possible edges at that node).
    for node in tree.postorder_node_iter():

        node_label = str(node.label)
        set_potential_local_edges = set()

        for leaf_edge in set_edges_in_leaves:
            local_edge = get_internal_form_of_leaf_edge(leaf_edge,
                                                        node_label,
                                                        mapping_leaf_orthogroup_to_local_orthogroup)
            if local_edge != "":
                set_potential_local_edges.add(local_edge)
                set_all_possible_edges.add(local_edge)

        mapping_treenode_to_possible_edges[node_label] = set_potential_local_edges

    # Map every possible edge to leaves containing at least one edge descending from the possible edge of interest.
    for possible_edge in set_all_possible_edges:
        mapping_possible_edge_to_leaves[possible_edge] = set()


    for leaf in tree.leaf_node_iter():
        leaf_label = str(leaf.label)
        actual_leaf_edges = mapping_leafnode_to_edges[leaf_label]

        # For each true edge at this leaf, generate all ancestor-level candidate possible_edges by computing all 
        # hierarchical prefixes of each OG, then checking if the combination exists in set_all_possible_edges.
        for actual_edge in actual_leaf_edges:
            og1, og2 = actual_edge.split(";")
            # Generate all hierarchical prefixes of og1 and og2
            # e.g. "5.1.2" → {"5", "5.1", "5.1.2"}
            prefixes1 = _all_hog_prefixes(og1)
            prefixes2 = _all_hog_prefixes(og2)
            for p1 in prefixes1:
                for p2 in prefixes2:
                    candidate = p1 + ";" + p2
                    if candidate in set_all_possible_edges:
                        mapping_possible_edge_to_leaves[candidate].add(leaf_label)

    return mapping_treenode_to_possible_edges, mapping_possible_edge_to_leaves



def inference_existing_edges_hierarchic_Dollo(tree: ddp.Tree, 
                                              mapping_treenode_to_possible_edges: dict, 
                                              mapping_possible_edge_to_leaves: dict) -> dict:

    mapping_treenode_to_existing_edges = {}
    mapping_treenode_to_computed_edges = {}
    mapping_node_to_edge_confidence_scores = {}

    for possible_edge, set_leaves in mapping_possible_edge_to_leaves.items(): # For every possible edge:

        list_leaf_labels_with_edge = list(set_leaves)

        # Defensive check: skip edges with no supporting leaves.
        if len(list_leaf_labels_with_edge) == 0:
            continue

        common_ancestor_node_object = tree.mrca(taxon_labels = list_leaf_labels_with_edge)
        common_ancestor = str(common_ancestor_node_object.label)

        set_already_browsed_nodes = set()
        for leaf_node in tree.leaf_node_iter():
            if str(leaf_node.label) in list_leaf_labels_with_edge:
                mapping_treenode_to_computed_edges = recursive_edge_inference_Dollo(possible_edge,
                                                                                    tree,
                                                                                    leaf_node,
                                                                                    common_ancestor,
                                                                                    set_already_browsed_nodes,
                                                                                    mapping_treenode_to_computed_edges)
        # At this point, every node having the edge (or a descendent form) is annotated as such in mapping_node_to_computed_edges.

        mapping_node_to_edge_confidence_scores = recursive_computing_of_possible_edge_confidence_score(
            mapping_node_to_edge_confidence_scores,
            possible_edge, 
            common_ancestor_node_object, 
            list_leaf_labels_with_edge, 
            mapping_possible_edge_to_leaves)

    # At THIS point, it has been done for every possible edge!

    # THEN, cross mapping_node_to_computed_edges set with mapping_node_to_possible_edges set, 
    # and the intersection gives the existing forms of edges at this point!
    for treenode in tree.postorder_internal_node_iter():
        treenode_label = str(treenode.label)
        set_possible_edges = mapping_treenode_to_possible_edges[treenode_label]
        set_computed_edges = mapping_treenode_to_computed_edges.get(treenode_label, set())
        set_existing_edges = set_possible_edges.intersection(set_computed_edges)

        mapping_treenode_to_existing_edges[treenode_label] = {}
        for existing_edge in set_existing_edges:
            if (treenode_label in mapping_node_to_edge_confidence_scores and
                    existing_edge in mapping_node_to_edge_confidence_scores[treenode_label]):
                score = mapping_node_to_edge_confidence_scores[treenode_label][existing_edge]
            else:
                score = 0.0
            mapping_treenode_to_existing_edges[treenode_label][existing_edge] = score
    
    return mapping_treenode_to_existing_edges



def recursive_edge_inference_Dollo(edge,
                                   tree,
                                   current_node,
                                   common_ancestor,
                                   visited,
                                   mapping_treenode_to_computed_edges):

    node_label = str(current_node.label)
    if node_label not in visited:

        if node_label not in mapping_treenode_to_computed_edges:
            mapping_treenode_to_computed_edges[node_label] = set()
        mapping_treenode_to_computed_edges[node_label].add(edge)

        visited.add(node_label)

        if node_label != common_ancestor:
            parental_node = current_node.parent_node
            mapping_treenode_to_computed_edges = recursive_edge_inference_Dollo(edge, 
                                                                                tree, 
                                                                                parental_node, 
                                                                                common_ancestor, 
                                                                                visited, 
                                                                                mapping_treenode_to_computed_edges)
    
    return mapping_treenode_to_computed_edges



def recursive_computing_of_possible_edge_confidence_score(mapping_node_to_edge_confidence_scores, 
                                                          edge, current_node, 
                                                          list_leaf_labels_with_edge, 
                                                          mapping_possible_edge_to_leaves):

    if not current_node.is_leaf():

        list_descendent_leaves = [str(leaf.label) for leaf in current_node.leaf_nodes()]
        set_leaves_with_possible_edge = mapping_possible_edge_to_leaves[edge]
        set_descendent_leaves_with_possible_edge = set_leaves_with_possible_edge.intersection(
            set(list_descendent_leaves))

        if set_descendent_leaves_with_possible_edge:

            current_node_label = str(current_node.label)
            if current_node_label not in mapping_node_to_edge_confidence_scores:
                mapping_node_to_edge_confidence_scores[current_node_label] = {}

            set_descendent_leaves_with_existing_edge = set(list_leaf_labels_with_edge).intersection(
                set(list_descendent_leaves))

            # The 'confidence score' is an arbitrary estimation, trying to evaluate the credibility of an inference.
            confidence_score = len(set_descendent_leaves_with_existing_edge) / len(set(list_descendent_leaves))
            mapping_node_to_edge_confidence_scores[current_node_label][edge] = confidence_score

            for child_node in current_node.child_node_iter():
                mapping_node_to_edge_confidence_scores = recursive_computing_of_possible_edge_confidence_score(
                    mapping_node_to_edge_confidence_scores, 
                    edge, 
                    child_node, 
                    list_leaf_labels_with_edge, 
                    mapping_possible_edge_to_leaves)

    return mapping_node_to_edge_confidence_scores