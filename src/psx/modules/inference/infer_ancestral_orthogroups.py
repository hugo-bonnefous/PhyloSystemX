# Third party imports
import dendropy as ddp



#################### Functions to infer ancestral orthogroups (type: simple) ####################



def infer_ancestral_orthogroups(tree: ddp.Tree, 
                                set_orthogroups_in_leaves: set, 
                                mapping_orthogroups_to_nodes: dict) -> tuple[dict, dict, dict]:
    '''
    This function infers orthogroups existing in internal nodes of 
    the tree, using following assumptions (Dollo parsimony):

    (1) members of an orthogroup are related by speciation through 
    vertical descent,
    (2) a lost orthogroup cannot be regained,
    (3) we try to minimize the number of loss events.

    In other words, we can conclude that a given orthogroup already 
    existed in the LCA (last common ancestor) of all leaves having it, 
    and that it has only been conserved or lost after this event.
    '''

    mapping_nodes_to_orthogroups = {}
    for treenode in tree.preorder_node_iter():
        mapping_nodes_to_orthogroups[str(treenode.label)] = set()

    # Mapping leaf_name (type: str) to leaf_node (type: treenode) in mapping_leafname_to_leafnode.
    mapping_leafname_to_leafnode = {}
    for leaf_node in tree.leaf_node_iter():
        leaf_name = str(leaf_node.label)
        mapping_leafname_to_leafnode[leaf_name] = leaf_node

    # For each orthogroup, computing internal nodes of the tree having the orthogroup.
    for orthogroup in set_orthogroups_in_leaves:

        set_leaf_names_with_orthogroup = mapping_orthogroups_to_nodes[orthogroup].copy()
        common_ancestor = str(tree.mrca(taxon_labels = list(set_leaf_names_with_orthogroup)).label) 
            # Identify the origin of the orthogroup.

        list_already_browsed_nodes = []
        list_leaf_nodes_with_orthogroup = [ mapping_leafname_to_leafnode[leaf_name] 
                                           for leaf_name in set_leaf_names_with_orthogroup ]

        for leaf_node in list_leaf_nodes_with_orthogroup:
            # From each leaf with orthogroup, browse the tree towards root; stop when reaching common_ancestor; 
            # add orthogroup to any node traversed on the way to common_ancestor (in mapping_nodes_to_orthogroups).
            recursive_orthogroup_inference(orthogroup, leaf_node, common_ancestor, list_already_browsed_nodes, 
                                           mapping_orthogroups_to_nodes, mapping_nodes_to_orthogroups)

    return mapping_orthogroups_to_nodes, mapping_nodes_to_orthogroups, mapping_leafname_to_leafnode



def recursive_orthogroup_inference(orthogroup: str, 
                                   current_node: ddp.Node, 
                                   common_ancestor: str, 
                                   list_already_browsed_nodes: list, 
                                   mapping_orthogroups_to_nodes: dict, 
                                   mapping_nodes_to_orthogroups: dict) -> None:
    '''
    Subfunction of infer_ancestral_orthogroups.
    For a given orthogroup of identified origin/LCA, browse a lineage 
    of the tree from leaf to origin/LCA and annotate each node on the 
    path as containing this orthogroup.
    '''

    node_label = str(current_node.label)
    if node_label not in list_already_browsed_nodes:

        mapping_nodes_to_orthogroups[node_label].add(orthogroup)
        mapping_orthogroups_to_nodes[orthogroup].add(node_label)
            # This direct modification of the dictionnary is the key part of the recursive function.

        list_already_browsed_nodes.append(node_label)

        if node_label != common_ancestor:
            parental_node = current_node.parent_node
            recursive_orthogroup_inference(orthogroup, 
                                           parental_node, 
                                           common_ancestor, 
                                           list_already_browsed_nodes, 
                                           mapping_orthogroups_to_nodes, 
                                           mapping_nodes_to_orthogroups)



#################### Functions to infer ancestral orthogroups (type: hierarchic) ####################



def infer_ancestral_hierarchic_homology_groups(tree: ddp.Tree, 
                                               mapping_leafnode_to_orthogroups: dict) -> dict:
    '''
    This function computes orthogroups existing in internal nodes of 
    the tree, with their precise hierarchical form. In the hierarchical 
    form, orthogroups are described as nested entities. Stricto sensu, 
    they are more 'homology nested families' than 'orthology groups'.
    
    For instance: '1.1' and '1.2' are two different subgroups belonging 
    to the main group '1', that were separated by a gene duplication event.
    Among a gene family, independent duplication processes at different 
    locations in the tree increase the value of the suffix. This means if 
    the family '3' undergoes a duplication in one branch, it will give birth 
    to '3.1' and '3.2' (for example). Then, if the same gene family undergoes 
    a duplication elsewhere in the tree, in a branch that did not 
    undertwent the other duplication, new subgroups are independent and 
    will be denoted '3.3' and '3.4'.
    Each successive process of duplication can add a new suffix, leading 
    to orthogroups names such as: 3.1.11.6 (group 3, subgroup 1, 
    subsubgroup 11, etc.)
    '''

    mapping_nodes_to_orthogroups = {}
    for node in tree.preorder_node_iter():
        mapping_nodes_to_orthogroups[str(node.label)] = set()

    ## FIRST STEP: identify the last common ancestor (treenode) of every group, whatever its hierarchical depth is
    #  (i.e. do the computation for 2, 3.7, 4.5.1, 4.5.1.12.24.7 and so on).

    mapping_group_to_leaves = {}

    # For each leaf of the phylogenetic tree: listing exhaustively all contemporary groups present 
    # + all their successive ancestral groups.
    # I.e. if the leaf contains [1.4.3, 8.1, 12.6.3.3], the list will be 
    # [1, 1.4, 1.4.3, 8, 8.1, 12, 12.6, 12.6.3, 12.6.3.3].
    # Storing results in mapping_group_to_leaves.
    for leaf, set_orthogroups in mapping_leafnode_to_orthogroups.items():
        for orthogroup in set_orthogroups:
            mapping_nodes_to_orthogroups[leaf].add(orthogroup)
            set_ancestral_groups = obtain_all_ancestral_groups_of_a_recent_group(orthogroup)
            for group in set_ancestral_groups:
                if group not in mapping_group_to_leaves:
                    mapping_group_to_leaves[group] = set()
                mapping_group_to_leaves[group].add(leaf)

    # For every group: identify the last common ancestor of all leaves containing 
    # either this group or/(and) one of its descendent groups 
    # (such descendant groups are considered to be instantiations of the older group of interest).
    for group, set_leaves in mapping_group_to_leaves.items():
        list_leaves = list(set_leaves)
        
        if len(list_leaves)>1:
            common_ancestor = str(tree.mrca(taxon_labels = list_leaves).label)
            mapping_nodes_to_orthogroups[common_ancestor] = solve_conflicts(
                group, mapping_nodes_to_orthogroups[common_ancestor])


    ## SECOND STEP: from the root, propagate every annotation of presence of a group towards the leaves. 
    # For a given group, stop propagating when either 
    # (1) the current internal node has no leaf containing a version of this group (or a version of a descendent group),
    # or (2) the current internal node possesses at least one more recent version of the group of interest, 
    # due to duplication(s) (in this second case, start propagating the most recent group instead of the previous one).

    for current_node in tree.preorder_internal_node_iter(exclude_seed_node=True):

        current_node_label = str(current_node.label)
        parent_node_label = str(current_node.parent_node.label)
        set_orthogroups_to_propagate = mapping_nodes_to_orthogroups[parent_node_label].copy()
        set_current_node_orthogroups = mapping_nodes_to_orthogroups[current_node_label]

        set_descendent_leaf_nodes = { node.taxon.label for node in current_node.leaf_nodes() }

        set_ancestral_groups_not_to_propagate = set()
        for group in set_current_node_orthogroups:
            set_ancestral_groups_not_to_propagate = set_ancestral_groups_not_to_propagate.union(
                obtain_all_ancestral_groups_of_a_recent_group(group))
        for group in set_orthogroups_to_propagate.copy():
            # Check if more recent groups of the same group-lineage are already present, due to duplication. 
            # If it is the case, do not propagate the previous group belonging to this group-lineage.
            if group in set_ancestral_groups_not_to_propagate:
                set_orthogroups_to_propagate.discard(group)
            else:
                # Check if at least one descendant leaf contains the group of interest. 
                # If not, the group is not propagated.
                set_leaves_with_group = mapping_group_to_leaves[group]
                set_descendent_leaves_with_group = set_descendent_leaf_nodes.intersection(set_leaves_with_group)
                if len(set_descendent_leaves_with_group) == 0:
                    set_orthogroups_to_propagate.discard(group)

        for group in set_orthogroups_to_propagate:
            mapping_nodes_to_orthogroups[current_node_label].add(group)

    return mapping_nodes_to_orthogroups



def obtain_all_ancestral_groups_of_a_recent_group(orthogroup: str) -> set:
    '''
    This function computes the set of all nested families containing a 
    group/subgroup of interest.
    Example: input '1.4.3' - output set('1' , '1.4' , '1.4.3')
    '''
    
    set_ancestral_groups = set()
    fields = str(orthogroup).split(".")
    new_string = str(fields.pop(0))
    set_ancestral_groups.add(new_string)
    while fields:
        new_string = new_string + "." + str(fields.pop(0))
        set_ancestral_groups.add(new_string)

    return set_ancestral_groups



def solve_conflicts(new_group: str, set_groups_already_inferred: set) -> set:
    '''
    This function avoid coexistence of two successive groups of a same 
    "group lineage" in the same tree node (example: 1.4 and 1.4.2, since 
    the existence of 1.4.2 suggests a duplication already occured for 1.4).
    '''

    add_group = True
    set_groups_corrected = set_groups_already_inferred.copy()
    for group in set_groups_already_inferred:
        new_is_ancestor_of_group = (group == new_group or group.startswith(new_group + "."))
        group_is_ancestor_of_new  = (new_group == group or new_group.startswith(group + "."))

        if new_is_ancestor_of_group or group_is_ancestor_of_new: # If groups have a hierarchical relationship.
            new_group_score = len(new_group.split("."))
            group_score = len(group.split("."))
            if new_group_score > group_score: # If the new group is younger:
                set_groups_corrected.discard(group) # We only keep this one!
                # ... since we know that it comes at least from the last_common_ancestor currently studied. 
                # Therefore, any older node is... older, and has been inferred here because of sparse data.
            elif new_group_score < group_score: # If at least one strictly younger node is already here:
                add_group=False
                break
    if add_group:
        set_groups_corrected.add(new_group)

    return set_groups_corrected
