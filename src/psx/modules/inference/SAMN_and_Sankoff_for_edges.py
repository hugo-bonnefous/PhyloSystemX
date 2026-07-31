# Standard library imports
import math  # To use math.inf (leaf scores initialization during the SAMN)
import numpy as np  # To build a matrix

# Third party imports
import dendropy as ddp



def create_cost_matrix(cost_gain: int,
                       cost_loss: int) -> np.ndarray:
    '''
    This function creates a transition cost matrix for Sankoff and 
    SAMN algorithm.
    '''

    cost_matrix = np.zeros((2,2))
    cost_matrix[0][1] = cost_gain
    cost_matrix[1][0] = cost_loss

    # Builds a numpy array:
    #      \ TO               state0  ,  state1
    # FROM  \   state0  [[  0         , cost_gain   ]
    #           state1   [  cost_loss , 0           ]]

    return cost_matrix



def run_Sankoff_for_edges(set_edges_in_leaves: set,
                          tree: ddp.Tree,
                          cost_matrix: np.ndarray,
                          mapping_leafnode_to_edges: dict,
                          mapping_orthogroups_to_nodes: dict,
                          inference_method: str) -> dict:
    '''
    This function computes the Sankoff algorithm or the SAMN for every 
    edge of the dataset (SAMN stands for 'Sankoff Algorithm Modified 
    for Networks')
    '''

    mapping_inferred_state_of_edges_on_tree_nodes = {}

    # N = len(set_edges_in_leaves)
    for edge in set_edges_in_leaves:
        if inference_method == 'simple_SAMN':
            mapping_inferred_state_of_edges_on_tree_nodes = SAMN_algorithm(edge,
                                                                           tree,
                                                                           cost_matrix,
                                                                           mapping_leafnode_to_edges,
                                                                           mapping_inferred_state_of_edges_on_tree_nodes,
                                                                           mapping_orthogroups_to_nodes)
        elif inference_method == 'simple_Sankoff':
            mapping_inferred_state_of_edges_on_tree_nodes = Sankoff_algorithm(edge,
                                                                              tree,
                                                                              cost_matrix,
                                                                              mapping_leafnode_to_edges,
                                                                              mapping_inferred_state_of_edges_on_tree_nodes,
                                                                              mapping_orthogroups_to_nodes)
        else:
            print("Error: inference_method expected to be either 'simple_SAMN' or 'simple_Sankoff'")

    return mapping_inferred_state_of_edges_on_tree_nodes



def phase_one_for_leaves(node: ddp.Node,
                         edge: str,
                         mapping_leafnode_to_edges: dict,
                         mapping_cost_of_edge_in_node: dict,
                         mapping_inferred_state_of_edges_on_tree_nodes: dict) -> tuple[dict, dict]:
    '''
    This function sets the costs of both states of the caracter 
    "having the edge" (state 0 or state 1), for leaves (where it 
    is known).
    The state observed in a leaf (either 0 or 1) costs 0, the other 
    costs infinity.
    '''

    node_label = str(node.label)
    set_network_content = mapping_leafnode_to_edges[node_label]

    # Costs initialization depends on the presence/absence of the edge in the PPI network of interest.
    if edge in set_network_content:
        mapping_cost_of_edge_in_node[node_label][0] = math.inf
        mapping_cost_of_edge_in_node[node_label][1] = 0
        mapping_inferred_state_of_edges_on_tree_nodes[node_label][str(edge)] = 1
            # And we add the information in the result dictionary!
    else:
        mapping_cost_of_edge_in_node[node_label][0] = 0
        mapping_cost_of_edge_in_node[node_label][1] = math.inf
        mapping_inferred_state_of_edges_on_tree_nodes[node_label][str(edge)] = 0
    
    return mapping_cost_of_edge_in_node, mapping_inferred_state_of_edges_on_tree_nodes



def phase_one_for_internal_nodes(node: ddp.Node,
                                 mapping_cost_of_edge_in_node: dict,
                                 cost_matrix: np.ndarray) -> dict:
    '''
    This function computes the minimal costs of each state of the 
    edge of interest, for a given internal node of the tree. Possible 
    states are "not existing" (state 0) and "existing" (state 1).
    This computation is based on the already-computed costs of both 
    states (0 and 1) in direct children nodes, and on the transition 
    costs in cost_matrix.
    '''

    node_label = str(node.label)
    cost_local_state0, cost_local_state1 = 0,0

    for child_node in node.child_node_iter():
                    
        child_node_label = str(child_node.label)

        if mapping_cost_of_edge_in_node[child_node_label][0] != "ignore":
        # Sankoff's algorithm: the cost can only be 0 or 1, so this condition is always True
        # SAMN: if the child node possesses both orthogroups, costs are computed. Otherwise, it is ignored.

            cost_child_node_state0 = mapping_cost_of_edge_in_node[child_node_label][0]
            cost_child_node_state1 = mapping_cost_of_edge_in_node[child_node_label][1]

            # The minimal cost of a given ancestral state is the sum of the minimal costs obtained to reach 
            # each child node from this ancestral state.
            # Each one of these costs (i.e. for a given child node) is:
            # min( cost_same_state_in_child_node + cost_no_state_change , 
            # cost_other_state_in_child_node + cost_state_change ).
            # Here, cost_no_state_change=0, but it is not necessarily the case 
            # (if the function create_cost_matrix() is to be modified).
            cost_local_state0 += min(cost_child_node_state0 + cost_matrix[0][0], 
                                     cost_child_node_state1 + cost_matrix[0][1])
            cost_local_state1 += min(cost_child_node_state1 + cost_matrix[1][1], 
                                     cost_child_node_state0 + cost_matrix[1][0])

    mapping_cost_of_edge_in_node[node_label][0] = cost_local_state0
    mapping_cost_of_edge_in_node[node_label][1] = cost_local_state1

    return mapping_cost_of_edge_in_node



def phase_two_for_root(node: ddp.Node,
                       edge: str,
                       mapping_cost_of_edge_in_node: dict,
                       mapping_inferred_state_of_edges_on_tree_nodes: dict) -> dict:
    '''
    This function sets the state of the edge (0 or 1, or 0.5 if both 
    are equiparsimonious) at the root of the tree, based on previous 
    cost computations.
    '''

    node_label = str(node.label)
    cost_state_0 = mapping_cost_of_edge_in_node[node_label][0]
    cost_state_1 = mapping_cost_of_edge_in_node[node_label][1]
    if cost_state_0 < cost_state_1: # If the state 0 is the most parcimonious:
        mapping_inferred_state_of_edges_on_tree_nodes[node_label][edge] = 0 
        # The state of the edge is 0 (the edge did not exist).
    elif cost_state_0 > cost_state_1: # If the state 1 is the most parcimonious:
        mapping_inferred_state_of_edges_on_tree_nodes[node_label][edge] = 1 
        # The state of the edge is 1 (the edge existed!).
    else: # If costs are the same:
        mapping_inferred_state_of_edges_on_tree_nodes[node_label][edge] = 1/2 
        # The state is uncertain.

    return mapping_inferred_state_of_edges_on_tree_nodes



def phase_two_for_not_root(node: ddp.Node,
                           edge: str,
                           mapping_cost_of_edge_in_node: dict,
                           mapping_inferred_state_of_edges_on_tree_nodes: dict,
                           cost_matrix: np.ndarray) -> dict:
    '''
    This function sets the state of the edge (0 or 1, or 0.5 if both 
    states are equiparsimonious) for internal nodes of the tree, based 
    on previous cost computations.
    '''

    node_label = str(node.label)

    cost_state_0 = mapping_cost_of_edge_in_node[node_label][0]
    cost_state_1 = mapping_cost_of_edge_in_node[node_label][1]

    parent_node_label = str(node.parent_node.label)
    parent_state = mapping_inferred_state_of_edges_on_tree_nodes[parent_node_label][edge]

    if parent_state != 1/2:
        # Cost of the state of a given node is the minimal value for already computed cost for this node 
        # + cost of the transition from parental node.
        cost_state_0 = cost_state_0 + cost_matrix[parent_state][0]
        cost_state_1 = cost_state_1 + cost_matrix[parent_state][1]
    else:
        cost_state_0 = cost_state_0 + min(cost_matrix[0][0], cost_matrix[1][0])
        cost_state_1 = cost_state_1 + min(cost_matrix[0][1], cost_matrix[1][1])
        # Here, "min(cost_matrix[a][a], cost_matrix[a][b]) = 0" because "cost_matrix[a][a] = 0",
        # but we can imagine other scenarios where it could be useful to be able to modify this term.
                
    if cost_state_0 < cost_state_1: # If the state 0 is the most parcimonious:
        mapping_inferred_state_of_edges_on_tree_nodes[node_label][edge] = 0 
        # The state of the edge is 0 (the edge did not exist).
    elif cost_state_0 > cost_state_1: # If the state 1 is the most parcimonious:
        mapping_inferred_state_of_edges_on_tree_nodes[node_label][edge] = 1 
        # The state of the edge is 1 (the edge existed!).
    else: # If costs are the same:
        mapping_inferred_state_of_edges_on_tree_nodes[node_label][edge] = 1/2 
        # The state is uncertain.
    
    return mapping_inferred_state_of_edges_on_tree_nodes



def Sankoff_algorithm(edge: str,
                      tree: ddp.Tree,
                      cost_matrix: np.ndarray,
                      mapping_leafnode_to_edges: dict,
                      mapping_inferred_state_of_edges_on_tree_nodes: dict,
                      mapping_orthogroups_to_nodes: dict) -> dict:
    '''
    This function computes the Sankoff's algorithm for one edge of the dataset.
    For each internal node of the tree, we determine whether the edge existed or not.
    '''

    mapping_cost_of_edge_in_node = {}
    # mapping_cost_of_edge_in_node[node][edge][0] = cost of local state "0" for the edge
    # mapping_cost_of_edge_in_node[node][edge][1] = cost of local state "1" for the edge

    ##### Sankoff's algorithm: first phase, postorder (from leaves to root).
        # See ["Inferring Phylogenies", Joseph Felsenstein, ISBN 0-87893-177-5, pp.13-16]

    # For each ancestral node of the tree, we are going to compute the costs of possible states 
    # (0 or 1, respectively presence or absence of the edge), 
    # considering states of child_nodes plus costs of needed changes.
    for node in tree.postorder_node_iter():
        node_label = str(node.label)

        # Initialize result dictionary
        if node_label not in mapping_inferred_state_of_edges_on_tree_nodes:
            mapping_inferred_state_of_edges_on_tree_nodes[node_label] = {}
        # Initialize costs dictionary
        mapping_cost_of_edge_in_node[node_label] = {}

        # If the node is a leaf of the tree: initialization of costs, depending on the actual state (which is known).
        if node.is_leaf():
            mapping_cost_of_edge_in_node, mapping_inferred_state_of_edges_on_tree_nodes = phase_one_for_leaves(node, 
                                                                                                               edge, 
                                                                                                               mapping_leafnode_to_edges, 
                                                                                                               mapping_cost_of_edge_in_node, 
                                                                                                               mapping_inferred_state_of_edges_on_tree_nodes)
        else:
            mapping_cost_of_edge_in_node = phase_one_for_internal_nodes(node, mapping_cost_of_edge_in_node, cost_matrix)

    # At this point, the whole tree has been traversed (all nodes have been visited), and for each node, 
    # the costs of reaching leaves of the tree from a state "0" and from the state "1" have been computed.

    ##### Sankoff's algorithm: second phase, preorder (from root to leaves, leaves excluded).
        # See ["Inferring Phylogenies", Joseph Felsenstein, ISBN 0-87893-177-5, pp.67-69]

    for node in tree.preorder_internal_node_iter():

        if node == tree.seed_node:
            mapping_inferred_state_of_edges_on_tree_nodes = phase_two_for_root(node, 
                                                                               edge, 
                                                                               mapping_cost_of_edge_in_node, 
                                                                               mapping_inferred_state_of_edges_on_tree_nodes)
        else:
            mapping_inferred_state_of_edges_on_tree_nodes = phase_two_for_not_root(node, 
                                                                                   edge, 
                                                                                   mapping_cost_of_edge_in_node, 
                                                                                   mapping_inferred_state_of_edges_on_tree_nodes, 
                                                                                   cost_matrix)

    return mapping_inferred_state_of_edges_on_tree_nodes



def SAMN_algorithm(edge: str,
                   tree: ddp.Tree,
                   cost_matrix: np.ndarray,
                   mapping_leafnode_to_edges: dict,
                   mapping_inferred_state_of_edges_on_tree_nodes: dict,
                   mapping_orthogroups_to_nodes: dict) -> dict:
    '''
    This function computes the SAMN algorithm for one edge of the dataset.
    For each internal node of the tree, we determine whether the edge existed or not.
    '''

    mapping_cost_of_edge_in_node = {}
    # mapping_cost_of_edge_in_node[node][edge][0] = cost of local state "0" for the edge
    # mapping_cost_of_edge_in_node[node][edge][1] = cost of local state "1" for the edge

    ban_list_edges_computation = []
    # When applying SAMN to an edge, the computation should only be done on nodes which contains the two orthogroups 
    # of the edge (explanation below:).
    # If at least one orthogroup is lost, the edge is automatically lost. So the absence of an orthogroup "masks" 
    # the previous existence (or inexistence) of an edge.
    # Therefore, the existence of an ancestral edge should only be infered from children nodes having the two orthogroups.
    # This ban list is used to ignore nodes not having the two orthogroups during the inference.


    ##### Sankoff's algorithm: first phase, postorder (from leaves to root)
        # See ["Inferring Phylogenies", Joseph Felsenstein, ISBN 0-87893-177-5, pp.13-16]

    # For each ancestral node of the tree, we are going to compute the costs of possible states (0 or 1, respectively 
    # presence or absence of the edge), considering states of child_nodes plus costs of needed changes.
    for node in tree.postorder_node_iter():
        node_label = str(node.label)

        # Initialize result dictionary
        if node_label not in mapping_inferred_state_of_edges_on_tree_nodes:
            mapping_inferred_state_of_edges_on_tree_nodes[node_label] = {}
        # Initialize costs dictionary
        mapping_cost_of_edge_in_node[node_label] = {}

        orthogroups = edge.split(";")
        orthogroup1, orthogroup2 = str(orthogroups[0]), str(orthogroups[1])
        # The following conditional statement is the main distinction between the Sankoff algorithm and the SAMN:
        if ((node_label in mapping_orthogroups_to_nodes[orthogroup1]) and 
            (node_label in mapping_orthogroups_to_nodes[orthogroup2])):
        # If the current node possesses the two orthogroups involved in the edge of interest:
            
            # If the node is a leaf of the tree: initialization of costs, depending on the actual state (which is known).
            if node.is_leaf():
                mapping_cost_of_edge_in_node, mapping_inferred_state_of_edges_on_tree_nodes = phase_one_for_leaves(node, 
                                                                                                                   edge, 
                                                                                                                   mapping_leafnode_to_edges, 
                                                                                                                   mapping_cost_of_edge_in_node, 
                                                                                                                   mapping_inferred_state_of_edges_on_tree_nodes)
            else:
                mapping_cost_of_edge_in_node = phase_one_for_internal_nodes(node, 
                                                                            mapping_cost_of_edge_in_node, 
                                                                            cost_matrix)

        else:
        # If one of the proteins is missing, the SAMN algorithm should not be computed for the current node, 
        # (for the current edge of interest).
            
            mapping_inferred_state_of_edges_on_tree_nodes[node_label][str(edge)] = 0 
                # (1) The edge does not exist in this node, therefore the state is 0.
            ban_list_edges_computation.append(node_label) 
                # (2) The SAMN algorithm will not be computed for this edge (especially the second part of the algorithm 
                # for which the ban_list has been made).
            mapping_cost_of_edge_in_node[node_label][0] = "ignore"
            mapping_cost_of_edge_in_node[node_label][1] = "ignore" 
                # (3) But a value is needed to compute child node states. We use a neutral value which does 
                # not influence the computation.
            mapping_inferred_state_of_edges_on_tree_nodes[node_label][str(edge)] = 0 
                # (4) And we indicate that this node does not contains the edge in the result dictionary.

    # At this point, the whole tree has been traversed (all nodes have been visited), and for each node, 
    # the costs of reaching leaves of the tree from a state "0" and from the state "1" have been computed.

    ##### Sankoff's algorithm: second phase, preorder (from root to leaves, leaves excluded)
        # See ["Inferring Phylogenies", Joseph Felsenstein, ISBN 0-87893-177-5, pp.67-69]

    for node in tree.preorder_internal_node_iter():

        node_label = str(node.label)
        if node_label not in ban_list_edges_computation:
        # Presence/absence of edges should not be computed on nodes that lack at least one orthogroup of the edge 
        # (they have already been treated).

            if node == tree.seed_node:
                mapping_inferred_state_of_edges_on_tree_nodes = phase_two_for_root(node, 
                                                                                   edge, 
                                                                                   mapping_cost_of_edge_in_node, 
                                                                                   mapping_inferred_state_of_edges_on_tree_nodes)
            else:
                mapping_inferred_state_of_edges_on_tree_nodes = phase_two_for_not_root(node, 
                                                                                       edge, 
                                                                                       mapping_cost_of_edge_in_node, 
                                                                                       mapping_inferred_state_of_edges_on_tree_nodes, 
                                                                                       cost_matrix)

    return mapping_inferred_state_of_edges_on_tree_nodes