# Standard library imports
from pathlib import Path
import random as rd # To build branches of random length.

# Third party imports
import dendropy as ddp # To manage tree structures.




def is_a_power_of_2(value: int) -> bool:
    '''
    This function checks whether a number is a power of 2.
    '''

    if value%2 == 0 and value !=2:
        boolean = is_a_power_of_2(value/2)
    elif value == 2:
        boolean = True
    else:
        boolean = False

    return boolean



def build_tree(n_leaves: int, 
               topology: str, 
               total_length_to_normalize: float, 
               outdir: Path) -> tuple[ddp.Tree, Path]:
    '''
    This function builds a tree, based on a number of leaves and a topology, 
    either fully-balanced ("symetrical") or fully-unbalanced ("asymetrical").
    Branches are of random length (from a uniform law), and the total length 
    of all branches of the tree is decided by the user.
    '''

    # Define list_taxa = [N1, N2, N3..., Nn_leaves].
    list_taxa = []
    for i in range(1, n_leaves+1):
        list_taxa.append("N"+str(i))
    
    # Define inputs for tree construction and build an empty tree (having only a root node).
    taxon_namespace = ddp.TaxonNamespace(list_taxa)
    seed = ddp.Node(label="0_0")

    simulated_tree = ddp.Tree(seed_node=seed, taxon_namespace=taxon_namespace)
    assert simulated_tree.seed_node is seed

    total_length_branches = 0

    ## Iterative process: select a speciation_node among current leaves and 
     # add a new bifurcation (with 2 child nodes) to this speciation_node 
     # (which becomes an internal node of the tree and is not a leaf anymore).
    if topology == "symetrical":
        if is_a_power_of_2(n_leaves):
            n=0
            list_current_leaves = simulated_tree.seed_node.leaf_nodes()
            current_n_leaves = len(list_current_leaves)
            while current_n_leaves < n_leaves: # while we do not have as many leaves as wanted

                for speciation_node in list_current_leaves: # all current leaves undergo speciation.
                    
                    # Label this speciation_node, which will become an internal node of the tree. 
                    # Labels are: "topological distance from root _ index of the internal node".
                    # Root is labeled "0_0", the second internal node will be labeled "1_1" 
                    # (1 step away from root, node number 1), the next one either "1_2" (1 step 
                    # away from root, node number 2) or "2_2" (2 steps away from root, node number 2), etc.
                    speciation_node.label = str(speciation_node.level()) + "_" + str(n)
                    n+=1

                    # Branch two new nodes to the speciation_node
                    for k in range(2):
                        noise = rd.uniform(0.5,1.5)
                        total_length_branches+=noise
                        new_node = ddp.Node(edge_length=noise) # Creation of the new_node object.
                        speciation_node.add_child(new_node) # Branching new_node to speciation_node in the tree.

                list_current_leaves = simulated_tree.seed_node.leaf_nodes()
                current_n_leaves = len(list_current_leaves)
        else:
            print("Impossible to build a fully-symetrical tree: n_leaves is not a power of 2.")
            print("\n")

    elif topology == "asymetrical":
        n=0
        name_next_speciation_node = "0_0"
        for j in range(1,n_leaves): # j represents the current number of "terminal" nodes, at the 
                                    # beginning of the loop (including the root for j=1). The last 
                                    # loop starts at n_leaves-1 and reaches n_leaves terminal nodes 
                                    # at the end of the loop.
            list_current_leaves = simulated_tree.seed_node.leaf_nodes()

            # Choose a node to undergo speciation.
            speciation_node = simulated_tree.find_node_with_label(name_next_speciation_node)

            # Branch two new nodes to the speciation_node.edge
            for k in range(2):

                if k==0: # create a long branch that will not undergo speciation anymore

                    noise = rd.uniform(0.5,1.5)
                    branch_length = (n_leaves-j) * noise
                    total_length_branches+=branch_length
                    new_node = ddp.Node(edge_length=branch_length) # Creation of the new_node object.
                    speciation_node.add_child(new_node) # Branching new_node to speciation_node in the tree.

                if k==1: # select one of the two new leaves to become the next speciation node

                    noise = rd.uniform(0.5,1.5)
                    total_length_branches+=noise
                    new_node = ddp.Node(edge_length=noise) # Creation of the new_node object.
                    speciation_node.add_child(new_node) # Branching new_node to speciation_node in the tree.

                    if j < n_leaves-1:
                        n+=1
                        new_node.label = str(new_node.level()) + "_" + str(n)
                        name_next_speciation_node = new_node.label
    
    else:
        print("Unknown topology: please, choose between 'symetric' and asymetric'.")

    # Assigning taxa to leaves.
    final_list_leaves = simulated_tree.seed_node.leaf_nodes()
    for m in range(n_leaves):
        leaf = final_list_leaves[m]
        taxon = list_taxa[m]
        leaf.taxon = taxon_namespace.get_taxon(str(taxon))
    
    for node in simulated_tree.postorder_node_iter():
        if node != simulated_tree.seed_node:
            node.edge_length = float(node.edge_length) * (total_length_to_normalize / total_length_branches)

    path_tree_outfile = outdir / "Tree_EF_1" / "simulated_tree.nwk"
    with path_tree_outfile.open("w") as tree_outfile:
        tree_outfile.write(simulated_tree.as_string(schema="newick"))

    return simulated_tree, path_tree_outfile



def expand_tree(tree_file: Path, expansion_factor: float, outdir: Path) -> Path:
    '''
    This function builds a new tree from an existing one (newick format file), 
    by multiplying the length of every branch by "expansion_factor", and store 
    the resulting tree in a new file.
    The topology and relative length differences between branches are conserved 
    by this transformation.
    '''

    with tree_file.open("r") as treefile:
        tree_text = ""
        for line in treefile:
            tree_text = tree_text + line.rstrip()

        new_tree_text = ""
        is_branch_length = False

        for char in tree_text:

            if char == ":":
                is_branch_length = True
                value = ""
                new_tree_text = new_tree_text + char
            else:
                if not is_branch_length:
                    new_tree_text = new_tree_text + char
                else:
                    if char in "0123456789.":
                        value = value + char
                    else:
                        is_branch_length = False
                        new_value = expansion_factor * float(value)
                        new_tree_text = new_tree_text + str(new_value) + char

    ef = str(expansion_factor)
    output_tree_file = outdir / f"Tree_EF_{ef}" / "simulated_tree.nwk"
    with output_tree_file.open("w") as outfile:
        outfile.write(new_tree_text + "\n")

    return output_tree_file