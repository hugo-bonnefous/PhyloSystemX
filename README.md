# PhyloSystemX

## What is PhyloSystemX?

### Related publications
PhyloSystemX is a tool to infer ancestral interaction networks from extant interaction networks. It is based on the idea of "phylosystemics" as introduced in [Watson et al., 2020](https://doi.org/10.1016/j.tim.2019.10.011).

If you want to learn more about PhyloSystemX performances, or if you want to use and cite this tool, please refer to [Bonnefous et al., 202X]() (yet unpublished).

### PhyloSystemX in short
**Input:** a phylogenetic tree where each **species** (leaf of the tree) is associated to an **interaction network**.

**Output:** an inferred ancestral **interaction network** for **every internal node** of the input phylogenetic tree.

**How it works:** PhyloSystemX uses **(1) the interaction networks** of species and **(2) the structure of the phylogenetic tree** to infer when interactions appeared and disapeared during the evolution of networks, using **parsimony algorithms** (see below "Inference algorithms").

To compare interactions (more generally: edges) between networks that have different genes (more generally: vertices), we need to map genes across species. To do so, PhyloSystemX uses orthogroups: if two different genes in two different species belong to the same orthogroup, they are described under the same name in their corresponding networks (i.e. the name of the orthogroup).
>[!NOTE]
>PhyloSystemX uses interaction networks of **orthogroups** as inputs. This let users both the whole responsiblity of orthogroups they use and a complete freedom on how they define them. This also means users have to translate their interaction networks into orthogroups interaction networks before using PhyloSystemX.

## What are the detailled inputs and outputs of PhyloSystemX?

### Necessary inputs
- A **phylogenetic tree** of species of the dataset.
  - Name of the argument: `-tree`
  - Format of the tree file: newick
- A file **mapping species/leaf names to networks files**.
  - Name of the argument: `-table_leafname_filename`
  - Format of the file: one line per species (`species_name;path_to_network_file\n`), where species_name is the name of a leaf (as written in the phylogenetic tree) and path_to_network_file is the path to the file containing the corresponding interaction network.
  - Format of each interaction network: the file is an edge list with one line per edge/interaction (`orthogroup_1;orthogroup_2\n`).
- An **output directory** (to be created if it does not exist)
  - Name of the argument: `-output_directory`

### Optional inputs

### Outputs
- An **output directory** with:
  - A file **"tree_with_internal_nodes.nwk"**. This file contains a copy of the input newick tree, where internal nodes have been (re)named (if the optional input "-rename_internal_treenodes" is true, the default option). This is done to give an ID to every internal node of the tree.
  - A file **orthogroups_in_ancestral_networks.csv**. This file contains the list of all orthogroups inferred from input data, for every internal node of the tree (one treenode per line: `treenode;orthogroup_1,orthogroup2,...\n`).
  - A directory **Inferred_ancestral_networks/** with:
    - Files **inferred_network_[treenode].csv** (one file per internal node of the tree), containing inferred ancestral interaction networks (one interaction per line: `orthogroup_1;orthogroup_2\n`).
  - A file **table_node_to_inferred_network.csv**. This file makes an explicit link between internal node IDs and network files (one line per treenode: `treenode;path_to_network_file\n`).

## What are the inference algorithms of PhyloSystemX?
PhyloSystemX provides 3 different algorithms. The user can choose one, or combine them to build consensus networks.

In brief, PhyloSystemX works as follows:
1. For every internal node of the tree, **infer existing orthogroups** based on input data (input networks + optional list of orthogroups in leaves, if provided). This computation uses Dollo's parsimony algorithm.
2. For every internal node of the tree, **infer existing interactions** between orthogroups, using one of the three algorithms.
   - Dollo's parsimony algorithm
   - Sankoff's parsimony algorithm
   - Neighborhood Conservation algorithm
3. Write output files

### "Interactions as orthologs" algorithm
- **Principle:** a given interaction is supposed to have appeared only once, so it dates back to the last common ancestor of all species still having it. Then, it has been either conserved or lost (and we minimized the number of losses).
- **Underlying evolutionary hypotheses:** interactions are rigid during evolutionary times and do not rewire a lot.

### Sankoff's parsimony algorithm
- **Principle:** a given interaction can appear and disappear multiple times along a lineage. The distribution of the interaction among leaves informs where it has been lost or gained. Gaining or losing an interaction has a parsimony cost, and the Sankoff's algorithm is used to compute the least-cost state for each edge ("existing" vs "not existing"), for each internal node.
- **Underlying evolutionary hypotheses:** interactions can rewire during evolution. They might be flexible objects, but only their distribution among leaves will tell us how much.

### Neighborhood Conservation algorithm
- **Principle:** 
- **Underlying evolutionary hypotheses:** interactions rewire during evolution, making difficult to infer their ancestral states.

## What are the performances of PhyloSystemX? Is it reliable?
If you want to learn more about PhyloSystemX performances, please check the benchmark of the method on [Bonnefous et al., 202X]() (yet unpublished).

## Other questions
You want to use PhyloSystemX but feel like some information is missing? Please, contact me!
