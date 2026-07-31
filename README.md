# PhyloSystemX

```PhyloSystemX``` is a tool to infer ancestral interaction networks from extant interaction networks.

It is named after the idea of "phylosystemics" as introduced in [Watson et al., 2020](https://doi.org/10.1016/j.tim.2019.10.011).

If you want to learn more about PhyloSystemX performances, or if you want to use and cite this tool, please refer to [Bonnefous et al., 202X]() (yet unpublished or under review).

Current stable release: v1.0.0

## PhyloSystemX in short
INPUT: a phylogenetic tree where each **species** (leaf of the tree) is associated to an **interaction network**.

OUTPUT: an inferred ancestral **interaction network** for every **internal node** of the input phylogenetic tree.

HOW IT WORKS: PhyloSystemX uses **(1) the interaction networks** of species and **(2) the topology of the phylogenetic tree** to infer when interactions appeared and disapeared during the evolution of networks. **Three different algorithms** are proposed to do this inference (see below "What are the inference algorithms of PhyloSystemX?").

To compare edges (for example: protein interactions) between networks that have different vertices (for example: genes/proteins), we need to map vertices across species. To do so, PhyloSystemX uses orthogroups: if two different vertices/genes in two different species belong to the same orthogroup, they are described under the same name in their corresponding networks (i.e. the name of the orthogroup).
>[!NOTE]
>PhyloSystemX uses interaction networks of **orthogroups** as inputs. This let users both the whole responsiblity of orthogroups they use and a complete freedom on how to define them. This also means users have to translate their interaction networks into orthogroups interaction networks before using PhyloSystemX.

Virtually, it is possible to use PhyloSystemX on any type of data that
- is represented as networks,
- in entities that are related by vertical descent with modification (with known tree topology),
- with a possible mapping of 'similar' vertices accross entities of the dataset ('orthogroups').

Most conventional applications are molecular interaction networks (protein-protein interactions, gene regulation, gene coexpression... either between species or between cell types of a given lineage), but it is not a formal restriction and conceptual exploration is possible.

## Installation

**Install with pip**

>[!NOTE]
>If you use virtual environments (conda/micromamba), please create one:
>```
>conda create -n psx python=3.10
>conda activate psx
>```
>(Otherwise, ignore this note.)

**[Step 1]** Clone the repository in your computer:
```
git clone https://github.com/hugo-bonnefous/PhyloSystemX.git
# will be cloned in your current directory
```
**[Step 2]** Then, install it as a Python package (this will manage dependencies in an automated manner):
```
cd PhyloSystemX/
pip install -e . # do not forget the "."
```
Now, PhyloSystemX should be working on your computer. Following commands will be available globally:
```
psx-inference # to infer ancestral networks
psx-simulation # to simulate the evolution of networks
psx-benchmark # to benchmark the performances of different inference methods
```

## Usage

>[!NOTE]
>The main use of PhyloSystemX is ```psx-inference```, which infers ancestral networks from real data.
>
>Other commands, ```psx-simulation``` (simulate the evolution of networks along a tree) and ```psx-benchmark``` (compare inferences to simulations), have been used to benchmark the quality of inference algorithms in the related publication. They are provided here in case any user wants to develop their own algorithms and benchmark them the same way we did. If you do not want to develop and benchmark new algorithms, ```psx-inference``` is probably the only command line you will use from PhyloSystemX.

```
psx-inference [-h] [-tree TREE] [-table_leafname_filename TABLE_LEAFNAME_FILENAME]
              [-output_directory OUTPUT_DIRECTORY] [-directed DIRECTED]
              [-inference_method INFERENCE_METHOD] [-cost_gain COST_GAIN] [-cost_loss COST_LOSS]
              [-alpha ALPHA] [-table_leafname_orthogroups TABLE_LEAFNAME_ORTHOGROUPS]
              [-rename_internal_treenodes RENAME_INTERNAL_TREENODES] [-verbose VERBOSE]

This program is a tool inferring ancestral interaction networks, using input interaction networks and their phylogenetic tree.
Please, read the documentation for more details.

optional arguments:

  -h, --help            show this help message and exit
  -tree TREE            File path to a rooted phylogenetic tree in newick format.
  -table_leafname_filename TABLE_LEAFNAME_FILENAME
                        Path to a csv table linking network files (as file paths) to leaves of the phylogenetic tree (as leaf
                        names). One network per line in the following format: leaf_name;network_file_path
  -output_directory OUTPUT_DIRECTORY
                        Path to an output directory (empty) to store result files. The directory will be used if it already exists,
                        created elseway.

  -directed DIRECTED    Optional. Are edges directed or not? True (directed) / False (not directed, default).
  -inference_method INFERENCE_METHOD
                        Optional. Describe the inference method you want to apply between 'simple_SAMN', 'simple_Sankoff',
                        'simple_Dollo' and 'simple_all'. Please, refer to documentation for further details.
  -cost_gain COST_GAIN  Optional. Cost of gaining an interaction for SAMN/Sankoff computation (default to 1).
  -cost_loss COST_LOSS  Optional. Cost of losing an interaction for SAMN/Sankoff computation (default to 1).
  -table_leafname_orthogroups TABLE_LEAFNAME_ORTHOGROUPS
                        Optional. Path to a file listing orthogroups known to exist in leaves of the tree. One leaf per line, in
                        the following format: leaf_name;group1,group2,group3...
  -rename_internal_treenodes RENAME_INTERNAL_TREENODES
                        Optional. Allow algorithm to rename all internal nodes of the tree? True (default) / False.
  -verbose VERBOSE      Optional. Activate self-description of ongoing process? True (default) / False.
```

### Inputs
- A rooted phylogenetic `-tree` of species of the dataset.
  - Format: newick
- A file `-table_leafname_filename`, linking species names to network files.
  - Format: one line per network/species (`species_name;path_to_network_file\n`), where `species_name` is the name of a leaf (as written in the phylogenetic tree) and `path_to_network_file` is the path to the file containing the corresponding interaction network.
  - Format of each interaction network: the file is an edge list with one line per edge/interaction (`orthogroup_1;orthogroup_2\n`), and no header.
- An `-output_directory` (to be created if it does not exist).
 
- An optional file `-table_leafname_orthogroups`, so the program knows what vertices exist in input networks (meaningful if some vertices are known to exist in a species/network, but do not belong to an edge and therefore are missing in the network file).
  - Format: one line per network/species (`species_name;group1,group2,group3\n`), where `species_name` is the name of a leaf (as written in the phylogenetic tree) and `group1,group2,group3` is a comma-separated list of orthogroups known to exist in the species (as written in network files across the dataset).
  - Precision: if you do not provide this file, PhyloSystemX will by default list all orthogroups present in edges. Therefore, build this file only if you have another source of information that is complementary to what is already in the network files.

Please, have a look to the folder `Toy_input_data/` to check what your input data should look like. Note that semicolumns are widely used as separators in input data.

### Outputs
- An **output directory** with:
  - A file **"tree_with_internal_nodes.nwk"**. This file contains a copy of the input newick tree, where internal nodes have been renamed (if the optional input "-rename_internal_treenodes" is true, the default option). This is done to make sure every internal node of the tree has an ID.
  - A file **orthogroups_in_ancestral_networks.csv**. This file contains the list of all orthogroups inferred from input data, for every internal node of the tree (one treenode per line: `treenode;orthogroup_1,orthogroup2,...\n`).
  - A directory **Inferred_ancestral_networks/** with:
    - Files **inferred_network_[treenode].csv** (one file per internal node of the tree), containing inferred ancestral interaction networks (one interaction per line: `orthogroup_1;orthogroup_2\n` or `orthogroup_1;orthogroup_2;edge_status\n`).
  - A file **table_node_to_inferred_network.csv**. This file makes an explicit link between internal node IDs and network files (one line per treenode: `treenode;path_to_network_file\n`).

## What are the inference algorithms of PhyloSystemX?
PhyloSystemX provides 3 different algorithms. The user can choose one, or combine them to build consensus networks.

In brief, PhyloSystemX works as follows:
1. For every internal node of the tree, **infer existing orthogroups** based on input data (input networks + optional list of orthogroups in leaves, if provided). This computation uses Dollo parsimony algorithm.
2. For every internal node of the tree, **infer existing interactions** between orthogroups, using one of the three algorithms.
   - Dollo parsimony
   - Sankoff algorithm
   - Sankoff Algorithm Modified for Networks (SAMN)
3. Write output files

### Dollo parsimony
- **Principle:** a given interaction is supposed to have appeared only once, so it dates back to the last common ancestor of all species still having it. Then, it has been either conserved or lost (and we minimize the number of losses).
- **Underlying evolutionary hypotheses:** convergent evolution of a given interaction in independent branches of the tree is not possible. A given interaction can only appear once.

### Sankoff parsimony algorithm
- **Principle:** a given interaction can appear and disappear multiple times along a lineage. The distribution of the interaction among leaves informs where it has been lost or gained in internal nodes of the tree. Gaining or losing an interaction has a parsimony cost, and the Sankoff algorithm is used to compute the least-cost state for each interaction ("existing" vs "not existing"), for each internal node.
- **Underlying evolutionary hypotheses:** interactions can rewire multiple times during evolution. They might be flexible objects, and their distribution among leaves will tell us how much they have been flexible during evolution.

### Sankoff Algorithm Modified for Networks (SAMN)
- **Principle:** the underlying approach is the same than Sankoff parsimony algorithm. However, we take into account that an interaction/edge relies on the presence of its two vertices to exist. So if one of the vertices is missing in a leaf of the tree, the edge is indeed also missing, but it is impossible to state whether the edge existed previously to the loss of the vertex. Therefore, only networks where both vertices exist are considered to infer the ancestral states of a given interaction (others are masked because they do not provide reliable evolutionary information about the interaction). In other words: missing edge in case of missing related vertex is considered as a false negative signal and is ignored during the inference.
- **Underlying evolutionary hypotheses:** interactions might be flexible objects, as previously. Moreover, we know with confidence what vertices exist in contemporary networks. We take advantage of this information to discard false-negative signal. (If you use SAMN, it is highly recommanded to provide the optional output ```-table_leafname_orthogroups``` listing all known orthogroups in the species of your input dataset. Otherwise, any vertex not involved in edges will be considered not to exist at all in the input network, since networks are provided as edge list. In such a case, a true negative would be interpreted as a false-negative, artificially increasing the signal).

### Which algorithm should I use?
Do you suppose your interactions are flexible objects at the evolutionary scale of interest?
- **No** : use Dollo parsimony ('simple_Dollo')
- **Yes** : do you have the list of orthogroups existing in your input networks?
  - **No**: use Sankoff algorithm ('simple_Sankoff')
  - **Yes**: use SAMN ('simple_SAMN')
- **I don't know (but I want to be stringent)**: use a combination of them ('simple_all') and filter results to obtain a consensus network. In this case, output networks are lists of edges with supplementary columns corresponding to predicted status of edges according to the three algorithms. The three possible status are: '0' (edge did not exist), '1' (edge did exist) and '0.5' (there is uncertainty, both scenarios are possible). Dollo parsimony only returns status '0' and '1', whereas Sankoff-based algorithms can return any of the three. An edge is written in an output file only if at least one inference predicted the edge status not to be '0'.

## Other questions
Can I use PhyloSystemX on directed networks?
- Yes, just use the option ```-directed``` with the argument 'True'.

Can I use PhyloSystemX on weighted networks/edges?
- No, currently there is no option to integrate weights in the inference. If your weights are somehow related to confidence you have in the edges, you can first filter your networks (set a threshold) and then try to infer ancestral networks. But the output will not give any weight to inferred ancestral edges (*please, note that output status of edges are not weights, they are qualitative indications*).

Why does PhyloSystemX only takes 'orthogroup' networks as inputs, and this step is not automated?
- Depending on the project, what we call here 'orthogroups' can be defined in a variety of ways, and automating the process might be full of arbitrary choices. For example, if a given gene in species A has two different homologs in species B due to a duplication, how to manage them? Should we collapse both genes in B under one name/vertex ? Should we ignore one of them? Should we duplicate the gene/vertex in A to belong to two different groups, to match B duplication? Every choice comes with advantages and drawbacks, altering the structure of at least one initial network. Moreover, orthology annotation is rarely perfect and unambiguous, so it is very difficult to predict what type of inconsistencies the tool would have to face. Not dealing with this tidious part of the job makes PhyloSystemX hopefully more robust and stable.

You want to use PhyloSystemX but feel like some information is missing? Please, contact me!

## Project architecture
```
PhyloSystemX/
├── pyproject.toml              # Project metadata, dependencies, CLI entry points
├── requirements.txt            # Optional: pip dependencies for conda/HPC users
├── README.md                   # Project documentation
├── LICENSE                     # Project license
│
├── src/
│   └── psx/                    # Main Python package
│       ├── __init__.py
│       │
│       ├── cli/                # Command-line interfaces (CLI)
│       │   ├── __init__.py
│       │   ├── PSX_AncestralNetworksInference.py       # psx-inference CLI script
│       │   ├── PSX_NetworkEvolutionSimulator.py        # psx-simulation CLI script
│       │   └── PSX_BenchmarkInferencePerformance.py    # psx-benchmark CLI script
│       │
│       └── modules/            # Computational logic, functions called by CLI scripts
│           ├── __init__.py
│           │
│           ├── inference/      # Functions used to infer ancestral networks
│           │   ├── __init__.py
│           │   ├── core_inference.py                  # core function called by CLI (psx-inference)
|           |   |
│           │   ├── inputs_manager.py                  #
│           │   ├── infer_ancestral_orthogroups.py     #
│           │   ├── Dollo_parsimony_for_edges.py       # submodules called by core_inference.py
│           │   ├── SAMN_and_Sankoff_for_edges.py      #
│           │   └── outputs_manager.py                 #
│           │
│           ├── simulation/     # Functions used to simulate networks evolution
│           │   ├── __init__.py
│           │   ├── core_simulation.py                 # core function called by CLI (psx-simulation)
|           |   |
│           │   ├── tree_manager.py                    # submodules called by core_simulation.py
│           │   └── network_evolution.py               #
│           │
│           └── benchmark/      # Functions used to benchmark inference algorithms
│               ├── __init__.py
│               ├── core_benchmark.py                  # core function called by CLI (psx-benchmark)
|               |
│               └── analysis_tools.py                  # submodule called by core_benchmark.py; calling core_inference.py and core_simulation.py
│
└── Toy_input_data/             # Example input dataset
    ├── toytree.nwk                    # phylogenetic tree
    ├── path_to_input_networks.csv     # file containing paths to network files
    |
    ├── N1.csv                         #
    ├── N2.csv                         #
    ├── N3.csv                         # network files
    ├── N4.csv                         #
    ├── N5.csv                         #
    |
    └── network_to_OGs.csv             # file listing orthogroups in species
```
