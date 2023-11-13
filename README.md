# PhyloSystemX

## Introduction
PhyloSystemX is a tool to infer ancestral interaction networks from extant interaction networks. It is based on the idea of "phylosystemics" as introduced in [Watson et al., 2020](https://doi.org/10.1016/j.tim.2019.10.011).
If you use PhyloSystemX, please cite [Bonnefous et al., 202X]() (yet unpublished).

## PhyloSystemX in short
**Input:** a phylogenetic tree where each **species** (leaf of the tree) is associated to an **interaction network**.

**Output:** an inferred ancestral **interaction network** for **every internal node** of the input phylogenetic tree.

**How it works:** PhyloSystemX uses **(1) the interaction networks** of species and **(2) the structure of the phylogenetic tree** to infer when interactions appeared and disapeared during the evolution of networks, using **parsimony algorithms** (see below).
To compare interactions (edges) between networks that have different genes (vertices), one needs to map genes across species. To do so, networks



### Vocabulary
**Interaction network: a network (a set of vertices and edges) where an edge between vertices represent an interaction between them.** _Vertices_ can describe various entities (for instance: genes or proteins) and _interaction_'s meaning depends on the aim of the study (physical interaction, functional interaction...).

**Species: leaves of a phylogenetic tree.** In a broad sense, leaves can be anything (biological species, people, cell types, languages...). Hereafter, we simply use the term "species" as a general concept to describe the leaves of a given tree.

To compare interactions (edges) between networks that have different genes (vertices), we need to map genes across species. To do so, we propose to transform “gene” networks into “orthogroup” networks that allow vertex and edge comparison across species.


## Inputs and outputs
### List of inputs
-

An "input network" is a file containing an edge list
As inputs, PhyloSystemX needs a dataset of interaction networks. Each interaction network is a file containing an edge list

it takes interaction networks of extant species as inputs and infer interaction network of last common ancestors as outputs. This tool provides three different inference algorithms the user can choose upon (Dollo’s parsimony algorithm, Sankoff’s parsimony algorithm, and a new approach based on the analysis of nodes’ neighborhood). To test the reliability of these three algorithms in inferring ancestral networks, we simulated in silico the evolution of networks along a phylogenetic tree, as a reference dataset. Then, we inferred ancestral networks using this dataset as an input and we compared the inferences of our tool to the ‘real’ simulated ancestral networks. For each inference algorithm, we computed (1) how much of the real ancestral networks has been recovered (the ‘recall’) and (2) how much of the inferred ancestral networks was correct (the ‘precision’) for different evolutionary time. To assess the robustness of inference algorithms, we also computed the recall and the precision of our tool in perturbated scenarios, simulating sparse input data, incomplete ortholog annotation and various rates of edge rewiring during evolution. We conducted 200 iterations of every scenario to estimate the results quality that can be expected using this tool.
