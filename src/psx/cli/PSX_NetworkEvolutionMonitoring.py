#!/usr/bin/env python3

# Standard library imports
import argparse # To transform command line inputs into python variables.
from pathlib import Path

# Local imports
from psx.modules.simulation.evolution_quantifier import compute_trajectories_and_write_output_file



def parser():
    # This function converts commandline arguments to Python variables.
    parser = argparse.ArgumentParser(description="This script simulates the evolution of "
                                     "biological interaction networks and track their transformation with time.")
    parser.add_argument("-o", "--output-directory",
                        type=Path,
                        help="Path to the output file.")
    parser.add_argument("-n", "--n-iterations",
                        type=int,
                        default=100,
                        help="Number of independent iterations to compute.")
    parser.add_argument("-t", "--n-threads",
                        type=int,
                        default=1,
                        help="Number of threads to use.")

    # Initial network parameters
    parser.add_argument("--evol-type",
                        type=str,
                        help="Mode of evolution: either 'random' or 'clustered'.")
    parser.add_argument("--network-model",
                        type=str, 
                        help="Model of initial ancestral network used in the simulation. "
                        "Either 'ER' (Erdös-Renyi), 'WS' (Watts-Strogatz) or 'BA' (Barabasi-Albert). "
                        "See NetworkX documentation for further precision.")
    parser.add_argument("--network-model-parameters",
                        nargs=3,
                        type=float,
                        help="Model parameters used to compute initial graph: n,k,p. "
                        "ER uses n 0 p; WS uses n k p; BA uses n k 0. "
                        "If no preference, write 0 0 0 and default parameters will be used.")
    parser.add_argument("--n-steps",
                        type=int,
                        default=1500,
                        help="Number of evolutionary steps to compute.")

    # Evolution parameters
    parser.add_argument("--theta-nodes",
                        type=float,
                        default=0.01,
                        help="Ornstein-Uhlenbeck process parameter (evolution of network vertices). "
                        "Elastic force pulling the number of vertices back towards the mean value.")
    parser.add_argument("--mu-nodes",
                        type=int,
                        default=500,
                        help="Ornstein-Uhlenbeck process parameter (evolution of network vertices). "
                        "Mean number of vertices in the network.")
    parser.add_argument("--sigma-nodes",
                        type=float,
                        default=10,
                        help="Ornstein-Uhlenbeck process parameter (evolution of network vertices). "
                        "Multiplicator of random fluctuations.")
    parser.add_argument("--theta-density",
                        type=float,
                        default=0.01,
                        help="Ornstein-Uhlenbeck process parameter (evolution of network density). "
                        "Elastic force pulling the density back towards the mean value.")
    parser.add_argument("--mu-density",
                        type=float,
                        default=0.2,
                        help="Ornstein-Uhlenbeck process parameter (evolution of network density). "
                        "Mean density of the network.")
    parser.add_argument("--sigma-density",
                        type=float,
                        default=0.01,
                        help="Ornstein-Uhlenbeck process parameter (evolution of network density). "
                        "Multiplicator of random fluctuations.")
    parser.add_argument("--mu-relative-range",
                        type=float,
                        default=0.2,
                        help="Range of Ornstein-Uhlenbeck fluctuations around the mean, relatively to mean value "
                        "(2 standard deviations of all reached values will belong to the interval "
                        "the interval [ µ ± mu-relative-range ]). "
                        "Needs to be used with the flag --auto-sigma-adjustment.")
    parser.add_argument("--auto-sigma-adjustment",
                        type=bool,
                        default=True,
                        help="Optional flag. Using the values of theta, mu and mu-relative-range "
                        "to set/constrain the value of sigma.")

    args = parser.parse_args()

    return args



def main():
    args = parser()

    # Unpacking args as variables
    output_directory = args.output_directory
    n_iterations = args.n_iterations
    n_threads = args.n_threads
    evol_type = args.evol_type
    network_model = args.network_model
    network_model_parameters = args.network_model_parameters
    n_steps = args.n_steps
    theta_nodes = args.theta_nodes
    mu_nodes = args.mu_nodes
    sigma_nodes = args.sigma_nodes
    theta_density = args.theta_density
    mu_density = args.mu_density
    sigma_density = args.sigma_density
    mu_relative_range = args.mu_relative_range
    auto_sigma_adjustment = args.auto_sigma_adjustment

    # compute_trajectories_and_write_output_file() receives all args variables
    compute_trajectories_and_write_output_file(output_directory,
                                               network_model, network_model_parameters, evol_type,
                                               theta_nodes, mu_nodes, sigma_nodes,
                                               theta_density, mu_density, sigma_density,
                                               mu_relative_range, auto_sigma_adjustment,
                                               n_steps, n_iterations, n_threads)



if __name__ == '__main__':
    main()