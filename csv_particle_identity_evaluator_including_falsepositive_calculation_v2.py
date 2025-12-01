# script to assess the accuracy and completenesss of particle picking
# tells you how good the particle picking was on a per-micrograph basis
# also tells you how many false hits occur before the last annotated true hit
# and several statistics about false positives above certain LCCmax score thresholds

import argparse
import pandas as pd
import numpy as np
import starfile
import warnings
warnings.filterwarnings("ignore", category=DeprecationWarning)
warnings.filterwarnings("ignore", category=FutureWarning)



def calculate_distances(test_df, true_df, apx_test, apx_true, cutoff):
    test_coords = test_df[['rlnCoordinateX_angstroms', 'rlnCoordinateY_angstroms', 'rlnCoordinateZ_angstroms']].values
    true_coords = true_df[['rlnCoordinateX_angstroms', 'rlnCoordinateY_angstroms', 'rlnCoordinateZ_angstroms']].values

    distances = np.linalg.norm(test_coords[:, None] - true_coords, axis=-1)

    # Initialize arrays to keep track of matched elements
    test_matched = np.zeros(len(test_df), dtype=bool)
    true_matched = np.zeros(len(true_df), dtype=bool)

    # Find the closest true element for each test element within the cutoff
    closest_true_index = np.argmin(distances, axis=1)
    min_distances = np.min(distances, axis=1)

    # Match each test element with its closest true element within the cutoff
    for test_index, true_index in enumerate(closest_true_index):
        if min_distances[test_index] <= cutoff and not true_matched[true_index]:
            test_matched[test_index] = True
            true_matched[true_index] = True

    # Calculate true positives, false positives, and false negatives based on matched elements
    true_positives = np.sum(test_matched)
    false_positives = np.sum(~test_matched)
    false_negatives = len(true_df) - np.sum(true_matched)

    return true_positives, false_positives, false_negatives, test_matched


def calculate_distances_within_micrograph(test_df, true_df, angstrom_per_pixel_test, angstrom_per_pixel_true, cutoff_distance_angstroms):
    results = []

    for micrograph_name in test_df['rlnMicrographName'].unique():
        test_micrograph_df = test_df[test_df['rlnMicrographName'] == micrograph_name]
        true_micrograph_df = true_df[true_df['rlnMicrographName'] == micrograph_name]

        true_positives, false_positives, false_negatives, test_matched = calculate_distances(
            test_micrograph_df, true_micrograph_df, angstrom_per_pixel_test, angstrom_per_pixel_true, cutoff_distance_angstroms
        )

        # Identify the last match index
        last_match_index = np.max(np.where(test_matched)) if np.any(test_matched) else -1

        # Count false positives before the last true positive
        false_positives_before_last_match = 0
        if last_match_index != -1:
            false_positives_before_last_match = np.sum(~test_matched[:last_match_index])

        total_particles_true_df = len(true_micrograph_df)  # Total number of particles in the true dataframe
        total_hits = true_positives + false_positives  # Total number of hits (true positives + false positives)

        if total_particles_true_df != total_hits:
            print(f"Total hits ({total_hits}) != particles in the true dataframe ({total_particles_true_df}) for micrograph '{micrograph_name}'. There are {true_positives} true hits.")

        # Calculate LCCmax-based metrics
        lccmax_scores = test_micrograph_df['rlnLCCmax'].values if 'rlnLCCmax' in test_micrograph_df.columns else None
        
        if lccmax_scores is not None:
            #print("Found scores")
            # Get scores for true positives and false positives
            tp_scores = lccmax_scores[test_matched]
            fp_scores = lccmax_scores[~test_matched]
            
            # Mean LCCmax score for true positives only
            mean_lccmax = np.mean(tp_scores) if len(tp_scores) > 0 else 0.0
            
            # Standard deviation of true positive scores
            std_tp_lccmax = np.std(tp_scores) if len(tp_scores) > 0 else 0.0
            
            # Number of false positives with LCCmax > mean
            fp_above_mean = np.sum(fp_scores > mean_lccmax) if len(fp_scores) > 0 else 0
            
            # Number of false positives within mean +/- std
            lower_bound = mean_lccmax - std_tp_lccmax
            upper_bound = mean_lccmax + std_tp_lccmax
            fp_within_std = np.sum((fp_scores >= lower_bound) & (fp_scores <= upper_bound)) if len(fp_scores) > 0 else 0
            
            # Number of false positives with LCCmax > (mean - std)
            fp_above_mean_minus_std = np.sum(fp_scores > lower_bound) if len(fp_scores) > 0 else 0
        else:
            print("Cannot find scores")
            mean_lccmax = np.nan
            std_tp_lccmax = np.nan
            fp_above_mean = 0
            fp_within_std = 0
            fp_above_mean_minus_std = 0

        results.append((
            micrograph_name,
            true_positives,
            false_positives,
            false_negatives,
            total_particles_true_df,
            false_positives_before_last_match,
            mean_lccmax,
            std_tp_lccmax,
            fp_above_mean,
            fp_within_std,
            fp_above_mean_minus_std
        ))

    result_df = pd.DataFrame(results, columns=[
        'MicrographName', 'TruePositives', 'FalsePositives', 'FalseNegatives',
        'TotalParticlesTrue', 'FalsePositivesBeforeLastMatch',
        'MeanLCCmax', 'StdDevTPLCCmax', 'FPAboveMean',
        'FPWithinMeanPlusMinusStd', 'FPAboveMeanMinusStd'
    ])
    return result_df


def main(args):
    test_df = starfile.read(args.test_star)
    true_df = starfile.read(args.true_star)

    test_df['rlnCoordinateX_angstroms'] = test_df['rlnCoordinateX'] * args.apx_test
    test_df['rlnCoordinateY_angstroms'] = test_df['rlnCoordinateY'] * args.apx_test
    test_df['rlnCoordinateZ_angstroms'] = test_df['rlnCoordinateZ'] * args.apx_test

    true_df['rlnCoordinateX_angstroms'] = true_df['rlnCoordinateX'] * args.apx_true
    true_df['rlnCoordinateY_angstroms'] = true_df['rlnCoordinateY'] * args.apx_true
    true_df['rlnCoordinateZ_angstroms'] = true_df['rlnCoordinateZ'] * args.apx_true

    result_df = calculate_distances_within_micrograph(test_df, true_df, args.apx_test, args.apx_true, args.cutoff)

    if args.headerless:
        result_df.to_csv(args.out, index=False, header=False)
    else:
        result_df.to_csv(args.out, index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Are particles from starfile TEST in starfile TRUE?")
    parser.add_argument("test_star", type=str, help="Path to the test STAR file.")
    parser.add_argument("true_star", type=str, help="Path to the true STAR file.")
    parser.add_argument("--apx_test", type=float, default=5.0, help="Angstrom per pixel for test data.")
    parser.add_argument("--apx_true", type=float, default=5.0, help="Angstrom per pixel for true data.")
    parser.add_argument("--cutoff", type=float, default=100, help="Cutoff distance in angstroms.")
    parser.add_argument("--out", type=str, default="output.csv", help="Path to the output file.")
    parser.add_argument("--headerless", action="store_true", help="Flag to create CSV without header lines.")
    args = parser.parse_args()
    main(args)