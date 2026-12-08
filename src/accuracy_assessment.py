"""Module for assessing AlphaImpute2 output accuracy against truth files."""

from dataclasses import dataclass
import os
import warnings

import numpy as np


ROWS_PER_INDIVIDUAL = {
    "genotypes": 1,
    "haplotypes": 2,
    "segregation": 4,
}
BASE_ACCURACY_FILES = ("genotypes", "haplotypes")
SEGREGATION_START_GEN = 2


@dataclass(frozen=True)
class AccuracyDimensions:
    """Simulation dimensions used by accuracy reports."""

    n_gen: int
    n_ind_per_gen: int
    n_loci_all: int


@dataclass(frozen=True)
class AssessmentContext:
    """Inputs shared by one accuracy assessment."""

    simulation_path: str
    parameters: dict
    output_path: str
    method: str
    file_out: object
    x_chr: bool = False


def _accuracy_files(method):
    """Return output file stems to compare for an accuracy run."""

    file_names = list(BASE_ACCURACY_FILES)
    if method in ["ped_only", "combined"]:
        file_names.append("segregation")

    return file_names


def _accuracy_dimensions(get_params):
    """Return generation, individual, and locus dimensions from parameters."""

    n_gen = int(get_params["nGen"])
    return AccuracyDimensions(
        n_gen=n_gen,
        n_ind_per_gen=int(get_params["nInd"] / n_gen),
        n_loci_all=int(get_params["nLociAll"]),
    )


def _load_accuracy_matrix(path, n_loci_all):
    """Load an output or truth matrix for accuracy comparison."""

    return np.loadtxt(path, usecols=np.arange(1, n_loci_all + 1))


def _output_file_path(output_path, file_name):
    """Build the path to an AlphaImpute2 output file."""

    return os.path.join(output_path, f"test.{file_name}")


def _truth_file_path(sim_path, file_name, x_chr=False):
    """Build the path to a truth file for an accuracy comparison."""

    true_prefix = "true-X_chr_" if x_chr else "true-"
    return os.path.join(sim_path, f"{true_prefix}{file_name}.txt")


def _load_accuracy_pair(output_path, sim_path, file_name, n_loci_all, x_chr=False):
    """Load one output/truth matrix pair for an accuracy comparison."""

    file_path = _output_file_path(output_path, file_name)
    true_path = _truth_file_path(sim_path, file_name, x_chr=x_chr)

    return (
        _load_accuracy_matrix(file_path, n_loci_all),
        _load_accuracy_matrix(true_path, n_loci_all),
    )


def _comparison_slice(matrix, file_name, n_ind_per_gen, n_row_per_ind):
    """Return the portion of a matrix used by the accuracy report."""

    if file_name == "segregation":
        start = 2 * (n_ind_per_gen * n_row_per_ind)
        return matrix[start:, 1:]

    return matrix[:, 1:]


def _generation_slice(matrix, gen, n_ind_per_gen, n_row_per_ind):
    """Return rows belonging to one generation."""

    start = gen * (n_ind_per_gen * n_row_per_ind)
    end = (gen + 1) * (n_ind_per_gen * n_row_per_ind)

    return matrix[start:end]


def _normal_metric_pair(output, truth, file_name):
    """Return output/truth values used by accuracy metrics."""

    if file_name != "haplotypes":
        return output, truth

    metric_output = output.astype(float, copy=True)
    metric_truth = truth.astype(float, copy=True)
    metric_output[metric_truth == 9] = 0
    metric_truth[metric_truth == 9] = 0

    return metric_output, metric_truth


def _write_accuracy_metric(file_out, file_name, label, metric_name, value):
    """Write one metric line to an accuracy report."""

    file_out.write(f"{file_name},{label},{metric_name},{value}\n")


def _safe_rate(numerator, denominator):
    """Return a rate, or nan when the denominator is empty."""

    if denominator == 0:
        return np.nan

    return numerator / denominator


def get_hap_switch_error_metrics(called_file, true_file, n_ind, n_loci_all):
    """Calculate haplotype switch and phase error metrics.

    This follows the AlphaPeel-style switch accounting for phased haplotype
    output, but is applied to AlphaImpute2's haplotype accuracy reporting.
    """

    counts = {
        "switch_error": 0,
        "phase_error": 0,
        "uncalled": 0,
        "wrong_homo": 0,
        "true_hetero": 0,
        "homo": 0,
        "hetero": 0,
    }

    for ind in range(n_ind):
        hap_p_new = called_file[ind * 2]
        hap_m_new = called_file[ind * 2 + 1]
        hap_p_true = true_file[ind * 2]
        hap_m_true = true_file[ind * 2 + 1]

        switched = False
        for loci in range(n_loci_all):
            if hap_p_true[loci] == hap_m_true[loci]:
                counts["homo"] += 1
            else:
                counts["hetero"] += 1

            if np.isnan(hap_p_new[loci]) or np.isnan(hap_m_new[loci]):
                counts["uncalled"] += 1
                continue

            if hap_p_new[loci] == 9 or hap_m_new[loci] == 9:
                counts["uncalled"] += 1
                continue

            if hap_p_true[loci] + hap_m_true[loci] == 1:
                if hap_p_new[loci] == hap_m_new[loci]:
                    counts["wrong_homo"] += 1
                    continue

                counts["true_hetero"] += 1
                if hap_p_new[loci] != hap_p_true[loci]:
                    counts["phase_error"] += 1

                if (hap_p_new[loci] != hap_p_true[loci] and not switched) or (
                    hap_p_new[loci] == hap_p_true[loci] and switched
                ):
                    switched = not switched
                    counts["switch_error"] += 1

    genotype_count = n_ind * n_loci_all
    switch_opportunity_count = n_ind * (n_loci_all - 1)

    return [
        (
            "switch_error_rate",
            _safe_rate(counts["switch_error"], switch_opportunity_count),
        ),
        ("phase_error_rate", _safe_rate(counts["phase_error"], genotype_count)),
        ("uncalled_rate", _safe_rate(counts["uncalled"], genotype_count)),
        (
            "wrong_homozygote_rate",
            _safe_rate(counts["wrong_homo"], genotype_count),
        ),
        (
            "correct_heterozygote_rate",
            _safe_rate(counts["true_hetero"], genotype_count),
        ),
        ("homozygote_count", counts["homo"]),
        ("heterozygote_count", counts["hetero"]),
        (
            "homo_to_hetero_ratio",
            _safe_rate(counts["homo"], counts["hetero"]),
        ),
    ]


def _hap_switch_metric_values(output, truth, dimensions):
    """Return whole-population and per-generation haplotype switch metrics."""

    n_loci_all = output.shape[1]
    metric_values = [
        (metric_name, [str(value)])
        for metric_name, value in get_hap_switch_error_metrics(
            output,
            truth,
            dimensions.n_gen * dimensions.n_ind_per_gen,
            n_loci_all,
        )
    ]
    values_by_metric = dict(metric_values)

    for gen in range(dimensions.n_gen):
        generation_output = _generation_slice(
            output,
            gen,
            dimensions.n_ind_per_gen,
            ROWS_PER_INDIVIDUAL["haplotypes"],
        )
        generation_truth = _generation_slice(
            truth,
            gen,
            dimensions.n_ind_per_gen,
            ROWS_PER_INDIVIDUAL["haplotypes"],
        )

        for metric_name, value in get_hap_switch_error_metrics(
            generation_output,
            generation_truth,
            dimensions.n_ind_per_gen,
            n_loci_all,
        ):
            values_by_metric[metric_name].append(str(value))

    return [
        (metric_name, values_by_metric[metric_name]) for metric_name, _ in metric_values
    ]


def _generation_is_skipped(file_name, gen):
    """Return whether a per-generation metric should be reported as nan."""

    return file_name == "segregation" and gen < SEGREGATION_START_GEN


def _per_generation_metric(metric_func, output, truth, dimensions, file_name, *args):
    """Return one metric value per generation."""

    values = []
    n_row_per_ind = ROWS_PER_INDIVIDUAL[file_name]
    for gen in range(dimensions.n_gen):
        if _generation_is_skipped(file_name, gen):
            values.append("nan")
            continue

        generation_output = _generation_slice(
            output,
            gen,
            dimensions.n_ind_per_gen,
            n_row_per_ind,
        )
        generation_truth = _generation_slice(
            truth,
            gen,
            dimensions.n_ind_per_gen,
            n_row_per_ind,
        )
        values.append(str(metric_func(generation_output, generation_truth, *args)))

    return values


def _metric_values(metric_func, output, truth, dimensions, file_name, *args):
    """Return whole-population and per-generation metric values."""

    n_row_per_ind = ROWS_PER_INDIVIDUAL[file_name]
    comparison_output, comparison_truth = (
        _comparison_slice(output, file_name, dimensions.n_ind_per_gen, n_row_per_ind),
        _comparison_slice(truth, file_name, dimensions.n_ind_per_gen, n_row_per_ind),
    )
    overall_value = metric_func(comparison_output, comparison_truth, *args)

    return [str(overall_value)] + _per_generation_metric(
        metric_func,
        output,
        truth,
        dimensions,
        file_name,
        *args,
    )


def _ind_corr_values(output, truth, dimensions, file_name):
    """Return whole-population and per-generation individual-correlation values."""

    n_row_per_ind = ROWS_PER_INDIVIDUAL[file_name]
    start_gen = SEGREGATION_START_GEN if file_name == "segregation" else None
    values = [
        str(
            get_ind_corr(
                output,
                truth,
                dimensions.n_ind_per_gen,
                n_row_per_ind,
                start_gen=start_gen,
            )
        )
    ]

    return values + _per_generation_metric(
        get_ind_corr,
        output,
        truth,
        dimensions,
        file_name,
        dimensions.n_ind_per_gen,
        n_row_per_ind,
    )


def _write_file_accuracy(context, dimensions, file_name):
    """Write accuracy metrics for one output file."""

    n_row_per_ind = ROWS_PER_INDIVIDUAL[file_name]
    new_file, true_file = _load_accuracy_pair(
        context.output_path,
        context.simulation_path,
        file_name,
        dimensions.n_loci_all,
        x_chr=context.x_chr,
    )

    metric_new_file, metric_true_file = _normal_metric_pair(
        new_file,
        true_file,
        file_name,
    )

    label = f"{context.method}_x_chr" if context.x_chr else context.method
    _write_accuracy_metric(
        context.file_out,
        file_name,
        label,
        "marker_corr",
        _metric_values(
            get_marker_corr,
            metric_new_file,
            metric_true_file,
            dimensions,
            file_name,
        ),
    )
    _write_accuracy_metric(
        context.file_out,
        file_name,
        label,
        "ind_corr",
        _ind_corr_values(
            metric_new_file,
            metric_true_file,
            dimensions,
            file_name,
        ),
    )
    _write_accuracy_metric(
        context.file_out,
        file_name,
        label,
        "abs_diff",
        _metric_values(
            get_abs_diff,
            metric_new_file,
            metric_true_file,
            dimensions,
            file_name,
            n_row_per_ind,
        ),
    )

    if file_name == "haplotypes":
        for metric_name, values in _hap_switch_metric_values(
            new_file,
            true_file,
            dimensions,
        ):
            _write_accuracy_metric(
                context.file_out,
                file_name,
                label,
                metric_name,
                values,
            )

    if file_name == "segregation":
        _write_accuracy_metric(
            context.file_out,
            file_name,
            label,
            "correct_rate",
            _metric_values(
                get_correct_rate,
                metric_new_file,
                metric_true_file,
                dimensions,
                file_name,
            ),
        )


def assess_accuracy(context):
    """Assess output accuracy against truth files."""

    dimensions = _accuracy_dimensions(context.parameters)
    for file_name in _accuracy_files(context.method):
        _write_file_accuracy(context, dimensions, file_name)


def assess_test_accuracy(
    sim_path, get_params, output_path, method, file_out, x_chr=False
):
    """Backward-compatible wrapper around :func:`assess_accuracy`."""

    assess_accuracy(
        AssessmentContext(
            simulation_path=sim_path,
            parameters=get_params,
            output_path=output_path,
            method=method,
            file_out=file_out,
            x_chr=x_chr,
        )
    )


def get_marker_corr(output, real):
    """Compute the average marker-wise Pearson correlation between two arrays."""

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        accus = []
        for i in range(real.shape[1]):
            valid = ~np.isnan(output[:, i]) & ~np.isnan(real[:, i])
            if np.sum(valid) < 2:
                accus.append(np.nan)
                continue

            accus.append(np.corrcoef(real[valid, i], output[valid, i])[0, 1])

        return round(np.nanmean(np.array(accus)), 3)


def get_ind_corr(output, real, nIndPerGen, n_row_per_ind, start_gen=None, end_gen=None):
    """Compute the average individual-wise Pearson correlation between two arrays."""

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        accus = []
        for i in range(real.shape[0]):
            valid = ~np.isnan(output[i, :]) & ~np.isnan(real[i, :])
            if np.sum(valid) < 2:
                accus.append(np.nan)
                continue

            accus.append(np.corrcoef(real[i, valid], output[i, valid])[0, 1])

        accus = np.array(accus)
        if isinstance(start_gen, int):
            start = start_gen * (nIndPerGen * n_row_per_ind)
            if isinstance(end_gen, int):
                end = end_gen * (nIndPerGen * n_row_per_ind)
                accus = accus[start:end]
            else:
                accus = accus[start:]

        return round(np.nanmean(accus), 3)


def get_abs_diff(output, real, n_row_per_ind):
    """Sum absolute differences divided by the number of loci counted."""

    valid = ~np.isnan(output) & ~np.isnan(real)
    valid_count = np.sum(valid)
    if valid_count == 0:
        return np.nan

    return n_row_per_ind * np.sum(np.abs(output[valid] - real[valid])) / valid_count


def get_correct_rate(output, real):
    """
    Sum probabilities of the true state divided by the number of loci counted.
    """

    return np.sum(output[real == 1]) / (np.size(real) / 4)
