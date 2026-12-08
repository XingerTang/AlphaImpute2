import os
import shutil
import warnings

import numpy as np
import pytest

from src.accuracy_core import (
    DEFAULT_OUTPUT_ROOT,
    DEFAULT_REPORT_PATH,
    prepare_report,
    read_simulation_parameters,
    sim_path as default_sim_path,
)
from src.accuracy_visualization import load_accuracy_report


METRIC_DESCRIPTIONS = {
    "abs_diff": [
        "The metric abs_diff is the sum of absolute difference divided by the norm of the number of loci being counted.",
        "The lower the value, the better the accuracy.",
    ],
    "marker_corr": [
        "Pearson correlation evaluated at markers, ranged from 0 to 1.",
    ],
    "ind_corr": [
        "Pearson correlation evaluated at individuals, ranged from 0 to 1.",
    ],
    "correct_rate": [
        "Summing up the probabilities of the true state from the output data divided by the number of loci being counted.",
    ],
    "switch_error_rate": [
        "Calculation follows the definition of SER from: https://www.cell.com/hgg-advances/fulltext/S2666-2477(25)00082-X",
    ],
    "phase_error_rate": [
        "Calculation follows the definition of PER_intra from: https://www.cell.com/hgg-advances/fulltext/S2666-2477(25)00082-X",
    ],
    "uncalled_rate": [
        "The number of loci with haplotypes uncalled divided by the total number of loci.",
    ],
    "wrong_homozygote_rate": [
        "The number of loci called homozygote but truly heterozygote, divided by the total number of loci.",
    ],
    "correct_heterozygote_rate": [
        "The number of loci that are truly heterozygote and imputed heterozygote, divided by the total number of loci.",
    ],
    "homozygote_count": [
        "The number of truth loci that are homozygous.",
    ],
    "heterozygote_count": [
        "The number of truth loci that are heterozygous.",
    ],
    "homo_to_hetero_ratio": [
        "The ratio of homozygous truth loci to heterozygous truth loci.",
    ],
}


@pytest.fixture(scope="session")
def get_params():
    return read_simulation_parameters()


@pytest.fixture(scope="session")
def sim_path():
    return default_sim_path()


@pytest.fixture(scope="session")
def accuracy_report_path(pytestconfig):
    return pytestconfig._accuracy_report_path


def pytest_configure(config):
    """
    Prepare path and report file for accuracy tests and functional tests
    """
    config._accuracy_report_path = DEFAULT_REPORT_PATH

    if os.path.exists(DEFAULT_OUTPUT_ROOT):
        shutil.rmtree(DEFAULT_OUTPUT_ROOT)
    os.makedirs(DEFAULT_OUTPUT_ROOT, exist_ok=True)

    func_output_path = os.path.join("tests", "functional_tests", "outputs")
    if os.path.exists(func_output_path):
        shutil.rmtree(func_output_path)
    os.makedirs(func_output_path, exist_ok=True)

    prepare_report(config._accuracy_report_path)


def _write_metric_description(terminalreporter, metric):
    """Write explanatory text for one accuracy metric."""

    for description in METRIC_DESCRIPTIONS.get(metric, []):
        terminalreporter.write_line(description)


def _bar_length(value, min_value, max_value, max_length):
    """Return the scaled bar length for one value."""

    if np.isnan(value):
        return 0
    if max_value == min_value:
        return max_length
    return int(max_length * (value - min_value) / (max_value - min_value))


def _write_accuracy_rows(terminalreporter, file_data):
    """Write all accuracy rows for one file."""

    bar_char = "#"
    empty_char = "."
    values = np.array([record["population"] for record in file_data], dtype=float)
    max_value = np.nanmax(values)
    min_value = np.nanmin(values)
    cols, _ = shutil.get_terminal_size()
    max_length = int(cols * 0.7)

    terminalreporter.write_line("{:<20} {:<10}".format("Method", "Value"))
    terminalreporter.write_sep("-")

    for record in file_data:
        value = record["population"]
        bar_length = _bar_length(value, min_value, max_value, max_length)
        bar = bar_char * bar_length + empty_char * (max_length - bar_length)
        terminalreporter.write_line(
            "{:<20} {:.3f} | {} |".format(
                record["label"],
                value,
                bar,
            )
        )


def _write_metric_summary(terminalreporter, metric, metric_data, files):
    """Write the accuracy summary for one metric."""

    terminalreporter.write_sep("~", metric)
    _write_metric_description(terminalreporter, metric)

    for file_name in files:
        file_data = [
            record for record in metric_data if record["file_name"] == file_name
        ]
        if not file_data:
            continue

        terminalreporter.write_sep("-", file_name)
        _write_accuracy_rows(terminalreporter, file_data)


@pytest.hookimpl()
def pytest_terminal_summary(terminalreporter):
    report_path = terminalreporter.config._accuracy_report_path
    if not os.path.exists(report_path) or os.path.getsize(report_path) == 0:
        return

    try:
        data = load_accuracy_report(report_path)
    except ValueError:
        warnings.warn(
            f"Some outputs may be missing for the accuracy report. You can check {report_path} for the recorded accuracies or rerun the tests."
        )
        return

    if not data:
        return

    terminalreporter.write_sep("=", " Accuracy")

    files = sorted({record["file_name"] for record in data})
    metrics = sorted({record["metric_name"] for record in data})

    for metric in metrics:
        metric_data = [record for record in data if record["metric_name"] == metric]
        _write_metric_summary(terminalreporter, metric, metric_data, files)
