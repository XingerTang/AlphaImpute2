"""Functional tests for AlphaImpute2."""

import contextlib
from pathlib import Path
import re

import numpy as np
import pytest

from src.alphaimpute2 import alphaimpute2


FUNCTIONAL_TEST_ROOT = Path("tests") / "functional_tests"
OUTPUT_ROOT = FUNCTIONAL_TEST_ROOT / "outputs"
TOO_FEW_HD_ERROR = (
    "Too few HD individuals were found for population imputation "
    "(the filter is set at 10 HD individuals, but you likely need way more!). "
    "Population imputation cannot proceed. Consider using -ped_only imputation "
    "or reducing the -hd_threshold parameter."
)
SEX_TEST_SUFFIXES = (
    "with_recom",
    "with_recom_missing",
    "no_recom",
    "no_recom_missing",
)
PED_ONLY_PHASE_OPTIONS = ["-ped_only", "-phase_output"]
SEX_TEST_OPTIONS = ["-ped_only", "-x_chr", "-phase_output"]
HAP_GENO_INPUTS = {
    "genotype_file": "hap_geno_genotypes.txt",
    "pedigree_file": "hap_geno_pedigree.txt",
}


class TestClass:
    """Functional test runner helpers for AlphaImpute2."""

    test_name = None
    output_name = None
    options = None
    genotype_file = "genotypes.txt"
    pedigree_file = "pedigree.txt"

    def _run_case(self, expected_file_types):
        """Run the configured case and assert expected outputs exist."""
        run_case(
            self.test_name,
            self.output_name,
            expected_file_types,
            options=self.options,
            genotype_file=self.genotype_file,
            pedigree_file=self.pedigree_file,
        )

    def _run_with_expectation(self, expected, match=None):
        """Run the configured case while asserting warnings or errors."""
        run_alphaimpute2_with_expectation(
            expected,
            match=match,
            test_name=self.test_name,
            output_name=self.output_name,
            options=self.options,
            genotype_file=self.genotype_file,
            pedigree_file=self.pedigree_file,
        )

    def _assert_exact_genotype_truth(self, truth_file_name):
        """Assert that the configured genotype output matches truth exactly."""
        assert_exact_genotype_truth(self.output_name, self.test_name, truth_file_name)

    def _assert_sex_case_matches_truth(self, suffix, threshold=2):
        """Run one X chromosome case and compare genotype and haplotype outputs."""
        self.test_name = "test_sex"
        self.output_name = f"test_sex_{suffix}"
        self.options = SEX_TEST_OPTIONS
        self.genotype_file = f"geno_file-{suffix}.txt"
        self.pedigree_file = f"ped_file-{suffix}.txt"

        self._run_case(["genotypes", "haplotypes"])

        compare_geno_hap(
            output_path_for(self.output_name, "genotypes"),
            expected_path_for(self.test_name, f"true-sex.{suffix}.genotypes"),
            total_error=threshold,
        )
        compare_geno_hap(
            output_path_for(self.output_name, "haplotypes"),
            expected_path_for(self.test_name, f"true-sex.{suffix}.haplotypes"),
            total_error=threshold,
        )

    def test_basic(self):
        """Basic functionality test with pedigree-only mode."""
        self.test_name = "test_basic"
        self.output_name = "test_basic"
        self.options = ["-ped_only", "-phase_output", "-seg_output"]
        self.genotype_file = "basic_genotypes.txt"
        self.pedigree_file = "basic_pedigree.txt"

        self._run_case(["genotypes", "haplotypes", "segregation"])
        self._assert_exact_genotype_truth("true_basic_genotypes.txt")

    def test_hap_geno(self):
        """Test consistency between genotype and haplotype outputs."""
        self.test_name = "test_hap_geno"
        self.output_name = "test_hap_geno"
        self.options = PED_ONLY_PHASE_OPTIONS
        self.genotype_file = HAP_GENO_INPUTS["genotype_file"]
        self.pedigree_file = HAP_GENO_INPUTS["pedigree_file"]

        self._run_case(["genotypes", "haplotypes"])

        genotypes = read_output_array(self.output_name, "genotypes", dtype=int)
        haplotypes = read_output_array(self.output_name, "haplotypes", dtype=int)
        assert_haplotype_sums_match_genotypes(genotypes, haplotypes)

    def test_pop_err(self):
        """Test population-imputation errors when too few HD individuals exist."""
        self.test_name = "test_hap_geno"
        self.output_name = "test_pop_err"
        self.genotype_file = HAP_GENO_INPUTS["genotype_file"]
        self.pedigree_file = HAP_GENO_INPUTS["pedigree_file"]

        for options in (["-phase_output"], ["-pop_only", "-phase_output"]):
            self.options = options
            self._run_with_expectation(
                ValueError,
                match=re.escape(TOO_FEW_HD_ERROR),
            )

    @pytest.mark.parametrize("suffix", SEX_TEST_SUFFIXES)
    def test_sex(self, suffix):
        """Test X chromosome imputation across four scenarios."""
        self._assert_sex_case_matches_truth(suffix)


def read_file(file_path, decimal_place=None):
    """Read a whitespace-separated output or truth file.

    :param file_path: Path to the file to read.
    :type file_path: str | Path
    :param decimal_place: Optional number of decimal places used to round
        numeric values before comparison.
    :type decimal_place: int | None
    :return: Parsed rows.
    :rtype: list
    """
    with open(file_path, "r", encoding="utf-8") as file:
        values = [line.strip().split() for line in file]

    if decimal_place is not None:
        values = [
            [line[0]] + [round(float(data), decimal_place) for data in line[1:]]
            if line
            else line
            for line in values
        ]
    else:
        values = [
            [line[0]] + [float(data) for data in line[1:]] if line else line
            for line in values
        ]

    return values


def read_and_sort_file(file_path, id_list=None, decimal_place=None):
    """Read a file, optionally filter by ids, and return rows sorted by id."""
    values = [row for row in read_file(file_path, decimal_place=decimal_place) if row]

    if id_list is not None:
        values = [row for row in values if row[0] in id_list]

    values.sort(key=lambda row: row[0])
    return values


def read_geno_hap(file_path):
    """Read a genotype or haplotype file into a dictionary keyed by id."""
    records = {}
    with open(file_path, "r", encoding="utf-8") as file:
        for line in file:
            parts = line.strip().split()
            if not parts:
                continue
            records.setdefault(parts[0], []).append(parts[1:])
    return records


def functional_path(*parts):
    """Return a path inside the functional test fixture tree."""
    return FUNCTIONAL_TEST_ROOT.joinpath(*parts)


def output_prefix(name):
    """Return the output prefix for one functional test run."""
    return OUTPUT_ROOT / name


def output_file(output_name, file_type):
    """Return the path to one generated output file."""
    return output_prefix(output_name).with_suffix(f".{file_type}")


def build_argv(
    test_name,
    output_name,
    options=None,
    genotype_file="genotypes.txt",
    pedigree_file="pedigree.txt",
):
    """Build command-line arguments for one AlphaImpute2 run."""
    argv = [
        "-genotypes",
        str(functional_path(test_name, genotype_file)),
        "-pedigree",
        str(functional_path(test_name, pedigree_file)),
    ]

    if options is not None:
        argv.extend(options)

    argv.extend(["-out", str(output_prefix(output_name))])
    return argv


def run_alphaimpute2(
    test_name,
    output_name,
    options=None,
    genotype_file="genotypes.txt",
    pedigree_file="pedigree.txt",
):
    """Run AlphaImpute2 in-process for one functional test case."""
    alphaimpute2.main(
        argv=build_argv(
            test_name,
            output_name,
            options,
            genotype_file,
            pedigree_file,
        )
    )


def run_alphaimpute2_with_expectation(
    expected,
    match=None,
    *,
    test_name,
    output_name,
    options=None,
    genotype_file="genotypes.txt",
    pedigree_file="pedigree.txt",
):
    """Run AlphaImpute2 while asserting expected warnings or exceptions."""
    expected_messages = expected if isinstance(expected, list) else [(expected, match)]

    with contextlib.ExitStack() as stack:
        for expected_type, expected_message in expected_messages:
            if issubclass(expected_type, Warning):
                context = pytest.warns(expected_type, match=expected_message)
            else:
                context = pytest.raises(expected_type, match=expected_message)
            stack.enter_context(context)

        run_alphaimpute2(
            test_name,
            output_name,
            options=options,
            genotype_file=genotype_file,
            pedigree_file=pedigree_file,
        )


def run_case(
    test_name,
    output_name,
    expected_file_types,
    options=None,
    genotype_file="genotypes.txt",
    pedigree_file="pedigree.txt",
):
    """Run one functional test case and assert its expected outputs exist."""
    run_alphaimpute2(
        test_name,
        output_name,
        options=options,
        genotype_file=genotype_file,
        pedigree_file=pedigree_file,
    )
    assert_output_files_exist(output_name, expected_file_types)


def assert_output_files_exist(output_name, file_types):
    """Assert that all expected output files were created."""
    for file_type in file_types:
        assert output_file(output_name, file_type).exists()


def read_output_array(output_name, file_type, dtype=str):
    """Return one generated output file as a NumPy array."""
    return np.array(read_file(output_file(output_name, file_type)), dtype=dtype)


def read_truth_array(test_name, file_name, dtype=str):
    """Return one truth file as a NumPy array."""
    return np.array(read_file(functional_path(test_name, file_name)), dtype=dtype)


def read_output_and_truth_arrays(
    output_name,
    output_file_type,
    test_name,
    truth_file_name,
    dtype=str,
):
    """Return one generated output array and its matching truth array."""
    return (
        read_output_array(output_name, output_file_type, dtype=dtype),
        read_truth_array(test_name, truth_file_name, dtype=dtype),
    )


def output_path_for(output_name, file_type):
    """Return the generated output path for one file type."""
    return output_file(output_name, file_type)


def expected_path_for(test_name, file_name):
    """Return the expected-output path for one truth file."""
    return functional_path(test_name, file_name)


def assert_total_difference_at_most(observed, expected, threshold, label):
    """Assert that the total absolute difference stays within a threshold."""
    observed_values = observed[:, 1:].astype(float)
    expected_values = expected[:, 1:].astype(float)
    total_difference = np.sum(np.abs(observed_values - expected_values))
    assert total_difference <= threshold, (
        f"{label} differ from truth\n" f"Total diff: {total_difference}"
    )


def compare_geno_hap(output_path, expected_path, total_error=2):
    """Compare genotype or haplotype files and fail on too many mismatches."""
    outputs = read_geno_hap(output_path)
    expected = read_geno_hap(expected_path)

    expected_ids = sorted(expected.keys())
    assert expected_ids == sorted(outputs.keys())

    number_error = 0
    for ind_id in expected_ids:
        for row_index, output_row in enumerate(outputs[ind_id]):
            expected_row = expected[ind_id][row_index]
            for value_index, (output_value, expected_value) in enumerate(
                zip(output_row, expected_row)
            ):
                if output_value != expected_value:
                    number_error += 1
                    print(
                        f"the {ind_id} {value_index}th "
                        f"genotype/haplotype{row_index} is different"
                    )
                if number_error > total_error:
                    raise ValueError(
                        f"the number of error is larger than {total_error}"
                    )


def assert_haplotype_sums_match_genotypes(genotypes, haplotypes):
    """Assert that each genotype row equals the sum of its two haplotype rows."""
    for ind, genotype in enumerate(genotypes):
        hap_0 = haplotypes[ind * 2][1:]
        hap_1 = haplotypes[ind * 2 + 1][1:]
        assert np.all(genotype[1:] == hap_0 + hap_1)


def assert_exact_genotype_truth(output_name, test_name, truth_file_name):
    """Assert that one genotype output matches its truth file exactly."""
    output = read_and_sort_file(output_path_for(output_name, "genotypes"))
    expected = read_and_sort_file(expected_path_for(test_name, truth_file_name))
    assert output == expected


def assert_output_matches_expected(
    output_name,
    output_file_type,
    test_name,
    truth_file_name,
    output_decimal_place=None,
    expected_decimal_place=None,
):
    """Assert that one generated output file matches its expected file."""
    output = read_and_sort_file(
        output_path_for(output_name, output_file_type),
        decimal_place=output_decimal_place,
    )
    expected = read_and_sort_file(
        expected_path_for(test_name, truth_file_name),
        decimal_place=expected_decimal_place,
    )
    assert output == expected
