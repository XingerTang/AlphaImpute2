import os
import re
import numpy as np
import pytest

from src.alphaimpute2 import alphaimpute2


FUNCTIONAL_TEST_ROOT = os.path.join("tests", "functional_tests")
OUTPUT_ROOT = os.path.join(FUNCTIONAL_TEST_ROOT, "outputs")
TOO_FEW_HD_ERROR = (
    "Too few HD individuals were found for population imputation "
    "(the filter is set at 10 HD individuals, but you likely need way more!). "
    "Population imputation cannot proceed. Consider using -ped_only imputation "
    "or reducing the -hd_threshold parameter."
)


def read_file(file_path, test_alt_allele_prob=False, **kwargs):
    """
    INPUT:
    file_path: str, the path of the file to be read
    decimal_place(optional): if provided, round the data with the given
    decimal places
    OUTPUT:
    values: 2d list of str, store the values of the records
    """
    with open(file_path, "r") as file:
        values = [line.strip().split() for line in file]
    if test_alt_allele_prob:
        MF = values[0]
        values.pop(0)

    if "decimal_place" in kwargs.keys():
        # round the data if data and rounding decimal place exist
        values = [
            [line[0]]
            + [round(float(data), kwargs["decimal_place"]) for data in line[1:]]
            if line
            else line
            for line in values
        ]
    else:
        # convert data to float for comparison if data exists
        values = [
            [line[0]] + [float(data) for data in line[1:]] if line else line
            for line in values
        ]
    if test_alt_allele_prob:
        return values, MF
    else:
        return values


class TestClass:
    """Functional tests for AlphaImpute2."""

    def _functional_path(self, *parts):
        return os.path.join(FUNCTIONAL_TEST_ROOT, *parts)

    def _output_prefix(self, name):
        return os.path.join(OUTPUT_ROOT, name)

    def _output_file(self, output_name, file_type):
        return f"{self._output_prefix(output_name)}.{file_type}"

    def _build_argv(
        self,
        test_name,
        output_name,
        options=None,
        genotype_file="genotypes.txt",
        pedigree_file="pedigree.txt",
    ):
        argv = [
            "-genotypes",
            self._functional_path(test_name, genotype_file),
            "-pedigree",
            self._functional_path(test_name, pedigree_file),
        ]

        if options is not None:
            argv.extend(options)

        argv.extend(["-out", self._output_prefix(output_name)])
        return argv

    def _run_alphaimpute2(
        self,
        test_name,
        output_name,
        options=None,
        genotype_file="genotypes.txt",
        pedigree_file="pedigree.txt",
    ):
        alphaimpute2.main(
            argv=self._build_argv(
                test_name,
                output_name,
                options,
                genotype_file,
                pedigree_file,
            )
        )

    def _assert_output_files_exist(self, output_name, file_types):
        output_prefix = self._output_prefix(output_name)
        for file_type in file_types:
            assert os.path.exists(f"{output_prefix}.{file_type}")

    def test_basic(self):
        """Basic functionality test with pedigree-only mode."""
        self._run_alphaimpute2(
            "test_basic",
            "test_basic",
            ["-ped_only", "-phase_output", "-seg_output"],
            genotype_file="basic_genotypes.txt",
            pedigree_file="basic_pedigree.txt",
        )
        self._assert_output_files_exist(
            "test_basic",
            ["genotypes", "haplotypes", "segregation"],
        )

        genotypes = read_file(self._output_file("test_basic", "genotypes"))
        expected_genotypes = read_file(
            self._functional_path("test_basic", "true_basic_genotypes.txt")
        )
        assert genotypes == expected_genotypes

    def test_hap_geno(self):
        """Test consistency between genotype and haplotype outputs."""
        self._run_alphaimpute2(
            "test_hap_geno",
            "test_hap_geno",
            ["-ped_only", "-phase_output"],
            genotype_file="hap_geno_genotypes.txt",
            pedigree_file="hap_geno_pedigree.txt",
        )
        self._assert_output_files_exist("test_hap_geno", ["genotypes", "haplotypes"])

        genotypes = read_file(self._output_file("test_hap_geno", "genotypes"))
        genotypes = np.array(genotypes, dtype=int)

        haplotypes = read_file(self._output_file("test_hap_geno", "haplotypes"))
        haplotypes = np.array(haplotypes, dtype=int)

        for ind, genotype in enumerate(genotypes):
            hap_0 = haplotypes[ind * 2][1:]
            hap_1 = haplotypes[ind * 2 + 1][1:]
            assert np.all(genotype[1:] == hap_0 + hap_1)

    def test_pop_err(self):
        """Test population-imputation errors when too few HD individuals exist."""
        with pytest.raises(ValueError, match=re.escape(TOO_FEW_HD_ERROR)):
            self._run_alphaimpute2(
                "test_hap_geno",
                "test_pop_err",
                ["-phase_output"],
                genotype_file="hap_geno_genotypes.txt",
                pedigree_file="hap_geno_pedigree.txt",
            )

        with pytest.raises(ValueError, match=re.escape(TOO_FEW_HD_ERROR)):
            self._run_alphaimpute2(
                "test_hap_geno",
                "test_pop_err",
                ["-pop_only", "-phase_output"],
                genotype_file="hap_geno_genotypes.txt",
                pedigree_file="hap_geno_pedigree.txt",
            )

    @pytest.mark.parametrize(
        "suffix",
        [
            "with_recom",
            "with_recom_missing",
            "no_recom",
            "no_recom_missing",
        ],
    )
    def test_sex(self, suffix):
        """Test X chromosome imputation across four scenarios."""
        out_name = f"test_sex_{suffix}"
        argv = [
            "-genotypes",
            self._functional_path("test_sex", f"geno_file-{suffix}.txt"),
            "-pedigree",
            self._functional_path("test_sex", f"ped_file-{suffix}.txt"),
            "-ped_only",
            "-x_chr",
            "-phase_output",
            "-out",
            self._output_prefix(out_name),
        ]

        alphaimpute2.main(argv=argv)
        self._assert_output_files_exist(out_name, ["genotypes", "haplotypes"])

        genotypes = np.array(
            read_file(self._output_file(out_name, "genotypes")), dtype=str
        )
        haplotypes = np.array(
            read_file(self._output_file(out_name, "haplotypes")), dtype=str
        )

        true_genotypes = np.array(
            read_file(
                self._functional_path("test_sex", f"true-sex.{suffix}.genotypes")
            ),
            dtype=str,
        )
        true_haplotypes = np.array(
            read_file(
                self._functional_path("test_sex", f"true-sex.{suffix}.haplotypes")
            ),
            dtype=str,
        )

        geno_vals = genotypes[:, 1:].astype(float)
        true_geno_vals = true_genotypes[:, 1:].astype(float)

        hap_vals = haplotypes[:, 1:].astype(float)
        true_hap_vals = true_haplotypes[:, 1:].astype(float)

        assert np.sum(np.abs(geno_vals - true_geno_vals)) <= 2, (
            f"[{suffix}] Genotypes differ from truth\n"
            f"Total diff: {np.sum(np.abs(geno_vals - true_geno_vals))}"
        )

        assert np.sum(np.abs(hap_vals - true_hap_vals)) <= 2, (
            f"[{suffix}] Haplotypes differ from truth\n"
            f"Total diff: {np.sum(np.abs(hap_vals - true_hap_vals))}"
        )
