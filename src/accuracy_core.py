import os
import shutil
import subprocess
import time

from alphaimpute2 import alphaimpute2


ACCURACY_TEST_ROOT = os.path.join("tests", "accuracy_tests")
DEFAULT_SIM_PATH = os.path.join(ACCURACY_TEST_ROOT, "sim_for_alphapeel_accu_test")
DEFAULT_OUTPUT_ROOT = os.path.join(ACCURACY_TEST_ROOT, "outputs")
DEFAULT_REPORT_PATH = os.path.join(ACCURACY_TEST_ROOT, "accu_report.txt")
SIMULATION_PARAMETER_PATH = os.path.join(
    ACCURACY_TEST_ROOT, "simulation_parameters.txt"
)

PIPELINE_METHODS = ("pop_only", "ped_only", "combined")
ACCURACY_REPORT_VALUE_NAMES = (
    "population",
    "generation_1",
    "generation_2",
    "generation_3",
    "generation_4",
    "generation_5",
)
DEFAULT_VISUALIZATION_METRICS = ("marker_corr", "abs_diff", "correct_rate")


def ensure_directory(path):
    os.makedirs(path, exist_ok=True)


def read_simulation_parameters(param_file=SIMULATION_PARAMETER_PATH):
    with open(param_file, "r") as file:
        sim_params = [line.strip().split() for line in file]

    params = {}
    for param_name, param_value in sim_params:
        params[param_name] = float(param_value)

    return params


def sim_path():
    return DEFAULT_SIM_PATH


def prepare_path(output_path):
    """
    Prepare an empty output folder
    """
    if os.path.exists(output_path):
        shutil.rmtree(output_path)

    os.makedirs(output_path)


def prepare_report(report_path):
    os.makedirs(os.path.dirname(report_path), exist_ok=True)
    with open(report_path, "w"):
        pass


def generate_output_path(name, output_root=DEFAULT_OUTPUT_ROOT):
    return os.path.join(output_root, name)


def generate_command(
    sim_path,
    method,
    output_path,
    x_chr=False,
):
    command = "AlphaImpute2 "

    arguments = {
        "cycles": "5",
        "maxthreads": "6",
        "phase_output": None,
        "seg_output": None,
    }
    if x_chr:
        command += "-x_chr "
        input_file = {"pedigree": "X_chr_ped_file"}
        input_file["genotypes"] = "X_chr_geno_file"
    else:
        input_file = {
            "pedigree": "pedigree",
            "genotypes": "genotypes",
        }

    if method in ["pop_only", "combined"]:
        arguments["hd_threshold"] = "0.8"

    if method in ["pop_only", "ped_only"]:
        command += f"-{method} "

    for argu in input_file.keys():
        command += f"-{argu} {os.path.join(sim_path, f'{input_file[argu]}.txt')} "

    for key, value in arguments.items():
        if value is not None:
            command += f"-{key} {value} "
        else:
            command += f"-{key} "

    command += f"-out {os.path.join(output_path, 'test')}"

    return command


def generate_argv(
    sim_path,
    method,
    output_path,
    x_chr=False,
):
    argv = []

    arguments = {
        "cycles": "5",
        "maxthreads": "6",
        "phase_output": None,
        "seg_output": None,
    }
    if x_chr:
        argv.append("-x_chr")
        input_file = {"pedigree": "X_chr_ped_file"}
        input_file["genotypes"] = "X_chr_geno_file"
    else:
        input_file = {
            "pedigree": "pedigree",
            "genotypes": "genotypes",
        }

    if method in ["pop_only", "combined"]:
        arguments["hd_threshold"] = "0.8"

    if method in ["pop_only", "ped_only"]:
        argv.append(f"-{method}")

    for argu in input_file.keys():
        argv.extend([f"-{argu}", os.path.join(sim_path, f"{input_file[argu]}.txt")])

    for key, value in arguments.items():
        argv.append(f"-{key}")
        if value is not None:
            argv.append(value)

    argv.extend(["-out", os.path.join(output_path, "test")])

    return argv


def run_command(command, output_path):
    exit_code = subprocess.run(command, shell=True).returncode
    outputs = [
        os.path.join(output_path, file_name)
        for file_name in os.listdir(output_path)
        if file_name.startswith("test.")
    ]
    assert exit_code == 0, (
        f"AlphaImpute2 failed with exit code {exit_code}; "
        f"command: {command}; outputs: {outputs}"
    )


def run_alphaimpute2_direct(argv):
    alphaimpute2.main(argv=argv)


def warmup_alphaimpute2_direct(argv, output_path=None):
    run_alphaimpute2_direct(argv)
    if output_path is not None:
        prepare_path(output_path)


def benchmark_alphaimpute2_direct(argv):
    start_time = time.perf_counter()
    run_alphaimpute2_direct(argv)

    return time.perf_counter() - start_time


def get_accuracy_case_name(method, x_chr=False):
    name_parts = []
    if x_chr:
        name_parts.append("x_chr")
    name_parts.append(method)
    return "_".join(name_parts)


def run_accuracy_case(
    get_params,
    method,
    sim_path,
    report_path=DEFAULT_REPORT_PATH,
    output_root=DEFAULT_OUTPUT_ROOT,
    benchmark=None,
    x_chr=False,
    direct=False,
):
    name = get_accuracy_case_name(method, x_chr=x_chr)
    output_path = generate_output_path(name, output_root=output_root)
    prepare_path(output_path)

    command = generate_command(sim_path, method, output_path, x_chr=x_chr)
    argv = generate_argv(sim_path, method, output_path, x_chr=x_chr)

    if direct:
        if benchmark is None:
            elapsed_time = benchmark_alphaimpute2_direct(argv)
            with open(report_path, "a") as file_out:
                file_out.write(f"runtime,{name},elapsed_seconds,{elapsed_time}\n")
        else:
            benchmark(argv, output_path, report_path, name)
    elif benchmark is None:
        start_time = time.perf_counter()
        run_command(command, output_path)
        elapsed_time = time.perf_counter() - start_time
        with open(report_path, "a") as file_out:
            file_out.write(f"runtime,{name},elapsed_seconds,{elapsed_time}\n")
    else:
        benchmark(run_command, command, output_path)

    from src.accuracy_assessment import (  # pylint: disable=import-outside-toplevel
        AssessmentContext,
        assess_accuracy,
    )

    with open(report_path, "a") as file_out:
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
