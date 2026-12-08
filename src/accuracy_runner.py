from src.accuracy_core import (
    ACCURACY_TEST_ROOT,
    DEFAULT_OUTPUT_ROOT,
    DEFAULT_REPORT_PATH,
    PIPELINE_METHODS,
    benchmark_alphaimpute2_direct,
    generate_argv,
    get_accuracy_case_name,
    prepare_report,
    read_simulation_parameters,
    run_accuracy_case,
    sim_path as default_sim_path,
    warmup_alphaimpute2_direct,
)


def _run_named_accuracy_suite(
    run_name=None,
    include_x_chr=False,
    methods=PIPELINE_METHODS,
):
    if run_name is None:
        output_root = DEFAULT_OUTPUT_ROOT
        report_path = DEFAULT_REPORT_PATH
    else:
        output_root = f"{DEFAULT_OUTPUT_ROOT}_{run_name}"
        report_path = f"{ACCURACY_TEST_ROOT}/reports_{run_name}/accu_report.txt"

    prepare_report(report_path)
    params = read_simulation_parameters()
    simulation_path = default_sim_path()

    for method in methods:
        run_accuracy_case(
            params,
            method,
            simulation_path,
            report_path=report_path,
            output_root=output_root,
        )

    if include_x_chr:
        for method in methods:
            run_accuracy_case(
                params,
                method,
                simulation_path,
                report_path=report_path,
                output_root=output_root,
                x_chr=True,
            )


def run_pipeline_accuracy_suite(run_name=None):
    _run_named_accuracy_suite(run_name=run_name)


def run_full_accuracy_suite(run_name="benchmark"):
    if run_name == "benchmark":
        _run_full_accuracy_benchmark_suite(run_name=run_name)
    else:
        _run_named_accuracy_suite(run_name=run_name, include_x_chr=True)


def _run_full_accuracy_benchmark_suite(run_name="benchmark"):
    if run_name == "test_accu":
        raise ValueError("Direct accuracy suite run_name must not be 'test_accu'.")

    output_root = f"{DEFAULT_OUTPUT_ROOT}_{run_name}"
    report_path = f"{ACCURACY_TEST_ROOT}/reports_{run_name}/accu_report.txt"

    prepare_report(report_path)
    params = read_simulation_parameters()
    simulation_path = default_sim_path()

    tinypeel_direct_is_warmed_up = False

    for x_chr in [False, True]:
        for method in PIPELINE_METHODS:
            name = get_accuracy_case_name(method, x_chr=x_chr)
            output_path = f"{output_root}/{name}"
            argv = generate_argv(simulation_path, method, output_path, x_chr=x_chr)

            if not tinypeel_direct_is_warmed_up:
                warmup_alphaimpute2_direct(argv, output_path=output_path)
                tinypeel_direct_is_warmed_up = True

            run_accuracy_case(
                params,
                method,
                simulation_path,
                report_path=report_path,
                output_root=output_root,
                benchmark=lambda argv, _output_path, report_path, name, expected_argv=argv: _benchmark_direct_case(
                    argv, report_path, name
                ),
                x_chr=x_chr,
                direct=True,
            )


def _benchmark_direct_case(argv, report_path, name):
    elapsed_time = benchmark_alphaimpute2_direct(argv)
    with open(report_path, "a") as file_out:
        file_out.write(f"runtime,{name},elapsed_seconds,{elapsed_time}\n")
