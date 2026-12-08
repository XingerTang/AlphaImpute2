from src.accuracy_core import (
    DEFAULT_OUTPUT_ROOT,
    DEFAULT_REPORT_PATH,
    PIPELINE_METHODS,
    prepare_report,
    read_simulation_parameters,
    run_accuracy_case,
    sim_path as default_sim_path,
)


def run_sex_accuracy_suite(
    methods=PIPELINE_METHODS,
    report_path=DEFAULT_REPORT_PATH,
    output_root=DEFAULT_OUTPUT_ROOT,
):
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
            x_chr=True,
        )


if __name__ == "__main__":
    run_sex_accuracy_suite()
