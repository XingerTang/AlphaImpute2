import pytest

from src.accuracy_core import PIPELINE_METHODS, run_accuracy_case


@pytest.mark.parametrize("method", PIPELINE_METHODS)
def test_accu(
    get_params,
    method,
    sim_path,
    accuracy_report_path,
    benchmark,
):
    run_accuracy_case(
        get_params,
        method,
        sim_path,
        report_path=accuracy_report_path,
        benchmark=benchmark,
    )
