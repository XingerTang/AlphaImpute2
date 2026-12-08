.. _testing-and-profiling:

Testing and profiling
=====================

Before committing code changes, run the tests and checks against a package built
from your modified source.

This page collects the common checks used during |Software| development: the regular ``pytest`` suite,
accuracy benchmark, and profiling and coverage checks.

``pytest`` suite
~~~~~~~~~~~~~~~~

The ``pytest`` suite is ran automatically on the GitHub Actions CI for every pull request, 
but it is recommended to run the tests locally before committing code changes.

Install test dependencies
-------------------------

Install ``pytest`` and ``pytest-benchmark`` before running the test suite.
For more background, see the `pytest documentation
<https://docs.pytest.org/en/stable/getting-started.html>`_ and the
`pytest-benchmark documentation
<https://pytest-benchmark.readthedocs.io/en/latest/installation.html>`_.

.. code-block:: bash

    pip install pytest
    pip install pytest-benchmark

Build and reinstall the modified package
----------------------------------------

Run tests against the package built from your current source tree.
This is required for the ``tests/accuracy_tests/run_accu_test.py`` as 
it runs the tests on the built package rather than the source code.

.. code-block:: bash

    python -m build
    python -m pip uninstall AlphaImpute2 -y
    python -m pip install dist/AlphaImpute2-*.whl

For more detail on building a local distribution, see :doc:`get_started`.

Run the ``pytest`` suite
------------------------

From the repository root, run:

.. code-block:: bash

    pytest

If the tests pass, the beginning of the output should look similar to this:

.. code-block:: 
    ========================================== test session starts ==========================================
    platform darwin -- Python 3.11.18, pytest-9.2.0, pluggy-1.7.0
    benchmark: 5.3.1 (defaults: timer=time.perf_counter disable_gc=False min_rounds=5 min_time=0.000005 max_time=1.0 calibration_precision=10 warmup=False warmup_iterations=100000)
    rootdir: /Users/s2186420/AlphaImpute2
    configfile: pyproject.toml
    plugins: benchmark-5.3.1
    collected 10 items

    tests/accuracy_tests/run_accu_test.py ...                                                         [ 30%]
    tests/functional_tests/run_func_test.py .......                                                   [100%]
    ...

Run a targeted functional test
------------------------------

To run one functional test, provide the pytest node id. For example, to run
``test_basic``:

.. code-block:: bash

    pytest tests/functional_tests/run_func_test.py::TestClass::test_basic

Inspect failed tests and printed output
---------------------------------------

When a test fails and you need to inspect printed output, add ``-s``:

.. code-block:: bash

    pytest -s

Run accuracy benchmarks
~~~~~~~~~~~~~~~~~~~~~~~

In addition to running ``pytest``, you can run the full accuracy benchmark suite. 
This is useful when you want to compare the impact of a
new change on accuracy and runtime across the configured benchmark cases in detail.

From the repository root, run:

.. code-block:: python

    from src.accuracy_runner import run_full_accuracy_suite

    run_full_accuracy_suite(run_name="benchmark")

This writes outputs under ``tests/accuracy_tests/outputs_benchmark`` and writes
an accuracy report to
``tests/accuracy_tests/reports_benchmark/accu_report.txt``.

The report is a comma-separated text file with records in the form
``file_name,label,metric_name,value``. For most accuracy metrics, ``value``
contains the population metric followed by the metrics for generations 1 to 5.
Runtime is written separately as
``runtime,<label>,elapsed_seconds,<seconds>``.

Here is an example of the first 3 lines of the accuracy report:

.. code-block:: text

    runtime,pop_only,elapsed_seconds,24.861033124965616
    genotypes,pop_only,marker_corr,['0.953', '0.946', '0.966', '0.97', '0.963', '0.925']
    genotypes,pop_only,ind_corr,['0.981', '0.977', '0.985', '0.987', '0.984', '0.97']

The accuracy report would have more than a hundred lines and could be difficult to read in a text editor. 
You can visualise the report with the
``create_accuracy_report_visualizations`` function described below.

It is recommended to save a copy of the accuracy report before the change and after the change, 
and compare them with the ``compare_reports`` function described below.

Visualise accuracy reports
--------------------------

You can create plots from an accuracy report (``matplotlib.pyplot`` is required):

.. code-block:: python

    from src.accuracy_visualization import create_accuracy_report_visualizations

    create_accuracy_report_visualizations(
        "tests/accuracy_tests/reports_benchmark/accu_report.txt",
        "tests/accuracy_tests/reports_benchmark/plots",
    )

By default, this creates plots for ``marker_corr``, ``abs_diff``, and
``correct_rate``, together with a separate runtime plot. To focus on a different
set of metrics or methods, pass explicit selections:

.. code-block:: python

    create_accuracy_report_visualizations(
        "tests/accuracy_tests/reports_benchmark/accu_report.txt",
        "tests/accuracy_tests/reports_benchmark/plots",
        metric_names=("marker_corr", "switch_error_rate", "phase_error_rate"),
        labels=("pop_only", "ped_only", "combined"),
    )

These plots are intended as a development aid before opening a pull request.

Compare accuracy reports
------------------------

After you have a baseline report and a report from your modified code, 
you can use the ``compare_reports`` function to compare them. 
The comparison highlights changes in runtime and accuracy, 
and can show whether differences are concentrated in
particular generations.

You can compare two accuracy reports with the
``compare_reports`` function by running the following 
code from the repository root:

.. code-block:: python

    from src.accuracy_report_comparison import compare_reports
    compare_reports()

It by default compares the two reports ``accu_report.txt`` (at root of the repository)
and ``tests/accuracy_tests/reports_benchmark/accu_report.txt``, but you 
can pass explicit paths to the two reports to compare with the arguments
``baseline_report_path`` and ``current_report_path``.

An example output of the comparison is:

.. code-block:: python

    TODO: Add example output of compare_reports

You can pass the ``output_path`` argument to save the comparison results to a CSV file.

Profiling and coverage
~~~~~~~~~~~~~~~~~~~~~~

Profiling is useful when you need to identify performance bottlenecks.

Memory profiling
----------------

For memory profiling, create a small temporary Python driver ``benchmark_memray.py``
that runs the workflow you want to inspect. For example:

.. code-block:: python

    from src.accuracy_runner import run_full_accuracy_suite

    run_full_accuracy_suite(run_name="benchmark")

Save the driver outside version control, or remove it after profiling. Then run
it with `memray <https://github.com/bloomberg/memray>`_:

.. code-block:: bash

    python -m pip install memray
    memray run benchmark_memray.py

This creates a ``.bin`` memory profile file. Inspect it by generating a
flamegraph:

.. code-block:: bash

    memray flamegraph memray-*.bin

This generates an HTML file that you can open in a browser to inspect memory
usage.

Runtime profiling
-----------------

For line-wise runtime profiling, create a small temporary Python driver with
`line_profiler <https://kernprof.readthedocs.io/en/latest/>`_. Add the functions
you want to inspect, then run one direct benchmark case inside the profiler:

.. code-block:: python

    import contextlib
    import io
    import tempfile

    from line_profiler import LineProfiler

    from src.accuracy_core import (
        generate_argv,
        sim_path,
        warmup_alphaimpute2_direct,
    )
    from src.alphaimpute2 import alphaimpute2
    from src.alphaimpute2.Imputation import Heuristic_Peeling


    def unwrap(fn):
        return getattr(fn, "__wrapped__", fn)


    lp = LineProfiler()

    for fn in [
        Heuristic_Peeling.runHeuristicPeeling,
        Heuristic_Peeling.run_peeling_cycles_autosome,
        alphaimpute2.main,
    ]:
        lp.add_function(unwrap(fn))

    with tempfile.TemporaryDirectory(prefix="alphaimpute2-line-profile-") as output_path:
        argv = generate_argv(
            sim_path(),
            "combined",
            output_path,
            x_chr=False,
        )

        with contextlib.redirect_stdout(io.StringIO()):
            warmup_alphaimpute2_direct(argv, output_path=output_path)

        with lp:
            alphaimpute2.main(argv)

    lp.print_stats()

Save this driver outside version control, or remove it after profiling. If the
temporary file is named ``line_profile.py``, run:

.. code-block:: bash

    pip install line_profiler
    python line_profile.py

To keep a reference profile for later comparison, redirect the output to a text
file with a descriptive name:

.. code-block:: bash

    python line_profile.py > before_change_line_profile.txt

Test coverage
-------------

Coverage can be collected with `coverage <https://coverage.readthedocs.io/en/latest/>`_:

.. code-block:: bash

    python -m pip install coverage
    coverage run -m pytest tests/functional_tests
    coverage report

To generate an HTML coverage report, run:

.. code-block:: bash

    coverage html

.. note::

    Coverage reports cannot identify time spent inside JIT-compiled code paths,
    so use them for test reachability rather than performance analysis.
