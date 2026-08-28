import re
from pathlib import Path

try:
    from importlib.metadata import PackageNotFoundError
    from importlib.metadata import version as package_version
except ImportError:
    PackageNotFoundError = Exception
    package_version = None


def _version_from_pyproject():
    pyproject_path = Path(__file__).parents[3] / "pyproject.toml"
    pyproject = pyproject_path.read_text()
    match = re.search(r'^version\s*=\s*"([^"]+)"', pyproject, re.MULTILINE)
    if match is None:
        raise RuntimeError(f"Could not find project version in {pyproject_path}")
    return match.group(1)


try:
    version = package_version("alphaimpute2")
except (PackageNotFoundError, TypeError):
    version = _version_from_pyproject()
