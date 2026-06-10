import importlib
import sys
from pathlib import Path


def _with_src_on_path():
    src_path = str(Path(__file__).resolve().parents[1] / "src")
    if src_path not in sys.path:
        sys.path.insert(0, src_path)


def test_lowercase_package_importable():
    _with_src_on_path()
    package = importlib.import_module("sctopppy")
    assert package is not None


def test_lowercase_package_exports_core_api():
    _with_src_on_path()
    package = importlib.import_module("sctopppy")

    assert "toppFun" in package.__all__
    assert "toppfun" in package.__all__
    assert "gene_lookup" in package.__all__
    assert "ToppFunAPI" in package.__all__

    assert callable(package.toppFun)
    assert callable(package.toppfun)
    assert callable(package.gene_lookup)
    assert callable(package.ToppFunAPI)
