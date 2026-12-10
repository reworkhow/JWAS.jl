"""Run the Gaussian marker benchmarks with the established serial resource limits."""

from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import sys

PREVIOUS = Path(__file__).resolve().parents[2] / "2026-12-09-packed-bayesa-bayesb-bayesr" / "reproduce"
FAMILIES = ("BayesL", "RR-BLUP")


def previous_module(name):
    """Load a reproducer from the preceding benchmark in this checkout."""
    location = PREVIOUS / f"{name}.py"
    spec = spec_from_file_location(f"prior_benchmark_{name}", location)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


runner = previous_module("run")
DEFAULT_SEEDS = runner.DEFAULT_SEEDS
ROUTES = runner.ROUTES
read_fit = runner.read_fit


def main():
    runner.FAMILIES = FAMILIES
    # The shared runner chooses fit.jl adjacent to its entrypoint.
    runner.__file__ = str(Path(__file__).resolve())
    return runner.main()


if __name__ == "__main__":
    sys.exit(main())
