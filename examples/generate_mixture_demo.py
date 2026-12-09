"""Generate synthetic inputs and a complete mixture-analysis export."""

import argparse
import json
from pathlib import Path

from electrochemical_methods.Analysis_Mixture import fit_mixture, load_traces, save_mixture, write_demo


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("output/mixture-demo"))
    options = parser.parse_args()
    paths = write_demo(options.output / "inputs")
    result = fit_mixture(
        load_traces(paths["reference_a_50uM"])[0], load_traces(paths["reference_b_50uM"])[0],
        load_traces(paths["mixture_30uM_A_70uM_B"])[0], load_traces(paths["blank"])[0],
        names=("Compound A", "Compound B"), reference_concentrations=(50, 50),
        conditions="SYNTHETIC EXAMPLE: known 30 µM A + 70 µM B; 50 µM references; not experimental measurements",
    )
    exported = save_mixture(result, options.output / "synthetic-mixture-fit.xlsx")
    expected = {"synthetic": True, "concentration_unit": "µM", "reference_concentrations": [50, 50],
                "mixture_concentrations": [30, 70], "random_seed": 42}
    (options.output / "expected.json").write_text(json.dumps(expected, indent=2) + "\n", encoding="utf-8")
    print(result.components[["Compound", "Estimated concentration (linear response assumed)"]].to_string(index=False))
    for path in exported:
        print(path.resolve())


if __name__ == "__main__":
    main()
