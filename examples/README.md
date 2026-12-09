# Synthetic examples

All inputs in `mixture/` are generated data. They are not measurements of
4-OH-PLA, ILA or another real sample.

| File | Meaning |
| --- | --- |
| `reference_a_50uM.csv` | Pure Compound A at a simulated 50 µM, including background |
| `reference_b_50uM.csv` | Pure Compound B at a simulated 50 µM, including background |
| `mixture_30uM_A_70uM_B.csv` | 30 µM A + 70 µM B, including background and fixed-seed noise |
| `blank.csv` | The shared simulated background |
| `expected.json` | Ground-truth concentrations and random seed |

In **Mixture Analysis**, import the corresponding four files, enter reference
concentrations of 50 and 50 µM, use **Measured blank**, and fit. Expect about
30.1 µM A and 69.9 µM B. Apex signal shares are approximately 16% and 84%,
demonstrating that signal share and molar share differ.

The built-in **Load synthetic example** button generates the same scenario.

From an installed checkout, regenerate complete results with:

```text
python examples/generate_mixture_demo.py
```

Regenerate the checked-in CSVs and documentation illustrations with:

```text
python examples/build_docs_assets.py
```

Generated workbooks and PDF/PNG exports are placed in ignored `output/` folders.
Only the selected synthetic inputs and documentation illustrations are committed.
