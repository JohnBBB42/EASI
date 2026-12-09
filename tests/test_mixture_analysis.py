"""Synthetic checks of mixture recovery, ambiguity, imports and exported results."""

import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
import pandas as pd

try:
    from electrochemical_methods.Analysis_Mixture import Trace, fit_mixture, load_traces, save_mixture, write_demo
except ModuleNotFoundError:
    from Analysis_Mixture import Trace, fit_mixture, load_traces, save_mixture, write_demo


class MixtureAnalysisTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.directory = Path(self.temporary.name)
        self.x = np.linspace(0.20, 0.65, 151)
        self.a = 2 * np.exp(-0.5 * ((self.x - 0.395) / 0.035) ** 2)
        self.b = 3.2 * np.exp(-0.5 * ((self.x - 0.435) / 0.045) ** 2)
        self.blank = 0.15 + 0.4 * (self.x - self.x[0])

    def tearDown(self):
        self.temporary.cleanup()

    def fit(self, ca=0.6, cb=1.4, noise=None, **options):
        mixture = ca * self.a + cb * self.b + self.blank
        if noise is not None:
            mixture += noise
        return fit_mixture(Trace(self.x, self.a + self.blank), Trace(self.x, self.b + self.blank),
                           Trace(self.x, mixture), Trace(self.x, self.blank), **options)

    def test_exact_mixture_recovers_concentrations_and_signal_fractions(self):
        result = self.fit(reference_concentrations=(50, 50))
        np.testing.assert_allclose(result.components["Scale"], [0.6, 1.4], atol=1e-10)
        np.testing.assert_allclose(result.components["Estimated concentration (linear response assumed)"], [30, 70], atol=1e-8)
        self.assertAlmostEqual(result.components["Apex signal (%)"].sum(), 100)
        self.assertAlmostEqual(result.components["Integrated signal (%)"].sum(), 100)
        self.assertLess(result.components.iloc[0]["Apex signal (%)"], 20)
        self.assertNotAlmostEqual(result.components.iloc[0]["Apex signal (%)"], 30)
        np.testing.assert_allclose(result.curves["Total fit (µA)"],
                                   result.curves["Possible A contribution (µA)"] + result.curves["Possible B contribution (µA)"])
        self.assertLess(result.diagnostics["RMSE (µA)"], 1e-10)

    def test_known_ratios_and_single_compound_do_not_force_two_components(self):
        for a, b in ((0, 1), (1, 0), (0.2, 2), (2, 0.2), (1, 1)):
            with self.subTest(a=a, b=b):
                result = self.fit(a, b, bootstrap_samples=0)
                np.testing.assert_allclose(result.components["Scale"], [a, b], atol=1e-10)

    def test_noise_intervals_are_repeatable_and_not_presented_as_calibration(self):
        noise = np.random.default_rng(42).normal(0, 0.018, self.x.size)
        first = self.fit(noise=noise, reference_concentrations=(50, 50))
        second = self.fit(noise=noise, reference_concentrations=(50, 50))
        pd.testing.assert_frame_equal(first.components, second.components)
        np.testing.assert_allclose(first.components["Scale"], [0.6, 1.4], atol=0.01)
        self.assertTrue((first.components["Scale 95% high"] > first.components["Scale 95% low"]).all())
        self.assertIn("fixed", first.notes[0])
        self.assertIn("calibration uncertainty", first.notes[0])

    def test_identical_references_withhold_molecular_estimates_despite_perfect_fit(self):
        result = fit_mixture(Trace(self.x, self.a), Trace(self.x, self.a * 2),
                             Trace(self.x, self.a * 3), background="none")
        self.assertFalse(result.separable)
        self.assertEqual(result.diagnostics["Status"], "Unresolved")
        self.assertTrue(result.components["Apex signal (%)"].isna().all())
        self.assertTrue(result.components["Scale"].isna().all())
        self.assertLess(result.diagnostics["RMSE (µA)"], 1e-10)

    def test_nearly_identical_references_are_also_flagged(self):
        near = 2 * np.exp(-0.5 * ((self.x - 0.3951) / 0.035) ** 2)
        result = fit_mixture(Trace(self.x, self.a), Trace(self.x, near),
                             Trace(self.x, self.a + near), background="none")
        self.assertGreater(result.diagnostics["Normalized condition number"], 30)
        self.assertFalse(result.separable)

    def test_incompatible_signal_flags_model_mismatch(self):
        result = self.fit(noise=np.sin(np.linspace(0, 15, self.x.size)))
        self.assertGreater(result.diagnostics["Relative curve error"], 0.10)
        self.assertEqual(result.diagnostics["Status"], "Caution")

    def test_blank_mixture_has_no_reported_percentages(self):
        result = self.fit(0, 0)
        self.assertFalse(result.separable)
        self.assertTrue(result.components["Integrated signal (%)"].isna().all())

    def test_already_corrected_inputs_and_distinct_grids(self):
        reference_x = np.linspace(0.15, 0.70, 551)
        a = np.interp(reference_x, self.x, self.a)
        b = np.interp(reference_x, self.x, self.b)
        result = fit_mixture(Trace(reference_x, a), Trace(reference_x, b),
                             Trace(self.x, self.a + 2 * self.b), background="none", bootstrap_samples=0)
        np.testing.assert_allclose(result.components["Scale"], [1, 2], atol=1e-9)

    def test_endpoint_background_preserves_known_mixture(self):
        result = self.fit(background="endpoints", bootstrap_samples=0)
        np.testing.assert_allclose(result.components["Scale"], [0.6, 1.4], atol=1e-9)

    def test_no_extrapolation_and_invalid_inputs(self):
        with self.assertRaisesRegex(ValueError, "shared data coverage"):
            self.fit(potential_range=(0, 0.8))
        with self.assertRaisesRegex(ValueError, "eight"):
            self.fit(potential_range=(0.3, 0.31))
        with self.assertRaisesRegex(ValueError, "measured blank"):
            fit_mixture(Trace(self.x, self.a), Trace(self.x, self.b), Trace(self.x, self.a + self.b))
        with self.assertRaisesRegex(ValueError, "Reference concentrations"):
            self.fit(reference_concentrations=(-5, 50))
        with self.assertRaisesRegex(ValueError, "different compound names"):
            self.fit(names=("same", "same"))
        with self.assertRaisesRegex(ValueError, "repeated potentials"):
            Trace([0, 0, 1], [1, 2, 3])

    def test_header_units_are_converted_and_text_rows_skipped(self):
        path = self.directory / "amperes.csv"
        path.write_text("Potential (mV),Current (A)\n200,0.000002\n300,0.000003\n400,0.000004\n", encoding="utf-8")
        trace = load_traces(path)[0]
        np.testing.assert_allclose(trace.potential, [0.2, 0.3, 0.4])
        np.testing.assert_allclose(trace.current, [2, 3, 4])

    def test_missing_values_before_header_do_not_hide_units(self):
        path = self.directory / "missing.csv"
        path.write_text("nan,nan\nPotential (mV),Current (A)\n200,0.000002\n300,0.000003\n400,0.000004\n", encoding="utf-8")
        trace = load_traces(path)[0]
        np.testing.assert_allclose(trace.potential, [0.2, 0.3, 0.4])
        np.testing.assert_allclose(trace.current, [2, 3, 4])

    def test_identity_follows_references_when_potential_order_is_reversed(self):
        result = fit_mixture(Trace(self.x, self.b), Trace(self.x, self.a),
                             Trace(self.x, 0.6 * self.a + 1.4 * self.b), names=("B", "A"),
                             background="none", bootstrap_samples=0)
        self.assertEqual(result.components["Compound"].tolist(), ["B", "A"])
        np.testing.assert_allclose(result.components["Scale"], [1.4, 0.6], atol=1e-10)

    def test_semicolon_decimal_comma_utf16_and_alternate_columns(self):
        path = self.directory / "decimal.csv"
        path.write_text("Sample;E/V;i/uA\na;0,2;2,1\nb;0,3;3,1\nc;0,4;4,1\n", encoding="utf-16")
        trace = load_traces(path, potential_column=2, current_column=3)[0]
        np.testing.assert_allclose(trace.potential, [0.2, 0.3, 0.4])
        np.testing.assert_allclose(trace.current, [2.1, 3.1, 4.1])

    def test_excel_import(self):
        path = self.directory / "curve.xlsx"
        pd.DataFrame({"Potential (V)": [0.2, 0.3, 0.4], "Current (nA)": [2000, 3000, 4000]}).to_excel(path, index=False)
        np.testing.assert_allclose(load_traces(path)[0].current, [2, 3, 4])

    def test_session_units_use_palmsens_type_instead_of_misleading_symbol(self):
        def axis(description, values, unit):
            return {"Description": description, "DataValues": [{"V": v} for v in values], "Unit": unit}

        xa = axis("potential", [200, 300, 400], {"Type": "PalmSens.Units.MilliVolt", "S": "V"})
        ya = axis("current", [2, 3, 4], {"Type": "PalmSens.Units.MicroAmpere", "S": "A"})
        session = {"Measurements": [{"Title": "DPV {test}", "Method": "METHOD_ID=dpv",
                                     "Curves": [{"XAxisDataArray": xa, "YAxisDataArray": ya}]}]}
        path = self.directory / "session.pssession"
        path.write_text("prefix\n" + json.dumps(session) + "\ntrailer", encoding="utf-16")
        trace = load_traces(path)[0]
        np.testing.assert_allclose(trace.current, [2, 3, 4])
        np.testing.assert_allclose(trace.potential, [0.2, 0.3, 0.4])

    def test_session_values_fallback(self):
        values = [{"Description": "potential", "DataValues": [0.2, 0.3, 0.4]},
                  {"Description": "current", "DataValues": [2, 3, 4]}]
        path = self.directory / "values.pssession"
        path.write_text(json.dumps({"Measurements": [{"Method": "DPV", "DataSet": {"Values": values}}]}))
        np.testing.assert_allclose(load_traces(path)[0].current, [2, 3, 4])

    def test_demo_and_workbook_export_include_auditable_curves_and_diagnostics(self):
        paths = write_demo(self.directory / "demo")
        result = fit_mixture(load_traces(paths["reference_a_50uM"])[0], load_traces(paths["reference_b_50uM"])[0],
                             load_traces(paths["mixture_30uM_A_70uM_B"])[0], load_traces(paths["blank"])[0],
                             reference_concentrations=(50, 50))
        output = save_mixture(result, self.directory / "fit.xlsx")
        for path in output:
            self.assertTrue(path.is_file())
        with pd.ExcelFile(output[0]) as book:
            self.assertEqual(book.sheet_names, ["Components", "Curves", "Diagnostics"])
        curves = pd.read_excel(output[0], sheet_name="Curves")
        np.testing.assert_allclose(curves["Corrected mixture (µA)"] - curves["Total fit (µA)"],
                                   curves["Residual measured minus fit (µA)"], atol=1e-12)
        self.assertTrue(output[1].read_bytes().startswith(b"\x89PNG"))
        self.assertTrue(output[2].read_bytes().startswith(b"%PDF-"))


if __name__ == "__main__":
    unittest.main()
