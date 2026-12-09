"""Headless regression checks for the desktop analysis updates.

These synthetic signals check data handling and output behavior; they do not
validate the analysis methods against experimental measurements.
"""

import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from electrochemical_methods.Analysis_CV import Analysis_CV
from electrochemical_methods.Analysis_DPV import Analysis_DPV
from electrochemical_methods.Analysis_EIS import Analysis_EIS


class DesktopAnalysisTests(unittest.TestCase):
    def setUp(self):
        self.original_directory = Path.cwd()
        self.temporary_directory = tempfile.TemporaryDirectory()
        self.directory = Path(self.temporary_directory.name)
        os.chdir(self.directory)
        self.matplotlib_settings = matplotlib.rc_context()
        self.matplotlib_settings.__enter__()

    def tearDown(self):
        plt.close("all")
        self.matplotlib_settings.__exit__(None, None, None)
        os.chdir(self.original_directory)
        self.temporary_directory.cleanup()

    @staticmethod
    def cv_signal():
        forward = np.linspace(-0.5, 0.5, 81)
        backward = forward[::-1]
        potential = np.concatenate((forward, backward))
        current = 0.2 + 0.1 * potential
        current[:81] += 3.0 * np.exp(-((forward - 0.2) / 0.05) ** 2)
        current[81:] -= 2.0 * np.exp(-((backward + 0.2) / 0.05) ** 2)
        return pd.DataFrame({"potential": potential, "current": current})

    @staticmethod
    def eis_signal(negative_imaginary=False):
        real = np.linspace(1.05, 4.95, 81)
        imaginary = np.sqrt(4.0 - (real - 3.0) ** 2)
        if negative_imaginary:
            imaginary = -imaginary
        return pd.DataFrame({"real": real, "imaginary": imaginary})

    def assert_pdf(self, path):
        self.assertTrue(path.is_file())
        self.assertTrue(path.read_bytes().startswith(b"%PDF-"))

    def test_cv_uses_selected_columns_and_scan_without_saving_or_showing(self):
        signal = self.cv_signal()
        selected_scan = pd.DataFrame({
            "current": signal["current"],
            "scan": 1,
            "potential": signal["potential"],
        })
        ignored_scan = selected_scan.assign(scan=2, current=1000.0)
        data = pd.concat((ignored_scan, selected_scan), ignore_index=True)
        original = data.copy(deep=True)

        with patch.object(plt, "show") as show:
            result = Analysis_CV(
                data,
                values_row_start=1,
                potential_column=3,
                current_column=1,
                scan_column=2,
                scan_number=1,
                show_plot=False,
            )

        show.assert_not_called()
        pd.testing.assert_frame_equal(data, original)
        self.assertAlmostEqual(result["E_pa"], 0.2)
        self.assertAlmostEqual(result["E_pc"], -0.2)
        self.assertAlmostEqual(result["E_diff"], 0.4)
        self.assertAlmostEqual(result["raw_i_pa"], 3.22)
        self.assertAlmostEqual(result["raw_i_pc"], -1.82)
        self.assertAlmostEqual(result["i_pa"], result["raw_i_pa"] - result["baseline_pa"])
        self.assertAlmostEqual(result["i_pc"], result["raw_i_pc"] - result["baseline_pc"])
        np.testing.assert_allclose(result["ax"].lines[0].get_xdata(), signal["potential"])
        self.assertIsNone(result["plot_path"])
        self.assertEqual(list(self.directory.iterdir()), [])
        result["fig"].savefig(self.directory / "saved_later.pdf")
        self.assert_pdf(self.directory / "saved_later.pdf")

    def test_cv_headered_table_keeps_peak_indices_and_numeric_scan_labels(self):
        signal = self.cv_signal()
        baseline = Analysis_CV(signal, values_row_start=1, show_plot=False)
        headered = pd.concat((pd.DataFrame([["Potential", "Current"]]),
                              pd.DataFrame(signal.to_numpy())), ignore_index=True)
        result = Analysis_CV(headered, values_row_start=2, show_plot=False)
        for key in ("E_pa", "E_pc", "raw_i_pa", "raw_i_pc"):
            self.assertAlmostEqual(result[key], baseline[key])
        headered[2] = ["Scan"] + ["1"] * len(signal)
        selected = Analysis_CV(headered, values_row_start=2, scan_column=3,
                               scan_number=1, show_plot=False)
        self.assertAlmostEqual(selected["E_pa"], baseline["E_pa"])

    def test_cv_explicit_save_creates_directory_and_closes_unneeded_figure(self):
        destination = self.directory / "new" / "results"
        result = Analysis_CV(
            self.cv_signal(),
            values_row_start=1,
            saving_folder=destination,
            save_filename="chosen_cv.pdf",
            show_plot=False,
            return_fig=False,
        )
        self.assertEqual(Path(result["plot_path"]), destination / "chosen_cv.pdf")
        self.assert_pdf(destination / "chosen_cv.pdf")
        self.assertIsNone(result["fig"])
        self.assertIsNone(result["ax"])
        self.assertEqual(plt.get_fignums(), [])

    def test_cv_session_loads_values_arrays_without_boolean_array_conversion(self):
        # Importing the GUI module must not change this test's temporary folder.
        with patch("os.chdir"):
            from electrochemical_methods.EASI import CVApp

        path = self.directory / "values_session.pssession"
        session = {"Measurements": [{
            "Title": "CV measurement",
            "Curves": [{"Values": [
                {"Description": "Potential", "DataValues": [{"v": 0.0}, {"v": 0.1}, {"v": 0.2}]},
                {"Description": "Current", "DataValues": [{"v": 1.0}, {"v": 2.0}, {"v": 3.0}]},
            ]}],
        }]}
        path.write_text(json.dumps(session), encoding="utf-16")

        frames, labels = CVApp.load_pssession_cv(None, path)

        self.assertEqual(labels, ["CV measurement | curve 1"])
        self.assertEqual(len(frames), 1)
        np.testing.assert_allclose(frames[0]["Potential"], [0.0, 0.1, 0.2])
        np.testing.assert_allclose(frames[0]["Current"], [1.0, 2.0, 3.0])

    def test_eis_normalizes_negative_imaginary_data_and_returns_circle_fit(self):
        data = self.eis_signal(negative_imaginary=True).iloc[::-1].copy()
        original = data.copy(deep=True)
        with patch.object(plt, "show") as show:
            result = Analysis_EIS(data, values_row_start=1, show_plot=False)

        show.assert_not_called()
        pd.testing.assert_frame_equal(data, original)
        self.assertAlmostEqual(result["diameter"], 4.0)
        self.assertAlmostEqual(result["circle"]["x_start"], 1.0)
        self.assertAlmostEqual(result["circle"]["x_end"], 5.0)
        self.assertIsNone(result["linear"])
        lines = {line.get_label(): line for line in result["ax"].lines}
        self.assertIn("Semicircle fit", lines)
        np.testing.assert_allclose(lines["Data"].get_ydata(), self.eis_signal()["imaginary"])
        self.assertIsNone(result["plot_path"])
        self.assertEqual(list(self.directory.iterdir()), [])
        result["fig"].savefig(self.directory / "saved_eis_later.pdf")
        self.assert_pdf(self.directory / "saved_eis_later.pdf")

    def test_eis_reports_known_linear_tail_and_plots_both_fits(self):
        circle = self.eis_signal()
        tail_real = np.arange(5.45, 9.0, 0.5)
        tail_imaginary = circle["imaginary"].iloc[-1] + 3.0 * (tail_real - 4.95)
        data = pd.concat((circle, pd.DataFrame({
            "real": tail_real,
            "imaginary": tail_imaginary,
        })), ignore_index=True)

        result = Analysis_EIS(data, values_row_start=1, show_plot=False)

        self.assertAlmostEqual(result["diameter"], 4.0)
        self.assertAlmostEqual(result["linear"]["slope"], 3.0)
        self.assertAlmostEqual(result["linear"]["r2"], 1.0)
        self.assertEqual(
            {line.get_label() for line in result["ax"].lines},
            {"Data", "Semicircle fit", "Linear tail fit"},
        )

    def test_eis_explicit_save_creates_directory_and_closes_unneeded_figure(self):
        destination = self.directory / "new" / "results"
        result = Analysis_EIS(
            self.eis_signal(),
            values_row_start=1,
            saving_folder=destination,
            save_filename="chosen_eis.pdf",
            show_plot=False,
            return_fig=False,
        )
        self.assertEqual(Path(result["plot_path"]), destination / "chosen_eis.pdf")
        self.assert_pdf(destination / "chosen_eis.pdf")
        self.assertIsNone(result["fig"])
        self.assertIsNone(result["ax"])
        self.assertEqual(plt.get_fignums(), [])

    def test_eis_rejects_too_few_points_for_circle_fit(self):
        with self.assertRaisesRegex(ValueError, "Not enough points for semicircle fit"):
            Analysis_EIS(self.eis_signal().iloc[:4], values_row_start=1, show_plot=False)

    def write_dpv_csv(self, voltage, current):
        path = self.directory / "synthetic_dpv.csv"
        rows = ["Synthetic session", "", "", "Metadata row: E1_HX_10uM_DPV", "", "V,µA"]
        rows.extend(f"{x:.8f},{y:.8f}" for x, y in zip(voltage, current))
        path.write_text("\n".join(rows) + "\n", encoding="utf-16")
        return path

    def test_dpv_falls_back_to_maximum_for_peak_below_prominence_threshold(self):
        voltage = np.linspace(0.0, 1.0, 101)
        current = 0.02 * np.exp(-((voltage - 0.5) / 0.07) ** 2)
        path = self.write_dpv_csv(voltage, current)

        with self.assertWarnsRegex(RuntimeWarning, "only 1 concentration point"):
            result = Analysis_DPV(path)

        self.assertEqual(len(result["results"]), 1)
        peak = result["results"][0]
        self.assertAlmostEqual(peak["Peak Voltage"], 0.5, delta=0.01)
        self.assertGreater(peak["Adjusted Peak Current"], 0.0)
        self.assertEqual(peak["Analytes"], "HX")

    def test_dpv_window_fallback_finds_weak_peak_instead_of_strong_peak_outside(self):
        voltage = np.linspace(0.0, 1.0, 101)
        current = np.exp(-((voltage - 0.3) / 0.04) ** 2)
        current += 0.02 * np.exp(-((voltage - 0.7) / 0.04) ** 2)
        path = self.write_dpv_csv(voltage, current)

        with self.assertWarnsRegex(RuntimeWarning, "only 1 concentration point"):
            result = Analysis_DPV(path, peak_regions={"HX": [(0.65, 0.75)]})

        self.assertEqual(len(result["results"]), 1)
        self.assertAlmostEqual(result["results"][0]["Peak Voltage"], 0.7, delta=0.02)

    def test_dpv_global_window_keys_filter_all_analytes(self):
        voltage = np.linspace(0.0, 1.0, 101)
        current = np.exp(-((voltage - 0.3) / 0.04) ** 2)
        current += 0.6 * np.exp(-((voltage - 0.7) / 0.04) ** 2)
        path = self.write_dpv_csv(voltage, current)

        for key in ("ALL", "*", "GLOBAL"):
            with self.subTest(key=key):
                with self.assertWarnsRegex(RuntimeWarning, "only 1 concentration point"):
                    result = Analysis_DPV(path, peak_regions={key: [(0.65, 0.75)]})
                self.assertEqual(len(result["results"]), 1)
                self.assertAlmostEqual(result["results"][0]["Peak Voltage"], 0.7, delta=0.02)


if __name__ == "__main__":
    unittest.main()
