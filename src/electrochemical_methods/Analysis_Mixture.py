"""Reference-based separation of two overlapping, positive DPV responses.

Concentrations are optional single-reference estimates, conditional on linear,
additive responses under matching measurement conditions. This is not a chemical
identification method. Bootstrap intervals treat reference curves as fixed.
"""

from dataclasses import dataclass
from pathlib import Path
import csv
import io
import json
import re

import numpy as np
import pandas as pd
from scipy.optimize import nnls
from scipy.integrate import trapezoid


CURRENT_FACTORS = {"A": 1e6, "mA": 1e3, "uA": 1.0, "µA": 1.0, "nA": 1e-3, "pA": 1e-6}
POTENTIAL_FACTORS = {"V": 1.0, "mV": 1e-3}
INTERVAL_NOTE = (
    "95% residual block-bootstrap intervals; references are treated as fixed. "
    "Electrode, reference, blank and calibration uncertainty are not included."
)


@dataclass
class Trace:
    potential: np.ndarray
    current: np.ndarray
    label: str = "Curve"
    source: str = ""

    def __post_init__(self):
        x, y = np.asarray(self.potential, dtype=float), np.asarray(self.current, dtype=float)
        if x.ndim != 1 or y.ndim != 1 or x.size != y.size:
            raise ValueError(f"{self.label}: potential and current must be equal-length vectors.")
        keep = np.isfinite(x) & np.isfinite(y)
        order = np.argsort(x[keep])
        self.potential, self.current = x[keep][order].copy(), y[keep][order].copy()
        if self.potential.size < 3:
            raise ValueError(f"{self.label}: fewer than three finite data points.")
        if np.any(np.diff(self.potential) <= 0):
            raise ValueError(f"{self.label}: repeated potentials; select a single DPV sweep.")


def _number(value):
    return float(str(value).strip().replace("−", "-").replace(",", "."))


def _array(value):
    if isinstance(value, dict):
        value = value.get("DataValues", value.get("datavalues"))
    if not isinstance(value, list):
        return None
    return np.asarray([v.get("V", v.get("v")) if isinstance(v, dict) else v for v in value], dtype=float)


def _axis_unit(axis, kind, fallback):
    unit = axis.get("Unit", {}) if isinstance(axis, dict) else {}
    if isinstance(unit, str):
        unit = {"S": unit}
    typename = str(unit.get("Type", "")).lower()
    # PalmSens can label a MicroAmpere axis with S='A'; Type takes precedence.
    for token, name in (("microampere", "µA"), ("milliampere", "mA"),
                        ("nanoampere", "nA"), ("picoampere", "pA"), ("millivolt", "mV")):
        if token in typename:
            return name
    if typename.endswith(".ampere"):
        return "A"
    if typename.endswith(".volt"):
        return "V"
    symbol = str(unit.get("S", fallback)).replace("μ", "µ")
    choices = CURRENT_FACTORS if kind == "current" else POTENTIAL_FACTORS
    if symbol not in choices:
        raise ValueError(f"Unsupported {kind} unit: {symbol!r}.")
    return symbol


def _header_unit(header, choices, fallback):
    text = str(header).replace("μ", "µ")
    for unit in sorted(choices, key=len, reverse=True):
        if re.search(r"(?<![A-Za-zµ])" + re.escape(unit) + r"(?![A-Za-z])", text):
            return unit
    return fallback


def _read_text(path):
    data = Path(path).read_bytes()
    if data.startswith((b"\xff\xfe", b"\xfe\xff")):
        return data.decode("utf-16")
    if b"\x00" in data[:100]:
        return data.decode("utf-16-le")
    try:
        return data.decode("utf-8-sig")
    except UnicodeDecodeError:
        return data.decode("cp1252")


def load_traces(path, potential_column=1, current_column=2, potential_unit="V", current_unit="µA"):
    """Load DPV curves, converting all values to V and µA.

    CSV/Excel columns are 1-based. Text/header rows are skipped; recognized unit
    headers override the fallback units. Session files offer one trace per curve.
    """
    path = Path(path)
    if current_unit not in CURRENT_FACTORS or potential_unit not in POTENTIAL_FACTORS:
        raise ValueError("Select supported current and potential units.")
    if path.suffix.lower() == ".pssession":
        text = _read_text(path)
        start = text.find("{")
        if start < 0:
            raise ValueError("No JSON measurement data found in this session.")
        session, _ = json.JSONDecoder().raw_decode(text[start:])
        traces = []
        for measurement in session.get("Measurements", []):
            method = str(measurement.get("Method", ""))
            if method and not re.search(r"\bdpv\b|differential.?pulse", method, re.I):
                continue
            curves = measurement.get("Curves", []) or [{}]
            for index, curve in enumerate(curves):
                xa, ya = curve.get("XAxisDataArray", {}), curve.get("YAxisDataArray", {})
                x, y = _array(xa), _array(ya)
                raw = curve.get("RawDataArray", {})
                if x is None:
                    x = _array(raw.get("Potential", raw.get("X")))
                if y is None:
                    y = _array(raw.get("Current", raw.get("Y")))
                for container in (curve, measurement, measurement.get("DataSet", {})):
                    for axis in container.get("Values", []):
                        description = str(axis.get("Description", "")).lower()
                        if x is None and ("potential" in description or "voltage" in description):
                            x, xa = _array(axis), axis
                        if y is None and "current" in description:
                            y, ya = _array(axis), axis
                if x is None or y is None:
                    continue
                title = measurement.get("Title") or measurement.get("Name") or path.stem
                label = f"{title} / curve {index + 1}"
                xu = _axis_unit(xa, "potential", potential_unit)
                yu = _axis_unit(ya, "current", current_unit)
                traces.append(Trace(x * POTENTIAL_FACTORS[xu], y * CURRENT_FACTORS[yu], label, str(path)))
        if not traces:
            raise ValueError("No readable DPV curves found in the session.")
        return traces

    if potential_column < 1 or current_column < 1 or potential_column == current_column:
        raise ValueError("Use different positive, 1-based potential and current columns.")
    xi, yi = potential_column - 1, current_column - 1

    def extract(rows):
        pairs, header = [], None
        for row in rows:
            if len(row) <= max(xi, yi):
                continue
            try:
                pair = (_number(row[xi]), _number(row[yi]))
            except (ValueError, TypeError):
                if not pairs:
                    header = row
                continue
            if not np.isfinite(pair).all():
                continue
            pairs.append(pair)
        return pairs, header

    if path.suffix.lower() in (".xlsx", ".xls"):
        pairs, header = extract(pd.read_excel(path, header=None).values.tolist())
    else:
        text = _read_text(path)
        candidates = [extract(csv.reader(io.StringIO(text), delimiter=d)) for d in (",", ";", "\t")]
        pairs, header = max(candidates, key=lambda item: len(item[0]))
    if not pairs:
        raise ValueError("No numeric potential/current pairs found. Check the selected columns.")
    if header:
        potential_unit = _header_unit(header[xi], POTENTIAL_FACTORS, potential_unit)
        current_unit = _header_unit(header[yi], CURRENT_FACTORS, current_unit)
    values = np.asarray(pairs)
    return [Trace(values[:, 0] * POTENTIAL_FACTORS[potential_unit],
                  values[:, 1] * CURRENT_FACTORS[current_unit], path.stem, str(path))]


@dataclass
class MixtureResult:
    curves: pd.DataFrame
    components: pd.DataFrame
    diagnostics: dict
    notes: list

    @property
    def separable(self):
        return self.diagnostics["Separable"]


def fit_mixture(reference_a, reference_b, mixture, blank=None, *,
                names=("4-OH-PLA", "ILA"), reference_concentrations=(None, None),
                concentration_unit="µM", background="blank", potential_range=None,
                conditions="", bootstrap_samples=200, seed=42):
    """Fit nonnegative scales of measured reference curves to a mixed response.

    No automatic shifts or freely changing peak widths are fitted. This preserves
    compound identity and exposes incompatibility through residuals. The condition
    number threshold (30), caution threshold (10), and relative-error threshold
    (10%) are screening heuristics, not experimental acceptance specifications.
    """
    if background not in ("blank", "none", "endpoints"):
        raise ValueError("Background must be blank, none, or endpoints.")
    if background == "blank" and blank is None:
        raise ValueError("Import a measured blank or select another background method.")
    if len(names) != 2 or not all(str(n).strip() for n in names) or names[0] == names[1]:
        raise ValueError("Enter two different compound names.")
    if len(reference_concentrations) != 2:
        raise ValueError("Provide one optional reference concentration for each compound.")
    for c in reference_concentrations:
        if c is not None and (not np.isfinite(c) or c <= 0):
            raise ValueError("Reference concentrations must be positive, or left blank.")
    if bootstrap_samples < 0 or int(bootstrap_samples) != bootstrap_samples:
        raise ValueError("Bootstrap samples must be a nonnegative integer.")

    traces = [reference_a, reference_b, mixture] + ([blank] if background == "blank" else [])
    lo = max(t.potential[0] for t in traces)
    hi = min(t.potential[-1] for t in traces)
    if potential_range is not None:
        requested_lo, requested_hi = map(float, potential_range)
        if not np.isfinite([requested_lo, requested_hi]).all() or requested_lo >= requested_hi:
            raise ValueError("The potential range must have a finite lower and higher limit.")
        if requested_lo < lo - 1e-12 or requested_hi > hi + 1e-12:
            raise ValueError(f"Selected range exceeds shared data coverage ({lo:g} to {hi:g} V).")
        lo, hi = requested_lo, requested_hi
    mask = (mixture.potential >= lo - 1e-12) & (mixture.potential <= hi + 1e-12)
    x = mixture.potential[mask]
    if x.size < 8:
        raise ValueError("At least eight mixture points must overlap both references and the selected blank.")
    values = np.column_stack([np.interp(x, t.potential, t.current) for t in traces[:3]])
    raw_mixture = values[:, 2].copy()
    background_values = np.zeros_like(values)
    if background == "blank":
        background_values[:] = np.interp(x, blank.potential, blank.current)[:, None]
    elif background == "endpoints":
        k = max(2, int(np.ceil(x.size * 0.05)))
        edges = np.r_[np.arange(k), np.arange(x.size - k, x.size)]
        for j in range(3):
            background_values[:, j] = np.polyval(np.polyfit(x[edges], values[edges, j], 1), x)
    values = values - background_values
    design, y = values[:, :2], values[:, 2]
    norms = np.linalg.norm(design, axis=0)
    if np.any(norms <= 1e-12):
        raise ValueError("A reference has no signal after background correction.")
    normalized = design / norms
    # This first version measures positive oxidation peaks, as in the thesis.
    reference_areas = trapezoid(design, x=x, axis=0)
    if np.any(reference_areas <= 0):
        raise ValueError("References must contain positive oxidation peaks in the selected range.")
    scaled, _ = nnls(normalized, y)
    coefficients = scaled / norms
    contributions = design * coefficients
    fitted = contributions.sum(axis=1)
    residual = y - fitted
    singular = np.linalg.svd(normalized, compute_uv=False)
    condition = float(singular[0] / singular[-1]) if singular[-1] > 1e-14 else float("inf")
    cosine = float(np.clip(np.dot(normalized[:, 0], normalized[:, 1]), -1, 1))
    signal_norm = float(np.linalg.norm(y))
    relative_error = float(np.linalg.norm(residual) / signal_norm) if signal_norm > 1e-12 else 0.0
    separable = bool(condition < 30 and np.max(fitted) > 1e-12)
    status = "Model checks passed"
    notes = [INTERVAL_NOTE, "Matching pH, buffer, electrode and DPV settings, and additive responses must be validated."]
    if background == "none":
        notes.append("Inputs were treated as already background corrected.")
    elif background == "endpoints":
        notes.append("Endpoint-line background is an estimate; check that the selected edges are outside the peaks.")
    if np.sum(mask) < mixture.potential.size:
        notes.append("Only the shared potential range was fitted; no extrapolation was used.")
    if not separable:
        status = "Unresolved"
        notes.append("Separate amounts are withheld: references are too similar, or the mixture has no positive fitted signal.")
    elif condition >= 10 or relative_error > 0.10:
        status = "Caution"
        notes.append("High template similarity or model mismatch: verify the split with known mixtures.")
    if relative_error > 0.10:
        notes.append("More than 10% relative curve error; check background, conditions, interferents and additivity.")

    apex = int(np.argmax(fitted))
    apex_currents = contributions[apex]
    areas = reference_areas * coefficients

    def percentages(v):
        if np.any(v < -1e-12) or v.sum() <= 1e-12:
            return np.full(2, np.nan)
        return 100 * v / v.sum()

    apex_percent, area_percent = percentages(apex_currents), percentages(areas)
    bootstrap = []
    if bootstrap_samples and separable:
        rng = np.random.default_rng(seed)
        centered = residual - residual.mean()
        block = max(2, int(np.sqrt(x.size)))
        for _ in range(int(bootstrap_samples)):
            starts = rng.integers(0, x.size, size=int(np.ceil(x.size / block)))
            indices = ((starts[:, None] + np.arange(block)) % x.size).ravel()[:x.size]
            draws, _ = nnls(normalized, fitted + centered[indices])
            bootstrap.append(draws / norms)
    samples = np.asarray(bootstrap) if bootstrap else coefficients[None, :]

    def interval(v):
        if not bootstrap:
            return (None, None)
        v = np.asarray(v)
        v = v[np.isfinite(v)]
        return tuple(float(q) for q in np.quantile(v, [0.025, 0.975])) if v.size else (None, None)

    sampled_apex = samples * design[apex]
    sampled_areas = samples * reference_areas
    rows = []
    for j in range(2):
        ci = interval(samples[:, j])
        apex_ci = interval(np.asarray([percentages(v)[j] for v in sampled_apex]))
        area_ci = interval(np.asarray([percentages(v)[j] for v in sampled_areas]))
        cref = reference_concentrations[j]
        rows.append({
            "Compound": names[j], "Reference concentration": cref,
            "Concentration unit": concentration_unit,
            "Scale": float(coefficients[j]) if separable else None,
            "Scale 95% low": ci[0] if separable else None,
            "Scale 95% high": ci[1] if separable else None,
            "Current at combined fitted apex (µA)": float(apex_currents[j]) if separable else None,
            "Apex signal (%)": float(apex_percent[j]) if separable else None,
            "Apex signal 95% low (%)": apex_ci[0] if separable else None,
            "Apex signal 95% high (%)": apex_ci[1] if separable else None,
            "Integrated signal (µA V)": float(areas[j]) if separable else None,
            "Integrated signal (%)": float(area_percent[j]) if separable else None,
            "Integrated signal 95% low (%)": area_ci[0] if separable else None,
            "Integrated signal 95% high (%)": area_ci[1] if separable else None,
            "Estimated concentration (linear response assumed)": float(coefficients[j] * cref) if separable and cref else None,
            "Concentration 95% low": ci[0] * cref if separable and cref and ci[0] is not None else None,
            "Concentration 95% high": ci[1] * cref if separable and cref and ci[1] is not None else None,
        })
    diagnostics = {
        "Status": status, "Separable": separable, "Conditions": conditions,
        "Background": background, "Fit start (V)": float(x[0]), "Fit end (V)": float(x[-1]),
        "Points": int(x.size), "Combined fitted apex (V)": float(x[apex]),
        "RMSE (µA)": float(np.sqrt(np.mean(residual ** 2))), "Relative curve error": relative_error,
        "Reference cosine similarity": cosine, "Normalized condition number": condition,
        "Unresolved condition threshold": 30, "Caution condition threshold": 10,
        "Caution relative error threshold": 0.10, "Bootstrap samples": int(bootstrap_samples),
        "Bootstrap seed": seed, "Reference A": reference_a.source + " | " + reference_a.label,
        "Reference B": reference_b.source + " | " + reference_b.label,
        "Mixture": mixture.source + " | " + mixture.label,
        "Blank": blank.source + " | " + blank.label if background == "blank" else "Not used",
    }
    curves = pd.DataFrame({
        "Potential (V)": x, "Raw mixture (µA)": raw_mixture,
        "Mixture background (µA)": background_values[:, 2], "Corrected mixture (µA)": y,
        "Reference A corrected (µA)": design[:, 0], "Reference B corrected (µA)": design[:, 1],
        "Possible A contribution (µA)": contributions[:, 0], "Possible B contribution (µA)": contributions[:, 1],
        "Total fit (µA)": fitted, "Residual measured minus fit (µA)": residual,
    })
    return MixtureResult(curves, pd.DataFrame(rows), diagnostics, notes)


def plot_mixture(result):
    from matplotlib.figure import Figure

    fig = Figure(figsize=(8, 6), constrained_layout=True)
    top, bottom = fig.subplots(2, 1, sharex=True, gridspec_kw={"height_ratios": [3, 1]})
    c, d = result.curves, result.diagnostics
    x = c["Potential (V)"]
    top.plot(x, c["Corrected mixture (µA)"], color="black", label="Measured mixture")
    top.plot(x, c["Total fit (µA)"], color="#6e45a3", label="Sum of fitted references", linewidth=2)
    for j, letter, color in ((0, "A", "#147d92"), (1, "B", "#d47d18")):
        label = result.components.iloc[j]["Compound"]
        if not result.separable:
            label += " (one possible split only)"
        top.plot(x, c[f"Possible {letter} contribution (µA)"], "--", color=color, label=label)
    top.set_ylabel("Background-corrected current (µA)")
    title = "Reference mixture analysis"
    if "SYNTHETIC" in str(d.get("Conditions", "")).upper():
        title = "Synthetic example — " + title.lower()
    top.set_title(title + "\n" + d["Status"])
    top.legend(fontsize=9)
    bottom.plot(x, c["Residual measured minus fit (µA)"], color="#555555")
    bottom.axhline(0, color="#999999", linewidth=0.8)
    bottom.set_ylabel("Residual (µA)")
    bottom.set_xlabel("Potential (V)")
    return fig


def save_mixture(result, path):
    """Write a workbook plus matching PNG/PDF plots; return the written paths."""
    path = Path(path).with_suffix(".xlsx")
    with pd.ExcelWriter(path, engine="openpyxl") as writer:
        result.components.to_excel(writer, sheet_name="Components", index=False)
        result.curves.to_excel(writer, sheet_name="Curves", index=False)
        info = [{"Item": k, "Value": v} for k, v in result.diagnostics.items()]
        info += [{"Item": f"Note {i + 1}", "Value": n} for i, n in enumerate(result.notes)]
        pd.DataFrame(info).to_excel(writer, sheet_name="Diagnostics", index=False)
    fig = plot_mixture(result)
    fig.savefig(path.with_suffix(".png"), dpi=160)
    fig.savefig(path.with_suffix(".pdf"))
    fig.clear()
    return [path, path.with_suffix(".png"), path.with_suffix(".pdf")]


def write_demo(directory):
    """Write synthetic examples, never presented as thesis measurements."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    x = np.linspace(0.20, 0.65, 151)
    a = 2.0 * np.exp(-0.5 * ((x - 0.395) / 0.035) ** 2)
    b = 3.2 * np.exp(-0.5 * ((x - 0.435) / 0.045) ** 2)
    blank = 0.15 + 0.4 * (x - x[0])
    noise = np.random.default_rng(42).normal(0, 0.018, x.size)
    values = {"reference_a_50uM": a + blank, "reference_b_50uM": b + blank,
              "mixture_30uM_A_70uM_B": 0.6 * a + 1.4 * b + blank + noise, "blank": blank}
    paths = {}
    for name, y in values.items():
        path = directory / (name + ".csv")
        pd.DataFrame({"Potential (V)": x, "Current (µA)": y}).to_csv(path, index=False)
        paths[name] = path
    return paths
