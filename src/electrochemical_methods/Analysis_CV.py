import os
import sys
import pylab as p
import numpy as np
#from electrochemical_methods.basics import Load_data, Table, getFilepath
import matplotlib.pyplot as plt
import matplotlib.ticker as mtick
from sklearn.metrics import r2_score
from sklearn.linear_model import LinearRegression

def Analysis_CV(
    df,
    values_row_start=2,
    potential_column=1,
    current_column=2,
    scan_column=0,
    scan_number=1,
    linreg_start_index=15,
    r2_accept_value=0.90,   # currently unused (kept for API compatibility)
    potential_unit="V",
    current_unit="A",
    num_decimals=3,
    saving_folder=None,     # <-- CHANGED: optional (None = don't save)
    save_filename=None,     # <-- NEW: custom filename when saving
    show_plot=True,         # <-- NEW: show plot now?
    return_fig=True         # <-- NEW: return fig handle?
):
    """
    Single-File Approach:
      - 'df' is a user-loaded DataFrame (headerless or parsed).
      - 'values_row_start' determines which row to start from. 2 => skip 1 line.
      - 'potential_column', 'current_column', 'scan_column' are 1-based columns
         (0 means 'no scan column used').
      - If 'scan_column'>0 => filter df by (df[scan_column-1] == scan_number).

    New behavior:
      - Saves ONLY if saving_folder is not None.
      - Shows plot ONLY if show_plot=True.
      - Returns fig/ax if return_fig=True so GUI can save later.
    """

    import os
    import numpy as np
    import matplotlib.pyplot as plt
    from sklearn.linear_model import LinearRegression

    font_size = 14

    # -----------------------------
    # 0) Trim rows if user wants to skip the first few lines
    # -----------------------------
    df = df.iloc[values_row_start - 1:].copy().reset_index(drop=True)
    df.columns = range(df.shape[1])  # rename columns to 0,1,2,...

    # -----------------------------
    # 1) If scan_column > 0, filter on scan_number
    # -----------------------------
    scan_column = int(scan_column) if scan_column is not None else 0
    if scan_column > 0:
        sc_idx = scan_column - 1
        df = df[df.iloc[:, sc_idx].astype(float) == float(scan_number)].reset_index(drop=True)

    if df.empty:
        raise ValueError("No data left after applying row_start/scan filter.")

    # -----------------------------
    # 2) Reorder columns so potential is col0 and current is col1
    # -----------------------------
    xcol = int(potential_column) - 1
    ycol = int(current_column) - 1

    if xcol != 0 or ycol != 1:
        df = df[[xcol, ycol] + [c for c in df.columns if c not in [xcol, ycol]]]

    # Now: df.iloc[:,0] = potential, df.iloc[:,1] = current

    # -----------------------------
    # 3) Peak finder (baseline-corrected peak heights)
    # -----------------------------
    def Peak_finder(Data, LinReg_start_index):
        upperPeak_index = Data.iloc[:, 1].astype(float).idxmax()
        lowerPeak_index = Data.iloc[:, 1].astype(float).idxmin()

        x_upperPeak = float(Data.iloc[upperPeak_index, 0])
        y_upperPeak = float(Data.iloc[upperPeak_index, 1])
        x_lowerPeak = float(Data.iloc[lowerPeak_index, 0])
        y_lowerPeak = float(Data.iloc[lowerPeak_index, 1])

        max_potential = Data.iloc[:, 0].astype(float).idxmax()
        min_potential = Data.iloc[:, 0].astype(float).idxmin()

        def safe_baseline(idx_peak, idx_extreme):
            nrows = len(Data)
            idx_peak = max(0, min(int(idx_peak), nrows - 1))
            idx_extreme = max(0, min(int(idx_extreme), nrows - 1))

            start = min(idx_peak, idx_extreme) + int(LinReg_start_index)
            end = max(idx_peak, idx_extreme) + 100

            start = max(0, start)
            end = min(nrows, end)

            if start >= end:
                return np.zeros(nrows, dtype=float)

            x_lin = Data.iloc[start:end, 0].astype(float).values.reshape(-1, 1)
            y_lin = Data.iloc[start:end, 1].astype(float).values.reshape(-1, 1)

            fit = LinearRegression().fit(x_lin, y_lin)
            y_pred = fit.intercept_ + fit.coef_[0] * Data.iloc[:, 0].astype(float).values
            return np.asarray(y_pred, dtype=float)

        y_pred_up = safe_baseline(upperPeak_index, max_potential)
        y_pred_low = safe_baseline(lowerPeak_index, min_potential)

        y_upperPeak_baseline = float(y_pred_up[upperPeak_index])
        y_lowerPeak_baseline = float(y_pred_low[lowerPeak_index])

        return (
            y_pred_up, y_pred_low,
            x_upperPeak, y_upperPeak,
            x_lowerPeak, y_lowerPeak,
            y_upperPeak_baseline, y_lowerPeak_baseline
        )

    y_pred1, y_pred2, x_up, y_up, x_low, y_low, up_base, low_base = Peak_finder(
        df, linreg_start_index
    )

    # baseline-corrected peak currents (these are your "peak heights")
    i_pa = float(y_up - up_base)
    i_pc = float(y_low - low_base)
    dE = float(abs(x_up - x_low))

    # -----------------------------
    # 4) Plot
    # -----------------------------
    fig = plt.figure()
    ax = fig.add_subplot(1, 1, 1)

    ax.plot(df.iloc[:, 0], df.iloc[:, 1], label=f"Scan: {scan_number}")
    ax.plot(df.iloc[:, 0], y_pred1, color="green")
    ax.plot(df.iloc[:, 0], y_pred2, color="grey")

    # arrows show baseline-corrected peak heights
    ax.arrow(
        x_up, y_up,
        0, (up_base - y_up),
        color="green", head_width=0.02,
        length_includes_head=True
    )
    ax.arrow(
        x_low, y_low,
        0, (low_base - y_low),
        color="grey", head_width=0.02,
        length_includes_head=True
    )

    ax.set_xlabel(f"Potential ({potential_unit})", fontsize=font_size)
    ax.set_ylabel(f"Current ({current_unit})", fontsize=font_size)
    ax.set_title(
        "Cyclic Voltammetry\n"
        + f"Oxidation peak: E_pa={x_up:.{num_decimals}g}{potential_unit}, "
          f"i_pa={i_pa:.{num_decimals}g}{current_unit}\n"
        + f"Reduction peak: E_pc={x_low:.{num_decimals}g}{potential_unit}, "
          f"i_pc={i_pc:.{num_decimals}g}{current_unit}",
        fontsize=font_size
    )
    ax.legend()
    plt.tight_layout()

    # -----------------------------
    # 5) Save ONLY if asked
    # -----------------------------
    plot_path = None
    if saving_folder:
        os.makedirs(saving_folder, exist_ok=True)
        if save_filename is None:
            save_filename = f"CV_analysis_scan_{scan_number}.pdf"
        plot_path = os.path.join(saving_folder, save_filename)
        fig.savefig(plot_path, bbox_inches="tight")

    # -----------------------------
    # 6) Show ONLY if asked
    # -----------------------------
    if show_plot:
        plt.show()

    # If caller doesn't want the figure kept alive, close it
    if not return_fig:
        plt.close(fig)
        fig = None
        ax = None

    # -----------------------------
    # 7) Return results
    # -----------------------------
    return {
        "plot_path": plot_path,
        "E_pa": x_up,
        "E_pc": x_low,
        "E_diff": dE,
        "i_pa": i_pa,  # baseline-corrected oxidation peak current (peak height)
        "i_pc": i_pc,  # baseline-corrected reduction peak current (peak height)
        "raw_i_pa": float(y_up),
        "raw_i_pc": float(y_low),
        "baseline_pa": float(up_base),
        "baseline_pc": float(low_base),
        "fig": fig,
        "ax": ax,
    }
