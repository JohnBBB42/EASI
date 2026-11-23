#_________________________________________
# EIS ANALYSIS
#_________________________________________
def Analysis_EIS(
    df,
    values_row_start=2,
    real_col=1,
    imag_col=2,
    x_start=None,
    x_end=None,
    y_start=None,
    y_end=None,
    unit="Ω",
    circle_pt1_index=0,
    circle_pt2_index=0,
    saving_folder=None,                 # <-- CHANGED: optional
    save_filename="EIS_single_file_plot.pdf",  # <-- NEW
    show_plot=True,                     # <-- NEW
    return_fig=True                     # <-- NEW (so UI can save later)
):
    """
    Single-file EIS analysis:
      - trims rows
      - sorts by real axis
      - detects end-linear region
      - circle-fit (semi-circle) on early region
      - linear-fit on tail region
      - plots data + both fits overlaid
      - saves ONLY if saving_folder is provided
    """
    import os
    import numpy as np
    import matplotlib.pyplot as plt
    import matplotlib.ticker as mtick
    from sklearn.metrics import r2_score
    from sklearn.linear_model import LinearRegression
    from scipy.optimize import curve_fit

    # -----------------------------
    # helpers
    # -----------------------------
    def parse_limit(val_start, val_end):
        if val_start is None or val_end is None or val_start == "" or val_end == "":
            return []
        return [float(val_start), float(val_end)]

    def func_circle(x, X_c, R):
        # Y^2 = R^2 - (x - X_c)^2  (circle centered on x-axis)
        return R**2 - (x - X_c)**2

    # -----------------------------
    # inputs / setup
    # -----------------------------
    values_row_start = int(values_row_start)
    Real_column      = int(real_col)
    Imag_column      = int(imag_col)

    x_lim_plot = parse_limit(x_start, x_end)
    y_lim_plot = parse_limit(y_start, y_end)

    cir_pt1_index = int(circle_pt1_index)
    cir_pt2_index = int(circle_pt2_index)

    font_size = 14

    # -----------------------------
    # trim + normalize df
    # -----------------------------
    df = df.iloc[values_row_start - 1:].copy()
    df.columns = range(df.shape[1])

    real_idx = Real_column - 1
    imag_idx = Imag_column - 1

    df.sort_values(by=df.columns[real_idx], inplace=True)

    if len(x_lim_plot) == 2:
        df = df[df.iloc[:, real_idx] > x_lim_plot[0]]
        df = df[df.iloc[:, real_idx] < x_lim_plot[1]]

    sorted_data = df.reset_index(drop=True)

    x_all = np.asarray(sorted_data.iloc[:, real_idx], dtype=float)
    y_all = np.asarray(sorted_data.iloc[:, imag_idx], dtype=float)

    # If imag is negative (raw ZIm), flip so we plot -Im(Z) positive
    if np.nanmedian(y_all) < 0:
        y_all = -y_all

    print("Single File EIS Analysis")

    # -----------------------------
    # detect linear tail region
    # -----------------------------
    y_flipped = y_all[::-1]
    slope_2 = np.gradient(y_flipped)

    slope_2_index = np.where(np.round(slope_2, 0) > -1)

    fit1 = None
    linear_info = None

    if len(slope_2_index[0]) == 0:
        circle_end_index = len(y_all)
        print("No linear curve was found.")
    else:
        slope_2_value = int(slope_2_index[0][0])
        circle_end_index = len(y_all) - slope_2_value

        # linear regression on tail
        if circle_end_index < len(x_all) - 2:
            x_reg = x_all[circle_end_index:].reshape(-1, 1)
            y_reg = y_all[circle_end_index:].reshape(-1, 1)

            fit1 = LinearRegression().fit(x_reg, y_reg)
            y_pred_tail = fit1.predict(x_reg).ravel()
            r2 = r2_score(y_reg.ravel(), y_pred_tail)

            m = float(fit1.coef_[0][0])
            b = float(fit1.intercept_[0])

            print(f"Linear function: {m:.4g} x + {b:.4g}")
            print(f"Linear interval: [{x_all[circle_end_index]:.4g}, {x_all[-1]:.4g}]")
            print(f"Linear R²: {r2:.4g}")

            linear_info = {
                "slope": m,
                "intercept": b,
                "r2": float(r2),
                "start_index": int(circle_end_index),
            }

    # -----------------------------
    # circle fit (semi-circle) on early region
    # -----------------------------
    start_i = max(0, cir_pt1_index)
    end_i   = max(start_i + 5, circle_end_index - cir_pt2_index)  # ensure some points

    # guard if circle region collapses
    end_i = min(end_i, len(x_all))

    xdata = x_all[start_i:end_i]
    ydata = y_all[start_i:end_i]

    if len(xdata) < 5:
        raise ValueError(f"Not enough points for semicircle fit (got {len(xdata)}).")

    popt, pcov = curve_fit(func_circle, xdata, (ydata**2))
    X_c = float(popt[0])
    R   = float(popt[1])
    D   = 2.0 * R
    # --- semicircle x-axis intercepts (start/end points) ---
    x_start_sc = X_c - R
    x_end_sc   = X_c + R

    print(f"Semicircle start (x-intercept): {x_start_sc:.4g} {unit}")
    print(f"Semicircle end   (x-intercept): {x_end_sc:.4g} {unit}")


    print("Diameter:", D)
    print(f"Resist Charge Transfer: {D:.3f} {unit}")

    # generate smooth semi-circle curve for plotting
    x_circle = np.linspace(np.min(xdata), np.max(xdata), 300)
    inside = (R**2 - (x_circle - X_c)**2)
    y_circle = np.sqrt(np.clip(inside, 0.0, None))

    circle_info = {
        "X_c": X_c,
        "R": R,
        "D": float(D),

        # NEW: x-axis intercepts of the fitted semicircle
        "x_start": float(x_start_sc),   # left intercept (often Rs)
        "x_end": float(x_end_sc),       # right intercept (often Rs + Rct)

        "fit_start_index": int(start_i),
        "fit_end_index": int(end_i),
    }

    # generate linear fit curve for plotting (only on tail)
    x_line = None
    y_line = None
    if fit1 is not None and linear_info is not None:
        x_line = x_all[circle_end_index:]
        y_line = (linear_info["slope"] * x_line) + linear_info["intercept"]

    # -----------------------------
    # plot: data + both fits
    # -----------------------------
    symbol = "Z"
    Title  = "Impedance Nyquist"

    fig, ax = plt.subplots()
    plt.rcParams["font.family"] = "georgia"
    ax.set_aspect('equal', adjustable='box')

    ax.plot(x_all, y_all, 'o-', label='Data')

    ax.plot(x_circle, y_circle, '-', linewidth=2, label='Semicircle fit')

    if x_line is not None and y_line is not None:
        ax.plot(x_line, y_line, '-', linewidth=2, label='Linear tail fit')

    ax.set_xlabel(f"{symbol}'  ; Re({symbol}) / {unit}", fontsize=font_size)
    ax.set_ylabel(f"-{symbol}''  ; -Im({symbol}) / {unit}", fontsize=font_size)
    ax.set_title(Title, fontsize=font_size)
    ax.legend(loc='best')

    if len(x_lim_plot) == 2:
        ax.set_xlim(x_lim_plot[0], x_lim_plot[1])
    if len(y_lim_plot) == 2:
        ax.set_ylim(y_lim_plot[0], y_lim_plot[1])

    if round(np.nanmax(x_all)) == 0:
        ax.xaxis.set_major_formatter(mtick.FormatStrFormatter('%.1e'))
    if round(np.nanmax(y_all)) == 0:
        ax.yaxis.set_major_formatter(mtick.FormatStrFormatter('%.1e'))

    # -----------------------------
    # save ONLY if asked
    # -----------------------------
    plot_path = None
    if saving_folder:
        os.makedirs(saving_folder, exist_ok=True)
        plot_path = os.path.join(saving_folder, save_filename)
        fig.savefig(plot_path, bbox_inches='tight')
        print(f"Plot saved: {plot_path}")

    if show_plot:
        plt.show()

    # Don't plt.close(fig) if UI wants to save later
    if not return_fig:
        plt.close(fig)
        fig = None

    return {
        "diameter": float(D),
        "unit": unit,
        "circle": circle_info,
        "linear": linear_info,
        "plot_path": plot_path,
        "fig": fig,
        "ax": ax if return_fig else None,
    }
