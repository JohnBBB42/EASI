"""Command-line entry point for the EASI desktop application."""

import argparse


def main(argv=None):
    parser = argparse.ArgumentParser(description="EASI - Electrochemical Analysis Software Interface")
    parser.add_argument("--demo", action="store_true", help="open the synthetic mixture example")
    parser.add_argument("--smoke-test", action="store_true", help="open and close the analysis windows (requires a display)")
    options = parser.parse_args(argv)

    import tkinter as tk
    from .EASI import MainApp
    from .Mixture_Analysis_App import MixtureAnalysisApp

    root = tk.Tk()
    app = MainApp(root)
    if options.smoke_test:
        try:
            root.withdraw()
            app.open_cv()
            app.open_dpv(root)
            app.open_eis()
            app.open_plot()
            app.open_mixture()
            root.update_idletasks()
            print("EASI GUI smoke test passed: main window and all five analysis modes opened.")
        finally:
            root.destroy()
        return
    if options.demo:
        window = tk.Toplevel(root)
        demo = MixtureAnalysisApp(window)
        demo.load_demo()
        demo.run()
    root.mainloop()


if __name__ == "__main__":
    main()
