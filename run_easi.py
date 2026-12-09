"""Launch the source checkout from any working directory."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))

from electrochemical_methods.launcher import main


if __name__ == "__main__":
    main()
