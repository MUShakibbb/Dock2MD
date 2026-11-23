"""C2 block 2 analysis: analyse_c2.py with the block-2 case list and key phrases. Usage as analyse_c2.py."""
import runpy, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_c2 as R
import run_c2b  # noqa: F401  (patches R.CASES and R.KEY)
runpy.run_path(str(Path(__file__).resolve().parent / "analyse_c2.py"), run_name="__main__")
