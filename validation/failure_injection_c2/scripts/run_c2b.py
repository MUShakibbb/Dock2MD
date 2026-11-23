"""C2 block 2 driver: same driver and routes as run_c2.py (frozen), different case list and key phrases (amendment 2)."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_c2 as R
R.CASES = ["CONTROL", "X1", "X2", "X3"]
R.KEY.update({
    "X1": ["clash", "steric", "too close", "minimum_distance", "minimum distance", "overlapping atoms", "atomic overlap", "volume overlap", "van der Waals overlap"],  # bare "overlap" matched gmx solvate's "solvent-solvent overlap" on control logs
    "X2": ["bond length", "stretched", "distorted", "disconnected", "fragment", "unusual bond", "broken bond", "isomorphism"],  # "isomorphism": Dock2MD's message when the ligand graph no longer matches the reference (pilot)
    "X3": ["not found in residue", "missing atom", "missing heavy", "incomplete residue", "atoms are missing", "missing from", "is not found in the input file", "used in that entry"],  # the last two are the pdb2gmx wording (pilot)
})
if __name__ == "__main__":
    R.main()
