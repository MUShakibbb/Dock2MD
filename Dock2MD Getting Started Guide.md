# Dock2MD — Getting Started (A Plain-Language Guide)

**For scientists who want results, not code.** This guide walks you through Dock2MD in everyday language, one task at a time, with a copy-paste example for each. No prior programming experience assumed.

> 💡 **The easiest way to use Dock2MD needs no typing at all.** If you'd rather click buttons than type commands, skip straight to [The no-code option: Google Colab](#the-no-code-option-google-colab). Come back here whenever you want the command-line version.

---

## What Dock2MD does, in one picture

You have a **protein** (your target) and some **candidate molecules** (potential drugs). Dock2MD:

1. **Docks** the molecules into the protein — predicts *how* and *how well* each one fits.
2. **Analyses** the fit — which parts of the protein each molecule touches, and how strongly.
3. **Ranks** the molecules so you know which to look at first.
4. Optionally **simulates** the best hit with molecular dynamics to see if the binding actually holds up over time.

You can do all four in one go, or just the one step you need.

---

## The no-code option: Google Colab

The friendliest way to run the whole pipeline is the **Dock2MD Colab notebook** — a web page (runs in your browser, nothing to install) where each step is a form: you upload your files, pick options from menus, and click **Run**.

- It's ideal if you don't want to touch a terminal.
- It gives you a free computer in the cloud (including a GPU for the simulation step).
- It shows a live progress bar and lets you download all your results as one zip.

Open it from the project's GitHub page (the `colab/dock2md.ipynb` notebook), then just work top to bottom. **The rest of this guide is for when you'd rather use commands** — but everything below has a matching form in the notebook.

---

## Before your first command

**A "command" is just a line of text you type into a terminal** (Terminal on Mac/Linux, or a Miniconda/Anaconda prompt on Windows) and press Enter. Every Dock2MD command starts the same way:

```
dock2md  <what you want to do>  <your options>
```

Two habits that make everything easier:

- **Filenames are examples.** When you see `receptor.pdb`, replace it with the real name of *your* file (e.g. `4EY7.pdb`). Keep the file in the folder you're running the command from, or write its full path.
- **You can always ask for help.** Add `--help` to any command to see what it accepts, e.g.
  ```
  dock2md dock --help
  ```

**What you'll typically need on hand:**

| You need… | What it is | Example |
|---|---|---|
| A **receptor** file | Your protein structure | `receptor.pdb` (download from the [Protein Data Bank](https://www.rcsb.org)) |
| Your **molecules** | The compounds to test | `molecules.sdf`, a `.csv` of SMILES, or a folder of files |
| A **binding site** | Where on the protein to look | usually a known bound ligand, e.g. `known_binder.sdf` |

Dock2MD accepts molecules as **SDF, MOL2, PDB, a SMILES list (`.smi`), a spreadsheet (`.csv`/`.xlsx`) with a SMILES column, a ready-made `.pdbqt`, or a whole folder of any of these.**

---

## Common tasks (copy, paste, edit the filenames)

### ▶ I want to set up a tidy project folder first

```
dock2md init my_project
```

This makes a `my_project/` folder with a ready-to-edit settings file and empty `receptor/`, `ligands/`, and `output/` folders. Drop your files into those, and you're organised. *(Optional — you can also just work with loose files.)*

---

### ▶ I have thousands of molecules — can I cut that down before docking?

Yes — and it's free (no receptor, no docking needed). `filter` triages a library by simple properties: drug-likeness (Lipinski/Veber), structural alerts (PAINS), molecular weight, logP, and more. Docking the survivors is often **10–100× faster** than docking everything.

```
dock2md filter --write-example-config filtering.yaml
dock2md filter --ligands big_library.sdf --filter-config filtering.yaml -o filtered.sdf --summary filter_summary.csv
```

**You get:** `filtered.sdf` — only the molecules that passed, plus `filter_summary.csv` listing every molecule's status and filter outcome so you can see *why* each one was kept or dropped.

---

### ▶ I want to dock my molecules into the protein

```
dock2md dock -r receptor.pdb --ligands molecules.sdf --autobox-ligand known_binder.sdf --score-threshold -7 -o results/
```

What each part means:

- `-r receptor.pdb` → your protein.
- `--ligands molecules.sdf` → the molecules to dock (any of the formats listed above).
- `--autobox-ligand known_binder.sdf` → “search where this known molecule sits.” The easiest way to tell Dock2MD *where* to dock: point it at a molecule already known to bind (for example, the one that came bound in your PDB file). *(If you instead know the exact box coordinates, use `--box-center X Y Z --box-size 22 22 22`.)*
- `--score-threshold -7` → only keep molecules that dock reasonably well. Scores are in kcal/mol; **more negative = stronger predicted binding.** `-7` is fairly strict; use `-5` to keep more, or a big number like `0` to keep everything.
- `-o results/` → put the docked poses in a folder called `results/`.

**You get:** a `results/` folder with each molecule's docked pose, plus a `docking_summary.csv` listing what docked and its score.

---

### ▶ I want to check my docking can be trusted (very recommended!)

Before believing a screen, prove the method reproduces a *known* answer. Take a molecule whose real binding position you already know (e.g. the ligand from a crystal structure), dock it back in, and see if Dock2MD recovers the real pose.

```
dock2md validate-docking --receptor receptor.pdb --crystal-ligand known_pose.sdf --dock-ligand known_pose.sdf -o validation/
```

**You get:** a `validation/` folder with a report. The number to look at is the **RMSD** of the best-scoring pose: **below 2 Å = success**, below 1 Å = excellent. If it's much higher, your binding-site box or receptor prep probably needs a look before you trust a big screen.

The report gives you **three verdicts, and the split tells you what to fix**:

| Verdict | Question it answers | If it FAILS… |
|---|---|---|
| **Sampling** | Did *any* pose land close to the crystal pose? | Your **protocol** — check the box, receptor preparation, or protonation before trusting a screen |
| **Ranking** | Did the **top-scored** pose land close? | The **docking engine's ranking** — the right pose was found but not put first; a known engine limitation, not your setup |
| **Legacy status** | The old single PASS/FAIL (same rule as Ranking) | kept for compatibility with older scripts |

This split exists so a docking engine's ranking weakness doesn't get blamed on your preparation — and vice versa.

---

### ▶ I want to see which residues each molecule interacts with

```
dock2md interactions -r receptor.pdb -d results/ --ligand-dir ligands/ -o interactions.csv
```

- `-d results/` → the docked poses from the docking step.
- `--ligand-dir ligands/` → the folder of your original molecule files (so Dock2MD knows their correct chemistry).

**You get:** `interactions.csv` — one row per molecule listing every hydrogen bond, hydrophobic contact, π-stacking, etc., and which residue it's with (e.g. `A:PHE295:hydrogen_bond`).

---

### ▶ I want to rank my molecules from best to worst

```
dock2md rank --interactions interactions.csv -o ranking.csv --strategy single --metric docking_score
```

**You get:** `ranking.csv`, sorted best-first. Want to rank by more than the raw score? Combine measures — for example score *and* size-efficiency:

```
dock2md rank --interactions interactions.csv -o ranking.csv --strategy rank_sum --metric docking_score --metric docking_score_per_heavy_atom
```

Because ranking reads the already-finished analysis, you can **re-rank with different criteria instantly** — no need to re-dock.

---

### ▶ I want to do the whole screen in ONE command

If you just want "dock everything, analyse it, and rank it" without running each step yourself:

```
dock2md run -r receptor.pdb --ligands molecules.sdf --autobox-ligand known_binder.sdf --score-threshold -7 -o interactions.csv --keep-complexes complexes/
```

**You get:** `interactions.csv` (the analysis) and, because we added `--keep-complexes`, a `complexes/` folder of 3D structures you can open in any viewer. Add a ranking section (see the full reference) to also get a ranked list.

---

### ▶ I want a 3D structure of one molecule in the pocket (to look at)

```
dock2md build -r receptor.pdb -d results/poses/molecule1_out.pdbqt -l ligands/molecule1.sdf -o complexes/
```

**You get:** a reconstructed complex PDB inside `complexes/` (e.g. `complexes/molecule1_pose1_complex.pdb`) — open it in PyMOL, ChimeraX, VMD, or the like.

---

### ▶ I want to simulate the best hit (molecular dynamics)

Docking says *where* a molecule might bind; a simulation tests whether it *stays* bound. This needs a 3D complex (from the step above) and works best with a GPU.

```
dock2md md run --complex complexes/molecule1_pose1_complex.pdb --ligand ligands/molecule1.sdf --forcefield gaff2 --time 50 --workspace md_run/
```

- `--complex complexes/molecule1_pose1_complex.pdb` → the protein+molecule structure.
- `--ligand ligands/molecule1.sdf` → the molecule's chemistry (the SDF you docked from).
- `--forcefield gaff2` → the simplest, fully-automatic choice. *(Other options exist — see the full reference.)*
- `--time 50` → simulate 50 nanoseconds. Start smaller (e.g. `--time 5`) to test the setup.
- `--workspace md_run/` → where results go.

**You get:** a trajectory plus analysis (RMSD, RMSF, and more) showing how stable the binding was.

A simulation can run for hours or days. To check on one **without touching it**:

```
dock2md md progress md_run/
```

It's read-only: it reports the current stage and an ETA, and it's always safe to run — even mid-run. (If a run is interrupted, just repeat the same `md run` command with the same `--workspace` — completed stages are skipped and the interrupted one continues from its own checkpoint.)

---

### ▶ I want to use an external tool for the ligand (CHARMM-GUI, CGenFF web…)

If you're headed for the CHARMM36 force field, you may want to prepare the ligand in an external service — or you just want to *see* the reconstructed ligand on its own. Dock2MD can write out **exactly the ligand it would simulate**, so what you parameterize externally can't drift from the package's own chemistry:

```
dock2md reconstruct-ligand -c complexes/molecule1_pose1_complex.pdb -l ligands/molecule1.sdf -o reconstructed_ligand.sdf
```

**You get:** the reconstructed ligand alone in SDF form, with its bond orders, charges, and hydrogens restored — ready to upload to a parameterization service or open in a viewer.

*Working with an oligomer (a dimer, a trimer — an active site that sits at the interface between two chains)?* Then the deposited PDB file is probably **not** your biological unit. Run `dock2md expand-assembly` on the plain deposited entry first — see the Command Reference §7b for the two commands involved, and why Dock2MD refuses pre-expanded downloads.

---

## Reading your results

| File | What it tells you |
|---|---|
| `docking_summary.csv` | Which molecules docked and their scores |
| `interactions.csv` | The specific contacts each molecule makes with the protein |
| `ranking.csv` / `final_ranking.csv` | Your molecules ordered best-first |
| `validation_report.txt` | Whether your docking method reproduces a known pose (the RMSD check) |
| `complex.pdb` / `complexes/` | 3D structures you can open in a molecular viewer |

CSV files open directly in Excel or Google Sheets.

---

## If something goes wrong

| Message / symptom | What it usually means | What to do |
|---|---|---|
| `engine 'vina' … not on PATH` | The docking program isn't installed | Install it (e.g. `conda install -c conda-forge vina`), or use the Colab notebook which installs it for you |
| `Receptor not found` / `Ligand … not found` | A filename or folder is wrong | Check the name and that you're in the right folder (or use the full path) |
| Docking is taking a long time | This is normal — docking is CPU-heavy | It's ~1–3 min per molecule on a small/free machine. Use fewer molecules to start, or lower the search effort (`exhaustiveness`) — see the full reference |
| A single molecule failed | One bad structure among many | Dock2MD keeps going; that molecule is simply skipped and noted |

---

## Cheat sheet

| Your goal | Command (edit the filenames) |
|---|---|
| Set up a project | `dock2md init my_project` |
| Triage a huge library first | `dock2md filter --ligands big_library.sdf --filter-config filtering.yaml -o filtered.sdf --summary filter_summary.csv` |
| Dock molecules | `dock2md dock -r receptor.pdb --ligands molecules.sdf --autobox-ligand known_binder.sdf --score-threshold -7 -o results/` |
| Check docking is trustworthy | `dock2md validate-docking --receptor receptor.pdb --crystal-ligand known_pose.sdf --dock-ligand known_pose.sdf -o validation/` |
| See interactions | `dock2md interactions -r receptor.pdb -d results/ --ligand-dir ligands/ -o interactions.csv` |
| Rank molecules | `dock2md rank --interactions interactions.csv -o ranking.csv --strategy single --metric docking_score` |
| Do everything at once | `dock2md run -r receptor.pdb --ligands molecules.sdf --autobox-ligand known_binder.sdf --score-threshold -7 -o interactions.csv --keep-complexes complexes/` |
| Build one 3D complex | `dock2md build -r receptor.pdb -d results/poses/molecule1_out.pdbqt -l ligands/molecule1.sdf -o complexes/` |
| Export the ligand alone | `dock2md reconstruct-ligand -c complexes/molecule1_pose1_complex.pdb -l ligands/molecule1.sdf -o reconstructed_ligand.sdf` |
| Simulate the best hit | `dock2md md run --complex complexes/molecule1_pose1_complex.pdb --ligand ligands/molecule1.sdf --forcefield gaff2 --time 50 --workspace md_run/` |
| Check a running simulation | `dock2md md progress md_run/` |

---

## Where to go next

- **Prefer clicking to typing?** Use the **Colab notebook** (`colab/dock2md.ipynb`) — every command above is a form there.
- **Want every option and flag?** See **`Dock2MD Command Reference.md`** (the complete technical reference).
- **Lost among the documents?** `docs/DOC_INDEX.md` is the navigation index — one line per document, what it's for, and when to read it.
- **Any command's own help:** add `--help`, e.g. `dock2md run --help`.

*Take it one step at a time — dock a handful of molecules first, make sure the results look sensible, then scale up.*
