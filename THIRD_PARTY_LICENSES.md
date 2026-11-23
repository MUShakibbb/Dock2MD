# Third-party licences and the PLIP question

Status: written 2026-10-02, not reviewed by a lawyer or a licensing office. The project's policy was decided as DD-354
(ACCEPTED, 2026-10-08, on the maintainer's delegation): stay MIT, never distribute PLIP or Open Babel with Dock2MD, and
distribute only source and environment YAML files, never a bundle. That decision stands; a legal opinion is optional and is
only needed if one of the events listed under "What would change this" in DD-354 occurs. This is a technical reading of
licence texts and of how Dock2MD uses each dependency, not legal advice.

## Short answer

Dock2MD is MIT-licensed (`LICENSE`, `pyproject.toml`). It imports PLIP, which is GPL-2.0-only, in the same Python process
(`src/dock2md/plip_runner.py`, inside a function, when interactions are analysed). PLIP in turn needs Open Babel, also
GPL-2.0-only. Publishing the Dock2MD source under MIT is not in conflict with that: the repository contains no PLIP or
Open Babel code, and PLIP is a conda-only dependency that no pip extra lists (DD-245), so a plain `pip install dock2md`
does not bring it in.

The conflict, if there is one, appears when Dock2MD and PLIP are distributed together as one thing: a container image, a
conda-pack archive, a virtual-machine image, or an environment bundle attached to a release or a DOI deposit. The common
reading of the GPL (the Free Software Foundation's) is that a program which loads a GPL library into its own process and
calls it directly forms, with that library, a combined work, and that a combined work can only be distributed under
terms that satisfy the GPL. MIT code can be combined with GPL code, and the combination is then distributed under the
GPL; the MIT notice stays valid for Dock2MD's own files. Whether a lazy import counts is argued both ways and
has not been settled in court for Python, so the cautious practice is to treat it as combined when bundled.

The notebook itself does not create that situation. It installs PLIP from conda-forge into the user's own Colab
runtime at run time. Dock2MD distributes the notebook and the package source, not the GPL binaries.

## How each dependency is used

"Checked (metadata)" means the licence string was read from the installed conda or pip metadata on 2026-10-02. "Checked
(upstream)" means it was read from the project's own repository on the same day (licence file or README).

| Component | Licence | Checked | How Dock2MD uses it |
|---|---|---|---|
| PLIP 3.0.0 | GPL-2.0-only | yes (metadata) | imported in process; the one that matters |
| Open Babel 3.1.1 | GPL-2.0-only | yes (metadata) | loaded in process by PLIP; Dock2MD also runs the `obabel` program separately for file conversion |
| ACPYPE 2023.10.27 | GPL-3.0-or-later | yes (metadata) | run as a separate command-line program |
| AmberTools 24.8 | GPL-3.0-or-later, LGPL-3.0-or-later, BSD-3-Clause, MIT | yes (metadata) | run as separate programs (antechamber, parmchk2, tleap) |
| AutoDock 4.2.6 | GPL-2.0-only | yes (metadata) | run as a separate program |
| rDock 2013.1 | LGPL-3.0 | yes (metadata) | run as a separate program |
| Smina 2020.12.10 | Apache-2.0 | yes (metadata) | run as a separate program |
| MDAnalysis 2.10.0 | LGPL-3.0-or-later | yes (metadata) | imported; LGPL permits this from MIT code |
| OpenMM 8.5.2 | LGPL-3.0-or-later (as first recorded); the installed metadata read on 2026-11-14 says "Python Software Foundation License (BSD-like)" | metadata, two readings that differ | imported; same. The stricter reading is kept here until the upstream licence file is read; either permits use from MIT code |
| ParmEd 4.3.1 | LGPL-2.1-or-later | yes (metadata) | imported by the OpenMM route; same |
| Meeko 0.7.1 | LGPL-2.1 | yes (metadata) | imported; same |
| GEMMI | MPL-2.0 | yes (metadata) | imported; file-level copyleft, no effect on Dock2MD files |
| RDKit 2025.09.5 (the development environment read 2026.3.6 on 2026-11-14) | BSD-3-Clause | yes (metadata) | imported |
| SciPy, NumPy, pandas | BSD-3-Clause | yes (metadata) | imported |
| OpenFF Toolkit 0.18.1, openmmforcefields 0.16.0, PDBFixer 1.12 | MIT | yes (metadata) | imported |
| spyrmsd | MIT | yes (metadata) | imported |
| AutoDock Vina | Apache-2.0 | yes (upstream LICENSE) | run as a separate program |
| GNINA 1.1 / 1.3 | GPL-2.0 and Apache-2.0, dual | yes (upstream README) | run as a separate program |
| GROMACS 2026.3 | LGPL-2.1 | yes (upstream README) | run as a separate program |

Open Babel's version string: the conda-forge package `openbabel 3.1.1` (build `py312hbfe4552_9`) reports `3.1.0` from
`OBReleaseVersion()` and from `obabel -V`, checked 2026-11-01. A provenance line that says "Open Babel 3.1.0" for a run
in the pinned environment is therefore the same build as the declared 3.1.1, not a different one.

GNINA states in its README that it is dual licensed under GPL and Apache, and that the GPL is needed because GNINA uses Open
Babel; the builds Dock2MD downloads include Open Babel, so treat them as GPL. Dock2MD only runs the program.

Two further points. First, programs that Dock2MD only launches as separate processes (ACPYPE, AmberTools, AutoDock 4,
rDock, Smina, GROMACS) are generally treated as separate works, so their GPL terms do not reach Dock2MD's code; they do
apply to anyone who redistributes those programs. Second, the LGPL packages above allow use from MIT code if the user
can replace the library, which holds when they are installed as ordinary packages; it stops holding if they are frozen
into a single executable.

Data, not code: ChEMBL data fetched in Stage 2 are CC BY-SA 3.0, and the notebook already tells users to credit ChEMBL.
RCSB Chemical Component Dictionary files fetched by the "Get from RCSB" button are, as far as I know, released by the wwPDB
under CC0 (not checked here; confirm on rcsb.org before the release). Cite the PDB entry or the CCD when you publish results
that depend on them.

## Guidance for anyone redistributing Dock2MD

Deposit or publish the source and the notebook, not a prebuilt environment, container image or conda-pack archive. If an
environment is wanted for reproducibility, share the environment YAML files: they list names and versions, not binaries.
A bundle that contains Dock2MD together with PLIP or Open Babel has to satisfy the GPL as a whole, including offering the
corresponding source of everything in it.

## Remaining questions (none blocks a source-only release)

- Optional: a short opinion from an institutional licensing office or a lawyer on the in-process PLIP import: does a
  GPL-2.0-only library that is required at runtime by every install profile, imported lazily, declared in conda
  environment files rather than in pip metadata (DD-245), and never shipped with the package, oblige the package to be
  GPL when users install both? DD-354 decided the policy without relying on the answer. Depositing the source (a GitHub
  release archive or a Zenodo deposit of the source tree) is consistent with that policy; depositing an environment,
  container or archive that contains PLIP is not.
- If the answer is unwelcome, the alternatives are to call PLIP through its own command-line program in a separate
  process (a weaker coupling, which needs a package change and evidence that results are unchanged), or to relicense
  Dock2MD as GPL-2.0-or-later. Neither is proposed here; both would be design decisions with their own DD.
- GPL-2.0-only (not "or later") matters if Dock2MD were ever relicensed: it is compatible with GPL-3.0 code only when the
  other code also allows GPL-2.0. ACPYPE and AmberTools are GPL-3.0-or-later and run as separate processes, so this does
  not arise today.

## Checked 2026-11-14

- **CCD and PDB data.** The RCSB usage policy states that the data files of the PDB archive, and the data its programmatic
  interfaces provide, are available under the CC0 1.0 Universal Public Domain Dedication (the wwPDB adopted CC0 for the
  archive). The search that found this did not return a statement about the Chemical Component Dictionary files in
  particular, so the CCD is covered here by that archive-wide statement and not by a CCD-specific one; read the wwPDB
  CCD page before relying on it. Sources: https://pdbj.org/news/wwpdb-cc0-10 and https://remediation.wwpdb.org/data/ccd.
- **CHARMM36 / CGenFF files.** A web search found no explicit licence or redistribution terms for the CHARMM36
  force-field files or CGenFF; none was found on the sources that came back, and the lab's own download pages were not
  read. **The repository tracks no CHARMM force-field file** (checked on `origin/main`: only workflow templates, the
  CHARMM-GUI reader and test code mention them), so a source-only deposit does not redistribute them; the routes download
  them into the user's own workspace. Do not add one to a release without reading the terms on the MacKerell laboratory's
  download pages.
- **Small data tracked in the repository.** `tests/fixtures/dd425_pose_loader/` holds five ligand records named for ChEMBL
  compounds (ChEMBL data are CC BY-SA 3.0; credit ChEMBL if these files are redistributed on their own) and
  `tests/fixtures/dd199_atommapper/` holds one ZINC-derived ligand (ZINC's terms were not checked). Everything else
  tracked under `benchmark/data/` is Dock2MD's own output, apart from `DEKOIS/targets.yaml`, a list of target names; no
  DEKOIS library is tracked.

## Not checked

The wwPDB CCD page's own licence statement, the CHARMM36 and CGenFF terms on the MacKerell laboratory's pages, ZINC's terms,
OpenMM's licence in its upstream repository (the two readings above differ), and whether the Colab base image's own
packages add terms. The Colab image is Google's runtime and is not redistributed by Dock2MD.
