# Contributing to Dock2MD

Dock2MD is a research package maintained by one author. This file records the working conventions the project already follows, so contributors do not have to infer them from `git log`. If you work with an AI coding agent, give it this file. The maintainers' own agent instructions and internal Git policy are kept outside the repository; older comments and decision records that cite "`CLAUDE.md`" or "`AI_GIT_POLICY.md`" refer to those files, and the frozen-area list, lane-routing summary, and decision-numbering rule are reproduced below.

## Start here

1. Install: [`docs/INSTALL.md`](docs/INSTALL.md) (`conda env create -f environment.yml`, then `pip install -e . --no-deps`). Check with `dock2md doctor`.
2. Find the document for your area in [`docs/DOC_INDEX.md`](docs/DOC_INDEX.md) before writing a new one; the project avoids duplicated documentation.
3. Read the design decisions (`DD-n`) for the module you will touch, via the index [`docs/DESIGN_DECISIONS.md`](docs/DESIGN_DECISIONS.md) (entries live in `docs/decisions/`). If a decision already covers it, propose reopening it instead of silently diverging.

## Principles

- **Orchestrate, do not reimplement.** If GROMACS, ACPYPE, RDKit, PLIP or another mature tool already does something correctly, call it.
- **Refuse, do not silently fix.** When input chemistry looks wrong or contradicts the reference, stop with a clear, actionable error. A refusal is a result, not a crash: report succeeded, refused and crashed separately wherever you measure failures.
- **A default that changes the science is declared, refused when missing, or at least logged and recorded.** A shipped template must not apply a threshold, filter, score combination, protonation state, conformer or search box unasked. Filters and the score gate ship disabled for this reason. The receptor-centroid docking box that used to be the exception was removed: a run with no box is refused (DD-464, issue #502). Do not add another.
- **Evidence over assertion.** Do not claim that something works, or that two things agree, without running it. Measured results go in the evidence ledger with their scope and limits.
- **No mocks at a scientific-tool boundary.** Tests that cross GROMACS, ACPYPE, CGenFF, OpenFF, PLIP or a docking engine use the real tool and are marked `slow`; orchestration logic may be mocked.
- **Do not work around a defect you find.** Root-cause it and record it (below) rather than routing around it.

## Frozen areas

- **MD Protocol v1** is frozen: `mdp_generator.py`, every `*.mdp.j2` template, topology generation, restraint generation and `validation/protocol_identity*.py`. Changing them needs the maintainer's explicit sign-off, including for v2 purposes.
- **Protocol v2** is **Stable (opt-in)** after its PR #9 refinement and validation (DD-511, `EV-BENCH-321`); **Protocol v1 stays frozen and the default**. Do not add a shipped template, CLI default or example that sets `protocol: version: v2`.
- **Execution and dispatch infrastructure** is frozen (for example `simulation_engine.py`, `execution_policy.py`, `md_resume.py`): changes need validation evidence, not argument.
- **Completed experiment records and checksummed datasets are provenance**, not working files: supersede them with a new labelled run, or amend them in a commit that states what changed, why and on whose authority. Never edit them in place.
- If a real defect surfaces in a protocol while a campaign is running, stop and report it as a new finding instead of fixing it forward.

## Decisions, notes and evidence

- A change someone could plausibly redo differently, without knowing it was considered, gets a numbered entry (`DD-n`): the decision, the rejected alternatives and why, the evidence, and the consequence. A question answered "do not implement" is a design note (`DN-n`, `docs/DESIGN_NOTES.md`).
- Before claiming a number, scan **every branch and remote** and every ledger part file for the highest used number; recorded "next free" values go stale within minutes. Run `git fetch origin --prune`, then:

  ```bash
  for b in $(git for-each-ref --format='%(refname:short)' refs/heads refs/remotes); do
    for f in docs/DESIGN_DECISIONS.md $(git ls-tree -r --name-only "$b" -- docs/decisions 2>/dev/null); do
      git show "$b:$f" 2>/dev/null | grep -ohE '^## DD-[0-9]+' | sed 's/## DD-//'
    done
  done | sort -n | tail -1
  ```

  The loop must cover every branch, every ledger part file (found with `ls-tree`, not hard-coded) and `docs/DESIGN_DECISIONS.md` itself, or it reports a number that is already taken. New entries go in the highest-numbered file under `docs/decisions/`.
- Ledgers are append-only. Never rewrite an entry that was later superseded; add a new one that says so. Entries are `docs/decisions/DESIGN_DECISIONS_part*.md` and `docs/evidence/EVIDENCE_LEDGER_part*.md`; the files `docs/DESIGN_DECISIONS.md` and `docs/EVIDENCE_LEDGER.md` are indexes.
- A new verified capability or measured result gets an evidence entry with: the claim, the evidence, the exact result with its denominator, the source commit it describes, and its limitations.
- Say **pre-specified**, not "pre-registered", unless a public, timestamped record exists before the data.

For non-trivial designs the project follows draft, challenge, freeze: propose, hunt for counterexamples, implement only once frozen. A small corrective fix needs only an entry recording what was wrong and how it was fixed.

## Tests

```bash
python -m pytest -m "not slow"        # the fast suite; what CI runs on a pull request
python -m pytest tests/               # also runs the slow tier: real GROMACS/ACPYPE, hours
```

Always run the fast suite with `-m "not slow"`, and do not pipe pytest through `tail`, which hides the exit code. **From a git worktree, set `PYTHONPATH=$PWD/src` first**: the editable install points at one fixed checkout, so otherwise you test a different tree than the one you edited. Mark new real-binary tests `slow` from the start. Thread counts and devices are command-line choices (`--threads`, `--device`): never write them into code, documentation or shipped YAML.

## Git and pull requests

- Change routing by risk: documentation and comments are low risk; ordinary code and tests go through a short pull request with CI as the full-suite gate; simulation protocols, execution policy, force fields, schemas, `validation/corpus.yaml`, scientific behaviour and decisions keep the full evidence record. When in doubt, treat a change as the higher-risk kind.
- Stage explicit paths (no `git add -A`), re-check the current branch before each commit, and check that the diffstat contains only what you meant.
- Commit messages cite the relevant `DD-n` where one exists (`fix(DD-087): ...`) or use a plain `docs:`, `feat:` or `fix:` prefix. One logical change per commit; a defect found along the way gets its own commit.
- Force-push, history rewrites and destructive resets are never done without the maintainer's explicit instruction.

## Reporting a defect

Open an issue or a design note with: the command line, the Dock2MD version (`dock2md --version`) and commit, the source tree you measured (state it; worktrees can import a different checkout), the observed output, and what you expected. For a refusal-versus-crash question, include the `DOCK2MD_OUTCOME:` line printed to stderr: `typed_error <Class>` is a condition Dock2MD anticipates (the class tells a refusal from an input fault), `unexpected_error <Class>` is a crash, `reported_failure` is a command that reported its own failure and returned nonzero, `exit_requested` is a usage error. Typed and unexpected errors both exit with code 1 (DD-462).

## Scope

Add only what the task needs. A comparator having a capability Dock2MD lacks is not, by itself, a reason to build it. New docking engines are not being added.
