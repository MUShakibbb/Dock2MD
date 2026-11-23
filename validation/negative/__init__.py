"""
Negative controls: what Dock2MD must REFUSE to do.

Every other part of the validation framework asks whether a correct
input produced a correct output. This part asks the opposite question,
and it is the one a publication-grade toolkit is least likely to have
an answer for: given an input that cannot be reconstructed correctly,
does Dock2MD stop, or does it produce something plausible-looking and
wrong?

A refusal is a PASS here. Failing for the wrong reason is still a
failure -- `docs/VALIDATION_FRAMEWORK.md` Appendix C is the policy, and
`validation/failure_taxonomy.yaml`'s `BEHAVIOR.*` area exists precisely
because "correct result, incorrect behaviour" is a defect class in its
own right.

Deliberately separate from `validation/phase1/`, which drives correct
systems through entry points and compares oracles. The two share the
taxonomy (imported, never copied) and the report schema, and nothing
else: a refusal has no reference molecule to compare against, so the
oracle machinery does not apply to it.
"""

#
# Deliberately no re-exports. Importing `.runner` here would make
# `python -m negative.runner` execute the module twice -- once as a
# side effect of importing the package, once as __main__ -- which
# Python warns about and which would run every probe twice. Import
# `negative.cases` and `negative.runner` directly.
#
