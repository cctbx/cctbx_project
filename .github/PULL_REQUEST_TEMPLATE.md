<!--
Keep this short. Problem, Changes and Tests together take about 200
words, written for a developer who has not seen the diff and may not
know the files changed. What is longer (a traceback, a table of
measurements, notes on single functions) goes into the folded Details
block. One problem per PR; split unrelated changes into separate PRs.
Write "Not applicable" under a section that does not apply.
-->

## Problem
<!-- Two to four sentences: what broke, what was missing, or what was
     slow, starting with what a user or a calling program sees. Name the
     evidence: a traceback, a user report, a failing test, a
     measurement. "Could theoretically fail" or "a review tool flagged
     this" is not a problem statement. Link the GitHub issue if there is
     one; "Fixes #123" closes it on merge. -->

## Changes
<!-- First, in one sentence, what is different afterwards for a user or
     a caller: behavior, results, interface. Then how, in up to five
     short bullets; when you name a function or option, say what it
     does. Give the reasoning only where the diff does not show it. -->

## Tests
<!-- One line per test added or changed, and one for the test suites you
     ran and the platform. For a bug fix, name the regression test and
     confirm it failed before the fix. If something was not run, say
     so. -->

<details>
<summary>Details</summary>

<!-- Optional: evidence and explanation too long for the sections above.
     Delete this block if you do not need it. -->

</details>

## Coding agent
<!-- Fill this in if an AI coding agent wrote any of this PR; a change
     is weighed by what produced it. If several agents wrote or fixed
     code, list each, in the same order in the model and harness rows.
     If no agent wrote any of it, write "Not applicable" and delete the
     rest of this section.

     Do not open a PR on an agent's first draft: run the
     adversarial review rounds, with the severity scale, that
     CONTRIBUTING.md, "Commits and pull requests", describes. In the
     reviewer row, write "person" for a human reviewer; for several
     reviewers, list each and mark the one that ran the final round
     "(final)". -->

| Field | Value |
|-------|-------|
| Model and version | |
| Harness | |
| Rounds of adversarial review | |
| Reviewer model, version, and harness | |

<details>
<summary>Final review round</summary>

<!-- Tell the reviewer its output will be public, so it leaves out
     personal instructions, memory, and local paths. Paste its complete
     output between the ~~~~~~~~ lines, which GitHub shows as plain
     text. Edit it only to replace private details, such as tracker
     keys, local paths, credentials, email addresses, code from
     non-public modules, or anything from personal instructions or
     memory, with [redacted], before posting: GitHub keeps earlier
     versions of an edited description. If the output
     makes this description too long for GitHub, have the reviewer
     write a concise summary that keeps every finding and its level,
     and paste that. If the summary is still too long, post it in order
     across PR comments, each in its own ~~~~~~~~ block, and say so
     here. If the output has a line of 8 or more tildes, lengthen both
     fence lines. -->
~~~~~~~~
~~~~~~~~

<!-- For each final-round finding that was fixed: its level if the
     reviewer gave none, and how it was fixed. -->

</details>

<!-- Only the final-round findings left as they are, one line each:
     level and why. "None left" if all were fixed. -->

## Checklist
- [ ] Searched open and closed PRs and issues for prior work (link them,
      or say "none found")
- [ ] New or changed tests are registered in the module's `run_tests.py`
- [ ] Docstrings and PHIL `.help` strings cover the new or changed behavior
- [ ] No new external dependency, or it was agreed with the developers
- [ ] No imports of modules outside this repository; `chem_data` and
      `phenix_regression` are used only for data, with a skip when absent
- [ ] Interface or breaking changes are called out under Changes
- [ ] Agent-written code: the writing agents had `AGENTS.md` and
      `CONTRIBUTING.md` in context, and the reviewing agents had
      `AGENTS.md`
- [ ] A human has reviewed the complete diff
