# Contributing to the Computational Crystallography Toolbox (cctbx)

## cctbx Developer Guidance

##### Table of Contents  
- [Short version](#shortversion) 
- [Long version](#longversion) 
- [Guidance for Developing Tests](#guidancetests) 
  - [Location](#testlocation)
  - [Name](#testname)
  - [Run Time](#testruntime)
  - [Three steps for adding a test](#teststeps)
  - [Guidelines for writing tests](#testguide)
  - [Some useful cctbx tools for tests](#testtools)
  - [How to use models and data](#testmodelsdata)
  - [Using non-cctbx modules](#testnoncctbxmodules)
  - [How to handle errors](#testerrors)
  - [Miscellaneous](#testmixed)
  - [Example for a test](#testexample)
  - [Good etiquette](#testetiquette)

<a name="shortversion"/>

## Short version

As discussed at the Gordon Research Conference for Diffraction Methods in Structural Biology, 07/30/18, the following guidelines are agreed upon for developers wishing to contribute code to cctbx:

* cctbx is open source.
* We welcome third party contributions, but note that there is a cost for managing third party contributions.
* cctbx is not a free-for-all.
* Contributors should be encouraged to review their plans for contributions before doing a large amount of work and submitting a pull request, but that shouldn't preclude users from submitting requests.

**Expectations for contributions**
* Include documentation: docstrings for functions, in-line comments, and help strings for command line programs.
* Include tests.  Testing includes unit tests (individual functions) and integration tests (full program), and possibly multiple of each with different inputs.
* Run the cctbx tests.  If appropriate, run tests from other projects affected by the new code.
* Do not add external dependencies without discussion.

**Expectations for developers**
* We will respond to contributions, at least with "I don't have time to review this right now".
* We can deny pull requests, but if we do so, we should do so with constructive feedback, following consistent rules.
* The build meeting team will review tickets and pull requests to ensure regular feedback.

<a name="longversion"/>

## Long version


The Computational Crystallography Toolbox (cctbx) is a large code base under active development by several groups worldwide. There are more than 1.5 million lines of code, over 100 commits per month, and about 20 active developers. It is therefore very important that all contributors follow some basic guidelines. Keep in mind that the intention is for the cctbx to provide a fully featured code base for crystallographic calculations while also remaining lightweight and straightforward to compile and install.

### 1. No new dependencies unless absolutely necessary

  * It is important to keep the cctbx easy to compile and install. The inclusion of third-party packages that have their own dependencies is therefore strongly discouraged. This applies especially if a dependency on a new compiler language is introduced.

  * Check if the desired functionality already exists in the cctbx.

  * Ask other developers if the functionality exists already in the code base.

  * If a new dependency is needed, **discuss with the other developers** before adding it.

### 2. Avoid duplicated and dead code

  * It is often the case that the desired functionality already exists somewhere in the cctbx. Therefore:
    
    * Review the code base prior to implementing new functionality.
    
    * Ask other cctbx developers if they know that this functionality exists already
    
  * Add new context independent functions into appropriate modules, not into specialized code. Example: a place for the function that calculates distance between two points is scitbx; however, it may be very tempting to inline this function into a specialized code as needed thus creating code duplication.

  * The reverse holds as well: keep specialized code out of general classes. A method that serves one program or one narrow kind of work does not belong in a class that much of the code uses, such as `mmtbx.model.manager`, the `DataManager`, `ProgramTemplate`, or the PDB hierarchy: every user of the class then has to read it, and every change to the class has to keep it working. Write a function that takes the object, in the module of that work; programs that share such code can derive from a subclass of `ProgramTemplate`. A method belongs in the class when it must read or keep the private state of the class, or when users of the class in general may want it.

  * Make a check, a conversion, or a fix at the earliest point that all callers pass, so that it is written once. Before adding it to one reader or entry point, look for the sibling paths that reach the same code. Example: a file can be read through `iotbx.file_reader.any_file` and through the `DataManager`.

  * Use constants from a central place. Example: use `math.pi` instead of defining
`pi = 3.14` every time it is needed. Note: there are plenty of other constants available, such as `scitbx::constants::two_pi_sq`; add more as needed. (Make sure not to use an OS-dependent constant)

  * Do not write the same logic twice within a change, and do not copy existing code to alter a detail: call the existing function, or extend it and call it from both places. Extending it is part of the change, not an unrelated refactoring. A few repeated lines that cannot give different results are fine where a helper would be harder to read.

  * Remove what a change leaves without a use: functions, branches, arguments, options, and files, and do not keep an argument or option that is accepted and ignored, unless a caller outside cctbx still passes it (next point). Code behind an option that is off by default is not dead code: new features are often developed that way and switched on later.

  * Phenix, DIALS, and users' scripts also call cctbx, so finding no caller in this repository does not prove that a public function or argument is unused. Search the projects you have access to; if nothing uses it, remove it and announce the removal as an interface change (section 11). If a caller outside cctbx still passes an argument that is now ignored, keep the argument until that caller is changed: change it, or ask its developers to.

### 3. Use the cctbx coding style

  * The Python Style guide is generally useful. Note however that where cctbx deviates from PEP8, follow cctbx (for example using 2 spaces to indent instead of 4).

  * Constructs should be used to make subsequent use and testing as easy to debug as possible (i.e. standard out and standard error output)

  * Printing output in library code (tests print to standard output)

    * Use `print(bla, file=log)` and not `print(bla)`.

    * Use `show` function to print a summary or result of code execution instead of in-lining print statements directly into the code.

    * Avoid unconditional printing.

    * Do not commit debugging output. Delete development prints before committing, or gate them behind a `verbose` or `debug` argument that defaults to `False`.

  * Consistency. If editing an existing file, follow the code style of that file.

  * Code clarity. Write code that reads clearly, and document it as well: clarity does not replace documentation. Having this in mind:

    * Use self-explanatory function/class/argument/file names. A clear long name is better than a short cryptic name.

    * While valid exceptions exist, generally if a function does not fit a page then it is likely to benefit from being broken into smaller functions.

  * Common modern computation courses emphasize the importance of in-code documentation

    * Since what is clear to one person might not so clear to another (or to the same person after several months or years).

    * Auto documentation creation (like sphinx) use the in-code documentation strings.

    * Time saving: a developer can read the documentation to understand what a function does, what are the arguments' types and formats and what it returns. This is much better than having to read and figure out what a function needs and what it does.

    * Longevity: Since developers and collaborators change over time and since the cctbx and related systems such as Phenix and DIALS are quite complex software, uncommented code might be a barrier for continuous development.

    * Update documentation to reflect code changes

    * Docstrings use the numpydoc format: a one-line summary that does not repeat the function or argument names, an optional paragraph of extended description, then `Parameters`, `Returns`, and `Raises` sections with dashed underlines:

      ```
      def d_spacing(unit_cell, miller_index):
        """Return the d-spacing of one reflection.

        Parameters
        ----------
        unit_cell : cctbx.uctbx.unit_cell
          Cell whose metric tensor defines the spacing.
        miller_index : tuple of int
          The (h, k, l) index.

        Returns
        -------
        float
          d-spacing in Å.
        """
      ```

  * Correct severe deviations from the coding style, and comments that are unclear, outdated, or do not render in the Sphinx documentation, in the code a change already touches, or in a separate change dedicated to that cleanup. Do not fold them into an unrelated change.

### 4. Run find clutter before commits

  * `libtbx.find_clutter` primarily checks for a few common errors:

    * Tabs or trailing whitespace, trailing empty lines, a missing final newline, DOS line endings, the executable bit, and mixed indentation: use `libtbx.clean_clutter` to fix the whitespace problems.

    * Unused imports: use `libtbx.find_unused_imports_crude` to find them and remove them, or mark a deliberate one (a re-export or a side-effecting import) by ending its line with `# import dependency` (the usual marker), `# implicit import`, `# special import`, or a flake8 `# noqa`. CI runs `libtbx.find_clutter --verbose` over the whole tree and fails on any report.

    * The use of bare except statements is prohibited, since it causes the `try...except` to catch `KeyboardInterrupt`. At a minimum use `except Exception`.

  * Before submitting your code, be sure to test it again after fixing problems by running `libtbx.find_clutter`.

### 5. Help and guidance

  * Use the cctbx mailing list to ask for guidance from other developers, and locate specific features in the current code base.

  * The other cctbx developers are an invaluable resource that can be used to help with getting started in cctbx development.

  * Link to the mailing list: http://www.phenix-online.org/mailman/listinfo/cctbxbb

### 6. Send an email to the mailing list stating the intent to submit a new code tree within the cctbx.

  * There are several sub projects within the cctbx, often embodied in the form of code trees within the main cctbx project. New code trees should not be introduced without good reason, and if abandoned the code tree should be removed. This reduces the accumulation of distracting code in the cctbx over time.

  * Periodically, unused code trees may be removed from the cctbx to minimize clutter.

### 7. Subscribe to git check-in alerts sent via email (code changes alerts) and review the diffs.

  * This will minimize surprises later when someone changes someone's code.

  * Point out inefficiencies or bugs spotted in diffs to the contributor, or fix them in a change of their own: a bug fix with its regression test, a speedup with a measurement showing the code matters in a realistic run.

### 8. Python do's and don'ts:

  * Use inheritance to specialize classes whenever possible to avoid the duplication of code.

  * Put most imports inside the method whenever possible, thus avoiding imports within the global space of a module. Imports at module level run for every program that imports the module, and chains of them create huge startup overhead, particularly as the code base has grown so large over time; an import inside a function costs a dictionary lookup per call. Small, cheap modules used in several places in a file (`os`, `sys`, `math`, and the like) belong at the top; keep heavy or optional imports inside the function that needs them.

  * Never use `import *`, thus it should always be clear within a module where a name comes from, i.e., `from math import sin, cos, pi`. The only exception is within the `__init__.py` module of a package, where it is permissible to import all items from a C++ extension module.

  * Prefer duck typing and polymorphism to `isinstance()` chains: a method is entitled to expect its arguments to conform to an interface specification; for example if the method prints an object, it should be expected (or documented) that the object has a `__str__()` method. A check against an abstract base class, or to narrow an argument that may legitimately be a string or a list, is fine; a ladder of concrete class checks that grows with every new type is not.

  * cctbx is Python 3 only and tracks the versions in the CI matrix (the `python_version` list in `.github/workflows/syntax.yml`). Do not add `from __future__` imports to new files; leave existing ones alone.

  * Type hints are optional. Match the host file: add them to new functions only where the file already uses them, and keep them on signatures rather than local variables.

  * Prefer the plain form over the clever one: explicit loops and sentinels rather than `for/else`, `dict.setdefault` as a lookup, the walrus operator, or nested comprehensions. No functions that only forward their arguments and no redundant guards; fix the root cause.

  * Build paths with `os.path.join`, never a hard-coded `/` or `\`; the code runs on macOS, Linux and Windows. Normalize with `os.path.normpath` before comparing paths, and guard `os.path.relpath`, which raises `ValueError` across Windows drive letters.

  * Run subprocesses through `libtbx.easy_run`, never `os.system` or raw `subprocess`. `easy_run.call(cmd)` returns the exit code and `fully_buffered(cmd)` captures the output; neither fails on its own, so a test must `assert easy_run.call(cmd) == 0` or call `.raise_if_errors()`. CI sets `PYTHONDEVMODE=1`, so a warning on a child's stderr fails `raise_if_errors()` there even when it passes locally.

### 9. Tests (see more below)

  * Any newly added functionality requires a unit test.

  * Adding a unit test to existing functionality that has none is welcome, as a change of its own.

  * Any bug fix requires a regression test.

### 10. Miscellaneous:
  
  * Some IDEs have Code inspection tools and Style formatting tools, that can help maintain the style and avoid other code pitfalls (for example: pycharm)

### 11. Commits and pull requests

  * Prefix the commit summary with a short scope hint for the module, subsystem, or command touched, followed by `: ` (for example `iotbx:`, `mmtbx:`). The summary says what changed, in one line of about 72 columns.

  * The body says why, and only where the why is not evident from the diff. Include the measured effect when a change moves numbers. Keep it to a few lines, about 5 to 8; anything past a dozen needs a reason, and a subject line alone is often enough. Write it as a short paragraph or, preferably, a bullet list with one bullet per distinct part of the change, hard-wrapped at about 72 columns with continuation lines indented under the bullet's text.

  * Leave out the investigation narrative, what you tried first, restatements of the diff, and reassurance that you ran the tests.

  * Do not add `Co-Authored-By:` or other tool-attribution trailers. Do not put private tracker keys (Jira `UR-...` and the like) in commit messages, comments, or test names; describe the bug instead. GitHub issue and PR numbers are fine.

  * Pull requests are usually rebased onto master, so the commits on a branch become the permanent history. Before pushing a branch for review, make that history read as the change, not the path to it: fold fixups, reverted experiments, and work-in-progress checkpoints into the commit they belong to, so each commit is one logical change with its tests. Non-interactively: `git reset --soft <base>` and recommit in logical pieces, or commit with `--fixup=<sha>` and run `GIT_SEQUENCE_EDITOR=true git rebase -i --autosquash <base>`. Commits on your own branch, whether pushed for CI or for a pull request, may be rewritten and force-pushed with `git push --force-with-lease --force-if-includes` until the pull request is approved, and afterwards only to rebase onto master; never rewrite master or a branch others build on.

  * Do not open a pull request on an agent's first draft or push that draft to master (pushing a work-in-progress branch for CI or for a reviewer is fine). Before either, put the agent-written code through one or more rounds of adversarial review. Review fixes are an exception to folding fixups before pushing: whether they are folded into existing commits is up to the person making the pull request and its human reviewers.

    * The reviewer did not write the code, does not carry the writer's conversation or a summary of it, and reports findings without editing the code: a fresh agent session, a subagent given the diff, the problem, and the project instructions but not the writer's reasoning, a review tool run outside the writing session, or a person.

    * It reviews the complete change, including uncommitted work and untracked new files (if the reviewer can't see the working tree, the person directing the work commits or pushes it first), against its merge base with the base branch as it now is in cctbx/cctbx_project, and ranks its findings, most severe first (if a review tool can't rank them, the person directing the work ranks them, not the writing agent):

      * high: a silent wrong result or data loss on any real path; a security hole; a crash, hang, error, or visibly wrong output on a common path that users or downstream code hit; an unintended interface change or a broken module dependency.

      * medium: a crash, hang, error, or visibly wrong output on a narrow path; a missing regression or unit test, or one that passes without the fix or never runs; a cost such as a slowdown; duplicated or dead code as section 2 describes it (high if the copies already give different results, or if the dead code is a check that was meant to run); a method added to a widely used class for a narrow use, or a check, conversion, or fix made on one path when a sibling path needs it too, as section 2 describes them; help, documentation, or a pull request description that would lead its reader to a wrong decision.

      * low: cosmetic problems; a single unused import or variable; a few repeated lines that cannot give different results, or repeated setup or data in tests; stale comments that mislead nobody about behavior; other weak tests.

    * A finding says first what goes wrong for a user or a developer, and when; then where and why. It makes sense to a reader who has not seen the diff.

    * Besides looking for bugs, it checks the change against the rules for writing one and ranks what it finds on the same scale: the change solves the stated problem and nothing more, with no code, options, files, or tests the problem does not require; each piece sits in the module where it belongs; the code reads plainly; and the tests cover the new behavior without duplicating each other.

    * Before a round is complete, check that the high and medium findings of earlier rounds are still fixed: a fresh reviewer is not told about them, and a later fix can bring one back.

    * Fixing (after confirming) or answering the findings completes a round; the person directing the agent decides when to stop. Between the final round and opening the pull request or pushing to master, change the code only as its findings or CI failures call for (rebasing and tidying the history are fine); after that, handle CI failures and review comments as usual.

    * Once the pull request is open, every push runs CI and the reviews again, so low findings alone do not justify one: fix them along with other changes, or leave them.

    * Report the rounds in the "Coding agent" section of the pull request template.

  * Fill in `.github/PULL_REQUEST_TEMPLATE.md` and keep to the length it asks for. Describe the problem solved, not just what changed. Keep the signatures existing callers use, and announce interface changes and other breaking changes to the other developers.

### 12. Writing a command-line program

  * New programs use `libtbx.program_template.ProgramTemplate`, which separates the task from its user interface: the `DataManager` reads the files, `params` holds the settings, and the program only computes.

  * Put the logic in `<module>/programs/<name>.py` as `class Program(ProgramTemplate)` with `description`, `datatypes`, `master_phil_str`, and the two required methods: `validate()` checks the inputs and raises `Sorry` on bad ones, and `run()` does the work. Override `get_results()` to return the output object and, where the results can be serialized, `get_results_as_JSON()`, which the `--json` flag writes to a file; `custom_init()` and `clean_up()` are optional.

  * Put a thin wrapper in `<module>/command_line/<name>.py`, then run `libtbx.refresh`. The `LIBTBX_SET_DISPATCHER_NAME` comment names the dispatcher; without it the name is `<module>.<name>`, and most `mmtbx` wrappers choose a `phenix.` name instead:

    ```
    # LIBTBX_SET_DISPATCHER_NAME phenix.<name>
    from iotbx.cli_parser import run_program
    from mmtbx.programs.<name> import Program

    if __name__ == "__main__":
      run_program(program_class=Program)
    ```

  * Test a program by calling `run_program(program_class=Program, args=[...], logger=null_out())` and asserting on the returned results rather than parsing printed output. A test that runs the program twice in one directory passes `--overwrite` in `args`; otherwise the `DataManager` refuses to overwrite the existing output file.

  * Do not add new programs in the older style that parses `sys.argv` itself in `command_line/`; extend existing ones only in their own style.

  * Program settings are PHIL scopes, defined as strings and parsed with `libtbx.phil.parse` (or `iotbx.phil.parse` when a parameter has `.type = unit_cell`, `space_group`, or `atom_selection`, which it registers):

    ```
    master_phil = libtbx.phil.parse("""
    nproc = 1
      .type = int
      .short_caption = Number of processors
    mode = fast *thorough exhaustive
      .type = choice
      .help = Search strategy: fast samples every tenth residue, thorough \
              covers all of them, exhaustive also tries alternate conformers.
    """)
    ```

  * Common `.type` values are `int`, `float`, `str`, `bool`, `path`, `choice`, `strings`, `ints`, and `floats`. Mark the default of a `choice` with `*`. Continue a multi-line `.help` with a trailing backslash, quoted or not; never with triple quotes or markdown.

  * `fetch` silently drops a user parameter that the master does not define. Check input with `master_phil.fetch(source=user_phil, track_unused_definitions=True)`, which returns `(working_phil, unused)`, and assert that `unused` is empty.

<a name="guidancetests"/>

## Guidance for Developing Tests

There are several reasons for writing good tests:
- **Tests ensure that the code does what it was intended to do:** During development, tests give us confidence that the code still works whenever new functionality is added. For established library code, tests can show us if code modifications -  in lower-level libraries or during refactoring -  yield errors. It may also happen that code intended to fix a bug actually produces conflicts.
- **Tests exemplify how to use your code:** Beyond the docstrings, unit tests are minimal examples that illustrate how to call the code.
- **Tests may help debugging:** It can be helpful to ask a user to run certain tests (or all tests of a module) on their system.

*Note*: not all tests available in the code base are good examples to follow. When adding a new test please follow the guidelines below. Ask questions on the cctbx mailing list.

<a name="testlocation"/>

### 1. Location:
  * Each module has a directory called regression. This is where tests should be placed. For example: `mmtbx/regression/`

  * Each module has a file called `run_tests.py`, for example `mmtbx/run_tests.py`. This file runs all tests listed in it. If you forget to add your test in that file, it won't be executed.

  * *Note*: Historically, many test files were added next to the actual implementation (in the same directory). Move one to the regression directory only in a change about that test; new tests go in `regression/`.

  * Entries in `run_tests.py` look like `"$D/regression/tst_xxx.py"`, where `$D` is the module's source directory and `$B` its build directory; a list such as `["$D/regression/tst_xxx.py", "--fast"]` passes arguments. Layouts differ per module: append to the module's main list and follow its layout.

  * Entries in `tst_list_expected_failures` or `tst_list_expected_unstable` cannot fail the suite, so moving a test there is the same as commenting it out.

<a name="testname"/>

### 2. Name:

  * The general name template for a test file is `tst_xxx.py`, where "xxx" may be the name of functionality or file being tested. Example: `tst_miller.py`.

<a name="testruntime"/>

### 3. Run time (per test file `tst_xxx.py`):

  * The faster, the better. Generally execution time should be well under 30 seconds, in exceptional cases 60 seconds should be the absolute max.

  * Slow tests may be marked as such by adding them to a list named `tst_list_slow` in the `run_tests.py` file.  These tests will not be executed by default, but can be run by adding the flag slow_tests=True to libtbx.run_tests_parallel. Slow tests should only be added with good reason, such as if 1) they are designed to test large problems that will always run slowly, such as constructing and inverting large matrices or 2) they are designed to reproduce results from a publication.

<a name="teststeps"/>

### 4. Adding a test involves three steps:

  * Create a file `tst_xxx.py`

  * Place it into the `module/regression` directory

  * Edit `module/run_tests.py` file (otherwise the test will not be executed).

<a name="testguide"/>

### 5. Guidelines for writing tests:

  * Tests should be focused, clear and exercise one functionality at a time. A general template is shown in the inset below.
  
  * Think about tests **during development**. If you start writing tests once the tool is finished, then you most likely forget important corner cases.

  * One file may contain several tests. Test entry points are plain functions; success is `print("OK")` at the end, failure an uncaught exception or assertion.

  * Ideally, the test code - "exercise" in the example below - should not exceed a page in length, so it can be quickly read and understood. This makes it also easier to fix.

  * A docstring should state the test objective, means and expected result. Docstrings should be put in triple quotes.

  * If a test fails, the failure should be obvious by showing the full traceback (no swallowing tracebacks with printing "TEST FAILED").
 
   * Output actual values in a failed assert statement:

```assert a>b, "%f > %f assertion failed" % (a,b)```

  * Compare strings with `assert not show_diff(got, expected)`: `libtbx.test_utils.show_diff` prints a readable diff and returns `True` when the strings differ.

<a name="testtools"/>

### 6. Some useful cctbx tools for tests:

  * `libtbx.test_utils` has many useful tools for tests. Use them as much as possible and add more as needed. Example: use `approx_equal` to assert that a number computed in the test is close to the expected result.

  * Auxiliary functionalities are available in specialized locations such as `cctbx/development`. An example is `cctbx/development/random_structure.py`, which generates a random atomic model. Don't hesitate to add more abstracted functionalities if they are used repeatedly across multiple tests and deemed useful for future tests.

  * Run programs with `libtbx.easy_run`. Print the command that is about to run to standard output. Use `easy_run.call` when the test only needs the exit code and the child's output should appear in the log. Use `easy_run.fully_buffered` when the test asserts on the output; it captures the output, so check `return_code` or call `.raise_if_errors()` and put `stderr_lines` in the assertion message so a failure still shows the traceback:

```
r = easy_run.fully_buffered(cmd)
assert r.return_code == 0, "\n".join(r.stderr_lines)
```

<a name="testmodelsdata"/>

### 7. How to use models and data

  * Avoid storing input files with models and data as much as possible as they take up too much space. Instead, use inputs that can be generated at run time.
  
  * Re-use models and data that are already available. For example, `mmtbx.regression` ships the model 1yjp as a string:
        ```
        from mmtbx.regression import model_1yjp
        ...
        def main():
          dm = DataManager()
          dm.process_model_str('testing', model_1yjp)
          model = dm.get_model()
        ```
    Files in `phenix_regression` or `chem_data` are located with `find_in_repositories`, skipping the test when they are absent (section 8 below).
  * Many tests don't require a full length protein. Consider using fragments of a model that exemplify the property being tested. Save these fragment(s) as PDB records or mmCIF string in the body of the test file `tst_xxx.py`. The strings can be read as pdb_input object like this: `pdb_inp = iotbx.pdb.input(lines=pdb_str.split("\n"), source_info=None)`

  * If you put a short description of the property being tested in the REMARK section of a PDB record, then it is immediately clear what the fragment is used for.
  
  * You can use `random_structure` to generate a random model.
  
  * Diffraction data can be calculated from an atomic model, for example with `phenix.fmodel`

  * `model.get_xray_structure()` returns `None` when the model has no CRYST1 record; give model literals a CRYST1 line or check for `None`.

  * `model_as_pdb()` and `hierarchy.as_pdb_string()` return an empty string when the model does not fit PDB format (a long chain id, for example); use `as_pdb_or_mmcif_string()` or `data_manager.write_model_file()`.

<a name="testnoncctbxmodules"/>

### 8. Using non-cctbx modules

cctbx stands alone: it builds, imports, and passes its tests without the other trees, so that it works for non-Phenix developers. Do not import modules outside this repository (`phenix`, `elbow`, `phaser`, and the like) in library code or tests, guarded or not; code that needs an application belongs in that application. The guarded imports already in the tree predate this rule: do not copy them.

The only outside input is data from the `chem_data` and `phenix_regression` modules, which may be absent. Locate a file with `libtbx.env.find_in_repositories` and skip the test when it returns `None`; library code raises `Sorry` instead:

```
import os
import libtbx.load_env
pdb_file = libtbx.env.find_in_repositories(
  relative_path="phenix_regression/pdb/1yjp_h.pdb",
  test=os.path.isfile)
if pdb_file is None:
  print("phenix_regression missing, skipping test")
else:
  tst_000(pdb_file)
```

<a name="testerrors"/>

### 9. How to handle errors

  * `libtbx.run_tests_parallel` shows a failed test's standard error and only summarizes its standard output, so make a failure raise rather than print.
  
  * It is OK to raise exceptions
  
  * Don't rely too much on parsing output files. Access results programmatically.

<a name="testmixed"/>

### 10. Miscellaneous:

  * It is best to keep the structure and style of tests as similar as possible, so that anyone (and not only the test author) can fix a broken test if necessary. Remember, fixing broken tests is not a pleasant exercise and often is time consuming. Therefore, any test design that can make this task easier is greatly appreciated; one is keeping tests similar in structure and style.

  * Tests should be robust w.r.t. platform, compiler and rounding errors. Keep test inputs and expected values away from an algorithm's exact thresholds: floating-point results differ in the last bits between platforms, and a test on the edge passes on one platform only.

  * Broken tests stop others from committing their code. **Fixing a failed test is the highest priority.**

<a name="testexample"/>

### 11. Example for a test:

```
from libtbx.utils import format_cpu_times
from libtbx.test_utils import approx_equal

def exercise():
  """ Make sure 2*2 is 4. """
  x = 2.
  result = x * x
  assert approx_equal(result, 4.)

if __name__ == "__main__":
  exercise()
  print(format_cpu_times())
  print("OK")
```

<a name="testetiquette"/>

### 12. Good etiquette:

  * Before committing, run the changed module's tests and the tests of the modules that use the changed code, for example `libtbx.run_tests_parallel module=mmtbx nproc=8 run_in_unique_dirs=True`, or a single file with `libtbx.python <module>/regression/tst_xxx.py`. Then run `libtbx.find_clutter` on the changed files (section 4 above).

  * Run tests from an empty scratch directory outside the checkout: `libtbx.run_tests_parallel` refuses to start in a non-empty directory, and many tests write fixed-name files into the current directory.

  * If your changes result in failed tests: Review your code and fix the tests. Even if they have been written originally by other developers. If you break code, it is your responsibility to fix it.

  * Fix tests in a timely manner.

  * Don't cheat: For example don't raise the standard deviation without understanding why the values differ more than before.

  * Don't comment out tests to prevent them from being run
