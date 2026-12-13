"""
Cases for libtbx.remove_unused_imports: files that it is to leave as they
are, reporting the line, and files that it is to edit.

Each case writes a small Python file and an instruction file in the current
folder, runs the tool on them and compares the Python file and the printed
lines with what is expected. With instructions None the instructions are the
text of python_code_parsing.unused_imports for the file (the format that
libtbx.find_unused_imports prints).
"""

import contextlib
import io
import os
from libtbx import python_code_parsing
from libtbx.command_line import remove_unused_imports
from libtbx.test_utils import show_diff

prefix = "tst_remove_unused_imports_case_"

# name, text, instructions, expected text, lines expected to be reported as
# left unchanged
cases = [
  # the tool is to leave these files as they are
  ("as_then_other",
   "from os import path as p, sep\nprint(sep)\n", None, None, [1]),
  ("other_then_as",
   "from os import sep, path as p\nprint(sep)\n", None, None, [1]),
  ("only_statement_of_block",
   "def f():\n  import os\nprint(f)\n", None, None, [2]),
  ("comment_with_name",
   "import os, sys # os , sys are needed\nprint(sys.argv)\n", None, None, [1]),
  ("comment_after_only_name",
   "import os # not used\nprint(1)\n", None, None, [1]),
  ("not_an_import",
   "import os\nresult = max(1, os, 3)\n", "os imported at line 2", None, [2]),
  ("import_after_colon",
   "x = 1\nif x: import os\n", None, None, [2]),
  ("import_and_more",
   "import os, sys; os\nprint(sys.argv)\n", "os imported at line 1", None, [1]),
  ("comment_line",
   "import os\n# os, sys\n", "os imported at line 2", None, [2]),
  ("name_not_imported_here",
   "from os import path,   sep\nprint(sep, path)\n", "os imported at line 1",
   None, [1]),
  ("inside_string",
   't = """\nimport os, sys\n"""\nprint(t)\n', "os imported at line 2",
   None, [2]),
  ("tab_indent",
   'sys = "original"\nif False:\n\tpass\n\timport os, sys\nprint(sys)\n',
   "os imported at line 4", None, [4]),
  ("string_then_import",
   't = """\nimport os, sys # """; import re\nprint(t, re)\n',
   "os imported at line 2", None, [2]),
  ("continued_line",
   "import os, \\\n  sys\nprint(sys.argv)\n", "os imported at line 1", None,
   [1]),
  ("name_not_on_line",
   "import os\nprint(os.sep)\n", "sys imported at line 1", None, [1]),
  ("empty_line",
   "\nimport os\n", "os imported at line 1", None, [1]),
  ("byte_order_mark_then_import",
   u"﻿import os, sys\nprint(sys.argv)\n", "os imported at line 1", None,
   [1]),
  # the tool is to edit these
  ("one_of_two",
   "import os, sys\nprint(sys.argv)\n", None, "import sys\nprint(sys.argv)\n",
   []),
  ("one_of_two_in_block",
   "if True:\n  import os, sys\n  print(sys.argv)\n", None,
   "if True:\n  import sys\n  print(sys.argv)\n", []),
  ("whole_line",
   "import os as o\nprint(1)\n", None, "\nprint(1)\n", []),
  ("byte_order_mark_kept",
   u"﻿# header\nimport os, sys\nprint(sys.argv)\n", "os imported at line 2",
   u"﻿# header\nimport sys\nprint(sys.argv)\n", []),
]

def run_case(name, text, instructions, expected, expected_unchanged):
  file_name = prefix + name + ".py"
  instructions_file_name = prefix + name + ".instructions"
  with open(file_name, "w") as f:
    f.write(text)
  if instructions is None:
    instructions = str(python_code_parsing.unused_imports(
      python_source_filename=file_name))
    assert instructions, "%s: no unused import found in %r" % (name, text)
  with open(instructions_file_name, "w") as f:
    f.write("In file %s:\n%s\n" % (file_name, instructions))
  out = io.StringIO()
  with contextlib.redirect_stdout(out):
    remove_unused_imports.run([instructions_file_name])
  with open(file_name) as f:
    found = f.read()
  os.remove(file_name)
  os.remove(instructions_file_name)
  if expected is None:
    expected = text
  assert not show_diff(found, expected), \
    "%s: %r became %r, expected %r" % (name, text, found, expected)
  messages = ["Line %d of %s left unchanged" % (i, file_name)
    for i in expected_unchanged]
  if expected_unchanged:
    messages.append("Errors in working with %s" % file_name)
  else:
    messages.append("Edited %s" % file_name)
  reported = out.getvalue().splitlines()
  assert reported == messages, \
    "%s: reported %r, expected %r" % (name, reported, messages)

def exercise_edit_is_correct():
  # a replacement importing an unrelated name is refused
  for line, new_line in (("import os, sys", "import re"),
                         ("import os", "import sys")):
    accepted = remove_unused_imports.edit_is_correct([line], 0, "os", new_line)
    assert not accepted, "%r accepted in place of %r" % (new_line, line)

def run():
  for case in cases:
    run_case(*case)
  exercise_edit_is_correct()

if __name__ == "__main__":
  run()
  print("OK")
