"""
Local sharpening (auto_sharpen_map_or_map_coeffs with local_sharpening=True)
called as a library function with an output directory and an output stream:
the files of the segmentation it runs go under that directory, not into
./segmented_maps of the current directory, and its log goes to the stream,
not to standard output. Calls with different output directories
(regions of a map sharpened in the same working directory) then do not
write into each other's files, also when the name of the directory holds
quotes or two backslashes in a row.
"""
import hashlib, os, sys
from io import StringIO
from libtbx.test_utils import approx_equal

def files_under(directory):
  found = []
  for folder, dirs, files in os.walk(directory):
    for f in files:
      found.append(os.path.relpath(os.path.join(folder, f), directory))
  return sorted(found)

def file_states(directory):
  """Size, modification time and SHA-256 of each file under directory."""
  states = {}
  for f in files_under(directory):
    path = os.path.join(directory, f)
    with open(path, 'rb') as fh:
      digest = hashlib.sha256(fh.read()).hexdigest()
    st = os.stat(path)
    states[f] = (st.st_size, st.st_mtime_ns, digest)
  return states

def call_capturing_stdout(function, **kw):
  """Returns what function(**kw) returns, and the text written to standard
  output (file descriptor 1) during the call."""
  streams = (sys.stdout, sys.__stdout__)
  for stream in streams:
    stream.flush()
  fd_sav = os.dup(1)
  try:
    with open('standard_output.txt', 'w') as f:
      os.dup2(f.fileno(), 1)
      try:
        result = function(**kw)
      finally:
        for stream in streams:
          stream.flush()
        os.dup2(fd_sav, 1)
  finally:
    os.close(fd_sav)
  with open('standard_output.txt') as f:
    text = f.read()
  os.remove('standard_output.txt')
  return result, text

def exercise():
  from cctbx.maptbx.segment_and_split_map import \
    auto_sharpen_map_or_map_coeffs
  from iotbx.map_model_manager import map_model_manager
  mmm = map_model_manager()
  mmm.generate_map(d_min = 3)
  map_data = mmm.map_manager().map_data()
  crystal_symmetry = mmm.map_manager().crystal_symmetry()

  start_dir = os.getcwd()
  work_dir = os.path.join(start_dir, 'tst_local_sharpening_output')
  os.mkdir(work_dir) # fails if it is there: run in an empty directory
  os.chdir(work_dir)
  names = ['region_1', 'region_2']
  if os.name != 'nt': # (a name Windows does not allow)
    # A name the parameter parser changes if it is not quoted for it
    names.append('region_3_"q"_\'_\\\\_b')
  try:
    results = {}
    region_1_files = None
    for name in names:
      if name == 'region_2':
        # (to check that the later calls leave the files of the first)
        region_1_files = file_states('region_1')
      os.mkdir(name)
      out = StringIO()
      si, standard_output = call_capturing_stdout(
        auto_sharpen_map_or_map_coeffs,
        resolution = 3,
        solvent_content = 0.88, # (as estimated; no estimate is made here)
        crystal_symmetry = crystal_symmetry,
        map = map_data.deep_copy(),
        local_sharpening = True,
        output_directory = name,
        out = out)
      results[name] = (si, out.getvalue(), files_under(name))

      # Nothing is written into the current directory
      assert sorted(os.listdir('.')) == sorted(results.keys()), \
        "local sharpening with output_directory = %s wrote into the " \
        "current directory: %s" % (name, sorted(os.listdir('.')))
      # The log, with that of the segmentation, goes to out
      assert standard_output == "", \
        "local sharpening wrote %d lines to standard output instead of " \
        "the output stream it was given; the first: %s" % (
        len(standard_output.splitlines()), standard_output.splitlines()[:3])

    for name in results:
      si, log, files = results[name]
      # the files of its segmentation are under its own directory
      segmentation_files = [f for f in files
         if f.startswith('segmented_maps' + os.sep)]
      assert os.path.join('segmented_maps',
        'segment_and_split_map_info.pkl') in segmentation_files, files
      assert 'sharpening_centers.pdb' in files, files
      assert 'Running local sharpening' in log
      assert 'Summary of b_iso values by local map:' in log
      # (a line of the log of the segmentation)
      assert 'Writing summary information to: %s' % (os.path.join(name,
        'segmented_maps', 'segment_and_split_map_info.pkl')) in log, \
        "the log of the segmentation is not in the output stream"
      assert si.map_data.all() == map_data.all()

    # The calls gave the same files and the same map, each in its own
    #  directory, and the later calls did not touch the files of the first
    for name in names[1:]:
      assert results[name][2] == results['region_1'][2], (name,
        results[name][2])
      assert approx_equal(results['region_1'][0].map_data.as_1d(),
        results[name][0].map_data.as_1d())
    assert files_under('region_1') == results['region_1'][2]
    region_1_files_after = file_states('region_1')
    changed = [f for f in region_1_files
       if region_1_files_after[f] != region_1_files[f]]
    assert not changed, \
      "the later calls changed files of region_1: %s" % changed
  finally:
    os.chdir(start_dir)

if __name__ == "__main__":
  import libtbx.load_env
  # Local sharpening boxes the map with mmtbx.command_line.map_box, which
  # imports the phenix GUI (wxGUI2) when it is loaded
  if not libtbx.env.has_module("phenix"):
    print("phenix is not available, skipping local sharpening")
  else:
    exercise()
  print("OK")
