from __future__ import absolute_import, division, print_function
from six.moves import range, zip, map

'''
Author      : Lyubimov, A.Y.
Created     : 06/02/2016
Last Changed: 02/09/2017
Description : XFEL UI Initialization module
'''

import os
import wx
import time
import collections
import numpy as np
from threading import Thread
from wx.lib.scrolledpanel import ScrolledPanel
from wx.lib.agw.floatspin import EVT_FLOATSPIN
from libtbx import easy_run

try:
  from MySQLdb import OperationalError # test import
except ImportError:
  from libtbx.utils import Sorry
  raise Sorry('Mysql not available')

from xfel.clustering.cluster import Cluster
import xfel.ui.components.xfel_gui_controls as gctr
from xfel.ui.components.online_help import open_help, HELP_TAB_PAGES
from xfel.ui.components.tooltips import setup_tooltip
import xfel.ui.components.xfel_gui_dialogs as dlg
import xfel.ui.components.xfel_gui_plotter as pltr

from xfel.ui import load_cached_settings, save_cached_settings
from xfel.ui.db import get_run_path
from xfel.ui.db.xfel_db import xfel_db_application

icons = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'icons/')

import getpass
user = getpass.getuser()

import libtbx.load_env
license = libtbx.env.under_root(os.path.join("modules","cctbx_project","LICENSE.txt"))
if not os.path.exists(license):
  license = libtbx.env.under_root(os.path.join("cctbx", "LICENSE.txt")) # conda installations

description = 'The cctbx.xfel UI is developed for use during data collection ' \
              'and initial processing of serial crystallographic data from' \
              'XFELs and synchrotrons.'

class TagSet(object):
  def __init__(self, tag_selection_mode, tags):
    assert tag_selection_mode in ['union', 'intersection']
    self.mode = tag_selection_mode
    self.tags = tags
  def __str__(self):
    if len(self.tags) > 1:
      return ", ".join([t.name for t in self.tags]) + (' (%s)' % self.mode[0])
    else:
      return ", ".join([t.name for t in self.tags])


# ------------------------------- Run Sentinel ------------------------------- #

# Set up events for and for finishing all cycles
tp_EVT_RUN_REFRESH = wx.NewEventType()
EVT_RUN_REFRESH = wx.PyEventBinder(tp_EVT_RUN_REFRESH, 1)

class RefreshRuns(wx.PyCommandEvent):
  ''' Send event when finished all cycles  '''
  def __init__(self, etype, eid):
    wx.PyCommandEvent.__init__(self, etype, eid)

class RunSentinel(Thread):
  ''' Worker thread for runs; generated so that the GUI does not lock up when
      processing is running '''

  def __init__(self,
               parent,
               active=True):
    Thread.__init__(self)
    self.parent = parent
    self.active = active

    if self.parent.params.facility.name == 'standalone':
      standalone = self.parent.params.facility.standalone
      if standalone.template is not None and '#' in standalone.template:
        from xfel.ui.db.xfel_db import numbered_run_finder
        self.finder = numbered_run_finder(self.parent.params)
      elif standalone.monitor_for == 'folders' and standalone.folders.method == 'status_file':
        from xfel.ui.db.xfel_db import cheetah_run_finder
        self.finder = cheetah_run_finder(self.parent.params)
      else:
        from xfel.ui.db.xfel_db import standalone_run_finder
        self.finder = standalone_run_finder(self.parent.params)

  def post_refresh(self):
    evt = RefreshRuns(tp_EVT_RUN_REFRESH, -1)
    wx.PostEvent(self.parent.run_window.runs_tab, evt)
    wx.PostEvent(self.parent.run_window.trials_tab, evt)

  def run(self):
    # one time post for an initial update
    self.post_refresh()
    from xfel.ui import runs_are_numbered
    db = xfel_db_application(self.parent.params)
    use_ids = not runs_are_numbered(self.parent.params)

    while self.active:
      try:
        # Find the delta
        known_runs = [r.run for r in db.get_all_runs()]
        if self.parent.params.facility.name == 'lcls':
          unknown_run_runs = [str(run['run']) for run in db.list_lcls_runs() if
                              str(run['run']) not in known_runs]
          unknown_run_paths = [''] * len(unknown_run_runs)
        elif self.parent.params.facility.name == 'standalone':
          standalone_runs = [run for run in self.finder.list_runs() if
                             run[0] not in known_runs]
          unknown_run_runs = [r[0] for r in standalone_runs]
          unknown_run_paths = [r[1] for r in standalone_runs]

        if len(unknown_run_runs) > 0:
          for run_run, run_path in zip(unknown_run_runs, unknown_run_paths):
            db.create_run(run = run_run, path = run_path)
          new_runs = [r for r in db.get_all_runs() if r.run in unknown_run_runs]
          if len(self.parent.run_window.runs_tab.persistent_tags) > 0:
            tags = [t for t in db.get_all_tags() if t.name in self.parent.run_window.runs_tab.persistent_tags]
            for r in new_runs:
              for t in tags:
                r.add_tag(t)
          # Sync new runs to rungroups
          for rungroup in db.get_all_rungroups(only_active=True):
            first_run, last_run = rungroup.get_first_and_last_runs()
            # HACK: to get working -- TODO: make nice
            if use_ids:
              first_run = first_run.id
              last_run = last_run.id if last_run is not None else None
            else:
              first_run = int(first_run.run)
              last_run = int(last_run.run) if last_run is not None else None
            rungroup.sync_runs(first_run, last_run, use_ids=use_ids)

          print("%d new runs" % len(unknown_run_runs))
          self.post_refresh()
        time.sleep(10)
      except Exception as e:
        print(e)
        wx.CallAfter(self.parent.run_window.run_light.change_status, 'alert')
        break


# ------------------------------ Calib Worker ------------------------------ #

# Requests handed from the Energy tab (main thread) to the CalibWorker. Each is
# an immutable snapshot of the inputs, appended to the tab's calib_requests
# list by the button handlers and popped by the worker, so neither side reads
# the other's mutable state.
FeeCalibRequest = collections.namedtuple('FeeCalibRequest',
                                         ['experiment', 'runs', 'energies', 'max_events'])
EbeamCalibRequest = collections.namedtuple('EbeamCalibRequest',
                                           ['experiment', 'runs', 'max_events', 'fee_eV_offset', 'fee_eV_per_pixel'])

class CalibWorker(Thread):
  ''' Worker thread to execute calibrations in the background without locking
      up the GUI. Data is read on this thread; only the drawing of results is
      handed to the main thread. Exceptions are reported with a message and the
      red light rather than raised, as this is production software; raise them
      here temporarily when debugging.'''

  def __init__(self,
               parent,
               active=True):
    Thread.__init__(self)
    self.parent = parent
    self.active = active

  def set_light(self, status):
    wx.CallAfter(self.parent.run_window.calib_light.change_status, status)

  def draw_on_main(self, name, draw):
    ''' Run a drawing closure on the main thread and set the light from its
        outcome: green when drawn, red with a message when it fails. '''
    light = self.parent.run_window.calib_light
    def _draw():
      try:
        draw()
        light.change_status('on')
      except Exception as e:
        print(f'{name} failed while plotting the results: {e}')
        light.change_status('alert')
    wx.CallAfter(_draw)

  def run(self):
    # one time setup
    try:
      self.energy_tab = self.parent.run_window.energy_tab
      self.db = xfel_db_application(self.parent.params)

      from serialtbx.util.energy_scan_notch_finder import notch_phil_string
      from xfel.command_line.fee_calibration import fee_phil_string
      from libtbx.phil import parse
      self.fee_params = parse(notch_phil_string + fee_phil_string).extract()
      wx.CallAfter(self.energy_tab.refresh_runs)
    except Exception as e:
      print(f'Calibration worker could not start: {e}')
      self.set_light('alert')
      self.active = False
      return

    while self.active:
      # list.pop is atomic, so the tab can append a request at any time
      while self.active and self.energy_tab.calib_requests:
        request = self.energy_tab.calib_requests.pop(0)
        name = 'FEE calibration' if isinstance(request, FeeCalibRequest) else 'Ebeam calibration'
        self.set_light('idle') # yellow: working
        try:
          if isinstance(request, FeeCalibRequest):
            self.run_fee_calib(request)
          else:
            self.run_ebeam_calib(request)
        except Exception as e:
          print(f'{name} failed: {e}')
          self.set_light('alert') # red: see the message above
      time.sleep(1)

  def run_fee_calib(self, request):
    from serialtbx.util.energy_scan_notch_finder import find_notch, plot_notches, calibrate_energy
    from xfel.command_line.fee_calibration import tally_fee_data

    runs = request.runs
    energies = request.energies
    rundata = tally_fee_data(request.experiment, runs, plot=False, verbose=True, max_events=request.max_events)
    notches = [find_notch(range(len(data)),
                          data,
                          self.fee_params.kernel_size,
                          self.fee_params.fit_half_range,
                          self.fee_params.baseline_cutoff)
              for data in rundata]

    spectra_fig = self.energy_tab.spectra_figure
    trendline_fig = self.energy_tab.trendline_figure
    energy_tab = self.energy_tab
    def _draw_fee():
      trendline_fig.clear()
      spectra_fig.clear()
      offset, per_px = calibrate_energy(notches,
                                        energies,
                                        use_figure=trendline_fig)
      plot_notches(runs,
                   rundata,
                   notches,
                   per_run_plots=False,
                   use_figure=spectra_fig)
      spectra_fig.canvas.draw_idle()
      trendline_fig.canvas.draw_idle()
      energy_tab.show_FEE_calib(offset, per_px)
    self.draw_on_main('FEE calibration', _draw_fee)

  def run_ebeam_calib(self, request):
    from xfel.ui.components.ebeam_plotter import gather_ebeam_fee_data, ebeam_fee_offsets, plot_ebeam_fee_comparison

    if not hasattr(self, 'loc_dir'):
      results_dir = self.parent.params.output_folder
      energy_dir = os.path.join(results_dir, '..', 'energy')
      try:
        os.makedirs(energy_dir, exist_ok=True)
        self.loc_dir = energy_dir
      except Exception:
        loc_dir = os.path.join(results_dir, 'locs')
        os.makedirs(loc_dir, exist_ok=True)
        self.loc_dir = loc_dir

    loc_parts = [f'experiment={request.experiment}',
                 f'spectrum_eV_offset={request.fee_eV_offset}',
                 f'spectrum_eV_per_pixel={request.fee_eV_per_pixel}']

    runs = [run for run in self.db.get_all_runs() if str(run.run) in request.runs]
    locfiles = []
    reordered_run_strings = []
    for run in runs:
      try:
        this_loc_parts = loc_parts[::]
        this_loc_parts.append(f'run={run.run}')
        try:
          rungroup = run.get_rungroups()[-1]
        except Exception:
          print(f'Run {run.run} does not appear to be in any rungroup. Skipping.')
          continue
        det_addr = rungroup.detector_address
        this_loc_parts.append(f'detector_address={det_addr}')
        if 'rayonix' in det_addr:
          this_loc_parts.append(f'rayonix.bin_size={rungroup.binning}')
        loc_path = os.path.join(self.loc_dir, f'{run.run}.loc')
        with open(loc_path, 'w') as locf:
          locf.write('\n'.join(this_loc_parts))
        locfiles.append(loc_path)
        reordered_run_strings.append(str(run.run))
      except Exception as e:
        print(f'Failed to load ebeam for run {run.run}')
        print(e)
        continue

    if len(locfiles) == 0:
      print('No runs to compare.')
      return

    # the slow part: every event of every run is read here, on the worker
    rundata = gather_ebeam_fee_data(locfiles, runs=reordered_run_strings, max_events=request.max_events)
    ebeam_eV_offset, ebeam_wavelength_offset = ebeam_fee_offsets(rundata)
    if ebeam_eV_offset is None:
      print('No events found with both FEE and eBeam in any run.')

    ebeam_fig = self.energy_tab.ebeam_figure
    energy_tab = self.energy_tab
    def _draw_ebeam():
      ebeam_fig.clear()
      plot_ebeam_fee_comparison(rundata, ebeam_fig)
      ebeam_fig.canvas.draw_idle()
      if ebeam_eV_offset is not None:
        energy_tab.show_ebeam_calib(ebeam_eV_offset, ebeam_wavelength_offset)
    self.draw_on_main('Ebeam calibration', _draw_ebeam)

# ------------------------------- Job Monitor ------------------------------- #

# Set up events for and for finishing all cycles
tp_EVT_JOB_MONITOR = wx.NewEventType()
EVT_JOB_MONITOR = wx.PyEventBinder(tp_EVT_JOB_MONITOR, 1)

class MonitorJobs(wx.PyCommandEvent):
  ''' Send event when finished all cycles  '''

  def __init__(self, etype, eid, trials = None, jobs = None):
    wx.PyCommandEvent.__init__(self, etype, eid)
    self.trials = trials
    self.jobs = jobs

class JobMonitor(Thread):
  ''' Monitor thread for jobs; generated so that the GUI does not lock up when
      monitoring is running '''

  def __init__(self,
               parent,
               active=True):
    Thread.__init__(self)
    self.parent = parent
    self.active = active
    self.only_active_jobs = True
    # {job.id: status} from the previous cycle, used to repaint only on a delta.
    self._last_snapshot = None

  def post_refresh(self, trials = None, jobs = None):
    evt = MonitorJobs(tp_EVT_JOB_MONITOR, -1, trials, jobs)
    wx.PostEvent(self.parent.run_window.jobs_tab, evt)

  def run(self):
    from xfel.ui.components.submission_tracker import TrackerFactory, CACHEABLE_TERMINAL

    # one time post for an initial update
    self.post_refresh()

    db = xfel_db_application(self.parent.params)
    tracker = TrackerFactory.from_params(self.parent.params)

    while self.active:
      try:
        wx.CallAfter(self.parent.run_window.jmn_light.change_status, 'idle')

        trials = db.get_all_trials()
        jobs = db.get_all_jobs(active = self.only_active_jobs)

        # Collect the jobs that still need tracking, then query the queueing system
        # in a single batched call (one squeue per cycle) rather than once per job.
        # Skip the terminal statuses (CACHEABLE_TERMINAL, which includes ERR and
        # TIMEOUT); UNKWN is intentionally NOT in that set because it is transient
        # for slurm (e.g. ensemble jobs with mixed states), so it keeps tracking.
        active_jobs = [job for job in jobs if job.status not in CACHEABLE_TERMINAL]
        new_statuses = tracker.track_many(
          [job.submission_id for job in active_jobs],
          [job.get_log_path() for job in active_jobs])
        updates = []
        for job, new_status in zip(active_jobs, new_statuses):
          # A just-submitted job may not be visible to the scheduler yet; keep it
          # SUBMITTED rather than flipping it to a transient ERR/UNKWN.
          if job.status == "SUBMITTED" and new_status in ("ERR", "UNKWN"):
            continue
          if job.status != new_status:
            updates.append((job, new_status))
        # Persist all status changes in one UPDATE (also syncs the Job objects).
        db.update_job_statuses(updates)

        # Repaint only when something actually changed (a status delta, or the
        # set of active jobs changed), to avoid needless UI churn.
        snapshot = {job.id: job.status for job in jobs}
        if snapshot != self._last_snapshot:
          self.post_refresh(trials, jobs)
          self._last_snapshot = snapshot
        wx.CallAfter(self.parent.run_window.jmn_light.change_status, 'on')
        time.sleep(10)
      except Exception as e:
        print(e)
        wx.CallAfter(self.parent.run_window.jmn_light.change_status, 'alert')
        break


# ------------------------------- Job Sentinel ------------------------------- #

# Set up events for and for finishing all cycles
tp_EVT_JOB_REFRESH = wx.NewEventType()
EVT_JOB_REFRESH = wx.PyEventBinder(tp_EVT_JOB_REFRESH, 1)

class RefreshJobs(wx.PyCommandEvent):
  ''' Send event when finished all cycles  '''
  def __init__(self, etype, eid):
    wx.PyCommandEvent.__init__(self, etype, eid)

class JobSentinel(Thread):
  ''' Worker thread for jobs; generated so that the GUI does not lock up when
      processing is running '''

  def __init__(self,
               parent,
               active=True):
    Thread.__init__(self)
    self.parent = parent
    self.active = active

  def post_refresh(self):
    pass

  def run(self):
    # one time post for an initial update
    self.post_refresh()
    db = xfel_db_application(self.parent.params)

    from xfel.ui.db.job import submit_all_jobs

    while self.active:
      try:
        submit_all_jobs(db)
        self.post_refresh()
        time.sleep(10)
      except Exception as e:
        print(e)
        wx.CallAfter(self.parent.run_window.job_light.change_status, 'alert')
        break

# ----------------------------- Progress Sentinel ---------------------------- #

# Set up events for and for finishing all cycles
tp_EVT_PRG_REFRESH = wx.NewEventType()
EVT_PRG_REFRESH = wx.PyEventBinder(tp_EVT_PRG_REFRESH, 1)

class RefreshStats(wx.PyCommandEvent):
  ''' Send event when finished all cycles  '''
  def __init__(self, etype, eid, result=None):
    wx.PyCommandEvent.__init__(self, etype, eid)
    self.result = result
  def GetValue(self):
    return self.result

class ProgressSentinel(Thread):
  ''' Worker thread for jobs; generated so that the GUI does not lock up when
      processing is running '''

  def __init__(self,
               parent,
               active=True):
    Thread.__init__(self)
    self.parent = parent
    self.active = active
    self.output = self.parent.params.output_folder
    self.number_of_pickles = 0
    self.info = {}
    self.noiso_cells = []

    # on initialization (and restart), make sure stats drawn from scratch
    self.parent.run_window.status_tab.redraw_windows = True

  def post_refresh(self):
    evt = RefreshStats(tp_EVT_PRG_REFRESH, -1, self.info)
    wx.PostEvent(self.parent.run_window.status_tab, evt)

  def run(self):
    # one time post for an initial update
    self.post_refresh()
    db = xfel_db_application(self.parent.params)

    while self.active:
      try:
        wx.CallAfter(self.parent.run_window.prg_light.change_status, 'idle')

        if len(db.get_all_trials()) > 0:
          trial = db.get_trial(
            trial_number=self.parent.run_window.status_tab.trial_no)

          trial_has_isoforms = len(trial.isoforms) > 0

          tags = self.parent.run_window.status_tab.selected_tags
          tag_ids = [tag.id for tag in tags]
          cells = db.get_stats(trial=trial, tags=tags, isigi_cutoff = self.parent.run_window.status_tab.isigi_cutoff)()

          if self.parent.run_window.status_tab.tag_trial_changed:
            self.parent.run_window.status_tab.redraw_windows = True
            self.parent.run_window.status_tab.tag_trial_changed = False

          run_numbers = []
          runs = []
          for rb in trial.rungroups:
            for run in rb.runs:
              if run.run not in run_numbers:
                if len(tags) > 0:
                  for tag in run.tags:
                    if tag.id in tag_ids:
                      run_numbers.append(run.run)
                      runs.append(run)
                else:
                  run_numbers.append(run.run)
                  runs.append(run)
          if not trial_has_isoforms:
            n_img = len(db.get_all_events(trial, runs))

          for cell in cells:
            # Check for cell isoform
            if cell.isoform is None:
              self.noiso_cells.append({'a':cell.cell_a,
                                       'b':cell.cell_b,
                                       'c':cell.cell_c,
                                       'alpha':cell.cell_alpha,
                                       'beta':cell.cell_beta,
                                       'gamma':cell.cell_gamma,
                                       'n_img':n_img})
            else:
              current_rows = self.parent.run_window.status_tab.rows
              if current_rows != {}:
                if cell.isoform._db_dict['name'] in current_rows:
                  bins = cell.bins[
                         :int(current_rows[cell.isoform._db_dict['name']]['high_bin'])]
                  highest_bin = cell.bins[int(current_rows[cell.isoform._db_dict['name']]['high_bin'])]
                else:
                  assert False, "This isoform is not available yet"
              else:
                bins = cell.bins
                d_mins = [b.d_min for b in bins]
                highest_bin = bins[d_mins.index(min(d_mins))]

              counts_all = [int(i.count) for i in bins]
              totals_all = [int(i.total_hkl) for i in bins]
              counts_highest = int(highest_bin.count)
              totals_highest = int(highest_bin.total_hkl)

              # Apply throttle to multiplicity calculation
              if trial.process_percent is None:
                process_percent = 100
              else:
                process_percent = trial.process_percent

              n_img = len(db.get_all_events(trial, runs, isoform = cell.isoform))

              # Generate multiplicity graph for isoforms
              mult_all = sum(counts_all) / sum(totals_all) / (process_percent / 100)
              mult_highest = counts_highest / totals_highest / (process_percent / 100)
              self.info[cell.isoform._db_dict['name']] = {'multiplicity_all':mult_all,
                                              'multiplicity_highest':mult_highest,
                                              'bins':bins,
                                              'isoform':cell.isoform._db_dict['name'],
                                              'a':cell.cell_a,
                                              'b':cell.cell_b,
                                              'c':cell.cell_c,
                                              'alpha':cell.cell_alpha,
                                              'beta':cell.cell_beta,
                                              'gamma':cell.cell_gamma,
                                              'n_img':n_img}
          #if len(self.noiso_cells) > 0:
          if len(self.info) == 0 and len(self.noiso_cells) > 0:
            sum_n_img = sum([cell['n_img'] for cell in self.noiso_cells])
            mean_a = sum([cell['n_img']*cell['a'] for cell in self.noiso_cells])/sum_n_img
            mean_b = sum([cell['n_img']*cell['b'] for cell in self.noiso_cells])/sum_n_img
            mean_c = sum([cell['n_img']*cell['c'] for cell in self.noiso_cells])/sum_n_img
            mean_alpha = sum([cell['n_img']*cell['alpha'] for cell in self.noiso_cells])/sum_n_img
            mean_beta  = sum([cell['n_img']*cell['beta']  for cell in self.noiso_cells])/sum_n_img
            mean_gamma = sum([cell['n_img']*cell['gamma'] for cell in self.noiso_cells])/sum_n_img
            noiso_entry = {'multiplicity_all':0,
                           'multiplicity_highest':0,
                           'bins':None,
                           'isoform':None,
                           'a':mean_a,
                           'b':mean_b,
                           'c':mean_c,
                           'alpha':mean_alpha,
                           'beta':mean_beta,
                           'gamma':mean_gamma,
                           'n_img':sum_n_img}
            self.info['noiso'] = noiso_entry
        self.post_refresh()
        self.info = {}
        wx.CallAfter(self.parent.run_window.prg_light.change_status, 'on')
        time.sleep(5)
      except Exception as e:
        print(e)
        wx.CallAfter(self.parent.run_window.prg_light.change_status, 'alert')
        break

# ----------------------------- Run Stats Sentinel ---------------------------- #

# Set up events for monitoring hitrate, indexing rate and I/sig(I)
tp_EVT_RUNSTATS_REFRESH = wx.NewEventType()
EVT_RUNSTATS_REFRESH = wx.PyEventBinder(tp_EVT_RUNSTATS_REFRESH, 1)

class RefreshRunStats(wx.PyCommandEvent):
  ''' Send event when finished all cycles  '''
  def __init__(self, etype, eid, result=None):
    wx.PyCommandEvent.__init__(self, etype, eid)
    self.result = result
  def GetValue(self):
    return self.result

class RunStatsSentinel(Thread):
  ''' Worker thread for run stats; generated so that the GUI does not lock up when
      processing is running '''
  # Per-run view: uncached runs queried per cycle. A whole trial's first
  # pass is minutes on a big database, so it is filled in a few runs at a
  # time, cycling without the pause until done.
  runs_per_query = 5

  def __init__(self,
               parent,
               active=True):
    Thread.__init__(self)
    self.parent = parent
    self.active = active
    self.output = self.parent.params.output_folder
    self.run_numbers = []
    self.stats = []
    self.run_tags = []
    self.run_statuses = []
    # Per-shot view: the HitrateStats of finished runs, which never change,
    # keyed by (run name, rungroup id); emptied when the trial or a cutoff
    # changes.
    self.hitrate_cache = {}
    self.hitrate_key = None
    # Per-run view: RunSummaryStats keeps finished runs cached, so it lives
    # across cycles and is replaced when the trial or a cutoff changes.
    self.run_summary_stats = None
    self.run_summary_key = None
    self.summary_first_cycle = True
    self.summary_run_numbers = []
    self.summaries = []
    self.summary_statuses = []
    self.summary_pending = 0

  def post_refresh(self):
    evt = RefreshRunStats(tp_EVT_RUNSTATS_REFRESH, -1)
    wx.PostEvent(self.parent.run_window.runstats_tab, evt)

  def run(self):
    # one time post for an initial update
    self.post_refresh()
    self.db = xfel_db_application(self.parent.params)

    while self.active:
      try:
        wx.CallAfter(self.parent.run_window.runstats_light.change_status, 'idle')
        self.plot_stats()
        self.fetch_timestamps(indexed=True)
        self.fetch_timestamps(indexed=False)
        self.post_refresh()
        if self.summary_pending:
          time.sleep(0.2)
        else:
          wx.CallAfter(self.parent.run_window.runstats_light.change_status, 'on')
          time.sleep(5)
      except Exception as e:
        # The tab restarts the sentinel when it is next shown.
        print("Run stats update failed: %s" % e)
        wx.CallAfter(self.parent.run_window.runstats_light.change_status, 'alert')
        break

  def refresh_stats(self):
    from xfel.ui.db.stats import HitrateStats, RunSummaryStats
    from xfel.ui.db.run import run_sort_key
    from xfel.ui.db.job import finished_job_statuses
    import copy
    tab = self.parent.run_window.runstats_tab
    if tab.trial_no is not None:
      trial = self.db.get_trial(trial_number=tab.trial_no)
      selected_runs = copy.deepcopy(tab.selected_runs)
      per_run = tab.per_run
      # Build locally and assign at the end so the GUI thread never sees
      # half-filled lists.
      run_numbers = []
      trial_ids = []
      rungroup_ids = []
      stats = []
      trgr = {}
      run_tags = []
      run_statuses = []
      # The selected runs with their rungroups, in run order rather than
      # rungroup order, so both plots read left to right in time
      pairs = []
      for rg in trial.rungroups:
        for run in rg.runs:
          if run.run in selected_runs and all(run.run != r.run for r, _ in pairs):
            pairs.append((run, rg))
      pairs.sort(key=lambda pair: run_sort_key(pair[0].run))
      jobs = self.db.get_all_jobs()
      for run, rg in pairs:
        run_numbers.append(run.run)
        trial_ids.append(trial.id)
        rungroup_ids.append(rg.id)
        trgr[run.run] = (trial, rg, run)
        run_tags.append([tag.name for tag in run.tags])
        status = 'UNKWN'
        for job in jobs:
          try:
            ok = job.run.run == run.run and job.rungroup.id == rg.id and job.trial.id == trial.id
          except AttributeError:
            pass
          else:
            if ok:
              status = job.status
              break
        run_statuses.append(status)
      if not per_run:
        # Per shot: every image of the run. A finished run's stats never
        # change, so they are fetched once; a run without a job is not
        # finished, it may get one.
        key = (trial.id, tab.d_min, tab.i_sigi)
        if self.hitrate_key != key:
          self.hitrate_cache = {}
          self.hitrate_key = key
        for (run, rg), status in zip(pairs, run_statuses):
          cached = self.hitrate_cache.get((run.run, rg.id))
          if cached is None:
            cached = HitrateStats(self.db, run.run, trial.trial, rg.id,
                                  i_sigi_cutoff=tab.i_sigi,
                                  d_min=tab.d_min,
                                  run=run, trial=trial, rungroup=rg)()
            if status in finished_job_statuses and status != 'UNKWN':
              self.hitrate_cache[(run.run, rg.id)] = cached
          stats.append(cached)
      if per_run:
        # Per run: counts from one aggregate query, finished runs cached.
        # A run without a job is not finished, so it is queried each cycle.
        key = (trial.id, tab.n_strong, tab.ratio, tab.d_min, tab.i_sigi)
        if self.run_summary_key != key:
          self.run_summary_stats = RunSummaryStats(self.db, trial, n_strong_cutoff=tab.n_strong,
                                                   ratio_cutoff=tab.ratio, d_min=tab.d_min, i_sigi_cutoff=tab.i_sigi)
          self.run_summary_key = key
          # The first cycle queries a few runs so the plot appears within
          # seconds; the next one takes the rest in a single query, which
          # costs a few times less per event than the same runs in chunks.
          self.summary_first_cycle = True
        statuses = {}
        for run_no, rg_id, status in zip(run_numbers, rungroup_ids, run_statuses):
          statuses[(run_no, rg_id)] = status if status != 'UNKWN' else 'Not found'
        summaries = self.run_summary_stats(statuses, max_query=self.runs_per_query if self.summary_first_cycle else None)
        self.summary_first_cycle = False
        # Kept apart from run_numbers, which fetch_timestamps pairs with the
        # per-shot stats
        self.summary_run_numbers = run_numbers
        self.summaries = [summaries[(run_no, rg_id)] for run_no, rg_id in zip(run_numbers, rungroup_ids)]
        self.summary_statuses = run_statuses
        self.summary_pending = self.run_summary_stats.pending
      else:
        self.run_numbers = run_numbers
        self.stats = stats
        self.trgr = trgr
        self.run_tags = run_tags
        self.run_statuses = run_statuses

  def get_xtc_process_params_for_run(self, trial, rg, run):
    params = {}
    params['experiment'] = str(self.parent.db.params.facility.lcls.experiment)
    try:
      params['output_dir'] = os.path.join(str(self.parent.db.params.output_folder),
        "r%04d"%(int(run.run)), "%03d_rg%03d"%(trial.trial, rg.rungroup_id), "all")
    except ValueError:
      params['output_dir'] = os.path.join(str(self.parent.db.params.output_folder),
        "r%s"%(run.run), "%03d_rg%03d"%(trial.trial, rg.rungroup_id), "all")
    params['run'] = run.run
    params['address'] = rg.detector_address
    params['format'] = rg.format
    params['config'] = rg.config_str if hasattr(rg, 'config_str') else None
    params['beamx'] = rg.beamx if hasattr(rg, 'beamx') else None
    params['beamy'] = rg.beamy if hasattr(rg, 'beamy') else None
    params['distance'] = rg.detz_parameter if hasattr(rg, 'detz_parameter') else None
    params['bin_size'] = rg.binning if hasattr(rg, 'binning') else None
    params['energy'] = rg.energy if hasattr(rg, 'energy') else None
    params['gain_mask_level'] = rg.gain_mask_level if hasattr(rg, 'gain_mask_level') else None
    return params

  def fetch_timestamps(self, indexed=False):
    from xfel.ui.components.run_stats_plotter import \
      get_multirun_should_have_indexed_timestamps, get_paths_from_timestamps, get_strings_from_timestamps
    runs, timestamps = \
      get_multirun_should_have_indexed_timestamps(self.stats,
                                                  self.run_numbers,
                                                  self.parent.run_window.runstats_tab.d_min,
                                                  self.parent.run_window.runstats_tab.n_strong,
                                                  indexed=indexed)

    image_paths_by_run = []
    timestamps_and_params_by_run = []
    for i in range(len(runs)):
      run = runs[i]
      ts = timestamps[i]
      outdir = "out" if indexed else "all"
      prepend = os.path.join(get_run_path(self.output, *self.trgr[run]), outdir)
      tag = "idx" if indexed else "shot"
      image_paths = get_paths_from_timestamps(ts, prepend=prepend, tag=tag, ext=self.trgr[run][1].format)
      image_paths_by_run.append(image_paths)
      timestamp_strings = get_strings_from_timestamps(ts, long_form=True)
      timestamps_and_params_by_run.append((self.get_xtc_process_params_for_run(*self.trgr[run]), timestamp_strings))
    if indexed:
      self.parent.run_window.runstats_tab.strong_indexed_image_timestamps = \
        timestamps_and_params_by_run
      self.parent.run_window.runstats_tab.strong_indexed_image_paths = \
        image_paths_by_run
    else:
      self.parent.run_window.runstats_tab.should_have_indexed_timestamps = \
        timestamps_and_params_by_run
      self.parent.run_window.runstats_tab.should_have_indexed_image_paths = \
        image_paths_by_run

  def plot_stats(self):
    from xfel.ui.components.run_stats_plotter import get_multirun_stats, plot_run_stats, plot_run_summaries
    self.refresh_stats()
    tab = self.parent.run_window.runstats_tab
    sizex, sizey = tab.runstats_panelsize
    figure = tab.figure
    if tab.per_run:
      run_numbers = list(self.summary_run_numbers)
      summaries = list(self.summaries)
      statuses = list(self.summary_statuses)
      high_vis = self.parent.high_vis
      def _draw_summaries():
        try:
          figure.clear()
          plot_run_summaries(run_numbers, summaries, statuses, figure, high_vis=high_vis)
          figure.canvas.draw_idle()
          tab.fill_summary_table(run_numbers, summaries, statuses)
          # Nothing per shot is drawn, so canvas clicks have nothing to open
          tab.plotted_stats = []
          tab.plotted_run_numbers = []
        except Exception as e:
          print("Run stats plot failed: %s" % e)
          self.parent.run_window.runstats_light.change_status('alert')
      wx.CallAfter(_draw_summaries)
      return
    stats = list(self.stats)
    run_numbers = list(self.run_numbers)
    run_tags = list(self.run_tags)
    run_statuses = list(self.run_statuses)
    d_min = tab.d_min
    n_multiples = tab.n_multiples
    ratio = tab.ratio
    n_strong = tab.n_strong
    i_sigi = tab.i_sigi
    entire_expt = tab.entire_expt
    high_vis = self.parent.high_vis
    # The sliding-window rates are computed here, on the sentinel thread;
    # only the drawing is handed to the GUI thread.
    stats_tuple, run_tags_with_data, run_statuses_with_data = get_multirun_stats(
      stats, run_numbers, d_min, n_multiples=n_multiples, ratio_cutoff=ratio,
      n_strong_cutoff=n_strong, i_sigi_cutoff=i_sigi,
      run_tags=run_tags, run_statuses=run_statuses)
    def _draw():
      # Runs on the GUI thread, outside the sentinel loop's handler.
      try:
        figure.clear()
        plot_run_stats(
          stats_tuple, d_min,
          n_multiples=n_multiples,
          run_tags=run_tags_with_data,
          run_statuses=run_statuses_with_data,
          minimalist=entire_expt,
          interactive=True,
          xsize=(sizex-25)/85, ysize=(sizey-25)/95,  # convert px to inches with fudge factor
          high_vis=high_vis,
          figure=figure)
        figure.canvas.draw_idle()
        # What the click handler maps clicks against: exactly what was drawn.
        tab.plotted_stats = stats
        tab.plotted_run_numbers = run_numbers
      except Exception as e:
        print("Run stats plot failed: %s" % e)
        self.parent.run_window.runstats_light.change_status('alert')
    wx.CallAfter(_draw)

class ImageDumpThread(Thread):
  def __init__(self,
               command):
    Thread.__init__(self)
    self.active = True
    self.command = command

  def run(self):
    print(self.command)
    easy_run.fully_buffered(command=self.command).show_stderr()

# ----------------------------- Unit Cell Sentinel ----------------------------- #

# Set up events for monitoring unit cell statistics
tp_EVT_UNITCELL_REFRESH = wx.NewEventType()
EVT_UNITCELL_REFRESH = wx.PyEventBinder(tp_EVT_UNITCELL_REFRESH, 1)

class RefreshUnitCell(wx.PyCommandEvent):
  ''' Send event when finished all cycles  '''
  def __init__(self, etype, eid):
    wx.PyCommandEvent.__init__(self, etype, eid)

# Which unit cell parameters vary independently, and so are worth clustering on,
# for each crystal system. None means the cell has too few degrees of freedom to
# cluster. Note the lengths alone are used where the angles are free but not
# informative, as for monoclinic and triclinic cells.
CLUSTERING_FEATURE_VECTORS = {
  "Triclinic": "a,b,c",
  "Monoclinic": "a,b,c",
  "Orthorhombic": "a,b,c",
  "Tetragonal": "a,c",
  "Hexagonal": "a,c",
  "Cubic": None,
}

# What the Unit Cell tab clusters with: the space group symbol the features were
# chosen for, the cell parameters making up the feature vector (in the order of
# xfel_gui_dialogs.CELL_PARAMETERS), the DBSCAN epsilon, whether to plot every
# pair of features rather than the first three, and what to draw beside the
# projections ('probability' plot or 'volume' histogram). The tab rebinds its
# record as a whole whenever any of these change and never mutates it, so the
# sentinel thread, which reads it once per cycle, sees either the old or the new
# settings and never a mixture.
ClusterSettings = collections.namedtuple('ClusterSettings',
                                         ['space_group', 'features', 'eps', 'plot_all_pairs', 'side_plot'])

# Which cells the Unit Cell tab takes as outliers: the histograms leave them
# out, while the cluster plot clusters on every cell and then zooms in on the
# rest. The mode ('none', 'iqr' or 'ranges'), the interquartile
# range multiplier used in mode 'iqr', the six (low, high) pairs used in mode
# 'ranges' (in the order of xfel_gui_dialogs.CELL_PARAMETERS, None for an open
# side), and whether the cluster plot hides the cells no cluster claimed. The
# values of the modes not in use are kept so the dialog can offer them again.
# Rebound as a whole and never mutated, like ClusterSettings.
OutlierSettings = collections.namedtuple('OutlierSettings',
                                         ['mode', 'iqr_ratio', 'ranges', 'hide_unclustered'])

def clustering_feature_vector(sginfo):
  ''' The default feature vector to cluster the cells of a space group on, or
      None if the crystal system has too few free parameters to be worth clustering.

      Trigonal groups need more than the crystal system to decide, because they
      are used with either of two cell settings and the free parameters differ:
      on hexagonal axes a equals b and gamma is 120, leaving a and c free, while
      on rhombohedral axes a, b and c are all equal, as are the three angles,
      leaving a and alpha. Both report a crystal system of Trigonal, so ask cctbx
      for a cell obeying the symmetry and read the setting off its gamma. '''
  crystal_system = sginfo.group().crystal_system()
  if crystal_system != "Trigonal":
    return CLUSTERING_FEATURE_VECTORS.get(crystal_system)
  gamma = sginfo.any_compatible_unit_cell(volume=1.e6).parameters()[5]
  return "a,c" if abs(gamma - 120.) < 1.e-6 else "a,alpha"

class UnitCellSentinel(Thread):
  ''' Worker thread for unit cell analysis; generated so that the GUI does not lock up when
      processing is running '''

  def __init__(self,
               parent,
               active=True):
    Thread.__init__(self)
    self.parent = parent
    self.active = active

  def post_refresh(self):
    evt = RefreshUnitCell(tp_EVT_UNITCELL_REFRESH, -1)
    wx.PostEvent(self.parent.run_window.unitcell_tab, evt)

  def run(self):
    import xfel.ui.components.xfel_gui_plotter as pltr

    # one time post for an initial update
    self.post_refresh()
    self.db = xfel_db_application(self.parent.params)

    while self.active:
      try:
        wx.CallAfter(self.parent.run_window.unitcell_light.change_status, 'idle')
        # The tab's trial object belongs to the main thread's database
        # connection, which is not safe to use from this thread while the main
        # thread is also querying: fetch the trial again over this thread's own
        # connection, so the run groups, runs and tags the stats walk through
        # are read over it too. No trial selected means nothing to plot.
        tab_trial = self.parent.run_window.unitcell_tab.trial
        trial = self.db.get_trial(trial_id=tab_trial.id) if tab_trial is not None else None
        tag_sets = self.parent.run_window.unitcell_tab.tag_sets if trial is not None else []
        sizex, sizey = self.parent.run_window.unitcell_tab.unit_cell_panelsize

        info_list = []
        legend_list = []
        for tag_set in tag_sets:
          legend_list.append(str(tag_set))
          cells = self.db.get_stats(trial=trial,
                                    tags=tag_set.tags,
                                    isigi_cutoff=1.0,
                                    tag_selection_mode=tag_set.mode)()
          info = []
          for cell in cells:
            info.append({'a':cell.cell_a,
                         'b':cell.cell_b,
                         'c':cell.cell_c,
                         'alpha':cell.cell_alpha,
                         'beta':cell.cell_beta,
                         'gamma':cell.cell_gamma,
                         'n_img':0})
          info_list.append(info)

        # One snapshot of the outlier settings, see OutlierSettings
        outlier_settings = self.parent.run_window.unitcell_tab.outlier_settings
        iqr_ratio = outlier_settings.iqr_ratio if outlier_settings.mode == 'iqr' else None
        ranges = outlier_settings.ranges if outlier_settings.mode == 'ranges' else None

        figure = self.parent.run_window.unitcell_tab.figure
        plotter = pltr.PopUpCharts(interactive=True, figure=figure)

        if not self.parent.run_window.unitcell_tab.plot_clusters:
          # the histograms leave the outliers out
          _info_list = [pltr.select_cells(info, iqr_ratio=iqr_ratio, ranges=ranges) for info in info_list]
          _legend_list = legend_list
          _xsize = (sizex-115)/82
          _ysize = (sizey-115)/82
          _high_vis = self.parent.high_vis
          def _draw_uc():
            figure.clear()
            _plotter = pltr.PopUpCharts(interactive=True, figure=figure)
            _plotter.plot_uc_histogram(
              info_list=_info_list,
              legend_list=_legend_list,
              xsize=_xsize, ysize=_ysize,
              high_vis=_high_vis,
              iqr_ratio=None) # already rejected above
            figure.canvas.draw_idle()
          wx.CallAfter(_draw_uc)
        elif len(info_list) > 0:
          from uc_metrics.clustering.step1 import phil_scope
          from uc_metrics.clustering.step_dbscan3d import dbscan_plot_manager

          if len(info_list) > 1:
            print("Warning, only first tag set will be plotted")

          # One snapshot of the clustering settings, see ClusterSettings
          settings = self.parent.run_window.unitcell_tab.cluster_settings
          sg = settings.space_group
          params = phil_scope.extract()
          params.input.space_group = sg

          iterable = ["{a} {b} {c} {alpha} {beta} {gamma} ".format(**c) + sg for c in info_list[0]]
          if hasattr(params.input, "iterable") and params.input.iterable == [None]: # seems to be the case recently, new python issue?
            del(params.input.iterable[0])
            params.input.iterable.extend(iterable)
          elif not hasattr(params.input.iterable):
            params.input.__inject__('iterable', iterable)
          else:
            assert False, 'Iterable already populated'
          params.file_name = None
          params.cluster.dbscan.eps = settings.eps
          params.show_plot = True
          params.plot.legend = legend_list[0]
          # Every cell is clustered on: the outlier settings only choose where
          # the plot zooms in afterwards. These are the cells DBSCAN left unassigned.
          show_unclustered = not outlier_settings.hide_unclustered
          params.plot.outliers = show_unclustered

          features = settings.features
          params.input.feature_vector = ",".join(features)

          if len(features) >= 2:
            figure = self.parent.run_window.unitcell_tab.figure
            _params = params
            # Run the clustering here on the worker thread (heavy numeric work,
            # no GUI interaction). Only the drawing into the embedded figure must
            # happen on the main thread, so build the plot manager now and pass
            # it into the CallAfter closure purely for rendering. Keeping a
            # reference here also lets us write the covariance pickle below.
            plots = dbscan_plot_manager(_params)
            labels = [dlg.CELL_PARAMETER_LABELS[f] for f in features]
            # the cells in the order the plot manager saw them, for the volume histogram
            cells = [(c['a'], c['b'], c['c'], c['alpha'], c['beta'], c['gamma']) for c in info_list[0]]
            zoom = None
            if iqr_ratio is not None or ranges is not None:
              zoom = np.array(list(pltr.accepted_cells(info_list[0], iqr_ratio=iqr_ratio, ranges=ranges)), dtype=bool)
            def _draw_cluster():
              figure.clear()
              shown = pltr.plot_unit_cell_clustering(figure, plots, cells,
                                                     all_pairs=settings.plot_all_pairs,
                                                     side_plot=settings.side_plot,
                                                     outliers=show_unclustered,
                                                     zoom=zoom, ranges=ranges)
              title = 'Clustered on %s' % ', '.join(labels)
              if shown < len(labels):
                title += '; showing %s' % ', '.join(labels[:shown])
              figure.suptitle(title)
              figure.canvas.draw_idle()
            wx.CallAfter(_draw_cluster)
            cluster_dir = os.path.join(self.parent.params.output_folder, "cluster")
            if not os.path.isdir(cluster_dir):
              os.makedirs(cluster_dir)
            cluster_file = os.path.join(cluster_dir,"cluster_%s.pickle"%(plots.FV.sample_name.strip().replace(" ", "_")))
            print("Writing cluster to", cluster_file)
            import pickle
            with open(cluster_file,"wb") as FF:
              pickle.dump(
                dict(populations=plots.pop,
                     features=plots.FV.features_,
                     info=plots.FV.output_info,
                     sample=plots.FV.sample_name),FF
                )
          else:
            print("Clustering needs at least two free unit cell parameters; space group %s offers %s" % (sg, ", ".join(features) or "none"))

        self.post_refresh()
        wx.CallAfter(self.parent.run_window.unitcell_light.change_status, 'on')
        time.sleep(15)
      except Exception as e:
        print(e)
        wx.CallAfter(self.parent.run_window.unitcell_light.change_status, 'alert')
        break

# ------------------------------- Frames Sentinel ------------------------------- #

# Set up events for FramesSeninel
tp_EVT_FRAMES_REFRESH = wx.NewEventType()
EVT_FRAMES_REFRESH = wx.PyEventBinder(tp_EVT_FRAMES_REFRESH, 1)

class RefreshFrames(wx.PyCommandEvent):
  ''' Send event when finished all cycles  '''

  def __init__(self, etype, eid):
    wx.PyCommandEvent.__init__(self, etype, eid)

class FramesSentinel(Thread):
  ''' Worker thread for frames; generated so that the GUI does not lock up when
      processing is running '''

  def __init__(self,
               parent,
               active=True):
    Thread.__init__(self)
    self.parent = parent
    self.active = active

  def post_refresh(self):
    pass

  def run(self):
    # one time post for an initial update
    self.post_refresh()
    db = xfel_db_application(self.parent.parent.params)

    while self.active:
      try:
        # Read from cached Python attributes maintained by the parent's event handlers
        # rather than calling wx widget methods directly from this background thread.
        trial = db.get_trial(trial_number=int(self.parent.selected_trial_number))
        runs = [db.get_run(run_number=int(r)) for r in list(self.parent.selected_run_numbers)]
        print("Total events in trial", trial.trial, end=' ')
        if len(runs) == 0:
          runs = None
        else:
          print("runs", ", ".join(sorted([str(r.run) for r in runs])), end=' ')
        print(":", len(db.get_all_events(trial, runs)))
        self.post_refresh()
        time.sleep(2)
      except Exception as e:
        print(e)
        #wx.CallAfter(self.parent.run_window.frames_light.change_status, 'alert')
        break

# ------------------------------- Clustering --------------------------------- #

# Set up events for and for finishing all cycles
tp_EVT_CLUSTERING = wx.NewEventType()
EVT_CLUSTERING = wx.PyEventBinder(tp_EVT_CLUSTERING, 1)

class ClusteringResult(wx.PyCommandEvent):
  ''' Send event when finished all cycles  '''

  def __init__(self, etype, eid, result=None):
    wx.PyCommandEvent.__init__(self, etype, eid)
    self.result = result
  def GetValue(self):
    return self.result

class Clusterer():
  def __init__(self, trial, runblocks, tags, output, sample_size, threshold):
    self.trial = trial
    self.runblocks = runblocks
    self.tags = tags
    self.output = output
    self.sample_size = sample_size
    self.threshold = threshold

  def unit_cell_clustering(self):

    # 1. Get all pickle files, check if new ones arrived
    run_numbers = []
    rb_paths = []
    tag_ids = set([t.id for t in self.tags])
    for rb in self.runblocks:
      for run in rb.runs:
        if run.run not in run_numbers:
          if len(tag_ids) > 0:
            run_tag_ids = set([t.id for t in run.tags])
            if len(tag_ids.intersection(run_tag_ids)) == 0:
              continue
          run_numbers.append(run.run)
          # test for integration folder
          path = os.path.join(get_run_path(self.output, self.trial, rb, run), "integration")
          if not os.path.exists(path):
            path = os.path.join(get_run_path(self.output, self.trial, rb, run), "out")
          rb_paths.append(path)

    all_pickles = []

    for path in rb_paths:
      try:
        pickles = [os.path.join(path, i) for i in os.listdir(path) if
                   i.endswith('pickle') and 'int-' in i]
        all_pickles = all_pickles + pickles
      except OSError as error:
        print('Folder not found!')
        print(error)

    if len(all_pickles) == 0:
      print('No images integrated (yet)')
      return

    # If clustering button was pressed, do clustering
    # 2. Pick subset
    subset = list(np.random.choice(all_pickles, size=int(self.sample_size)))

    # 3. Do clustering
    ucs = Cluster.from_files(subset, use_b=True)
    clusters, _ = ucs.ab_cluster(self.threshold,
                                 log=False, write_file_lists=False,
                                 schnell=False, doplot=False)
    return clusters

class ClusteringWorker(Thread):
  ''' Worker thread for jobs; generated so that the GUI does not lock up when
      processing is running '''

  def __init__(self,
               parent,
               trial,
               runblocks,
               tags,
               output,
               sample_size=1000,
               threshold=250,):
    Thread.__init__(self)
    self.parent = parent
    self.trial = trial
    self.runblocks = runblocks
    self.tags = tags
    self.output = output
    self.sample_size = sample_size
    self.threshold = threshold

  def run(self):
    clusterer = Clusterer(self.trial, self.runblocks, self.tags, self.output,
                          self.sample_size, self.threshold)
    self.clusters = clusterer.unit_cell_clustering()

    evt = ClusteringResult(tp_EVT_CLUSTERING, -1, self.clusters)
    wx.PostEvent(self.parent, evt)

# ----------------------------- Merging Stats Sentinel ---------------------------- #

# Set up events for monitoring merging stats
tp_EVT_MERGINGSTATS_REFRESH = wx.NewEventType()
EVT_MERGINGSTATS_REFRESH = wx.PyEventBinder(tp_EVT_MERGINGSTATS_REFRESH, 1)

class RefreshMergingStats(wx.PyCommandEvent):
  ''' Send event when finished all cycles  '''
  def __init__(self, etype, eid, result=None):
    wx.PyCommandEvent.__init__(self, etype, eid)
    self.result = result
  def GetValue(self):
    return self.result

# Detector drift (cctbx.xfel.drift) on the Merging stats tab. The settings are
# the scraping and coloring choices the page offers; the tab rebinds its record
# whole, and the sentinel reads it once per cycle, as with the Unit Cell tab's
# ClusterSettings. The result is what the sentinel hands back: the drift table
# for one dataset version at one set of settings, or a message saying why there
# is none.
DriftSettings = collections.namedtuple('DriftSettings', ['origin', 'color_by', 'unit_cell', 'uncertainties', 'iqr_ratio'])
DriftResult = collections.namedtuple('DriftResult', ['version_id', 'settings', 'table', 'message'])
DRIFT_ORIGINS = ['first', 'average', 'distribution', 'panel_com_first', 'panel_com_average', 'panel_com_distribution']
DRIFT_COLOR_BY = ['run', 'rungroup', 'chunk', 'task', 'trial', 'merge']
DRIFT_UNIT_CELLS = ['average', 'distribution']
DRIFT_IQR_RATIO = 1.5  # the ratio the drift page starts with when rejecting outliers

def drift_parameters(settings):
  ''' cctbx.xfel.drift parameters for a DriftSettings, with plotting set up for
      embedding in the GUI. '''
  from xfel.util.drift import phil_scope
  params = phil_scope.extract()
  params.scrap.origin = settings.origin
  params.scrap.uncertainties = settings.uncertainties
  params.scrap.unit_cell = settings.unit_cell
  params.scrap.iqr_ratio = settings.iqr_ratio
  params.plot.color.by = settings.color_by
  params.plot.show = False
  return params

def drift_entries_for_version(app, version):
  ''' The ensemble refinement output behind a dataset version, as the
      (combine_phil_path, metadata) entries drift's ExplicitDriftScraper reads:
      one per chunk of every run whose local job the version holds, found by
      walking that job's task back to the ensemble refinement task and taking
      the task's run path. Empty when the pipeline has no ensemble refinement
      or nothing has been written yet. The metadata comes from the database
      rather than from the paths, so run names of any form are fine. '''
  import glob
  import re
  entries = []
  for job in version.jobs:
    if job.trial is None or job.rungroup is None or job.run is None:
      continue  # a global job (merging, phenix) belongs to the version as a whole
    task = job.task
    while task is not None and task.type != 'ensemble_refinement':
      task = task.parent
    if task is None:
      continue
    run_path = get_run_path(app.params.output_folder, job.trial, job.rungroup, job.run, task)
    pattern = os.path.join(run_path, 'combine_experiments_t%03d' % job.trial.trial,
                           'intermediates', '*_combine_experiments.phil')
    for combine_phil_path in sorted(glob.glob(pattern)):
      match = re.search(r'chunk(\d+)', os.path.basename(combine_phil_path))
      entries.append((combine_phil_path,
                      {'merge': 'v%03d' % version.version, 'run': str(job.run.run),
                       'rungroup': job.rungroup.id, 'trial': job.trial.trial, 'task': task.id,
                       'chunk': int(match.group(1)) if match else 0}))
  return entries

def stats_figure_size(page_size):
  ''' Size in inches of the merging statistics figure for a plot page of the
      given pixel size, never below one inch: a page that is not showing can
      report a size of one pixel, which must not become a negative figure. '''
  width, height = page_size
  return max((width - 25) / 85, 1.0), max((height - 25) / 95, 1.0)

class MergingStatsSentinel(Thread):
  ''' Worker thread for merging stats; generated so that the GUI does not lock up when
      processing is running '''

  def __init__(self,
               parent,
               active=True):
    Thread.__init__(self)
    self.parent = parent
    self.active = active
    self.output = self.parent.params.output_folder

    # on initialization (and restart), make sure run stats drawn from scratch
    self.parent.run_window.mergingstats_tab.redraw_windows = True

  def post_refresh(self):
    evt = RefreshMergingStats(tp_EVT_MERGINGSTATS_REFRESH, -1)
    wx.PostEvent(self.parent.run_window.mergingstats_tab, evt)

  def run(self):
    # one time post for an initial update
    self.post_refresh()
    self.db = xfel_db_application(self.parent.params)

    while self.active:
      try:
        wx.CallAfter(self.parent.run_window.mergingstats_light.change_status, 'idle')
        self.plot_stats_static()
        self.scrap_drift()
        self.post_refresh()
        wx.CallAfter(self.parent.run_window.mergingstats_light.change_status, 'on')
        time.sleep(5)
      except Exception as e:
        print(e)
        wx.CallAfter(self.parent.run_window.mergingstats_light.change_status, 'alert')
        break

  def plot_stats_static(self):
    from xfel.ui.db.merging_log_scraper import Scraper

    if not self.parent.run_window.mergingstats_tab.dataset_versions: return

    sizex, sizey = stats_figure_size(self.parent.run_window.mergingstats_tab.mergingstats_panelsize)

    if len(self.parent.run_window.mergingstats_tab.dataset_versions) > 1:
      # Several versions at once: an embedding plot belongs to one merging run,
      # so there is no single one to show.
      self.parent.run_window.mergingstats_tab.cosym_pngs = []
      all_results = []
      for folder in self.parent.run_window.mergingstats_tab.dataset_versions:
        scraper = Scraper(folder, '#')
        all_results.append(scraper.scrape())
      self.parent.run_window.mergingstats_tab.png = scraper.plot_many_results(all_results,
                                                                              self.parent.run_window.mergingstats_tab.dataset_name,
                                                                              sizex, sizey, interactive=False)
    else:
      from xfel.ui.db.merging_log_scraper import find_cosym_embedding_plots
      version_path = self.parent.run_window.mergingstats_tab.dataset_versions[0]
      # Only a path lookup, so it is safe to do on this worker thread; the tab
      # loads and draws the images on the main thread.
      self.parent.run_window.mergingstats_tab.cosym_pngs = find_cosym_embedding_plots(
        version_path, self.parent.run_window.mergingstats_tab.merging_task_parameters)
      scraper = Scraper(version_path, '%')
      results = scraper.scrape()
      self.parent.run_window.mergingstats_tab.png = scraper.plot_single_results(results,
                                                                                self.parent.run_window.mergingstats_tab.dataset_name,
                                                                                sizex, sizey, interactive=False)
    self.parent.run_window.mergingstats_tab.redraw_windows = True

  def scrap_drift(self):
    ''' Build the detector drift table for the tab's selected version, when its
        drift page is showing. Reading every chunk's refined experiments is slow,
        so results are cached per chunk beside the dataset's version folders and
        only new or changed chunks are read again; a cycle with nothing new costs
        a few file stats. Everything here runs over this thread's own database
        connection; the table is handed to the main thread to draw. '''
    import pickle
    from xfel.util.drift import DriftTable, DriftScraperFactory, ExplicitDriftScraper
    tab = self.parent.run_window.mergingstats_tab
    if not tab.drift_wanted:
      return
    version_id = tab.drift_version_id
    settings = tab.drift_settings  # one snapshot, see DriftSettings
    if version_id is None:
      tab.drift_result = DriftResult(None, settings, None, 'Select a dataset version.')
      return
    try:
      version = self.db.get_dataset_version(version_id)
      entries = drift_entries_for_version(self.db, version)
    except Exception as e:
      # Report on the drift page and leave the statistics running
      import traceback
      traceback.print_exc()
      tab.drift_result = DriftResult(version_id, settings, None, 'Could not read the drift data: %s' % e)
      return
    if not entries:
      tab.drift_result = DriftResult(version_id, settings, None,
        'No ensemble refinement output behind this version yet.\nThe drift plot reads the '
        'refined experiments the ensemble refinement stage writes for each run and chunk.')
      return
    cache_dir = os.path.join(self.db.params.output_folder, version.dataset.name)
    cache_path = os.path.join(cache_dir, 'drift_cache_v%03d_%s_%s_%s_%s.pkl' % (
      version.version, settings.origin, settings.unit_cell, 'unc' if settings.uncertainties else 'nounc',
      'iqr%g' % settings.iqr_ratio if settings.iqr_ratio is not None else 'noiqr'))
    cache = {}
    try:
      with open(cache_path, 'rb') as f:
        cache = pickle.load(f)
    except (IOError, OSError, EOFError, pickle.UnpicklingError, AttributeError):
      pass
    params = drift_parameters(settings)
    table = DriftTable()
    def progress(done, total):
      wx.CallAfter(tab.show_drift_progress, version_id, settings, done, total)
    scraper = DriftScraperFactory.get_drift_scraper_class(ExplicitDriftScraper, params)(
      table, params, entries, cache, progress=progress)
    scraper.scrap()
    try:
      if not os.path.isdir(cache_dir):
        os.makedirs(cache_dir)
      with open(cache_path, 'wb') as f:
        pickle.dump(cache, f)
    except (IOError, OSError) as e:
      print('Could not write drift cache', cache_path, e)
    message = ''
    if scraper.failures:
      path, why = scraper.failures[0]
      message = ('Read %d of %d chunks. First skipped: %s\n%s'
                 % (len(table), len(entries), os.path.basename(path), why))
    tab.drift_result = DriftResult(version_id, settings, table, message)

# ------------------------------- Main Window -------------------------------- #

class MainWindow(wx.Frame):

  def __init__(self, parent, id, title, params=None):
    wx.Frame.__init__(self, parent, id, title, size=(200, 200))

    self.run_sentinel = None
    self.calib_worker = None
    self.job_sentinel = None
    self.job_monitor = None
    self.runstats_sentinel = None
    self.unitcell_sentinel = None
    self.mergingstats_sentinel = None

    if not params:
      params = load_cached_settings()
    self.params = params
    self.db = None

    self.high_vis = False

    # Toolbar
    self.toolbar = self.CreateToolBar(wx.TB_TEXT)
    self.tb_btn_quit = self.toolbar.AddTool(wx.ID_EXIT,
                       label='Quit',
                       bitmap=wx.Bitmap('{}/32x32/exit.png'.format(icons)),
                       bmpDisabled=wx.NullBitmap,
                       shortHelp='Quit',
                       longHelp='Exit CCTBX.XFEL')
    self.toolbar.AddSeparator()
    if not self.params.monitoring_mode:
      self.tb_btn_watch_new_runs = self.toolbar.AddTool(wx.ID_ANY,
                                   label='Watch for new runs',
                                   bitmap=wx.Bitmap('{}/32x32/quick_restart.png'.format(icons)),
                                   bmpDisabled=wx.NullBitmap,
                                   shortHelp='Watch for new runs',
                                   longHelp='Watch for new runs')
      self.tb_btn_auto_submit = self.toolbar.AddTool(wx.ID_ANY,
                                label='Auto-submit jobs',
                                bitmap=wx.Bitmap('{}/32x32/play.png'.format(icons)),
                                bmpDisabled=wx.NullBitmap,
                                shortHelp='Auto-submit jobs',
                                longHelp='Auto-submit all pending jobs')
      self.toolbar.AddSeparator()
      #self.tb_btn_calibrate = self.toolbar.AddTool(wx.ID_ANY,
      #                    label='Calibration',
      #                    bitmap=wx.Bitmap('{}/32x32/calib.png'.format(icons)),
      #                    bmpDisabled=wx.NullBitmap,
      #                    shortHelp='Calibration',
      #                    longHelp='Detector geometry calibration')
      #self.toolbar.AddSeparator()
      self.tb_btn_settings = self.toolbar.AddTool(wx.ID_ANY,
                          label='Settings',
                          bitmap=wx.Bitmap('{}/32x32/settings.png'.format(icons)),
                          bmpDisabled=wx.NullBitmap,
                          shortHelp='Settings',
                          longHelp='Database, user and experiment settings')
    self.tb_btn_zoom = self.toolbar.AddCheckTool(wx.ID_ANY,
                                                 label='Large text',
                                                 bitmap1=wx.Bitmap('{}/32x32/search.png'.format(icons)),
                                                 bmpDisabled=wx.NullBitmap,
                                                 shortHelp='Change text size',
                                                 longHelp='Change text size for plots')
    self.toolbar.AddSeparator()
    self.tb_btn_help = self.toolbar.AddTool(wx.ID_HELP,
                                            label='Help',
                                            bitmap=wx.Bitmap('{}/32x32/info.png'.format(icons)),
                                            bmpDisabled=wx.NullBitmap,
                                            shortHelp='Help',
                                            longHelp='Open the online documentation for the current tab')
    self.toolbar.Realize()

    # Status bar
    self.sb = self.CreateStatusBar()

    # Menu bar
    menubar = wx.MenuBar()
    m_help = wx.Menu()
    self.mb_about = m_help.Append(wx.ID_ANY, '&About')
    self.mb_docs = m_help.Append(wx.ID_ANY, '&Online help')
    menubar.Append(m_help, '&Help')
    self.SetMenuBar(menubar)

    # Place elements in main PRIME window
    main_box = wx.BoxSizer(wx.VERTICAL)

    # Instantiate windows
    self.run_window = RunWindow(self)

    # Single input window
    main_box.Add(self.run_window, 1, flag=wx.ALL | wx.EXPAND, border=10)
    main_box.Add((-1, 20))


    # Menubar button bindings
    self.Bind(wx.EVT_MENU, self.OnAboutBox, self.mb_about)
    self.Bind(wx.EVT_MENU, self.onHelp, self.mb_docs)

    # Bindings
    self.Bind(wx.EVT_TOOL, self.onQuit, self.tb_btn_quit)
    if not self.params.monitoring_mode:
      self.Bind(wx.EVT_TOOL, self.onWatchRuns, self.tb_btn_watch_new_runs)
      self.Bind(wx.EVT_TOOL, self.onAutoSubmit, self.tb_btn_auto_submit)
      #self.Bind(wx.EVT_TOOL, self.onCalibration, self.tb_btn_calibrate)
      self.Bind(wx.EVT_TOOL, self.onSettings, self.tb_btn_settings)
    self.Bind(wx.EVT_TOOL, self.onZoom, self.tb_btn_zoom)
    self.Bind(wx.EVT_TOOL, self.onHelp, self.tb_btn_help)
    self.Bind(wx.EVT_NOTEBOOK_PAGE_CHANGED, self.onTabChange,
              self.run_window.main_nbook)
    self.Bind(wx.EVT_NOTEBOOK_PAGE_CHANGING, self.onLeavingTab,
              self.run_window.main_nbook)

    # Draw the main window sizer
    self.SetSizer(main_box)

  def connect_to_db(self, drop_tables = False):
    self.db = xfel_db_application(self.params, drop_tables = drop_tables, verify_tables = True)

    return True

  def stop_sentinels(self):
    if not self.params.monitoring_mode:
      self.stop_run_sentinel()
      self.stop_calib_worker()
      self.stop_job_sentinel()
      self.stop_job_monitor()
    self.stop_runstats_sentinel()
    self.stop_unitcell_sentinel()
    self.stop_mergingstats_sentinel()

  def start_run_sentinel(self):
    self.run_sentinel = RunSentinel(self, active=True)
    self.run_sentinel.start()
    self.run_window.run_light.change_status('on')

    self.toolbar.SetToolNormalBitmap(self.tb_btn_watch_new_runs.Id, wx.Bitmap('{}/32x32/pause.png'.format(icons)))

  def stop_run_sentinel(self, block = True):
    if self.run_sentinel is not None and self.run_sentinel.active:
      self.run_sentinel.active = False
      if block:
        self.run_sentinel.join()
    self.run_window.run_light.change_status('off')
    self.toolbar.SetToolNormalBitmap(self.tb_btn_watch_new_runs.Id, wx.Bitmap('{}/32x32/quick_restart.png'.format(icons)))

  def start_calib_worker(self):
    self.calib_worker = CalibWorker(self, active=True)
    self.calib_worker.start()
    self.run_window.calib_light.change_status('on')

  def stop_calib_worker(self, block = True):
    if self.calib_worker is not None and self.calib_worker.active:
      self.calib_worker.active = False
      if block:
        self.calib_worker.join()
    self.run_window.calib_light.change_status('off')

  def start_job_monitor(self):
    self.job_monitor = JobMonitor(self, active=True)
    self.job_monitor.start()

  def stop_job_monitor(self, block = True):
    if self.job_monitor is not None and self.job_monitor.active:
      self.job_monitor.active = False
      if block:
        self.job_monitor.join()

  def start_job_sentinel(self):
    self.job_sentinel = JobSentinel(self, active=True)
    self.job_sentinel.start()
    self.run_window.job_light.change_status('on')

    self.toolbar.SetToolNormalBitmap(self.tb_btn_auto_submit.Id, wx.Bitmap('{}/32x32/pause.png'.format(icons)))

  def stop_job_sentinel(self, block = True):
    if self.job_sentinel is not None and self.job_sentinel.active:
      self.job_sentinel.active = False
      if block:
        self.job_sentinel.join()
    self.run_window.job_light.change_status('off')
    self.toolbar.SetToolNormalBitmap(self.tb_btn_auto_submit.Id, wx.Bitmap('{}/32x32/play.png'.format(icons)))

  def start_prg_sentinel(self):
    self.prg_sentinel = ProgressSentinel(self, active=True)
    self.prg_sentinel.start()
    self.run_window.prg_light.change_status('on')

  def stop_prg_sentinel(self, block = True):
    if self.prg_sentinel is not None and self.prg_sentinel.active:
      self.prg_sentinel.active = False
      if block:
        self.prg_sentinel.join()
    self.run_window.prg_light.change_status('off')

  def start_runstats_sentinel(self):
    self.runstats_sentinel = RunStatsSentinel(self, active=True)
    self.runstats_sentinel.start()
    self.run_window.runstats_light.change_status('on')

  def stop_runstats_sentinel(self, block = True):
    if self.runstats_sentinel is not None and self.runstats_sentinel.active:
      self.runstats_sentinel.active = False
      if block:
        self.runstats_sentinel.join()
    self.run_window.runstats_light.change_status('off')

  def start_unitcell_sentinel(self):
    self.unitcell_sentinel = UnitCellSentinel(self, active=True)
    self.unitcell_sentinel.start()
    self.run_window.unitcell_light.change_status('on')

  def stop_unitcell_sentinel(self, block = True):
    if self.unitcell_sentinel is not None and self.unitcell_sentinel.active:
      self.unitcell_sentinel.active = False
      if block:
        self.unitcell_sentinel.join()
    self.run_window.unitcell_light.change_status('off')

  def start_mergingstats_sentinel(self):
    self.mergingstats_sentinel = MergingStatsSentinel(self, active=True)
    self.mergingstats_sentinel.start()
    self.run_window.mergingstats_light.change_status('on')

  def stop_mergingstats_sentinel(self, block = True):
    if self.mergingstats_sentinel is not None and self.mergingstats_sentinel.active:
      self.mergingstats_sentinel.active = False
      if block:
        self.mergingstats_sentinel.join()
    self.run_window.mergingstats_light.change_status('off')

  def OnAboutBox(self, e):
    ''' About dialog '''
    import wx.adv
    info = wx.adv.AboutDialogInfo()
    info.SetName('cctbx.xfel')
    info.SetLicense(open(license).read())
    info.SetDescription(description)
    info.AddDeveloper('Artem Lyubimov')
    info.AddDeveloper('Aaron Brewster')
    info.AddDeveloper('Iris Young')
    info.AddDeveloper('Asmit Bhowmick')
    info.AddDeveloper('Daniel Paley')
    info.AddDeveloper('Derek A. Mendez')
    info.AddDeveloper('Johannes Blaschke')
    info.AddDeveloper('Robert Bolotovsky')
    info.AddDeveloper('Vanessa Oklejas')
    info.AddDeveloper('Axel Brunger')
    info.AddDeveloper('Nicholas Sauter')
    wx.adv.AboutBox(info)

  def onHelp(self, e):
    ''' Open the online documentation at the page for the tab currently showing. '''
    nbook = self.run_window.main_nbook
    selection = nbook.GetSelection()
    tab_name = nbook.GetPageText(selection) if selection != wx.NOT_FOUND else None
    open_help(self, HELP_TAB_PAGES.get(tab_name))

  def onSettings(self, e):
    settings_dlg = dlg.SettingsDialog(self,
                                      params=self.params,
                                      lock_db=True)
    settings_dlg.SetTitle('Settings')

    if (settings_dlg.ShowModal() == wx.ID_OK):
      self.params = settings_dlg.params
      save_cached_settings(self.params)
      self.update_title()

  def update_title(self):
    ''' The window title names the project, the experiment tag and, at LCLS,
        the experiment. '''
    from xfel.ui import get_current_project
    parts = ['CCTBX.XFEL', get_current_project(), self.params.experiment_tag]
    if self.params.facility.name == 'lcls':
      parts.append(self.params.facility.lcls.experiment)
    self.SetTitle(' | '.join(part for part in parts if part))

  def onZoom(self, e):
    self.high_vis = not self.high_vis

  # def onCalibration(self, e):
  #   calib_dlg = dlg.CalibrationDialog(self, db=self.db)
  #   calib_dlg.Fit()

  #   calib_dlg.ShowModal()

  def onWatchRuns(self, e):
    ''' Toggle autosubmit '''
    if self.run_sentinel is not None and self.run_sentinel.active:
      self.stop_run_sentinel(block = True)
    else:
      self.start_run_sentinel()

  def onAutoSubmit(self, e):
    ''' Toggle autosubmit '''
    if self.job_sentinel is not None and self.job_sentinel.active:
      self.stop_job_sentinel(block = True)
    else:
      self.start_job_sentinel()

  def onTabChange(self, e):
    name = self.run_window.main_nbook.GetPageText((self.run_window.main_nbook.GetSelection()))
    if name == self.run_window.jobs_tab.name:
      if self.job_monitor is None or not self.job_monitor.active:
        self.start_job_monitor()
        self.run_window.jmn_light.change_status('on')
    elif name == self.run_window.energy_tab.name:
      if self.calib_worker is None or not self.calib_worker.active:
        self.start_calib_worker()
        self.run_window.calib_light.change_status('on')
    elif name == self.run_window.trials_tab.name:
      self.run_window.trials_tab.refresh_trials()
    elif name == self.run_window.runstats_tab.name:
      if not self.params.monitoring_mode and (self.job_monitor is None or not self.job_monitor.active):
        self.start_job_monitor()
        self.run_window.jmn_light.change_status('on')
      if self.run_window.runstats_tab.auto_update and (self.runstats_sentinel is None or not self.runstats_sentinel.active):
        self.start_runstats_sentinel()
        self.run_window.runstats_light.change_status('on')
    elif name == self.run_window.unitcell_tab.name:
      if self.run_window.unitcell_tab.auto_update and (self.unitcell_sentinel is None or not self.unitcell_sentinel.active):
        self.start_unitcell_sentinel()
        self.run_window.unitcell_light.change_status('on')
    elif name == self.run_window.datasets_tab.name:
      self.run_window.datasets_tab.refresh_datasets()
    elif name == self.run_window.mergingstats_tab.name:
      self.run_window.mergingstats_tab.refresh_datasets()
      if self.run_window.mergingstats_tab.auto_update and \
         (self.mergingstats_sentinel is None or not self.mergingstats_sentinel.active):
        self.start_mergingstats_sentinel()
        self.run_window.mergingstats_light.change_status('on')

  def onLeavingTab(self, e):
    name = self.run_window.main_nbook.GetPageText((self.run_window.main_nbook.GetSelection()))
    if name == self.run_window.jobs_tab.name:
      if self.job_monitor.active:
        self.stop_job_monitor(block = False)
        self.run_window.jmn_light.change_status('off')
    elif name == self.run_window.energy_tab.name:
      if self.calib_worker.active:
        self.stop_calib_worker(block = False)
        self.run_window.calib_light.change_status('off')
    elif name == self.run_window.runstats_tab.name:
      if not self.params.monitoring_mode and self.job_monitor.active:
        self.stop_job_monitor(block = False)
        self.run_window.jmn_light.change_status('off')
      if self.runstats_sentinel.active:
        self.stop_runstats_sentinel(block = False)
        self.run_window.runstats_light.change_status('off')
    elif name == self.run_window.unitcell_tab.name:
      if self.unitcell_sentinel.active:
        self.stop_unitcell_sentinel(block = False)
        self.run_window.unitcell_light.change_status('off')
    elif name == self.run_window.mergingstats_tab.name:
      if self.mergingstats_sentinel is not None and self.mergingstats_sentinel.active:
        self.stop_mergingstats_sentinel(block = False)
        self.run_window.mergingstats_light.change_status('off')


  def onQuit(self, e):
    self.stop_sentinels()
    save_cached_settings(self.params)
    # wx windows resolve to False if closed
    if self.run_window.runstats_tab.sf_frame:
      self.run_window.runstats_tab.sf_frame.Close()
    self.Destroy()


class RunWindow(wx.Panel):
  ''' Window panel that will house all the run tabs '''

  def __init__(self, parent):
    self.parent = parent
    super(RunWindow, self).__init__(self.parent)

    self.main_panel = wx.Panel(self)
    self.main_nbook = wx.Notebook(self.main_panel, style=0)
    self.runs_tab = RunTab(self.main_nbook, main=self.parent)
    self.energy_tab = EnergyTab(self.main_nbook, main=self.parent)
    self.trials_tab = TrialsTab(self.main_nbook, main=self.parent)
    self.jobs_tab = JobsTab(self.main_nbook, main=self.parent)
    self.runstats_tab = RunStatsTab(self.main_nbook, main=self.parent)
    self.unitcell_tab = UnitCellTab(self.main_nbook, main=self.parent)
    self.datasets_tab = DatasetTab(self.main_nbook, main=self.parent)
    self.mergingstats_tab = MergingStatsTab(self.main_nbook, main=self.parent)
    self.main_nbook.AddPage(self.runs_tab, self.runs_tab.name)
    self.main_nbook.AddPage(self.energy_tab, self.energy_tab.name)
    self.main_nbook.AddPage(self.trials_tab, self.trials_tab.name)
    self.main_nbook.AddPage(self.jobs_tab, self.jobs_tab.name)
    self.main_nbook.AddPage(self.runstats_tab, self.runstats_tab.name)
    self.main_nbook.AddPage(self.unitcell_tab, self.unitcell_tab.name)
    self.main_nbook.AddPage(self.datasets_tab, self.datasets_tab.name)
    self.main_nbook.AddPage(self.mergingstats_tab, self.mergingstats_tab.name)

    self.sentinel_box = wx.FlexGridSizer(1, 7, 0, 20)
    self.run_light = gctr.SentinelStatus(self.main_panel, label='Run Sentinel')
    self.calib_light = gctr.SentinelStatus(self.main_panel, label='Calib Worker')
    self.job_light = gctr.SentinelStatus(self.main_panel, label='Job Sentinel')
    self.jmn_light = gctr.SentinelStatus(self.main_panel, label='Job Monitor')
    self.runstats_light = gctr.SentinelStatus(self.main_panel, label='Run Stats Sentinel')
    self.unitcell_light = gctr.SentinelStatus(self.main_panel, label='Unit Cell Sentinel')
    self.mergingstats_light = gctr.SentinelStatus(self.main_panel, label='Merging Stats Sentinel')
    self.sentinel_box.Add(self.run_light)
    self.sentinel_box.Add(self.calib_light)
    self.sentinel_box.Add(self.job_light)
    self.sentinel_box.Add(self.jmn_light)
    self.sentinel_box.Add(self.runstats_light)
    self.sentinel_box.Add(self.unitcell_light)
    self.sentinel_box.Add(self.mergingstats_light)

    nb_sizer = wx.BoxSizer(wx.VERTICAL)
    nb_sizer.Add(self.main_nbook, 1, flag=wx.EXPAND | wx.ALL, border=3)
    nb_sizer.Add((-1, 20))
    nb_sizer.Add(self.sentinel_box, flag=wx.ALIGN_CENTER_HORIZONTAL)
    self.main_panel.SetSizer(nb_sizer)

    main_sizer = wx.BoxSizer(wx.VERTICAL)
    main_sizer.Add(self.main_panel, 1, flag=wx.EXPAND | wx.ALL, border=3)
    self.SetSizer(main_sizer)

    self.show_hide_tabs()

  def show_hide_tabs(self):
    if self.parent.params.monitoring_mode:
      self.runs_tab.Hide()
      self.trials_tab.Hide()
      self.jobs_tab.Hide()
      self.datasets_tab.Hide()
      self.run_light.Hide()
      self.job_light.Hide()
      self.jmn_light.Hide()
    else:
      self.runs_tab.Show()
      self.trials_tab.Show()
      self.jobs_tab.Show()
      self.datasets_tab.Show()
      self.run_light.Show()
      self.job_light.Show()
      self.jmn_light.Show()

    show_energy = self.parent.params.facility.name == "lcls" and not self.parent.params.monitoring_mode
    self.set_page_shown(self.energy_tab, show_energy, after=self.runs_tab)
    self.calib_light.Show(show_energy)
    self.main_panel.Layout()

  def set_page_shown(self, tab, shown, after):
    ''' Add or remove a notebook page: hiding the page window alone leaves
        its tab in the notebook '''
    index = self.main_nbook.FindPage(tab)
    if shown and index == wx.NOT_FOUND:
      self.main_nbook.InsertPage(self.main_nbook.FindPage(after) + 1, tab, tab.name)
    elif not shown and index != wx.NOT_FOUND:
      self.main_nbook.RemovePage(index)
      tab.Hide()

# --------------------------------- UI Tabs ---------------------------------- #

class BaseTab(wx.Panel):
  ''' Base class for runtime tab '''

  def __init__(self, parent):
    wx.Panel.__init__(self, parent=parent, id=wx.ID_ANY, size=(200, 200))

    self.main_sizer = wx.BoxSizer(wx.VERTICAL)
    self.SetSizer(self.main_sizer)


class RunTab(BaseTab):
  def __init__(self, parent, main):
    BaseTab.__init__(self, parent=parent)
    self.name = 'Runs'
    self.main = main
    self.last_run = 0
    self.all_runs = []
    self.all_tags = []
    self.all_tag_buttons = []
    self.persistent_tags = []
    self.run_rows = []
    self._drop_highlight = None

    self.run_panel = ScrolledPanel(self)
    self.run_sizer = wx.BoxSizer(wx.VERTICAL)
    self.run_panel.SetSizer(self.run_sizer)
    # ScrolledPanel's default EVT_CHILD_FOCUS handler calls ScrollChildIntoView,
    # which miscalculates for our nested buttons (run_panel -> RunEntry -> button)
    # and jumps the scrollbar to the top when a run low in the list is clicked.
    # We don't need scroll-on-focus here, so drop the default handler.
    self.run_panel.Unbind(wx.EVT_CHILD_FOCUS)

    self.colname_sizer = wx.FlexGridSizer(1, 2, 0, 10)
    run_label = wx.StaticText(self, label='Run', size=(60, -1))
    tag_label = wx.StaticText(self, label='Sample Tags', size=(620, -1))
    self.colname_sizer.Add(run_label, flag=wx.ALIGN_RIGHT)
    self.colname_sizer.Add(tag_label, flag=wx.ALIGN_RIGHT | wx.EXPAND)
    self.colname_sizer.AddGrowableCol(1, 1)
    self.main_sizer.Add(self.colname_sizer, flag=wx.ALL | wx.EXPAND, border=10)

    self.btn_multirun_tags = wx.Button(self, label='Change Tags on Multiple Runs', size=(240, -1))
    self.btn_persistent_tags = gctr.Button(self, name='btn_persistent_tags', label='Manage Persistent Tags', size=(240, -1))
    self.btn_manage_tags = gctr.Button(self, name='btn_manage_tags', label='Manage Tags', size=(120, -1))
    self.main_sizer.Add(self.run_panel, 1, flag=wx.EXPAND | wx.ALL, border=10)
    self.main_sizer.Add(wx.StaticLine(self), flag=wx.EXPAND | wx.ALL, border=10)

    self.button_sizer = wx.BoxSizer(wx.HORIZONTAL)
    self.button_sizer.Add(self.btn_multirun_tags,
                          flag=wx.RIGHT | wx.LEFT | wx.BOTTOM,
                          border=10)
    self.button_sizer.Add(self.btn_persistent_tags,
                          flag=wx.RIGHT | wx.LEFT | wx.BOTTOM,
                          border=10)
    self.button_sizer.Add(self.btn_manage_tags,
                          flag=wx.RIGHT | wx.LEFT | wx.BOTTOM,
                          border=10)
    self.main_sizer.Add(self.button_sizer, flag=wx.EXPAND | wx.ALL, border=10)

    # Bindings
    self.Bind(EVT_RUN_REFRESH, self.onRefresh)
    self.Bind(wx.EVT_BUTTON, self.onMultiRunTags, self.btn_multirun_tags)
    self.Bind(wx.EVT_BUTTON, self.onManagePersistentTags, self.btn_persistent_tags)
    self.Bind(wx.EVT_BUTTON, self.onManageTags, self.btn_manage_tags)

  def onRefresh(self, e):
      self.refresh_rows()

  def onMultiRunTags(self, e):
    """Add or remove tags applied to multiple runs at a time."""
    multirun_tag_dialog = dlg.MultiRunTagDialog(self, db=self.main.db)
    multirun_tag_dialog.Fit()
    multirun_tag_dialog.ShowModal()
    multirun_tag_dialog.Destroy()

  def onManageTags(self, e):
    ''' User can add / remove / edit sample tags '''
    mtag_dlg = dlg.TagDialog(self, db=self.main.db)
    mtag_dlg.Fit()
    mtag_dlg.ShowModal()
    mtag_dlg.Destroy()

    # Update tags on all tag buttons
    for btn in self.all_tag_buttons:
      btn.tags = btn.run.tags
      btn.update_label()

  def onManagePersistentTags(self, e):
    '''Update which tags are applied automatically to new runs'''
    tags = self.main.db.get_all_tags()
    tag_names = [i.name for i in tags]
    mptag_dlg = wx.MultiChoiceDialog(self,
                                     message='Available tags',
                                     caption='Persistent Tags',
                                     choices=tag_names)
    # Get indices of selected items (if any) and set them to checked
    persistent_tags = self.persistent_tags
    indices = [tag_names.index(i) for i in tag_names if i in persistent_tags]
    mptag_dlg.SetSelections(indices)
    mptag_dlg.Fit()
    if (mptag_dlg.ShowModal() == wx.ID_OK):
      indices = mptag_dlg.GetSelections()
      tag_names = [t.name for t in tags if tag_names.index(t.name) in indices]
      self.persistent_tags = tag_names
    mptag_dlg.Destroy()

  def refresh_rows(self, all=False):
    # Get new runs
    old_run_numbers = [run.run for run in self.all_runs]
    all_runs = self.main.db.get_all_runs()
    new_runs = [run for run in all_runs if run.run not in old_run_numbers]

    font = self.GetFont()
    dc = wx.ScreenDC()
    dc.SetFont(font)
    if len(all_runs) > 0:
      max_width = max([dc.GetTextExtent(str(run))[0] for run in all_runs])
    else:
      max_width = None

    # Update either all or only new runs
    if all:
      runs = self.all_runs
    else:
      runs = new_runs
    for run in runs:
      run_row = RunEntry(self.run_panel, run=run, params=self.main.params, label_width = max_width, tab=self)
      self.all_tag_buttons.append(run_row.tag_button)
      self.run_rows.append(run_row)
      self.run_sizer.Add(run_row, flag=wx.ALL | wx.EXPAND, border=0)

    self.all_runs = all_runs

    # Update labels on all new tag buttons
    self.all_tags = self.main.db.get_all_tags()
    for button in self.all_tag_buttons:
      button.all_tags = self.all_tags
      button.update_label()

    self.run_panel.SetupScrolling(scroll_x=False, scrollToTop=False)
    self.run_panel.Refresh()

  def row_at_screen_point(self, screen_pt):
    ''' Return the RunEntry whose on-screen rectangle contains screen_pt,
        or None. Used to resolve the drop target of a tag drag. '''
    for row in self.run_rows:
      try:
        if row.IsShown() and row.GetScreenRect().Contains(screen_pt):
          return row
      except RuntimeError:
        # row was destroyed on a refresh; ignore it
        continue
    return None

  def highlight_drop_target(self, screen_pt, source):
    ''' Highlight the row currently under the pointer during a drag. '''
    target = self.row_at_screen_point(screen_pt)
    if target is source:
      target = None
    if target is not self._drop_highlight:
      self.clear_drop_highlight()
      if target is not None:
        self._drop_highlight = target
        target.set_highlight(True)

  def clear_drop_highlight(self):
    if self._drop_highlight is not None:
      try:
        self._drop_highlight.set_highlight(False)
      except RuntimeError:
        pass
      self._drop_highlight = None

  def copy_tags(self, source, target):
    ''' Add every tag on the source run to the target run (union; existing
        target tags are kept), then refresh the target's tag button. '''
    existing = [t.name for t in target.run.tags]
    added = [t for t in source.run.tags if t.name not in existing]
    for tag in added:
      target.run.add_tag(tag)
    if added:
      target.tag_button.tags = target.run.tags
      target.tag_button.update_label()

class EnergyTab(BaseTab):
  def __init__(self, parent, main):
    BaseTab.__init__(self, parent=parent)
    self.name = 'Energy'
    self.main = main

    self.all_runs = []
    self.fee_runs = []
    self.fee_energies = []
    self.fee_eV_per_pixel = None
    self.fee_eV_offset = None
    self.ebeam_eV_offset = None
    self.ebeam_wavelength_offset = None
    self.max_events = None

    self.calib_requests = [] # FeeCalibRequest / EbeamCalibRequest, consumed by the CalibWorker
    self.experiment = main.params.facility.lcls.experiment

    self.calib_panel = ScrolledPanel(self)
    self.calib_sizer = wx.BoxSizer(wx.VERTICAL)
    self.calib_panel.SetSizer(self.calib_sizer)
    # Three columns: the inputs at their natural width, then two plot columns
    # that share whatever space is left. Both rows grow with the window.
    self.calib_grid_sizer = wx.GridBagSizer(vgap=10, hgap=10)

    import matplotlib as mpl
    from matplotlib.backends.backend_wxagg import (
      FigureCanvasWxAgg as FigureCanvas,
      NavigationToolbar2WxAgg as NavigationToolbar)

    def plot_panel(figure):
      panel = wx.Panel(self.calib_panel)
      sizer = wx.BoxSizer(wx.HORIZONTAL)
      panel.SetSizer(sizer)
      canvas = FigureCanvas(panel, -1, figure)
      canvas.SetMinSize((300, 200)) # the figure size is only the starting size
      # No x,y readout: on a vertical toolbar its text adds to the toolbar's
      # width, so the toolbar widened and the plot narrowed whenever the
      # pointer was over the plot.
      toolbar = NavigationToolbar(canvas, coordinates=False)
      toolbar.SetWindowStyle(wx.TB_VERTICAL)
      toolbar.Realize()
      sizer.Add(canvas, 1, flag=wx.EXPAND)
      sizer.Add(toolbar, 0)
      return panel, canvas, toolbar

    # FEE scan section
    self.scan_runs_panel = wx.Panel(self.calib_panel)
    self.scan_runs_sizer = wx.BoxSizer(wx.VERTICAL)
    self.scan_runs_panel.SetSizer(self.scan_runs_sizer)

    self.scan_runs_panel_label = wx.StaticText(self.scan_runs_panel, label='FEE Energy Scan Description')
    self.scan_runs_sizer.Add(self.scan_runs_panel_label, border=10, flag=wx.BOTTOM)

    self.scan_inputs_sizer = wx.FlexGridSizer(2, 2, 5, 5)
    self.scan_inputs_sizer.AddGrowableCol(1, 1)
    self.scan_runs_experiment_label = wx.StaticText(self.scan_runs_panel, label='Experiment:')
    self.scan_runs_experiment = wx.TextCtrl(self.scan_runs_panel)
    self.scan_runs_experiment.SetValue(self.experiment)
    self.max_evts_label = wx.StaticText(self.scan_runs_panel, label='Max events:')
    self.max_evts = wx.TextCtrl(self.scan_runs_panel)
    self.max_evts.SetValue("200")
    self.scan_inputs_sizer.Add(self.scan_runs_experiment_label, flag=wx.ALIGN_CENTER_VERTICAL)
    self.scan_inputs_sizer.Add(self.scan_runs_experiment, flag=wx.EXPAND)
    self.scan_inputs_sizer.Add(self.max_evts_label, flag=wx.ALIGN_CENTER_VERTICAL)
    self.scan_inputs_sizer.Add(self.max_evts, flag=wx.EXPAND)
    self.scan_runs_sizer.Add(self.scan_inputs_sizer, flag=wx.EXPAND | wx.BOTTOM, border=5)

    self.scan_runs_list = dlg.EdListCtrl(self.scan_runs_panel, style=wx.LC_REPORT)
    self.scan_runs_list.SetMinSize((200, 120))
    self.scan_runs_list.InsertColumn(0, 'Run', width=60)
    self.scan_runs_list.InsertColumn(1, 'Notch Energy (eV)', width=140)
    self.scan_runs_list.InsertItem(0, 0)
    self.scan_runs_list.Select(0)
    self.scan_runs_sizer.Add(self.scan_runs_list, 1, flag=wx.EXPAND)

    self.scan_runs_button_sizer = wx.GridBagSizer(0, 0)
    self.scan_runs_button_add   = wx.Button(self.scan_runs_panel, label='Add Row')
    self.scan_runs_button_clear = wx.Button(self.scan_runs_panel, label='Clear All')
    self.scan_runs_button_run   = wx.Button(self.scan_runs_panel, label='Run Calibration')
    self.scan_runs_button_sizer.Add(self.scan_runs_button_add,
                                    pos=(0,0), border=3, flag=wx.ALL | wx.EXPAND)
    self.scan_runs_button_sizer.Add(self.scan_runs_button_clear,
                                    pos=(0,1), border=3, flag=wx.ALL | wx.EXPAND)
    self.scan_runs_button_sizer.Add(self.scan_runs_button_run,
                                    pos=(1,0), span=(1,2), border=3, flag=wx.ALL | wx.EXPAND)
    self.scan_runs_button_sizer.AddGrowableCol(0, 1)
    self.scan_runs_button_sizer.AddGrowableCol(1, 1)
    self.scan_runs_sizer.Add(self.scan_runs_button_sizer, flag=wx.EXPAND | wx.TOP, border=5)
    self.calib_grid_sizer.Add(self.scan_runs_panel, pos=(0, 0), flag=wx.EXPAND)

    # FEE scan trendline
    self.trendline_figure = mpl.figure.Figure(figsize=(4,2.3))
    self.trendline_panel, self.trendline_canvas, self.trendline_toolbar = plot_panel(self.trendline_figure)
    self.calib_grid_sizer.Add(self.trendline_panel, pos=(0, 1), flag=wx.EXPAND)

    # FEE scan spectra
    self.spectra_figure = mpl.figure.Figure(figsize=(4,2.3))
    self.spectra_panel, self.spectra_canvas, self.spectra_toolbar = plot_panel(self.spectra_figure)
    self.calib_grid_sizer.Add(self.spectra_panel, pos=(0, 2), flag=wx.EXPAND)

    # Ebeam calibration section
    self.ebeam_runs_panel = wx.Panel(self.calib_panel)
    self.ebeam_runs_sizer = wx.BoxSizer(wx.VERTICAL)
    self.ebeam_runs_panel.SetSizer(self.ebeam_runs_sizer)

    self.ebeam_runs_selection = gctr.CheckListCtrl(self.ebeam_runs_panel,
                                                   label='Runs for Ebeam Calibration',
                                                   label_size=wx.DefaultSize,
                                                   label_style='normal',
                                                   ctrl_size=(200, 120),
                                                   direction='vertical',
                                                   choices=[])
    self.ebeam_runs_sizer.Add(self.ebeam_runs_selection, 1, flag=wx.EXPAND)

    self.ebeam_runs_button_sizer = wx.GridBagSizer(0, 0)
    self.ebeam_runs_refresh_button = wx.Button(self.ebeam_runs_panel, label='Refresh')
    self.ebeam_runs_clear_button = wx.Button(self.ebeam_runs_panel, label='Clear')
    self.ebeam_runs_launch_button = wx.Button(self.ebeam_runs_panel, label='Run Calibration')
    self.ebeam_runs_button_sizer.Add(self.ebeam_runs_refresh_button,
                                     pos=(0,0), border=3, flag=wx.ALL | wx.EXPAND)
    self.ebeam_runs_button_sizer.Add(self.ebeam_runs_clear_button,
                                     pos=(0,1), border=3, flag=wx.ALL | wx.EXPAND)
    self.ebeam_runs_button_sizer.Add(self.ebeam_runs_launch_button,
                                     pos=(1,0), span=(1,2), border=3, flag=wx.ALL | wx.EXPAND)
    self.ebeam_runs_button_sizer.AddGrowableCol(0, 1)
    self.ebeam_runs_button_sizer.AddGrowableCol(1, 1)
    self.ebeam_runs_sizer.Add(self.ebeam_runs_button_sizer, flag=wx.EXPAND | wx.TOP, border=5)
    self.calib_grid_sizer.Add(self.ebeam_runs_panel, pos=(1, 0), flag=wx.EXPAND)

    # Ebeam vs calibrated FEE spectra overlay
    self.ebeam_figure = mpl.figure.Figure(figsize=(4,2.3))
    self.ebeam_panel, self.ebeam_canvas, self.ebeam_toolbar = plot_panel(self.ebeam_figure)
    self.calib_grid_sizer.Add(self.ebeam_panel, pos=(1, 1), flag=wx.EXPAND)

    # Display and export calibrated values
    self.results_panel = wx.Panel(self.calib_panel)
    self.results_box = wx.StaticBox(self.results_panel, label='Calibration Results')
    self.results_sizer = wx.StaticBoxSizer(self.results_box, wx.VERTICAL)
    self.results_panel.SetSizer(self.results_sizer)
    self.results_text_sizer = wx.FlexGridSizer(3, 2, 5, 10)

    # The contents are children of the panel, not the box: on GTK a box's
    # best size follows its children's current size, so a box that once
    # grew with the window never shrinks back
    self.eV_per_px_text = wx.StaticText(self.results_panel, label='')
    self.eV_offset_text = wx.StaticText(self.results_panel, label='')
    self.ebeam_offset_text = wx.StaticText(self.results_panel, label='')
    for label, text in (('FEE eV per pixel:', self.eV_per_px_text),
                        ('FEE eV offset:', self.eV_offset_text),
                        ('Ebeam offset:', self.ebeam_offset_text)):
      self.results_text_sizer.Add(wx.StaticText(self.results_panel, label=label))
      self.results_text_sizer.Add(text)
    self.results_sizer.Add(self.results_text_sizer, flag=wx.ALL, border=5)

    self.export_button = wx.Button(self.results_panel, label='Save calibration')
    self.results_sizer.Add(self.export_button, flag=wx.EXPAND | wx.ALL, border=5)

    self.save_notif_text = wx.StaticText(self.results_panel, label='')
    self.results_sizer.Add(self.save_notif_text, flag=wx.LEFT | wx.RIGHT | wx.BOTTOM, border=5)

    self.calib_grid_sizer.Add(self.results_panel, pos=(1, 2), flag=wx.EXPAND)

    self.calib_grid_sizer.AddGrowableCol(1, 1)
    self.calib_grid_sizer.AddGrowableCol(2, 1)
    self.calib_grid_sizer.AddGrowableRow(0, 1)
    self.calib_grid_sizer.AddGrowableRow(1, 1)
    self.calib_sizer.Add(self.calib_grid_sizer, 1, flag=wx.EXPAND | wx.ALL, border=10)
    self.main_sizer.Add(self.calib_panel, 1, flag=wx.EXPAND | wx.ALL, border=10)

    # Bindings
    self.Bind(wx.EVT_BUTTON, self.onAddScanRuns, self.scan_runs_button_add)
    self.Bind(wx.EVT_BUTTON, self.onClearScanRuns, self.scan_runs_button_clear)
    self.Bind(wx.EVT_BUTTON, self.onRunFEECalib, self.scan_runs_button_run)
    self.Bind(wx.EVT_BUTTON, self.onRunsRefresh, self.ebeam_runs_refresh_button)
    self.Bind(wx.EVT_BUTTON, self.onRunsClear, self.ebeam_runs_clear_button)
    self.Bind(wx.EVT_BUTTON, self.onRunEbeamCalib, self.ebeam_runs_launch_button)
    self.Bind(wx.EVT_BUTTON, self.onSaveCalib, self.export_button)

    self.update_export_button()
    self.calib_panel.SetupScrolling(scrollToTop=False)
    self.Layout()

  def show_error(self, message):
    error = wx.MessageDialog(self, message=message, caption='Error', style=wx.OK | wx.ICON_ERROR)
    error.ShowModal()
    error.Destroy()

  def read_max_events(self):
    ''' The Max events entry as a positive integer, or None after an error dialog '''
    text = self.max_evts.GetValue().strip()
    try:
      max_events = int(text)
      if max_events <= 0:
        raise ValueError(text)
    except ValueError:
      self.show_error(f'Max events must be a positive integer, not "{text}".')
      return None
    return max_events

  def onAddScanRuns(self, e):
    n_rows = self.scan_runs_list.GetItemCount()
    self.scan_runs_list.InsertItem(n_rows, 0)
    self.scan_runs_list.Select(n_rows)

  def onClearScanRuns(self, e):
    self.scan_runs_list.DeleteAllItems()
    self.scan_runs_list.InsertItem(0, 0)
    self.scan_runs_list.Select(0)
    e.Skip()

  def onRunFEECalib(self, e):
    self.refresh_runs()

    experiment = self.scan_runs_experiment.GetValue().strip() or self.main.params.facility.lcls.experiment
    if not experiment:
      self.show_error('Experiment not set.')
      return
    max_events = self.read_max_events()
    if max_events is None:
      return

    fee_runs = []
    fee_energies = []
    for row in range(self.scan_runs_list.GetItemCount()):
      run = self.scan_runs_list.GetItem(itemIdx=row, col=0).GetText()
      if not run in self.all_runs:
        self.show_error(f'Run {run} not recognized.')
        return
      energy_text = self.scan_runs_list.GetItem(itemIdx=row, col=1).GetText()
      try:
        energy = float(energy_text)
      except ValueError:
        self.show_error(f'Energy "{energy_text}" for run {run} is not a number.')
        return
      fee_runs.append(int(run)) # psana runs are always integers
      fee_energies.append(energy)

    self.experiment = experiment
    self.max_events = max_events
    self.fee_runs = fee_runs
    self.fee_energies = fee_energies
    self.clear_FEE_calib()
    self.calib_requests.append(FeeCalibRequest(experiment, list(fee_runs), list(fee_energies), max_events))
    e.Skip()

  def onRunEbeamCalib(self, e):
    selected_runs = self.ebeam_runs_selection.ctr.GetCheckedStrings()
    if len(selected_runs) == 0:
      self.show_error('Select the runs to compare first.')
      return
    if self.fee_eV_offset is None:
      self.show_error('Calibrate the spectrometer first.')
      return
    max_events = self.read_max_events()
    if max_events is None:
      return
    self.max_events = max_events
    self.clear_ebeam_calib()
    self.calib_requests.append(EbeamCalibRequest(self.experiment, list(selected_runs), max_events,
                                                 self.fee_eV_offset, self.fee_eV_per_pixel))
    e.Skip()

  def onRunsRefresh(self, e):
    self.refresh_runs()
    e.Skip()

  def onRunsClear(self, e):
    self.ebeam_runs_selection.ctr.SetCheckedItems([])
    self.clear_ebeam_calib()
    e.Skip()

  def onSaveCalib(self, e):
    save_dlg = wx.FileDialog(self,
                             message='Save FEE Calibration',
                             defaultDir=os.path.join(str(self.main.db.params.output_folder), '..', 'fee'),
                             defaultFile='fee_calib.phil',
                             wildcard='*.phil',
                             style=wx.FD_SAVE | wx.FD_OVERWRITE_PROMPT)
    if save_dlg.ShowModal() == wx.ID_OK:
      self.write_calib_phil(save_dlg.GetPath())
    e.Skip()

  def refresh_runs(self):
    try:
      all_runs = self.main.db.get_all_runs()
      for run in all_runs:
        if run.run not in self.all_runs:
          self.ebeam_runs_selection.ctr.Append(str(run.run))
          self.all_runs.append(run.run)
    except AttributeError:
      print('Unable to find runs')

  def update_export_button(self):
    self.export_button.Enable(self.fee_eV_offset is not None or self.ebeam_eV_offset is not None)

  def current_calibration(self):
    ''' The latest results as an immutable record for the run group dialog,
        or None before the FEE calibration has run '''
    if self.fee_eV_offset is None:
      return None
    return dlg.EnergyCalibration(self.fee_eV_per_pixel, self.fee_eV_offset, self.ebeam_wavelength_offset)

  def clear_FEE_calib(self):
    ''' Forget both calibrations: the ebeam offset is measured against the
        FEE calibration, so it cannot outlive it '''
    for figure in (self.trendline_figure, self.spectra_figure):
      figure.clear()
      figure.canvas.draw_idle()
    self.fee_eV_offset = None
    self.fee_eV_per_pixel = None
    for text in (self.eV_per_px_text, self.eV_offset_text):
      text.SetLabel('')
    self.clear_ebeam_calib()

  def clear_ebeam_calib(self):
    self.ebeam_figure.clear()
    self.ebeam_figure.canvas.draw_idle()
    self.ebeam_eV_offset = None
    self.ebeam_wavelength_offset = None
    self.ebeam_offset_text.SetLabel('')
    self.save_notif_text.SetLabel('')
    self.update_export_button()

  def show_FEE_calib(self, eV_offset, eV_per_pixel):
    ''' Called on the main thread by the CalibWorker once the figures are drawn '''
    self.fee_eV_offset = eV_offset
    self.fee_eV_per_pixel = eV_per_pixel
    self.eV_offset_text.SetLabel(f'{eV_offset:.4f} eV')
    self.eV_per_px_text.SetLabel(f'{eV_per_pixel:.4f} eV')
    self.update_export_button()
    self.calib_panel.Layout()

  def show_ebeam_calib(self, eV_offset, wavelength_offset):
    self.ebeam_eV_offset = eV_offset
    self.ebeam_wavelength_offset = wavelength_offset
    ang = u'Å' # Angstrom
    self.ebeam_offset_text.SetLabel(f'{eV_offset:.2f} eV ({wavelength_offset:.6f} {ang})')
    self.update_export_button()
    self.calib_panel.Layout()

  def write_calib_phil(self, path):
    lines = []
    if self.fee_eV_per_pixel is not None:
      lines.append(f'spectrum_eV_per_pixel={self.fee_eV_per_pixel}\n')
    if self.fee_eV_offset is not None:
      lines.append(f'spectrum_eV_offset={self.fee_eV_offset}\n')
    if self.ebeam_eV_offset is not None:
      lines.append(f'ebeam_eV_offset={self.ebeam_eV_offset}\n')
    if self.ebeam_wavelength_offset is not None:
      lines.append(f'wavelength_offset={self.ebeam_wavelength_offset}\n')
    if len(lines) == 0:
      self.show_error('Nothing to save: run a calibration first.')
      return
    with open(path, 'w') as outfile:
      for line in lines:
        outfile.write(line)
    print(f'Wrote calibrated values to {path}')
    self.save_notif_text.SetLabel(f'Saved {os.path.basename(path)}')
    self.calib_panel.Layout()

class TrialsTab(BaseTab):
  def __init__(self, parent, main):
    BaseTab.__init__(self, parent=parent)
    self.name = 'Trials'

    self.main = main
    self.show_active_only = False

    self.trial_panel = ScrolledPanel(self, size=(200, 200))
    self.trial_sizer = wx.BoxSizer(wx.HORIZONTAL)
    self.trial_panel.SetSizer(self.trial_sizer)

    self.btn_sizer = wx.FlexGridSizer(1, 2, 0, 10)
    self.btn_sizer.AddGrowableCol(0)
    self.btn_add_trial = wx.Button(self, label='New Trial', size=(120, -1))
    self.btn_active_only = wx.ToggleButton(self,
                                           label='Show Only Active Trials',
                                    size=(180, self.btn_add_trial.GetSize()[1]))
    self.btn_sizer.Add(self.btn_active_only, flag=wx.ALIGN_RIGHT)
    self.btn_sizer.Add(self.btn_add_trial)

    self.main_sizer.Add(self.trial_panel, 1, flag=wx.EXPAND | wx.ALL, border=10)
    self.main_sizer.Add(self.btn_sizer, flag=wx.EXPAND | wx.ALL, border=10)

    # Bindings
    self.Bind(EVT_RUN_REFRESH, self.onRefresh)
    self.Bind(wx.EVT_BUTTON, self.onAddTrial, self.btn_add_trial)
    self.Bind(wx.EVT_TOGGLEBUTTON, self.onActiveOnly, self.btn_active_only)

  def onRefresh(self, e):
    self.refresh_trials()

  def refresh_trials(self):
    self.trial_sizer.Clear(delete_windows=True)
    self.all_trials = self.main.db.get_all_trials()
    for trial in self.all_trials:
      if self.show_active_only:
        if trial.active:
          self.add_trial(trial=trial)
      else:
        self.add_trial(trial=trial)

    self.trial_panel.SetSizer(self.trial_sizer)
    #self.trial_panel.Layout()
    self.trial_sizer.Layout()
    self.trial_panel.SetupScrolling(scrollToTop=False)

  def add_trial(self, trial):
    new_trial = TrialPanel(self.trial_panel,
                           db=self.main.db,
                           trial=trial,
                           box_label='Trial {} {}'.format(trial.trial,
                             trial.comment[:min(len(trial.comment), 20)] if trial.comment is not None else ""))
    new_trial.chk_active.SetValue(trial.active)
    new_trial.refresh_trial()
    self.trial_sizer.Add(new_trial, flag=wx.EXPAND | wx.ALL, border=10)

  def onAddTrial(self, e):
    new_trial_dlg = dlg.TrialDialog(self, db=self.main.db)
    new_trial_dlg.fit_to_screen()

    if new_trial_dlg.ShowModal() == wx.ID_OK:
      self.refresh_trials()

  def onActiveOnly(self, e):
    self.show_active_only = self.btn_active_only.GetValue()
    self.refresh_trials()


class JobsTab(BaseTab):
  def __init__(self, parent, main):
    BaseTab.__init__(self, parent=parent)
    self.name = 'Jobs'

    self.main = main
    self.all_trials = []
    self.all_jobs = None
    self.filter = 'All jobs'
    self.data = {}

    self.job_list = gctr.SortableListCtrl(self, style=wx.LC_REPORT|wx.BORDER_SUNKEN)
    self.job_list.InsertColumn(0, "Job")
    self.job_list.InsertColumn(1, "Type")
    self.job_list.InsertColumn(2, "Dataset")
    self.job_list.InsertColumn(3, "Trial")
    self.job_list.InsertColumn(4, "Run")
    self.job_list.InsertColumn(5, "Block")
    self.job_list.InsertColumn(6, "Task")
    self.job_list.InsertColumn(7, "Version")
    self.job_list.InsertColumn(8, "Subm ID")
    self.job_list.InsertColumn(9, "Status")

    self.job_list.integer_columns = {0, 7}
    self.job_list_sort_flag = [0, 0, 0, 0, 0, 0, 0, 0, 0, 0]
    self.job_list_col = 0

    self.trial_choice = gctr.ChoiceCtrl(self,
                                        label='Filter by:',
                                        label_size=(60, -1),
                                        label_style='normal',
                                        ctrl_size=(100, -1),
                                        choices=[])
    self.btn_stop_job = wx.Button(self, label='Stop job', size=(120, -1))
    self.btn_delete_job = wx.Button(self, label='Delete job', size=(120, -1))
    self.btn_restart_job = wx.Button(self, label='Restart job', size=(120, -1))
    self.chk_active = wx.CheckBox(self, label='Only display jobs from active trials/blocks')
    self.chk_active.SetValue(True)
    self.option_sizer = wx.FlexGridSizer(1, 5, 0, 20)
    self.option_sizer.AddMany([(self.trial_choice), (self.chk_active), (self.btn_stop_job), (self.btn_delete_job), (self.btn_restart_job)])

    self.main_sizer.Add(self.job_list, 1, flag=wx.EXPAND | wx.ALL, border=10)
    self.main_sizer.Add(self.option_sizer, flag=wx.EXPAND | wx.ALL, border=10)


    self.Bind(wx.EVT_BUTTON, self.onStopJob, self.btn_stop_job)
    self.Bind(wx.EVT_BUTTON, self.onDeleteJob, self.btn_delete_job)
    self.Bind(wx.EVT_BUTTON, self.onRestartJob, self.btn_restart_job)
    self.Bind(wx.EVT_CHOICE, self.onTrialChoice, self.trial_choice.ctr)
    self.chk_active.Bind(wx.EVT_CHECKBOX, self.onToggleActive)
    self.Bind(EVT_JOB_MONITOR, self.onMonitorJobs)
    self.Bind(wx.EVT_LIST_COL_CLICK, self.onColClick, self.job_list)

  def onToggleActive(self, e):
    self.main.job_monitor.only_active_jobs = self.chk_active.GetValue()

  def onTrialChoice(self, e):
    self.filter = self.trial_choice.ctr.GetString(
                  self.trial_choice.ctr.GetSelection())

  def GetSelectedJobIds(self):
    return [self.job_list.GetItemData(i) for i in range(self.job_list.GetItemCount()) if self.job_list.IsSelected(i)]

  def onStopJob(self, e):
    if self.all_jobs is None:
      return

    jobs_to_stop = self.GetSelectedJobIds()
    if len(jobs_to_stop) == 0:
      return

    if len(jobs_to_stop) == 1:
      message='Are you sure to stop job %d?'%jobs_to_stop[0]
    else:
      message='Are you sure to stop %d jobs?'%len(jobs_to_stop)

    msg = wx.MessageDialog(self,
                           message=message,
                           caption='Warning',
                           style=wx.YES_NO | wx.ICON_EXCLAMATION)

    if (msg.ShowModal() == wx.ID_NO):
      return

    from xfel.ui.components.submission_tracker import JobStopper
    stopper = JobStopper(self.main.params.mp.method)
    for job in self.all_jobs:
      if job.id in jobs_to_stop:
        stopper.stop_job(job.submission_id)

  def onDeleteJob(self, e):
    if self.all_jobs is None:
      return

    jobs_to_delete = self.GetSelectedJobIds()
    if len(jobs_to_delete) == 0:
      return

    if len(jobs_to_delete) == 1:
      message='Are you sure to delete all processing results from job %d?'%jobs_to_delete[0]
    else:
      message='Are you sure to delete all processing results from %d jobs?'%len(jobs_to_delete)

    msg = wx.MessageDialog(self,
                           message=message,
                           caption='Warning',
                           style=wx.YES_NO | wx.ICON_EXCLAMATION)

    if (msg.ShowModal() == wx.ID_NO):
      return

    # self.all_jobs contains objects created by the JobMonitor thread's own
    # DB connection. Calling job.delete() on them from the main thread while
    # the monitor concurrently uses that same connection segfaults the MySQL
    # C connector. Fetch fresh objects via the main app's connection instead.
    jobs_to_delete = set(jobs_to_delete)
    for job in self.main.db.get_all_jobs():
      if job.id in jobs_to_delete:
        try:
          job.delete()
        except Exception as e:
          print("Error deleting job %d: %s" % (job.id, e))

  def onRestartJob(self, e):
    if self.all_jobs is None:
      return

    jobs_to_restart = self.GetSelectedJobIds()
    if len(jobs_to_restart) == 0:
      return

    if len(jobs_to_restart) == 1:
      message='Are you sure to restart job %d? This will delete all processing results from from this job and re-submit it. Be sure the job has been stopped first.'%jobs_to_restart[0]
    else:
      message='Are you sure to restart %d jobs? This will delete all processing results from these jobs and re-submit them. Be sure the jobs have been stopped first.'%len(jobs_to_restart)

    msg = wx.MessageDialog(self,
                           message=message,
                           caption='Warning',
                           style=wx.YES_NO | wx.ICON_EXCLAMATION)

    if (msg.ShowModal() == wx.ID_NO):
      return

    jobs_to_restart = set(jobs_to_restart)
    for job in self.main.db.get_all_jobs():
      if job.id in jobs_to_restart:
        try:
          job.delete()
        except Exception as e:
          print("Error deleting job %d: %s" % (job.id, e))
          continue
        if job.status != "DELETED":
          print("Couldn't restart job", job.id, "job is not deleted")
          continue
        job.remove_from_db()

  def onMonitorJobs(self, e):
    # Find new trials
    if e.trials is not None:
      all_db_trials = [str(i.trial) for i in e.trials]
      new_trials = [i for i in all_db_trials if i not in self.all_trials]
      if len(new_trials) > 0:
        self.find_trials()
        self.all_trials = all_db_trials

    if e.jobs is not None:
      self.all_jobs = e.jobs
      if str(self.filter).lower() == 'all jobs':
        selected_trials = [int(t) for t in self.all_trials]
      else:
        selected_trials = [int(self.filter.split()[-1])]

      selected_jobs = self.GetSelectedJobIds()
      if self.job_list.GetFocusedItem() > 0:
        focused_job_id = self.job_list.GetItemData(self.job_list.GetFocusedItem())
      else:
        focused_job_id = None

      self.data = {} # reset contents of the table, with unique row ids

      # assemble updated list of job ids
      job_list_ids = [self.job_list.GetItemData(i) for i in range(self.job_list.GetItemCount())]

      for job in e.jobs:
        if job.trial is not None:
          if job.trial.trial not in selected_trials: continue

        # Order: job, type, dataset, trial, run, rungroup, submission id, status
        j = str(job.id)
        jt = job.task.type if job.task is not None else "-"
        ds = job.dataset.name if job.dataset is not None else "-"
        t = "t%03d" % job.trial.trial if job.trial is not None else "-"
        try:
          r = "r%04d" % int(job.run.run) if job.run is not None else "-"
        except ValueError:
          r = "r%s" % job.run.run
        rg = "rg%03d" % job.rungroup.id if job.rungroup is not None else "-"
        tsk = "%d" % job.task.id if job.task is not None else "-"
        ver = "%d" % job.dataset_version.version if job.dataset_version is not None else "-"
        sid = str(job.submission_id)

        short_status = str(job.status).strip("'")
        if short_status == "SUBMIT_FAIL":
          short_status = "S_FAIL"
        elif short_status == "SUBMITTED":
          short_status = "SUBMIT"
        s = short_status

        self.data[job.id] = [j, jt, ds, t, r, rg, tsk, ver, sid, s]
        found_it = False
        # Look to see if item already in list
        for i, jid in enumerate(job_list_ids):
          if jid == job.id:
            for k, item in enumerate(self.data[job.id]):
              self.job_list.SetItem(i, k, item)
            found_it = True
            break
        if found_it: continue

        # Item not present, so deposit the row in the table
        local_job_id = self.job_list.Append(self.data[job.id])
        self.job_list.SetItemData(local_job_id, job.id)

      # Remove items not sent in the event or otherwise filtered out
      # Need to do it in reverse order to avoid list re-ordering when deleting items
      for i in reversed(range(self.job_list.GetItemCount())):
        if self.job_list.GetItemData(i) not in self.data:
          self.job_list.DeleteItem(i)

      # Initialize sortable column mixin
      self.job_list.initialize_sortable_columns(n_col=5, itemDataMap=self.data)
      self.job_list.RestoreSortOrder(self.job_list_col, self.job_list_sort_flag)

      # Restore selected items
      for i in range(self.job_list.GetItemCount()):
        job_id = self.job_list.GetItemData(i)
        if job_id in selected_jobs:
          self.job_list.Select(i)
        if job_id == focused_job_id:
          self.job_list.Focus(i)

  def onColClick(self, e):
    # Note: the sortable list binds the event first and activates this method after.
    # print "Click recorded in column %s" % str(self.job_list._col) ## DEBUG
    # print self.job_list.GetSortState() ## DEBUG
    self.job_list_col = self.job_list._col
    self.job_list_sort_flag = self.job_list._colSortFlag

  def find_trials(self):
    print("Found trials")
    if self.main.db is not None:
      choices = ['All jobs'] + \
                ['trial {}'.format(i.trial) for i in self.main.db.get_all_trials()]
      self.trial_choice.ctr.Clear()
      for choice in choices:
        self.trial_choice.ctr.Append(choice)

      if self.filter == 'All jobs':
        self.trial_choice.ctr.SetSelection(0)
      else:
        self.trial_choice.ctr.SetSelection(int(self.filter[-1]))


class RunStatsTab(BaseTab):
  def __init__(self, parent, main):
    BaseTab.__init__(self, parent=parent)
    self.name = 'Run Stats'

    self.main = main
    self.all_trials = []
    self.trial_no = None
    self.trial = None
    self.all_runs = []
    self.selected_runs = []
    self.tag_last_five = False
    self.entire_expt = False
    self.d_min = 2
    self.n_multiples = 2
    self.ratio = 1
    self.n_strong = 16
    self.i_sigi = 1
    self.n_dump = 10
    self.should_have_indexed_image_paths = None
    self.should_have_indexed_timestamps = None
    self.strong_indexed_image_paths = None
    self.strong_indexed_image_timestamps = None
    self.auto_update = True
    self.sf_frame = None
    self.cached_run = None
    self.plotted_stats = []
    self.plotted_run_numbers = []
    self.per_run = False
    self.show_table = True

    self.runstats_panel = wx.Panel(self, size=(100, 100))
    self.runstats_box = wx.StaticBox(self.runstats_panel, label='Run Statistics')
    self.runstats_sizer = wx.StaticBoxSizer(self.runstats_box, wx.HORIZONTAL)
    self.runstats_panel.SetSizer(self.runstats_sizer)

    import matplotlib as mpl
    from matplotlib.backends.backend_wxagg import (
      FigureCanvasWxAgg as FigureCanvas,
      NavigationToolbar2WxAgg as NavigationToolbar)

    self.figure = mpl.figure.Figure()
    self.canvas = FigureCanvas(self.runstats_box, -1, self.figure)
    # The canvas's default minimum is the figure's 640x480; let the sizer
    # share the box between the canvas and the per-run table.
    self.canvas.SetMinSize((100, 100))
    self.toolbar = NavigationToolbar(self.canvas, coordinates=False)
    self.toolbar.SetWindowStyle(wx.TB_VERTICAL)
    self.toolbar.Realize()

    # Per-run view: the counts as a table under the plot, hidden per shot
    self.summary_columns = ['Run', 'Frames', 'Hits', '%', 'Solvent', '%', 'Indexed', '%',
                            'Lattices', 'High qual', '%', 'HQ/idx %', 'Status']
    self.summary_table = gctr.CopyGrid(self.runstats_box, self.summary_columns)
    self.summary_table.Hide()
    self.plot_sizer = wx.BoxSizer(wx.VERTICAL)
    self.plot_sizer.Add(self.canvas, 3, wx.EXPAND)
    self.plot_sizer.Add(self.summary_table, 2, wx.EXPAND | wx.TOP, 4)
    self.runstats_sizer.Add(self.plot_sizer, 1, wx.EXPAND)
    self.runstats_sizer.Add(self.toolbar, 0, wx.LEFT)

    self.options_box = wx.StaticBox(self, label='Statistics Options')

    self.trial_number = gctr.ChoiceCtrl(self.options_box,
                                        label='Trial:',
                                        label_size=(90, -1),
                                        label_style='normal',
                                        ctrl_size=(100, -1),
                                        choices=[])
    self.last_five_runs =  wx.Button(self.options_box,
                                     label='Auto plot last five runs',
                                     size=(200, -1))
    self.plot_entire_expt = wx.Button(self.options_box,
                                     label='Auto plot entire experiment',
                                     size=(200,-1))
    self.d_min_select = gctr.OptionCtrl(self.options_box,
                                        name='rs_d_min',
                                        label='High resolution limit:',
                                        sub_labels=[''],
                                        label_size=(160, -1),
                                        ctrl_size=(60, -1),
                                        items=[('d_min', 2.0)])
    self.n_multiples_selector = gctr.OptionCtrl(self.options_box,
                                               name='rs_multiples',
                                               label='# multiples threshold:',
                                               sub_labels=[''],
                                               label_size=(160, -1),
                                               ctrl_size=(60, -1),
                                               items=[('multiples', 2)])
    self.ratio_cutoff = gctr.OptionCtrl(self.options_box,
                                        name='rs_ratio',
                                        label='two theta ratio cutoff:',
                                        sub_labels=[''],
                                        label_size=(160, -1),
                                        ctrl_size=(60, -1),
                                        items=[('ratio', 1)])
    self.n_strong_cutoff = gctr.OptionCtrl(self.options_box,
                                           name='rs_n_strong',
                                           label='# strong spots cutoff:',
                                           sub_labels=[''],
                                           label_size=(160, -1),
                                           ctrl_size=(60, -1),
                                           items=[('n_strong', 16)])
    self.i_sigi_cutoff = gctr.OptionCtrl(self.options_box,
                                         name='rs_isigi',
                                         label='I/sig(I) cutoff:',
                                         sub_labels=[''],
                                         label_size=(160, -1),
                                         ctrl_size=(60, -1),
                                         items=[('isigi', 1)])
    self.n_dump_cutoff = gctr.OptionCtrl(self.options_box,
                                         name='rs_n_dump',
                                         label='# images to dump:',
                                         sub_labels=[''],
                                         label_size=(160, -1),
                                         ctrl_size=(60, -1),
                                         items=[('n_dump', 10)])
    self.run_numbers =  gctr.CheckListCtrl(self.options_box,
                                           label='Selected runs:',
                                           label_size=(200, -1),
                                           label_style='normal',
                                           ctrl_size=(150, 250),
                                           direction='vertical',
                                           choices=[])

    self.strong_indexed_box = wx.StaticBox(self, label='Strongest Indexed Images')
    self.strong_indexed_list = wx.TextCtrl(self.strong_indexed_box,
                                           style=wx.TE_MULTILINE | wx.TE_READONLY)
    self.idx_show_images_button = wx.Button(self.strong_indexed_box,
                                            label='Open images',
                                            size=(200, -1))
    self.should_have_indexed_box = wx.StaticBox(self, label='Strong Images that Didn\'t Index')
    self.should_have_indexed_list = wx.TextCtrl(self.should_have_indexed_box,
                                                style=wx.TE_MULTILINE | wx.TE_READONLY)
    self.shi_dump_images_button = wx.Button(self.should_have_indexed_box,
                                            label='Dump images',
                                            size=(200, -1))

    self.bottom_sizer = wx.FlexGridSizer(1, 2, 0, 10)

    self.options_box_sizer = wx.StaticBoxSizer(self.options_box, wx.VERTICAL)
    self.options_opt_sizer = wx.GridBagSizer(1, 1)

    self.options_opt_sizer.Add(self.trial_number, pos=(0, 0),
                               flag=wx.ALL, border=2)
    self.options_opt_sizer.Add(self.last_five_runs, pos=(1, 0),
                               flag=wx.ALL, border=2)
    self.options_opt_sizer.Add(self.plot_entire_expt, pos=(2, 0),
                                   flag=wx.ALL, border=2)
    self.options_opt_sizer.Add(self.d_min_select, pos=(3, 0),
                               flag=wx.ALL, border=2)
    self.options_opt_sizer.Add(self.n_multiples_selector, pos=(4, 0),
                               flag=wx.ALL, border=2)
    self.options_opt_sizer.Add(self.ratio_cutoff, pos=(5, 0),
                               flag=wx.ALL, border=2)
    self.options_opt_sizer.Add(self.n_strong_cutoff, pos=(7, 0),
                               flag=wx.ALL, border=2)
    self.options_opt_sizer.Add(self.i_sigi_cutoff, pos=(6, 0),
                               flag=wx.ALL, border=2)
    self.options_opt_sizer.Add(self.n_dump_cutoff, pos=(8, 0),
                               flag=wx.ALL, border=2)
    self.options_opt_sizer.Add(self.run_numbers, pos=(0, 1), span=(8, 1),
                               flag=wx.BOTTOM | wx.TOP | wx.RIGHT | wx.EXPAND,
                               border=10)
    self.options_box_sizer.Add(self.options_opt_sizer)
    self.bottom_sizer.Add(self.options_box_sizer)

    self.dump_images_sizer = wx.GridBagSizer(3, 1)

    self.strong_indexed_box_sizer = wx.StaticBoxSizer(self.strong_indexed_box, wx.VERTICAL)

    self.strong_indexed_results_sizer = wx.GridBagSizer(1, 1)
    self.strong_indexed_results_sizer.Add(self.strong_indexed_list, pos=(0, 0),
                                          span=(5, 45),
                                          flag=wx.LEFT | wx.RIGHT | wx.EXPAND,
                                          border=10)
    self.strong_indexed_box_sizer.Add(self.strong_indexed_results_sizer)

    self.strong_indexed_box_sizer.Add(self.idx_show_images_button,
                                      flag=wx.LEFT | wx.RIGHT | wx.ALL | wx.EXPAND,
                                      border=5)

    self.should_have_indexed_box_sizer = wx.StaticBoxSizer(self.should_have_indexed_box, wx.VERTICAL)

    self.should_have_indexed_results_sizer = wx.GridBagSizer(1, 1)
    self.should_have_indexed_results_sizer.Add(self.should_have_indexed_list, pos=(0, 0),
                                               span=(5, 45),
                                               flag=wx.LEFT | wx.RIGHT | wx.EXPAND,
                                               border=10)
    self.should_have_indexed_box_sizer.Add(self.should_have_indexed_results_sizer)

    self.should_have_indexed_box_sizer.Add(self.shi_dump_images_button,
                                           flag=wx.LEFT | wx.RIGHT | wx.ALL | wx.EXPAND,
                                           border=5)

    self.manage_panel = wx.Panel(self)
    self.manage_sizer = wx.BoxSizer(wx.HORIZONTAL)

    self.btn_toggle_options = wx.ToggleButton(self.manage_panel,
                                              label='Hide options')
    self.chk_auto_update = wx.CheckBox(self.manage_panel, label='Auto update')
    self.chk_auto_update.SetValue(True)
    self.view_radio = wx.RadioBox(self.manage_panel, label='Show', name='rs_view',
                                  choices=['Per shot', 'Per run'], style=wx.RA_HORIZONTAL)
    setup_tooltip(self.view_radio)
    self.chk_show_table = wx.CheckBox(self.manage_panel, label='Show table', name='rs_show_table')
    self.chk_show_table.SetValue(True)
    self.chk_show_table.Disable()
    setup_tooltip(self.chk_show_table)
    self.manage_sizer.Add(self.btn_toggle_options, flag=wx.ALIGN_CENTER_VERTICAL)
    self.manage_sizer.Add(self.chk_auto_update, flag=wx.ALIGN_CENTER_VERTICAL | wx.LEFT, border=10)
    self.manage_sizer.Add(self.view_radio, flag=wx.LEFT, border=20)
    self.manage_sizer.Add(self.chk_show_table, flag=wx.ALIGN_CENTER_VERTICAL | wx.LEFT, border=10)
    self.manage_panel.SetSizer(self.manage_sizer)

    self.dump_images_sizer.Add(self.manage_panel, pos=(0, 0))
    self.dump_images_sizer.Add(self.strong_indexed_box_sizer, pos=(1, 0))
    self.dump_images_sizer.Add(self.should_have_indexed_box_sizer, pos=(2, 0))

    if self.main.params.dispatcher != "cctbx.xfel.xtc_process":
      self.n_dump_cutoff.Hide()
      self.strong_indexed_box.Hide()
      self.strong_indexed_list.Hide()
      self.idx_show_images_button.Hide()
      self.should_have_indexed_box.Hide()
      self.should_have_indexed_list.Hide()
      self.shi_dump_images_button.Hide()

    # self.bottom_sizer.Add(self.should_have_indexed_box_sizer, flag=wx.EXPAND | wx.ALL)
    # self.bottom_sizer.Add(self.strong_indexed_box_sizer, flag=wx.EXPAND | wx.ALL)
    self.bottom_sizer.Add(self.dump_images_sizer, flag=wx.EXPAND | wx.ALL)

    self.main_sizer.Add(self.runstats_panel, 1,
                        flag=wx.EXPAND | wx.ALL, border=10)
    self.main_sizer.Add(self.bottom_sizer, 0,
                        flag=wx.EXPAND | wx.ALL, border=10)

    # Bindings
    self.Bind(wx.EVT_CHOICE, self.onTrialChoice, self.trial_number.ctr)
    self.Bind(wx.EVT_BUTTON, self.onLastFiveRuns, self.last_five_runs)
    self.Bind(wx.EVT_BUTTON, self.onEntireExpt, self.plot_entire_expt)
    # Parameters take effect on Enter or when the box loses focus.
    for ctrl, handler in ((self.d_min_select.d_min, self.onDMin),
                          (self.n_multiples_selector.multiples, self.onMultiples),
                          (self.ratio_cutoff.ratio, self.onRatioCutoff),
                          (self.n_strong_cutoff.n_strong, self.onHitCutoff),
                          (self.i_sigi_cutoff.isigi, self.onIsigICutoff),
                          (self.n_dump_cutoff.n_dump, self.onNDump)):
      self.Bind(wx.EVT_TEXT_ENTER, handler, ctrl)
      ctrl.Bind(wx.EVT_KILL_FOCUS, handler)
    self.Bind(wx.EVT_CHECKLISTBOX, self.onRunChoice, self.run_numbers.ctr)
    self.Bind(wx.EVT_RADIOBOX, self.onViewChoice, self.view_radio)
    self.Bind(wx.EVT_CHECKBOX, self.onShowTable, self.chk_show_table)
    self.Bind(wx.EVT_BUTTON, self.onOpenImages, self.idx_show_images_button)
    self.Bind(wx.EVT_BUTTON, self.onDumpImages, self.shi_dump_images_button)
    self.Bind(wx.EVT_TOGGLEBUTTON, self.onToggleOptions, self.btn_toggle_options)
    self.Bind(wx.EVT_CHECKBOX, self.onChkAutoUpdate, self.chk_auto_update)
    self.Bind(EVT_RUNSTATS_REFRESH, self.onRefresh)
    self.Bind(wx.EVT_SIZE, self.OnSize)

    self.figure.canvas.mpl_connect('button_press_event', self.onCanvasClick)

    self.Layout()
    self.runstats_panelsize = self.runstats_box.GetSize()

  def OnSize(self, e):
    self.runstats_panelsize = self.runstats_box.GetSize()
    e.Skip()

  def onTrialChoice(self, e):
    trial_idx = self.trial_number.ctr.GetSelection()
    self.trial_no = None
    self.trial = None
    self.run_numbers.ctr.Clear()
    self.all_runs = []
    self.selected_runs = []
    if trial_idx > 0:
      trial_no = self.trial_number.ctr.GetClientData(trial_idx)
      if trial_no is not None:
        self.trial_no = int(trial_no)
        self.trial = self.main.db.get_trial(trial_number=int(self.trial_no))
        self.runstats_box.SetLabel('Run Statistics - Trial {}'.format(self.trial_no))
        self.find_runs()

  def onRunChoice(self, e):
    self.tag_last_five = False
    self.entire_expt = False
    run_numbers_selected = self.run_numbers.ctr.GetCheckedStrings()
    if self.trial is not None:
      self.selected_runs = [r.run for r in self.trial.runs if r.run in run_numbers_selected]
      self.main.run_window.runstats_light.change_status('idle')

  def onRefresh(self, e):
    self.refresh_trials()
    self.refresh_runs()
    if self.tag_last_five:
      self.select_last_n_runs(5)
    elif self.entire_expt:
      self.select_all()
    self.print_strong_indexed_paths()
    self.print_should_have_indexed_paths()
    if self.trial is not None:
      self.runstats_box.SetLabel('Run Statistics - Trial {}'.format(self.trial_no))
    else:
      self.runstats_box.SetLabel('Run Statistics - No trial selected')

  def onToggleOptions(self, e):
    if self.btn_toggle_options.GetValue():
      self.options_box.Hide()
      self.strong_indexed_box.Hide()
      self.should_have_indexed_box.Hide()
    else:
      self.options_box.Show()
      if self.main.params.dispatcher == "cctbx.xfel.xtc_process":
        self.strong_indexed_box.Show()
        self.should_have_indexed_box.Show()
    self.Layout()

  @staticmethod
  def onCanvasClick(event):
    if event.canvas.toolbar.mode: return
    if event.xdata is None: return
    tab = event.canvas.GetParent().GetParent().GetParent()
    params = tab.main.params
    if params.facility.name != 'lcls': return
    all_stats = tab.plotted_stats
    if not all_stats:
      return

    if 'strong' in event.inaxes.get_ylabel():
      twod_data = np.concatenate([event.inaxes.collections[0].get_offsets().data, event.inaxes.collections[1].get_offsets().data])
    elif 'high res' in event.inaxes.get_ylabel():
      twod_data = event.inaxes.collections[0].get_offsets().data
    else:
      return
    twod_picture = event.inaxes.transData.transform(twod_data)
    evt_xy_picture = event.inaxes.transData.transform((event.xdata, event.ydata))
    diffs = twod_picture - (evt_xy_picture)
    diffs = np.linalg.norm(diffs, axis=1)
    mindiff = np.argmin(diffs)
    x = round(twod_data[mindiff][0])

    run_numbers = tab.plotted_run_numbers
    found_it = False
    for run_number, stats in zip(run_numbers, all_stats):
      timestamps, two_theta_low, two_theta_high, n_strong, resolutions, n_lattices, wavelengths = stats
      if x < len(timestamps):
        found_it = True
        break
      else:
        x -= len(timestamps)
    assert found_it, x

    trial = tab.trial
    found_it = False
    for rg in trial.rungroups:
      for run in rg.runs:
        if run.run == run_number:
          found_it = True
          break
      if found_it:
        break
    assert found_it, run_number

    locator_path = os.path.join(params.output_folder, "r%04d"%int(run_number), \
                                "%03d_rg%03d"%(trial.trial, rg.id), 'data.loc')
    print("Loading run %s, image %d"%(run.run, x+1))

    from dials.command_line.image_viewer import phil_scope
    from dials.util.image_viewer.spotfinder_frame import SpotFrame, chooser_wrapper
    from dxtbx.model.experiment_list import ExperimentListFactory
    if not tab.sf_frame: # if closed, wx windows resolve to False
      expts = ExperimentListFactory.from_filenames([locator_path], load_models=False)
      tab.sf_frame = SpotFrame(tab.main, params=phil_scope.extract(), experiments=[expts], reflections=[])
      tab.sf_frame.SetSize((1024, 780))
    elif tab.cached_run.run != run.run:
      expts = ExperimentListFactory.from_filenames([locator_path], load_models=False)
      tab.sf_frame.imagesets = expts.imagesets()
    tab.sf_frame.add_file_name_or_data(chooser_wrapper(tab.sf_frame.imagesets[x], 0))
    tab.sf_frame.load_image(chooser_wrapper(tab.sf_frame.imagesets[x], 0))
    tab.sf_frame.Show()
    tab.cached_run = run

  def onChkAutoUpdate(self, e):
    self.auto_update = self.chk_auto_update.GetValue()
    if not self.auto_update:
      self.main.stop_runstats_sentinel()
    elif self.main.runstats_sentinel is None or not self.main.runstats_sentinel.active:
      self.main.start_runstats_sentinel()

  def onViewChoice(self, e):
    self.per_run = self.view_radio.GetSelection() == 1
    self.chk_show_table.Enable(self.per_run)
    self.layout_summary_table()
    self.main.run_window.runstats_light.change_status('idle')

  def onShowTable(self, e):
    self.show_table = self.chk_show_table.GetValue()
    self.layout_summary_table()

  def layout_summary_table(self):
    self.summary_table.Show(self.per_run and self.show_table)
    self.runstats_panel.Layout()

  def fill_summary_table(self, run_numbers, summaries, statuses):
    ''' The per-run counts, one row per run plus a total. A run not queried
        yet (summary None) shows only its name and status. '''
    def pct(a, b):
      return '%.1f' % (100. * a / b if b else 0)
    def row(label, s, status):
      if s is None:
        return [label] + [''] * 11 + [status]
      return [label, str(s.n_frames), str(s.n_hits), pct(s.n_hits, s.n_frames),
              str(s.n_drop_hits), pct(s.n_drop_hits, s.n_frames),
              str(s.n_indexed), pct(s.n_indexed, s.n_frames), str(s.n_lattices),
              str(s.n_high_quality), pct(s.n_high_quality, s.n_frames), pct(s.n_high_quality, s.n_indexed), status]
    rows = [row(run_no, s, status) for run_no, s, status in zip(run_numbers, summaries, statuses)]
    known = [s for s in summaries if s is not None]
    if len(summaries) > 1 and known:
      from xfel.ui.db.stats import RunSummary
      total = RunSummary('Total', None, *[sum(getattr(s, k) for s in known) for k in
                         ('n_frames', 'n_hits', 'n_drop_hits', 'n_indexed', 'n_lattices', 'n_high_quality')], None, None)
      label = 'Total' if len(known) == len(summaries) else 'Total of %d of %d runs' % (len(known), len(summaries))
      rows.append(row(label, total, ''))
    self.summary_table.set_rows(rows)

  def print_strong_indexed_paths(self):
    try:
      paths = []
      for p in self.strong_indexed_image_paths:
        paths.extend(p)
      image_paths = '\n'.join(paths)
      self.strong_indexed_list.SetValue(image_paths)
    except TypeError:
      print("Error getting list of best indexed images")
      pass

  def print_should_have_indexed_paths(self):
    if self.trial is not None:
      try:
        paths = []
        for p in self.should_have_indexed_image_paths:
          paths.extend(p)
        image_paths = '\n'.join(paths)
        self.should_have_indexed_list.SetValue(image_paths)
      except TypeError:
        print("Error getting list of images that should have indexed")
        pass

  def onLastFiveRuns(self, e):
    self.entire_expt = False
    self.tag_last_five = True
    self.select_last_n_runs(5)
    self.main.run_window.runstats_light.change_status('idle')

  def onEntireExpt(self, e):
    self.entire_expt = True
    self.tag_last_five = False
    self.select_all()
    self.main.run_window.runstats_light.change_status('idle')

  def read_option(self, ctrl, attr, convert, expected):
    ''' Commit the text in ctrl to self.<attr> via convert. Bad input puts
        the value in use back in the box and says why. '''
    text = ctrl.GetValue().strip()
    try:
      setattr(self, attr, convert(text))
    except ValueError:
      ctrl.SetValue(str(getattr(self, attr)))
      # Deferred: a modal dialog must not open from inside a focus event.
      wx.CallAfter(wx.MessageBox,
                   '"%s" is not %s. Keeping %s.' % (text, expected, getattr(self, attr)),
                   'Run stats', wx.OK | wx.ICON_ERROR, self)

  @staticmethod
  def count(text):
    ''' int() restricted to non-negative whole numbers '''
    if not text.isdigit():
      raise ValueError(text)
    return int(text)

  def onDMin(self, e):
    self.read_option(self.d_min_select.d_min, 'd_min', float, 'a number')
    e.Skip()

  def onMultiples(self, e):
    self.read_option(self.n_multiples_selector.multiples, 'n_multiples', self.count, 'a whole number')
    e.Skip()

  def onRatioCutoff(self, e):
    self.read_option(self.ratio_cutoff.ratio, 'ratio', float, 'a number')
    e.Skip()

  def onHitCutoff(self, e):
    self.read_option(self.n_strong_cutoff.n_strong, 'n_strong', self.count, 'a whole number')
    e.Skip()

  def onIsigICutoff(self, e):
    self.read_option(self.i_sigi_cutoff.isigi, 'i_sigi', float, 'a number')
    e.Skip()

  def onNDump(self, e):
    self.read_option(self.n_dump_cutoff.n_dump, 'n_dump', self.count, 'a whole number')
    e.Skip()

  def dump_timestamps(self, params, ts_list, img_list):
    if not os.path.isdir(params['output_dir']):
      os.makedirs(params['output_dir'])
    command = ('cctbx.xfel.xtc_dump input.experiment=%s '%params['experiment'])+\
    ('input.run_num=%s input.address=%s '%(str(params['run']), params['address']))+\
    ('format.file_format=%s '%params['format'])+\
    ('output.output_dir=%s '%params['output_dir'])
    if params['format'] == 'cbf':
      command += 'format.cbf.detz_offset=%f '%params['distance']
      if params['energy'] is not None:
        command += 'format.cbf.override_energy=%f '%params['energy']
      if 'Rayonix' in params['address']:
        command += 'format.cbf.mode=rayonix '
        if params['beamx'] is not None:
          command += 'format.cbf.rayonix.override_beam_x=%d '%params['beamx']
        if params['beamy'] is not None:
          command += 'format.cbf.rayonix.override_beam_y=%d '%params['beamy']
        if params['bin_size'] is not None:
          command += 'format.cbf.rayonix.bin_size=%d '%params['bin_size']
      elif 'cspad' in params['address'].lower():
        if params['gain_mask_level'] is not None:
          command += 'format.cbf.cspad.gain_mask_value=%f '% params['gain_mask_level']
    elif params['format'] == 'pickle':
      if params['config'] is not None:
        command += 'input.cfg=%s '%params['config']
    command += 'dispatch.selected_events=True '
    for timestamp_string in ts_list[:self.n_dump]:
      command += 'input.timestamp=%s '%timestamp_string
    command += '&& dials.image_viewer %s'%\
      ' '.join(map(str, img_list[:self.n_dump]))
    thread = ImageDumpThread(command)
    thread.start()

  def onDumpImages(self, e):
    for idx in range(len(self.should_have_indexed_timestamps)):
      params, ts_list = self.should_have_indexed_timestamps[idx]
      imgs = self.should_have_indexed_image_paths[idx]
      self.dump_timestamps(params, ts_list, imgs)

  def onOpenImages(self, e):
    for idx in range(len(self.strong_indexed_image_timestamps)):
      params, ts_list = self.strong_indexed_image_timestamps[idx]
      ext = '.' + params['format']
      image_paths = self.strong_indexed_image_paths[idx][:self.n_dump]
      indexed_paths = [path.split(ext)[0]+'_indexed.refl' for path in image_paths]
      if all([os.path.exists(p) for p in (image_paths + indexed_paths)]):
        command = str('dials.image_viewer ' + ' '.join(image_paths) + \
          ' ' + ' '.join(indexed_paths))
        thread = ImageDumpThread(command)
        thread.start()
      else:
        shot_paths = [p.split('out')[0] + 'all' + p.split('out')[1].replace('idx', 'shot') \
          for p in image_paths]
        self.dump_timestamps(params, ts_list, shot_paths)

  def find_trials(self):
    all_db_trials = [str(i.trial) for i in self.main.db.get_all_trials()]
    new_trials = [i for i in all_db_trials if i not in self.all_trials]
    if len(new_trials) > 0:
      self.trial_number.ctr.Clear()
      self.all_trials = [None] + all_db_trials
      for trial in self.all_trials:
        if trial is None:
          entry = 'None'
          self.trial_number.ctr.Append(entry)
          self.trial_number.ctr.SetClientData(0, None)
        else:
          entry = trial
          self.trial_number.ctr.Append(entry)
          item_idx = self.trial_number.ctr.FindString(entry)
          self.trial_number.ctr.SetClientData(item_idx, trial)

      if self.trial_no is not None:
        self.trial_number.ctr.SetSelection(self.trial_number.ctr.FindString(str(self.trial_no)))
      else:
        self.trial_number.ctr.SetSelection(0)

  def find_runs(self):
    self.run_numbers.ctr.Clear()
    self.all_runs = []
    if self.trial is not None:
      self.all_runs = [str(r.run) for r in self.trial.runs]
      if len(self.all_runs) > 0:
        self.run_numbers.ctr.InsertItems(items=self.all_runs, pos=0)

  def refresh_trials(self):
    if self.all_trials == []:
      self.find_trials()
    avail_trials = [str(i.trial) for i in self.main.db.get_all_trials()]
    for t in avail_trials:
      if t not in self.all_trials:
        self.trial_number.ctr.Append(t)
        self.all_trials.append(t)
        item_idx = self.trial_number.ctr.FindString(t)
        self.trial_number.ctr.SetClientData(item_idx, t)

  def refresh_runs(self):
    if self.all_runs == []:
      self.find_runs()
    if self.trial is not None:
      avail_runs = [str(r.run) for r in self.trial.runs]
      for r in avail_runs:
        if r not in self.all_runs:
          self.run_numbers.ctr.Append(r)
          self.all_runs.append(r)

  def select_last_n_runs(self, n):
    if self.trial is not None:
      self.selected_runs = [r.run for r in self.trial.runs][-n:]
      self.show_selected_runs()

  def select_all(self):
    if self.trial is not None:
      self.selected_runs = [r.run for r in self.trial.runs]
      self.show_selected_runs()

  def show_selected_runs(self):
    ''' Tick the run checklist to match selected_runs '''
    strings = self.run_numbers.ctr.GetStrings()
    self.run_numbers.ctr.SetCheckedItems([i for i, s in enumerate(strings) if s in self.selected_runs])

class UnitCellTab(BaseTab):
  def __init__(self, parent, main):
    BaseTab.__init__(self, parent=parent)
    self.name = 'Unit Cell'

    self.main = main
    self.all_trials = []
    self.trial_no = None
    self.trial = None
    self.tags = []
    self.tag_sets = []
    self.outlier_settings = OutlierSettings('iqr', 1.5, ((None, None),) * 6, True)
    self.cluster_settings = None  # a ClusterSettings, set by sync_cluster_settings
    self.plot_clusters = False
    self.auto_update = True

    # self.tab_panel = wx.Panel(self, size=(300, 300))
    self.tab_sizer = wx.BoxSizer(wx.HORIZONTAL)
    # self.tab_panel.SetSizer(self.tab_sizer)

    # The column: the tag selection lists scroll when the window is shorter
    # than they need; the plot controls under them stay in view.
    self.selection_columns_panel = wx.Panel(self)
    self.selection_columns_box = wx.StaticBox(self.selection_columns_panel, label='Select tag sets')
    self.selection_columns_sizer = wx.StaticBoxSizer(self.selection_columns_box, wx.VERTICAL)
    self.selection_columns_panel.SetSizer(self.selection_columns_sizer)
    self.selection_scroll = ScrolledPanel(self.selection_columns_box)
    self.selection_scroll_sizer = wx.BoxSizer(wx.VERTICAL)
    self.selection_scroll.SetSizer(self.selection_scroll_sizer)

    self.trial_number = gctr.ChoiceCtrl(self.selection_scroll,
                                        label='Trial:',
                                        label_size=(90, -1),
                                        label_style='normal',
                                        ctrl_size=(100, -1),
                                        choices=[])

    self.tag_checklist = gctr.CheckListCtrl(self.selection_scroll,
                                            label='Available tags:',
                                            label_size=(200, -1),
                                            label_style='normal',
                                            ctrl_size=(150, 80),
                                            direction='vertical',
                                            choices=[])

    self.selection_type_radio = gctr.RadioCtrl(self.selection_scroll,
                                               name='uc_selection_type',
                                               label='',
                                               label_style='normal',
                                               label_size=(-1, -1),
                                               direction='horizontal',
                                               items={'union':'union',
                                                      'inter':'intersection'})

    self.add_sele_button = wx.Button(self.selection_scroll, label='Add selection')

    self.tag_set_checklist = gctr.CheckListCtrl(self.selection_scroll,
                                                label='Tag sets to display:',
                                                label_size=(200, -1),
                                                label_style='normal',
                                                ctrl_size=(150, 80),
                                                direction='vertical',
                                                choices=[])

    self.remove_sele_button = wx.Button(self.selection_scroll, label='Remove selection')

    self.reset_sele_button = wx.Button(self.selection_scroll, label='Reset selections')

    self.txt_outliers = wx.StaticText(self.selection_columns_box, label='')
    self.btn_outlier_options = gctr.Button(self.selection_columns_box,
                                           name='uc_outlier_options',
                                           label='Outliers...')

    self.chk_plot_clusters = wx.CheckBox(self.selection_columns_box, label='Plot clusters')
    self.btn_cluster_options = gctr.Button(self.selection_columns_box,
                                           name='uc_cluster_options',
                                           label='Options...')

    self.chk_auto_update = wx.CheckBox(self.selection_columns_box, label='Auto update')
    self.chk_auto_update.SetValue(True)

    try:
      import uc_metrics # import dependency
    except ImportError:
      self.chk_plot_clusters.Hide()
      self.btn_cluster_options.Hide()

    self.add_sele_sizer = wx.GridBagSizer(4, 1)
    self.add_sele_sizer.Add(self.trial_number, pos=(0, 0),
                            flag=wx.ALL, border=0)
    self.add_sele_sizer.Add(self.tag_checklist, pos=(1, 0),
                            flag=wx.ALL | wx.EXPAND, border=0)
    self.add_sele_sizer.Add(self.selection_type_radio, pos=(2, 0),
                            flag=wx.ALL | wx.ALIGN_CENTER, border=0)
    self.add_sele_sizer.Add(self.add_sele_button, pos=(3, 0),
                            flag=wx.ALL | wx.EXPAND)
    self.add_sele_sizer.AddGrowableCol(0)
    self.add_sele_sizer.AddGrowableRow(1)
    self.selection_scroll_sizer.Add(self.add_sele_sizer, 1, flag=wx.ALL | wx.EXPAND, border=10)

    self.remove_sele_sizer = wx.GridBagSizer(3, 1)
    self.remove_sele_sizer.Add(self.tag_set_checklist, pos=(0, 0),
                               flag=wx.ALL | wx.EXPAND, border=0)
    self.remove_sele_sizer.Add(self.remove_sele_button, pos=(1, 0),
                               flag=wx.ALL | wx.EXPAND)
    self.remove_sele_sizer.Add(self.reset_sele_button, pos=(2, 0),
                               flag=wx.ALL | wx.EXPAND)
    self.remove_sele_sizer.AddGrowableCol(0)
    self.remove_sele_sizer.AddGrowableRow(0)
    self.selection_scroll_sizer.Add(self.remove_sele_sizer, 1, flag=wx.ALL | wx.EXPAND, border=10)
    self.selection_columns_sizer.Add(self.selection_scroll, 1, flag=wx.EXPAND)
    self.outlier_sizer = wx.BoxSizer(wx.HORIZONTAL)
    self.outlier_sizer.Add(self.txt_outliers, flag=wx.ALIGN_CENTER_VERTICAL)
    self.outlier_sizer.AddStretchSpacer()
    self.outlier_sizer.Add(self.btn_outlier_options, flag=wx.ALIGN_CENTER_VERTICAL | wx.LEFT, border=10)
    self.selection_columns_sizer.Add(self.outlier_sizer, flag=wx.ALL | wx.EXPAND, border=5)
    self.show_outlier_settings()
    self.cluster_sizer = wx.BoxSizer(wx.HORIZONTAL)
    self.cluster_sizer.Add(self.chk_plot_clusters, flag=wx.ALIGN_CENTER_VERTICAL)
    self.cluster_sizer.AddStretchSpacer()
    self.cluster_sizer.Add(self.btn_cluster_options, flag=wx.ALIGN_CENTER_VERTICAL | wx.LEFT, border=10)
    self.selection_columns_sizer.Add(self.cluster_sizer, flag=wx.ALL | wx.EXPAND, border=5)
    self.selection_columns_sizer.Add(self.chk_auto_update, flag=wx.ALL | wx.EXPAND, border=5)

    # The column is as wide as its contents need, which depends on the
    # platform's fonts and widget padding. The two lists share any extra
    # height, and scroll rather than clip when the window is shorter than
    # they need.
    self.selection_scroll.SetupScrolling(scroll_x=False, scrollToTop=False)
    scrollbar_width = max(wx.SystemSettings.GetMetric(wx.SYS_VSCROLL_X), 0)
    self.selection_scroll.SetMinSize((self.selection_scroll_sizer.GetMinSize().width + scrollbar_width, -1))
    self.sync_cluster_settings()

    self.unit_cell_panel = wx.Panel(self, size=(200, 120))
    self.unit_cell_box = wx.StaticBox(self.unit_cell_panel, label='Unit cell analysis')
    self.unit_cell_panelsize = self.unit_cell_box.GetSize()
    self.unit_cell_sizer = wx.StaticBoxSizer(self.unit_cell_box, wx.VERTICAL)
    self.unit_cell_panel.SetSizer(self.unit_cell_sizer)

    import matplotlib as mpl
    from matplotlib.backends.backend_wxagg import (
      FigureCanvasWxAgg as FigureCanvas,
      NavigationToolbar2WxAgg as NavigationToolbar)

    self.figure = mpl.figure.Figure()
    self.canvas = FigureCanvas(self.unit_cell_box, -1, self.figure)
    self.toolbar = NavigationToolbar(self.canvas)
    self.toolbar.Realize()

    self.unit_cell_sizer.Add(self.canvas, 1, wx.EXPAND)
    self.unit_cell_sizer.Add(self.toolbar, 0, wx.LEFT | wx.EXPAND)

    # self.main_sizer.Add(self.selection_columns_panel, 1,
    #                     flag=wx.EXPAND | wx.ALL, border=10)
    # self.main_sizer.Add(self.unit_cell_panel, 1,
    #                     flag=wx.EXPAND | wx.ALL, border=10)

    self.tab_sizer.Add(self.selection_columns_panel, 0,
                       flag=wx.ALIGN_LEFT | wx.EXPAND, border=10)
    self.tab_sizer.Add(self.unit_cell_panel, 1,
                       flag=wx.EXPAND | wx.ALL, border=0)
    self.main_sizer.Add(self.tab_sizer, 1,
                        flag=wx.EXPAND | wx.ALL, border=10)

    self.Bind(wx.EVT_CHOICE, self.onTrialChoice, self.trial_number.ctr)
    self.Bind(wx.EVT_BUTTON, self.onAddTagSet, self.add_sele_button)
    self.Bind(wx.EVT_BUTTON, self.onRemoveTagSet, self.remove_sele_button)
    self.Bind(wx.EVT_BUTTON, self.onResetTagSets, self.reset_sele_button)
    self.Bind(wx.EVT_BUTTON, self.onOutlierOptions, self.btn_outlier_options)
    self.Bind(wx.EVT_CHECKBOX, self.onChkPlotClusters, self.chk_plot_clusters)
    self.Bind(wx.EVT_BUTTON, self.onClusterOptions, self.btn_cluster_options)
    self.Bind(wx.EVT_CHECKBOX, self.onChkAutoUpdate, self.chk_auto_update)
    self.Bind(EVT_UNITCELL_REFRESH, self.onRefresh)
    self.Bind(wx.EVT_SIZE, self.OnSize)

  def OnSize(self, e):
    self.unit_cell_panelsize = self.unit_cell_box.GetSize()
    e.Skip()

  def find_trials(self):
    all_db_trials = [str(i.trial) for i in self.main.db.get_all_trials()]
    new_trials = [i for i in all_db_trials if i not in self.all_trials]
    if len(new_trials) > 0:
      self.trial_number.ctr.Clear()
      self.all_trials = [None] + all_db_trials
      for trial in self.all_trials:
        if trial is not None:
          entry = trial
          self.trial_number.ctr.Append(entry)
          item_idx = self.trial_number.ctr.FindString(entry)
          self.trial_number.ctr.SetClientData(item_idx, trial)
        else:
          entry = 'None'
          self.trial_number.ctr.Append(entry)
          self.trial_number.ctr.SetClientData(0, None)
      if self.trial_no is not None:
        self.trial_number.ctr.SetSelection(self.trial_no)
      else:
        self.trial_number.ctr.SetSelection(0)

  def onTrialChoice(self, e):
    trial_idx = self.trial_number.ctr.GetSelection()
    if trial_idx == 0:
      self.trial_no = None
      self.trial = None
    elif self.trial_number.ctr.GetClientData(trial_idx) != self.trial_no:
      self.trial_no = int(self.trial_number.ctr.GetClientData(trial_idx))
      self.trial = self.main.db.get_trial(trial_number=self.trial_no)
    self.sync_cluster_settings()
    self.find_tags()

  def cluster_space_group(self):
    ''' Symbol of the space group the selected trial's cells are indexed in,
        P1 when no trial is selected or the trial has no target cell. '''
    try:
      symbol = self.trial.cell.lookup_symbol
    except AttributeError:
      symbol = 'P1'
    return ''.join(str(symbol).split())

  def sync_cluster_settings(self):
    ''' Make the clustering settings follow the selected trial: when its space
        group differs from the one the features were chosen for, the features
        return to the defaults for the new group. The record is rebound whole,
        never mutated, see ClusterSettings. '''
    symbol = self.cluster_space_group()
    if self.cluster_settings is not None and symbol == self.cluster_settings.space_group:
      return
    from cctbx.sgtbx import space_group_info
    default = clustering_feature_vector(space_group_info(symbol))
    previous = self.cluster_settings
    self.cluster_settings = ClusterSettings(symbol, default.split(',') if default else [],
                                            previous.eps if previous is not None else 0.8,
                                            previous.plot_all_pairs if previous is not None else False,
                                            previous.side_plot if previous is not None else 'probability')

  def onClusterOptions(self, e):
    settings = self.cluster_settings
    options = dlg.ClusterOptionsDialog(self, eps=settings.eps, features=settings.features,
                                       space_group=settings.space_group,
                                       plot_all_pairs=settings.plot_all_pairs,
                                       side_plot=settings.side_plot)
    if options.ShowModal() == wx.ID_OK:
      self.cluster_settings = ClusterSettings(settings.space_group, options.features, options.eps,
                                              options.plot_all_pairs, options.side_plot)
    options.Destroy()

  def find_tags(self):
    self.tag_checklist.ctr.Clear()
    if self.trial is not None:
      self.tags = self.trial.tags
      tag_names = [t.name for t in self.tags]
      if tag_names:
        self.tag_checklist.ctr.InsertItems(items=tag_names, pos=0)
    self.refresh_tag_sets()

  def onAddTagSet(self, e):
    checked_items = self.tag_checklist.ctr.GetCheckedStrings()
    selected_tags = [i for i in self.main.db.get_all_tags()
                     if i.name in checked_items]
    selected_tags = selected_tags
    if self.selection_type_radio.union.GetValue() == 1:
      mode = 'union'
    else:
      mode = 'intersection'
    tag_set = TagSet(mode, selected_tags)
    self.tag_sets.append(tag_set)
    self.refresh_tag_sets()

  def refresh_tag_sets(self):
    self.tag_set_checklist.ctr.Clear()
    tag_set_strings = [str(ts) for ts in self.tag_sets]
    if tag_set_strings:
      self.tag_set_checklist.ctr.InsertItems(items = tag_set_strings, pos=0)

  def onRemoveTagSet(self, e):
    all_items = self.tag_set_checklist.ctr.GetStrings()
    checked_items = self.tag_set_checklist.ctr.GetCheckedStrings()
    selected_tag_sets = [ts for ts in self.tag_sets if str(ts) in checked_items]
    for ts in selected_tag_sets:
      idx = all_items.index(str(ts))
      self.tag_set_checklist.ctr.Delete(idx)
      self.tag_sets.remove(ts)

  def onResetTagSets(self, e):
    self.tag_set_checklist.ctr.Clear()
    self.tag_sets = []
    self.selected_tag_sets = []

  def show_outlier_settings(self):
    ''' Say beside the button which outlier rejection is in force. '''
    settings = self.outlier_settings
    if settings.mode == 'iqr':
      label = u'Outliers: IQR \u00d7 %g' % settings.iqr_ratio
    elif settings.mode == 'ranges':
      label = 'Outliers: by range'
    else:
      label = 'Outliers: kept'
    self.txt_outliers.SetLabel(label)
    self.selection_columns_panel.Layout()

  def onOutlierOptions(self, e):
    settings = self.outlier_settings
    options = dlg.OutlierOptionsDialog(self, mode=settings.mode, iqr_ratio=settings.iqr_ratio,
                                       ranges=settings.ranges,
                                       hide_unclustered=settings.hide_unclustered)
    if options.ShowModal() == wx.ID_OK:
      self.outlier_settings = OutlierSettings(options.mode, options.iqr_ratio, options.ranges,
                                              options.hide_unclustered)
      self.show_outlier_settings()
    options.Destroy()

  def onChkPlotClusters(self, e):
    self.plot_clusters = self.chk_plot_clusters.GetValue()

  def onChkAutoUpdate(self, e):
    self.auto_update = self.chk_auto_update.GetValue()

    if self.auto_update and (self.main.unitcell_sentinel is None or not self.main.unitcell_sentinel.active):
      self.main.start_unitcell_sentinel()
    else:
      self.main.stop_unitcell_sentinel()

  def onRefresh(self, e):
    self.find_trials()

class DatasetTab(BaseTab):
  def __init__(self, parent, main):
    BaseTab.__init__(self, parent=parent)
    self.name = 'Datasets'

    self.main = main

    self.show_active_only = False

    self.dataset_panel = ScrolledPanel(self, size=(200, 200))
    self.dataset_sizer = wx.BoxSizer(wx.HORIZONTAL)
    self.dataset_panel.SetSizer(self.dataset_sizer)

    self.btn_sizer = wx.FlexGridSizer(1, 3, 0, 10)
    self.btn_sizer.AddGrowableCol(0)

    self.filter = gctr.TextButtonCtrl(self,
                                      name='filter',
                                      label='Filter',
                                      label_style='bold',
                                      label_size=(100, -1),
                                      value="")
    self.btn_sizer.Add(self.filter, flag=wx.ALIGN_RIGHT)

    self.btn_add_dataset = wx.Button(self, label='New Dataset', size=(120, -1))
    self.btn_active_only = wx.ToggleButton(self,
                                           label='Show Only Active Datasets',
                                    size=(180, self.btn_add_dataset.GetSize()[1]))
    self.btn_sizer.Add(self.btn_active_only, flag=wx.ALIGN_RIGHT)
    self.btn_sizer.Add(self.btn_add_dataset)

    self.main_sizer.Add(self.dataset_panel, 1, flag=wx.EXPAND | wx.ALL, border=10)
    self.main_sizer.Add(self.btn_sizer, flag=wx.EXPAND | wx.ALL, border=10)

    # Bindings
    self.Bind(wx.EVT_TEXT, self.onFilter, self.filter.ctr)
    self.Bind(wx.EVT_BUTTON, self.onAddDataset, self.btn_add_dataset)
    self.Bind(wx.EVT_TOGGLEBUTTON, self.onActiveOnly, self.btn_active_only)

    #self.refresh_datasets()

  def refresh_datasets(self):
    self.dataset_sizer.Clear(delete_windows=True)
    self.all_datasets = self.main.db.get_all_datasets()

    filter_str = self.filter.ctr.GetValue()

    for dataset in self.all_datasets:
      if filter_str and filter_str not in dataset.name:
        continue
      if self.show_active_only:
        if dataset.active:
          self.add_dataset(dataset=dataset)
      else:
        self.add_dataset(dataset=dataset)

    self.dataset_panel.SetSizer(self.dataset_sizer)
    self.dataset_sizer.Layout()
    self.dataset_panel.SetupScrolling(scrollToTop=False)

  def add_dataset(self, dataset):
    new_dataset = DatasetPanel(self.dataset_panel,
                           db=self.main.db,
                           dataset=dataset,
                           tab=self)
    new_dataset.chk_active.SetValue(dataset.active)
    new_dataset.refresh_dataset()
    self.dataset_sizer.Add(new_dataset, flag=wx.EXPAND | wx.ALL, border=10)

  def onAddDataset(self, e):
    # New datasets are created through the guided wizard; the full dialog is
    # still used for editing an existing dataset (the magnifying glass button).
    wizard = dlg.DatasetWizard(self, db=self.main.db)
    wizard.fit_to_screen()

    if wizard.ShowModal() == wx.ID_OK:
      self.refresh_datasets()
    wizard.Destroy()

  def onFilter(self, e):
    self.refresh_datasets()

  def onActiveOnly(self, e):
    self.show_active_only = self.btn_active_only.GetValue()
    self.refresh_datasets()

class MergingStatsTab(BaseTab):
  def __init__(self, parent, main):
    BaseTab.__init__(self, parent=parent)
    self.name = 'Merging stats'

    self.main = main
    self.all_datasets = []
    self.dataset_versions = []
    self.merging_task_parameters = None
    self.cosym_pngs = []
    self.png = None
    self.static_bitmap = None
    self.cosym_bitmap = None
    self.redraw_windows = True
    # Detector drift page state, shared with the sentinel: see DriftSettings
    self.drift_settings = DriftSettings('first', 'run', 'average', True, None)
    self.auto_update = True
    self.drift_version_id = None
    self.drift_wanted = False
    self.drift_result = None
    self.drift_drawn = None

    self.tab_sizer = wx.BoxSizer(wx.HORIZONTAL)

    self.datasets_panel = wx.Panel(self, size=(240, 120))
    self.datasets_box = wx.StaticBox(self.datasets_panel, label='Select dataset')
    self.datasets_sizer = wx.StaticBoxSizer(self.datasets_box, wx.VERTICAL)
    self.datasets_panel.SetSizer(self.datasets_sizer)

    self.datasets = wx.ListBox(self.datasets_panel,
                               size=(220, 100))
    self.datasets_sizer.Add(self.datasets, flag=wx.EXPAND | wx.ALL, border = 5)

    self.chk_active = wx.CheckBox(self.datasets_panel, label='Active only')
    self.chk_active.SetValue(True)
    self.datasets_sizer.Add(self.chk_active, flag=wx.EXPAND | wx.ALL, border = 5)

    self.dataset_version = gctr.ChoiceCtrl(self.datasets_panel,
                                           label='Dataset version:',
                                           label_size=(120, -1),
                                           label_style='normal',
                                           ctrl_size=(100, -1),
                                           choices=[])
    self.datasets_sizer.Add(self.dataset_version, flag=wx.EXPAND | wx.ALL, border = 5)

    # Unchecked, the sentinel stops and the plots stay as they are, so a zoomed
    # drift plot is not redrawn out from under the user.
    self.chk_auto_update = wx.CheckBox(self.datasets_panel, name='mergingstats_auto_update', label='Auto update')
    self.chk_auto_update.SetValue(True)
    setup_tooltip(self.chk_auto_update)
    self.datasets_sizer.Add(self.chk_auto_update, flag=wx.EXPAND | wx.ALL, border = 5)

    self.plots_panel = wx.Panel(self, size=(200, 120))
    self.plots_nb = wx.Notebook(self.plots_panel)

    self.stats_page = wx.Panel(self.plots_nb)
    self.plots_sizer = wx.BoxSizer(wx.VERTICAL)
    self.stats_page.SetSizer(self.plots_sizer)

    # The embedding plot cosym writes is the only way to tell whether it resolved
    # the indexing ambiguity or merely produced a number, so it gets a page of its
    # own rather than being left as a file in the output directory.
    self.cosym_page = wx.Panel(self.plots_nb)
    self.cosym_sizer = wx.BoxSizer(wx.VERTICAL)
    self.cosym_choice = gctr.ChoiceCtrl(self.cosym_page,
                                        label='Plot:',
                                        label_size=(50, -1),
                                        label_style='normal',
                                        ctrl_size=(250, -1),
                                        choices=[])
    self.cosym_label = wx.StaticText(self.cosym_page, label='')
    self.cosym_image_sizer = wx.BoxSizer(wx.VERTICAL)
    self.cosym_sizer.Add(self.cosym_choice, 0, flag=wx.ALL, border=5)
    self.cosym_sizer.Add(self.cosym_label, 0, flag=wx.ALL, border=5)
    self.cosym_sizer.Add(self.cosym_image_sizer, 1, flag=wx.EXPAND)
    self.cosym_page.SetSizer(self.cosym_sizer)

    # Detector drift: cctbx.xfel.drift's figure of detector origin and cell
    # lengths against run and chunk, read from the ensemble refinement output
    # behind the selected version. Scraped by the sentinel only while this page
    # is showing, since it reads every chunk's refined experiments.
    import matplotlib as mpl
    from matplotlib.backends.backend_wxagg import (
      FigureCanvasWxAgg as FigureCanvas,
      NavigationToolbar2WxAgg as NavigationToolbar)
    self.drift_page = wx.Panel(self.plots_nb)
    self.drift_sizer = wx.BoxSizer(wx.VERTICAL)
    drift_controls = wx.WrapSizer(wx.HORIZONTAL)  # flows onto a second line on a narrow page
    self.drift_origin = gctr.ChoiceCtrl(self.drift_page, name='drift_origin', label='Origin:',
                                        label_size=(-1, -1), label_style='normal',
                                        ctrl_size=(-1, -1), choices=DRIFT_ORIGINS)
    self.drift_color_by = gctr.ChoiceCtrl(self.drift_page, name='drift_color_by', label='Color by:',
                                          label_size=(-1, -1), label_style='normal',
                                          ctrl_size=(-1, -1), choices=DRIFT_COLOR_BY)
    self.drift_unit_cell = gctr.ChoiceCtrl(self.drift_page, name='drift_unit_cell', label='Unit cell:',
                                           label_size=(-1, -1), label_style='normal',
                                           ctrl_size=(-1, -1), choices=DRIFT_UNIT_CELLS)
    self.chk_drift_uncertainties = wx.CheckBox(self.drift_page, name='drift_uncertainties', label='Uncertainties')
    setup_tooltip(self.chk_drift_uncertainties)
    self.chk_drift_reject_outliers = wx.CheckBox(self.drift_page, name='drift_reject_outliers', label='Reject outliers')
    setup_tooltip(self.chk_drift_reject_outliers)
    self.drift_iqr_ratio = gctr.SpinCtrl(self.drift_page, name='drift_iqr_ratio', label='IQR ratio:',
                                         label_size=(-1, -1), label_style='normal', ctrl_size=(150, -1),
                                         ctrl_value=str(DRIFT_IQR_RATIO), ctrl_min=0, ctrl_max=100,
                                         ctrl_step=0.5, ctrl_digits=1)
    for ctrl, value in ((self.drift_origin, self.drift_settings.origin),
                        (self.drift_color_by, self.drift_settings.color_by),
                        (self.drift_unit_cell, self.drift_settings.unit_cell)):
      ctrl.ctr.SetStringSelection(value)
    self.chk_drift_uncertainties.SetValue(self.drift_settings.uncertainties)
    self.chk_drift_reject_outliers.SetValue(self.drift_settings.iqr_ratio is not None)
    if self.drift_settings.iqr_ratio is not None:
      self.drift_iqr_ratio.ctr.SetValue(self.drift_settings.iqr_ratio)
    self.drift_iqr_ratio.Enable(self.drift_settings.iqr_ratio is not None)
    for ctrl in (self.drift_origin, self.drift_color_by, self.drift_unit_cell):
      drift_controls.Add(ctrl, flag=wx.ALIGN_CENTER_VERTICAL | wx.RIGHT | wx.BOTTOM, border=5)
    drift_controls.Add(self.chk_drift_uncertainties, flag=wx.ALIGN_CENTER_VERTICAL | wx.RIGHT | wx.BOTTOM, border=15)
    drift_controls.Add(self.chk_drift_reject_outliers, flag=wx.ALIGN_CENTER_VERTICAL | wx.RIGHT | wx.BOTTOM, border=5)
    drift_controls.Add(self.drift_iqr_ratio, flag=wx.ALIGN_CENTER_VERTICAL | wx.BOTTOM, border=5)
    self.drift_label = wx.StaticText(self.drift_page, label='')
    self.drift_figure = mpl.figure.Figure()
    self.drift_canvas = FigureCanvas(self.drift_page, -1, self.drift_figure)
    self.drift_toolbar = NavigationToolbar(self.drift_canvas)
    self.drift_toolbar.Realize()
    self.drift_sizer.Add(drift_controls, 0, flag=wx.ALL, border=5)
    self.drift_sizer.Add(self.drift_label, 0, flag=wx.LEFT | wx.RIGHT, border=5)
    self.drift_sizer.Add(self.drift_canvas, 1, flag=wx.EXPAND)
    self.drift_sizer.Add(self.drift_toolbar, 0, flag=wx.LEFT | wx.EXPAND)
    self.drift_page.SetSizer(self.drift_sizer)

    self.plots_nb.AddPage(self.stats_page, 'Statistics')
    self.plots_nb.AddPage(self.cosym_page, 'Cosym embedding')
    self.plots_nb.AddPage(self.drift_page, 'Detector drift')
    plots_panel_sizer = wx.BoxSizer(wx.VERTICAL)
    # Without a floor GTK warns about a negative content width while laying the
    # notebook header out inside the panel's small initial size.
    self.plots_nb.SetMinSize((240, 120))
    plots_panel_sizer.Add(self.plots_nb, 1, flag=wx.EXPAND)
    self.plots_panel.SetSizer(plots_panel_sizer)
    # The statistics figure is generated to fit its page, so measure the page
    # rather than the panel that holds the notebook.
    self.mergingstats_panelsize = self._plots_page_size()

    self.tab_sizer.Add(self.datasets_panel, 0,
                       flag=wx.ALIGN_LEFT | wx.EXPAND, border=10)
    self.tab_sizer.Add(self.plots_panel, 1,
                       flag=wx.EXPAND | wx.ALL, border=0)
    self.main_sizer.Add(self.tab_sizer, 1,
                        flag=wx.EXPAND | wx.ALL, border=10)

    self.Bind(wx.EVT_LISTBOX, self.onSelectDataset, self.datasets)
    self.Bind(wx.EVT_CHOICE, self.onVersionChoice, self.dataset_version.ctr)
    self.Bind(EVT_MERGINGSTATS_REFRESH, self.onRefresh)
    self.chk_active.Bind(wx.EVT_CHECKBOX, self.onToggleActivity)
    self.Bind(wx.EVT_SIZE, self.OnSize)
    self.Bind(wx.EVT_CHOICE, self.onCosymChoice, self.cosym_choice.ctr)
    for ctrl in (self.drift_origin, self.drift_color_by, self.drift_unit_cell):
      self.Bind(wx.EVT_CHOICE, self.onDriftSettings, ctrl.ctr)
    self.Bind(wx.EVT_CHECKBOX, self.onDriftSettings, self.chk_drift_uncertainties)
    self.Bind(wx.EVT_CHECKBOX, self.onDriftSettings, self.chk_drift_reject_outliers)
    self.Bind(EVT_FLOATSPIN, self.onDriftSettings, self.drift_iqr_ratio.ctr)
    self.Bind(wx.EVT_CHECKBOX, self.onChkAutoUpdate, self.chk_auto_update)
    self.plots_nb.Bind(wx.EVT_NOTEBOOK_PAGE_CHANGED, self.onPlotPageChanged)

  def onChkAutoUpdate(self, e):
    self.auto_update = self.chk_auto_update.GetValue()
    if self.auto_update and (self.main.mergingstats_sentinel is None or not self.main.mergingstats_sentinel.active):
      self.main.start_mergingstats_sentinel()
    elif not self.auto_update:
      self.main.stop_mergingstats_sentinel(block=False)

  def onPlotPageChanged(self, e):
    self.drift_wanted = self.plots_nb.GetCurrentPage() is self.drift_page
    e.Skip()

  def onDriftSettings(self, e):
    reject_outliers = self.chk_drift_reject_outliers.GetValue()
    self.drift_iqr_ratio.Enable(reject_outliers)
    # Rebind whole, never mutate: the sentinel reads this record
    self.drift_settings = DriftSettings(self.drift_origin.ctr.GetStringSelection(),
                                        self.drift_color_by.ctr.GetStringSelection(),
                                        self.drift_unit_cell.ctr.GetStringSelection(),
                                        self.chk_drift_uncertainties.GetValue(),
                                        self.drift_iqr_ratio.ctr.GetValue() if reject_outliers else None)
    self.drift_label.SetLabel('Reading...')

  def _plots_page_size(self):
    ''' The size of the notebook's page area, taken from whichever page is
        showing since a hidden page reports one pixel; the statistics page's own
        size when nothing better is known. '''
    current = self.plots_nb.GetCurrentPage()
    if current is not None:
      size = current.GetSize()
      if size.width > 20 and size.height > 20:
        return size
    return self.stats_page.GetSize()

  def OnSize(self, e):
    # Only record the size. Both plots are redrawn at the new size on the next
    # refresh, which is how the statistics figure has always behaved, and it
    # keeps resizing from rescaling an image on every event.
    self.mergingstats_panelsize = self._plots_page_size()
    e.Skip()

  def onCosymChoice(self, e):
    self._draw_cosym()

  def onToggleActivity(self, e):
    self.refresh_datasets()

  def refresh_datasets(self):
    self.datasets.Clear()
    self.all_datasets = self.main.db.get_all_datasets()
    if self.chk_active.GetValue():
      self.all_datasets = [d for d in self.all_datasets if d.active]
    for dataset in self.all_datasets:
      self.datasets.Append(dataset.name)
    self.refresh_dataset()

  def onVersionChoice(self, e):
    self.refresh_stats()

  def onSelectDataset(self, e):
    self.refresh_dataset()

  def refresh_dataset(self):
    self.dataset_version.ctr.Clear()
    sel = self.datasets.GetSelection()
    if sel < 0: return
    try:
      dataset = self.all_datasets[sel]
    except IndexError:
      pass
    else:
      self.dataset_version.ctr.Append('All')
      for version in dataset.active_versions:
        self.dataset_version.ctr.Append(str(version.version))
      self.dataset_version.ctr.SetSelection(0)
      self.refresh_stats()

  def refresh_stats(self):
    sel = self.datasets.GetSelection()
    dataset = self.all_datasets[sel]
    self.dataset_name = dataset.name
    # The merging task owns the cosym settings, including what its embedding plot
    # is called. Read here, on the main thread, for the sentinel to use later.
    self.merging_task_parameters = None
    try:
      for task in dataset.tasks:
        if task.type == 'merging' and task.parameters:
          self.merging_task_parameters = task.parameters
    except Exception:
      pass
    versions = dataset.active_versions
    if self.dataset_version.ctr.GetSelection() == 0:
      self.dataset_versions = [version.output_path() for version in versions]
      # The drift plot shows one version at a time: the latest when all are chosen
      self.drift_version_id = versions[-1].id if versions else None
    else:
      version = versions[self.dataset_version.ctr.GetSelection()-1]
      self.dataset_name += " v%03d"%version.version
      self.dataset_versions = [version.output_path()]
      self.drift_version_id = version.id
    if self.drift_wanted:
      self.drift_label.SetLabel('Reading...')

  def onRefresh(self, e):
    self.plot_merging_stats()

  def _scaled_bitmap(self, path, panel):
    ''' Load an image and scale it to fit the panel, keeping its aspect ratio and
        never enlarging it. Returns None when the file cannot be read, which is a
        normal transient: these files are written by a running job and a refresh
        can catch one part way through. '''
    with wx.LogNull():
      image = wx.Image(path, wx.BITMAP_TYPE_ANY)
    if not image.IsOk():
      return None
    width, height = image.GetWidth(), image.GetHeight()
    panel_width, panel_height = panel.GetSize()
    if width > 0 and height > 0 and panel_width > 20 and panel_height > 20:
      scale = min((panel_width - 10) / width, (panel_height - 10) / height, 1.0)
      if scale < 1.0:
        image = image.Scale(max(1, int(width * scale)), max(1, int(height * scale)),
                            wx.IMAGE_QUALITY_HIGH)
    return wx.Bitmap(image)

  def plot_merging_stats(self):
    # EVT_SIZE fires once, before the tab has been laid out at its real size, and
    # not again when a notebook page is selected, so the size recorded there can
    # stay at its construction value until the user happens to resize the window.
    # Take it here as well, where it is certain to be current, so the statistics
    # figure is generated at the right size from the next refresh onwards.
    self.mergingstats_panelsize = self._plots_page_size()
    self._draw_stats()
    self._draw_cosym()
    self._draw_drift()

  def show_drift_progress(self, version_id, settings, done, total):
    ''' Called from the sentinel, through CallAfter, before it reads a chunk:
        show how far it is, unless the page has since moved on to another
        version or other settings. '''
    if version_id == self.drift_version_id and settings is self.drift_settings:
      self.drift_label.SetLabel('Reading... (%d/%d chunks)' % (done, total))

  def _draw_drift(self):
    ''' Draw the sentinel's latest drift result, once per result. '''
    result = self.drift_result
    if result is None or result is self.drift_drawn:
      return
    self.drift_drawn = result
    self.drift_figure.clear()
    if result.table is None or len(result.table) == 0:
      self.drift_label.SetLabel(result.message or 'No drift data for this selection.')
    else:
      from xfel.util.drift import DriftArtist
      try:
        DriftArtist(result.table, drift_parameters(result.settings), fig=self.drift_figure).plot()
        self.drift_label.SetLabel(result.message or '%d chunks' % len(result.table))
      except Exception as e:
        self.drift_figure.clear()
        self.drift_label.SetLabel('Could not draw the drift plot: %s' % e)
    self.drift_canvas.draw_idle()
    self.drift_page.Layout()

  def _draw_stats(self):
    ''' Draw the statistics figure, or nothing at all when there is none. Clearing
        first matters: leaving the previous version's figure up while a different
        one is selected reads as an answer rather than an absence. '''
    self.plots_sizer.Clear(delete_windows=True)
    self.static_bitmap = None
    bitmap = self._scaled_bitmap(self.png, self.stats_page) if self.png else None
    if bitmap is not None:
      self.static_bitmap = wx.StaticBitmap(self.stats_page, wx.ID_ANY, bitmap)
      self.plots_sizer.Add(self.static_bitmap, 0, wx.EXPAND | wx.ALL, 3)
    self.stats_page.Layout()

  def _draw_cosym(self):
    ''' Draw the cosym embedding plot for the current selection, or explain why
        there is not one. '''
    self.cosym_image_sizer.Clear(delete_windows=True)
    self.cosym_bitmap = None

    paths = [path for path in (self.cosym_pngs or []) if os.path.exists(path)]
    names = [os.path.basename(path) for path in paths]
    # Keep the selector in step with what was found, holding on to the user's
    # pick across the refreshes that happen every few seconds.
    if names != list(self.cosym_choice.ctr.GetStrings()):
      previous = self.cosym_choice.ctr.GetStringSelection()
      self.cosym_choice.ctr.Set(names)
      if previous in names:
        self.cosym_choice.ctr.SetStringSelection(previous)
      elif names:
        self.cosym_choice.ctr.SetSelection(0)
    self.cosym_choice.Show(len(paths) > 1)

    if not paths:
      self.cosym_label.SetLabel(
        'No cosym embedding plot for this selection.\nOne is written by the '
        'merging job when modify_cosym runs, and is shown for a single dataset '
        'version at a time.')
      self.cosym_label.Show(True)
      self.cosym_page.Layout()
      return

    index = min(max(0, self.cosym_choice.ctr.GetSelection()), len(paths) - 1)
    bitmap = self._scaled_bitmap(paths[index], self.cosym_page)
    if bitmap is None:
      # Unreadable rather than absent: a format wx cannot display (cosym can be
      # asked for pdf) or a file still being written.
      self.cosym_label.SetLabel('Cannot display %s' % names[index])
      self.cosym_label.Show(True)
    else:
      self.cosym_label.Show(False)
      self.cosym_bitmap = wx.StaticBitmap(self.cosym_page, wx.ID_ANY, bitmap)
      self.cosym_image_sizer.Add(self.cosym_bitmap, 0, flag=wx.ALL, border=3)
    self.cosym_page.Layout()


class TrialPanel(wx.Panel):
  ''' A scrolled panel that contains run blocks and trial controls '''

  def __init__(self, parent, db, trial, box_label=None):
    wx.Panel.__init__(self, parent=parent, size=(270, 200))

    self.db = db
    self.trial = trial
    self.parent = parent

    trial_box = wx.StaticBox(self, label=box_label)
    self.main_sizer = wx.StaticBoxSizer(trial_box, wx.VERTICAL)

    self.block_panel = ScrolledPanel(self, size=(150, 180))
    self.block_sizer = wx.BoxSizer(wx.VERTICAL)
    self.block_panel.SetSizer(self.block_sizer)
    self.one_block_sizer = wx.BoxSizer(wx.HORIZONTAL)
    self.add_panel = wx.Panel(self)
    self.add_sizer = wx.BoxSizer(wx.VERTICAL)
    self.add_panel.SetSizer(self.add_sizer)

    # Add "New Block" button to a separate sizer (so it is always on bottom)
    self.btn_add_block = wx.Button(self.add_panel, label='New Block',
                                   size=(200, -1))
    self.btn_select_blocks = wx.Button(self.add_panel, label='Select Blocks',
                                       size=(200, -1))
    self.btn_view_phil = gctr.BitmapButton(self.add_panel, name='btn_view_phil',
                                           bitmap=wx.Bitmap('{}/16x16/viewmag.png'.format(icons)))
    self.chk_active = wx.CheckBox(self.add_panel, label='Active Trial')
    self.view_sizer = wx.FlexGridSizer(1, 2, 0, 10)
    self.view_sizer.Add(self.btn_view_phil)
    self.view_sizer.Add(self.chk_active, flag=wx.EXPAND)

    self.add_sizer.Add(self.btn_add_block,
                       flag=wx.TOP | wx.LEFT | wx.RIGHT | wx.ALIGN_CENTER,
                       border=10)
    self.add_sizer.Add(self.btn_select_blocks,
                       flag=wx.TOP | wx.LEFT | wx.RIGHT | wx.ALIGN_CENTER,
                       border=10)
    self.add_sizer.Add(self.view_sizer,
                       flag=wx.TOP | wx.LEFT | wx.RIGHT | wx.ALIGN_LEFT,
                       border=10)

    self.main_sizer.Add(self.block_panel, 1, flag=wx.EXPAND | wx.ALL, border=10)
    self.main_sizer.Add(self.add_panel, flag=wx.ALL, border=5)

    # Bindings
    self.Bind(wx.EVT_BUTTON, self.onAddBlock, self.btn_add_block)
    self.Bind(wx.EVT_BUTTON, self.onSelectBlocks, self.btn_select_blocks)
    self.Bind(wx.EVT_BUTTON, self.onViewPHIL, self.btn_view_phil)
    self.chk_active.Bind(wx.EVT_CHECKBOX, self.onToggleActivity)

    self.SetSizer(self.main_sizer)

  def onViewPHIL(self, e):
    view_dlg = dlg.TrialDialog(self, db=self.db, trial=self.trial, new=False)
    view_dlg.fit_to_screen()
    view_dlg.ShowModal()
    view_dlg.Destroy()

  def onToggleActivity(self, e):
    if self.chk_active.GetValue():
      from xfel.ui.db.job import predict_trial_jobs
      counts = predict_trial_jobs(self.db, self.trial)
      if not dlg.confirm_job_count(self, self.db, counts, 'Activating this trial'):
        self.chk_active.SetValue(False)
        return
      self.trial.active = True
    else:
      self.trial.active = False

  def energy_calibration(self):
    ''' The Energy tab's current results, handed to the run group dialog '''
    try:
      return self.parent.GetParent().main.run_window.energy_tab.current_calibration()
    except AttributeError:
      return None

  def onAddBlock(self, e):
    rblock_dlg = dlg.RunBlockDialog(self, trial=self.trial,
                                    db=self.db,
                                    calibration=self.energy_calibration())
    rblock_dlg.fit_to_screen()

    if (rblock_dlg.ShowModal() == wx.ID_OK):
      self.refresh_trial()
    rblock_dlg.Destroy()

  def onSelectBlocks(self, e):
    rblocksel_dlg = dlg.SelectRunBlocksDialog(self, trial=self.trial,
                                           db=self.db)
    rblocksel_dlg.Fit()

    if (rblocksel_dlg.ShowModal() == wx.ID_OK):
      self.refresh_trial()
    rblocksel_dlg.Destroy()

  def refresh_trial(self):
    self.block_sizer.Clear(delete_windows=True)
    self.active_blocks = self.trial.rungroups
    for block in self.active_blocks:
      self.draw_block_button(block)
    self.block_panel.Layout()
    self.block_panel.SetupScrolling(scrollToTop=False)

  def draw_block_button(self, block):
    ''' Add new run block button '''
    new_block = gctr.RunBlock(self.block_panel, block=block)
    self.Bind(wx.EVT_BUTTON, self.onRunBlockOptions, new_block.new_runblock)
    self.block_sizer.Add(new_block,
                         flag=wx.TOP | wx.LEFT | wx.RIGHT | wx.ALIGN_CENTER,
                         border=5)

  def onRunBlockOptions(self, e):
    ''' Open dialog and change run_block options '''
    run_block = e.GetEventObject().block
    rblock_dlg = dlg.RunBlockDialog(self, block=run_block,
                                    db=self.db,
                                    calibration=self.energy_calibration())
    rblock_dlg.fit_to_screen()

    if (rblock_dlg.ShowModal() == wx.ID_OK):
      wx.CallAfter(self.refresh_trial)
    rblock_dlg.Destroy()

class DatasetPanel(wx.Panel):
  ''' A scrolled panel that contains dataset and task controls '''

  def __init__(self, parent, db, dataset, box_label="", tab=None):
    wx.Panel.__init__(self, parent=parent, size=(270, 200))

    self.db = db
    self.dataset = dataset
    self.parent = parent
    self.tab = tab   # owning DatasetTab, refreshed after duplicating

    self.dataset_box = wx.StaticBox(self, label=box_label)
    self.main_sizer = wx.StaticBoxSizer(self.dataset_box, wx.VERTICAL)

    self.dataset_comment = wx.StaticText(self)
    self.task_panel = ScrolledPanel(self, size=(150, 180))
    self.task_sizer = wx.BoxSizer(wx.VERTICAL)
    self.task_panel.SetSizer(self.task_sizer)
    self.one_task_sizer = wx.BoxSizer(wx.HORIZONTAL)
    self.add_panel = wx.Panel(self)
    self.add_sizer = wx.BoxSizer(wx.VERTICAL)
    self.add_panel.SetSizer(self.add_sizer)

    # Edit and duplicate buttons and active checkbox for the dataset
    self.btn_edit_dataset = wx.BitmapButton(self.add_panel,
                                            bitmap=wx.Bitmap('{}/16x16/viewmag.png'.format(icons)))
    self.btn_duplicate_dataset = gctr.BitmapButton(
      self.add_panel, name='btn_duplicate_dataset',
      bitmap=wx.ArtProvider.GetBitmap(wx.ART_COPY, wx.ART_BUTTON, (16, 16)))
    self.chk_active = wx.CheckBox(self.add_panel, label='Active Dataset')
    self.chk_sizer = wx.FlexGridSizer(1, 3, 0, 10)
    self.chk_sizer.Add(self.btn_edit_dataset)
    self.chk_sizer.Add(self.btn_duplicate_dataset)
    self.chk_sizer.Add(self.chk_active, flag=wx.EXPAND)

    self.add_sizer.Add(self.chk_sizer,
                       flag=wx.TOP | wx.LEFT | wx.RIGHT | wx.ALIGN_LEFT,
                       border=10)

    self.main_sizer.Add(self.dataset_comment, 0, flag=wx.ALL, border=10)
    self.main_sizer.Add(self.task_panel, 1, flag=wx.EXPAND | wx.ALL, border=10)
    self.main_sizer.Add(self.add_panel, flag=wx.ALL, border=5)

    # Bindings
    self.Bind(wx.EVT_BUTTON, self.onEditDataset, self.btn_edit_dataset)
    self.Bind(wx.EVT_BUTTON, self.onDuplicateDataset, self.btn_duplicate_dataset)
    self.chk_active.Bind(wx.EVT_CHECKBOX, self.onToggleActivity)

    self.SetSizer(self.main_sizer)

  def onToggleActivity(self, e):
    if self.chk_active.GetValue():
      from xfel.ui.db.job import predict_dataset_jobs
      counts = predict_dataset_jobs(self.db, dataset=self.dataset)
      if not dlg.confirm_job_count(self, self.db, counts, 'Activating this dataset'):
        self.chk_active.SetValue(False)
        return
      self.dataset.active = True
    else:
      self.dataset.active = False

  def _extract_task_params(self, task):
    """Extract key parameters from PHIL text for display."""
    if not task.parameters:
      return None

    params = []
    for line in task.parameters.split('\n'):
      line = line.strip()
      if 'd_min' in line and '=' in line:
        # Extract d_min value
        parts = line.split('=')
        if len(parts) >= 2:
          val = parts[1].strip()
          # Remove any comments or extra text
          val = val.split('#')[0].strip()
          if val:
            params.append("d_min {}".format(val))
      elif 'scaling.model' in line and '=' in line:
        # Extract scaling.model basename
        parts = line.split('=')
        if len(parts) >= 2:
          path = parts[1].strip()
          path = path.split('#')[0].strip()
          basename = path.split('/')[-1] if path else ""
          if basename:
            params.append("model: {}".format(basename))

    return " — " + ", ".join(params) if params else None

  def refresh_dataset(self):
    self.dataset_comment.SetLabel(self.dataset.comment if self.dataset.comment is not None else "")
    self.dataset_box.SetLabel('Dataset {} {}'.format(self.dataset.dataset_id,
                               self.dataset.name[:min(len(self.dataset.name), 20)]
                               if self.dataset.name is not None else ""))
    tasks = self.dataset.tasks
    self.task_sizer.Clear(delete_windows=True)

    # Wrap summary text to (roughly) the column width so nothing is clipped.
    wrap_width = max(self.GetClientSize()[0] - 40, 150)

    def add_line(text):
      lbl = wx.StaticText(self.task_panel, label=text, style=wx.ALIGN_LEFT)
      lbl.Wrap(wrap_width)
      self.task_sizer.Add(lbl,
                          flag=wx.TOP | wx.LEFT | wx.RIGHT | wx.EXPAND,
                          border=5)

    # Show tags
    tags = self.dataset.tags
    if tags:
      add_line("Tags: " + ", ".join([t.name for t in tags]))
    else:
      add_line("No tags selected")
    # The merging schedule changes how many versions the Merging stats tab
    # will show; mention it when it is not the default every dataset had
    merge_mode = getattr(self.dataset, 'merge_mode', 'incremental')
    if merge_mode in dlg.MERGE_MODE_LABELS and merge_mode != 'incremental':
      add_line(dlg.MERGE_MODE_LABELS[merge_mode])

    # Show pipeline summary
    if tasks:
      # Show trial once if available
      if tasks[0].trial:
        add_line("Trial: {}".format(tasks[0].trial.trial))

      # Map task type to friendly label
      type_map = {
        'indexing': 'Indexing',
        'ensemble_refinement': 'Ensemble refinement',
        'scaling': 'Scaling',
        'merging': 'Merging',
        'phenix': 'Phenix'
      }

      # Show each task in the pipeline
      for idx, task in enumerate(tasks, 1):
        friendly_type = type_map.get(task.type, task.type)
        task_text = "{}. {}".format(idx, friendly_type)

        # Add parameters for scaling/merging
        if task.type in ['scaling', 'merging']:
          params_text = self._extract_task_params(task)
          if params_text:
            task_text += params_text

        add_line(task_text)

      # Show version info if available
      if self.dataset.latest_version:
        add_line("Latest: v{:03d}".format(self.dataset.latest_version.version))

    self.task_panel.Layout()
    self.task_panel.SetupScrolling(scrollToTop=False)

  def onEditDataset(self, e):
    new_dataset_dlg = dlg.DatasetDialog(self, db=self.db, dataset=self.dataset, new=False)
    new_dataset_dlg.fit_to_screen()

    if new_dataset_dlg.ShowModal() == wx.ID_OK:
      self.refresh_dataset()

  def onDuplicateDataset(self, e):
    ''' Create an inactive copy of this dataset under a new name, with the
        same pipeline, tags, tag operator and comment. Tasks are content-
        addressed, so the copy starts out on the original's tasks and moves to
        its own as soon as its parameters are edited. Dataset names are unique
        in the database, so the name is checked here rather than letting the
        insert fail. '''
    existing = set(d.name for d in self.db.get_all_datasets())
    suggestion = '%s copy' % self.dataset.name
    n = 2
    while suggestion in existing:
      suggestion = '%s copy %d' % (self.dataset.name, n)
      n += 1

    name = None
    while name is None:
      name_dlg = wx.TextEntryDialog(
        self, 'Name for the copy of dataset "%s":' % self.dataset.name,
        caption='Duplicate Dataset', value=suggestion)
      if name_dlg.ShowModal() != wx.ID_OK:
        name_dlg.Destroy()
        return
      candidate = name_dlg.GetValue().strip()
      name_dlg.Destroy()
      if not candidate:
        wx.MessageBox('Enter a name for the new dataset.', 'Duplicate Dataset',
                      wx.OK | wx.ICON_WARNING, self)
      elif candidate in existing:
        wx.MessageBox('A dataset named "%s" already exists. Choose another name.'
                      % candidate, 'Duplicate Dataset', wx.OK | wx.ICON_WARNING, self)
        suggestion = candidate
      else:
        name = candidate

    new_dataset = self.db.create_dataset(name=name,
                                         comment=self.dataset.comment,
                                         active=False,
                                         tag_operator=self.dataset.tag_operator,
                                         merge_mode=self.dataset.merge_mode)
    for tag in self.dataset.tags:
      new_dataset.add_tag(tag)
    for sequence, task in enumerate(self.dataset.tasks):
      new_dataset.add_task(task, sequence=sequence)

    # Refreshing the tab destroys every DatasetPanel, this one included, so
    # defer it until this button's event handler has returned.
    if self.tab is not None:
      wx.CallAfter(self.tab.refresh_datasets)

class RunEntry(wx.Panel):
  ''' Adds run row to table, with average and view buttons'''
  DRAG_THRESHOLD = 5  # pixels of motion before a click becomes a drag

  def __init__(self, parent, run, params, label_width = None, tab = None):
    self.run = run
    self.params = params
    self.tab = tab
    self._drag_start = None
    self._dragging = False

    wx.Panel.__init__(self, parent=parent)
    if label_width is None: label_width = 60

    self.sizer = wx.FlexGridSizer(1, 4, 0, 10)
    run_no = wx.StaticText(self, label=str(run),
                           size=(label_width, -1))
    self.tag_button = gctr.TagButton(self, run=run)
    self.avg_button = wx.Button(self, label='Average')
    self.view_button = wx.Button(self, label='View')
    self.view_button.Hide()

    self.sizer.Add(run_no, flag=wx.EXPAND)
    self.sizer.Add(self.tag_button, flag=wx.EXPAND)
    self.sizer.AddGrowableCol(1)
    self.sizer.Add(self.avg_button)
    self.sizer.Add(self.view_button, flag=wx.RESERVE_SPACE_EVEN_IF_HIDDEN)

    # Button Bindings
    self.Bind(wx.EVT_BUTTON, self.onTagButton, self.tag_button)
    self.Bind(wx.EVT_BUTTON, self.onAvgButton, self.avg_button)
    self.Bind(wx.EVT_BUTTON, self.onViewButton, self.view_button)

    # Drag-to-copy-tags bindings. A drag can start anywhere on the row: the
    # run number cell, the row's own surface, or the tag button. We do not
    # grab the mouse until the pointer moves past DRAG_THRESHOLD, so a plain
    # click on the tag button still opens the tag dialog as before (the
    # MetallicButton posts its click on left-up and never captures the mouse).
    for w in (self, run_no, self.tag_button):
      w.Bind(wx.EVT_LEFT_DOWN, self.onDragStart)
      w.Bind(wx.EVT_MOTION, self.onDragMotion)
      w.Bind(wx.EVT_LEFT_UP, self.onDragEnd)
    self.Bind(wx.EVT_MOUSE_CAPTURE_LOST, self.onCaptureLost)

    self.SetSizer(self.sizer)

  def set_highlight(self, on):
    ''' Visually mark this row as the current drop target. '''
    self.SetBackgroundColour(wx.Colour(200, 225, 255) if on else wx.NullColour)
    self.Refresh()

  def onDragStart(self, e):
    # Remember where the press began but DON'T capture yet, so a plain click
    # on a child control (e.g. the tag button) still fires normally. The drag
    # only begins once the pointer moves past DRAG_THRESHOLD (onDragMotion).
    if self.tab is not None:
      self._drag_start = wx.GetMousePosition()
      self._dragging = False
    e.Skip()

  def onDragMotion(self, e):
    if self._drag_start is None:
      e.Skip()
      return
    if not e.LeftIsDown():
      # the button came up without us seeing it; abandon the gesture
      self._drag_start = None
      self._dragging = False
      e.Skip()
      return
    pos = wx.GetMousePosition()
    if not self._dragging:
      moved = abs(pos.x - self._drag_start.x) + abs(pos.y - self._drag_start.y)
      if moved <= self.DRAG_THRESHOLD:
        e.Skip()
        return
      self._dragging = True
      if not self.HasCapture():
        self.CaptureMouse()
      self.SetCursor(wx.Cursor(wx.CURSOR_HAND))
    self.tab.highlight_drop_target(pos, source=self)

  def onDragEnd(self, e):
    if not self._dragging:
      # a plain click, not a drag: let the underlying control handle it
      self._drag_start = None
      e.Skip()
      return
    if self.HasCapture():
      self.ReleaseMouse()
    self.SetCursor(wx.NullCursor)
    pos = wx.GetMousePosition()
    self._drag_start = None
    self._dragging = False
    self.tab.clear_drop_highlight()
    target = self.tab.row_at_screen_point(pos)
    if target is not None and target is not self:
      self.tab.copy_tags(source=self, target=target)
    # if the drag began on the tag button it may be stuck looking 'pressed'
    # (it never received its left-up); restore its normal appearance.
    self.tag_button.SetState(gctr.mb.GRADIENT_NORMAL)

  def onCaptureLost(self, e):
    self._drag_start = None
    self._dragging = False
    self.SetCursor(wx.NullCursor)
    if self.tab is not None:
      self.tab.clear_drop_highlight()
      self.tag_button.SetState(gctr.mb.GRADIENT_NORMAL)

  def onTagButton(self, e):
    self.tag_button.change_tags()

  def onAvgButton(self, e):
    avg = dlg.AveragingDialog(self, self.run, self.params)
    avg.Fit()
    avg.Center()

    if (avg.ShowModal() == wx.ID_OK):
      e.GetEventObject().SetLabel('Running')
      e.GetEventObject().Disable()
      self.view_button.Show()
      # TODO: hook up the calibration app

  def onViewButton(self, e):
    # TODO: hook up view function
    pass
