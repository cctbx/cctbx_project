from __future__ import absolute_import, division, print_function
from six.moves import range
import six

'''
Author      : Lyubimov, A.Y.
Created     : 06/04/2016
Last Changed: 06/04/2016
Description : XFEL UI Custom Dialogs
'''

import time
import os
import collections
import wx
from wx.lib.mixins.listctrl import TextEditMixin, getListCtrlSelection, ColumnSorterMixin
from wx.lib.scrolledpanel import ScrolledPanel
from wx.lib.agw.floatspin import EVT_FLOATSPIN
from iotbx.phil import parse
import numpy as np

import xfel.ui.components.xfel_gui_controls as gctr
from xfel.ui.components.tooltips import setup_tooltip, tooltips
from xfel.ui.components.online_help import open_help
from xfel.ui.components.submission_tracker import QueueInterrogator

icons = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'icons/')

# Platform-specific stuff
# TODO: Will need to test this on Windows at some point
if wx.Platform == '__WXGTK__':
  norm_font_size = 10
  button_font_size = 12
  LABEL_SIZE = 14
  CAPTION_SIZE = 12
elif wx.Platform == '__WXMAC__':
  norm_font_size = 12
  button_font_size = 14
  LABEL_SIZE = 14
  CAPTION_SIZE = 12
elif (wx.Platform == '__WXMSW__'):
  norm_font_size = 9
  button_font_size = 11
  LABEL_SIZE = 11
  CAPTION_SIZE = 9


class EdListCtrl(wx.ListCtrl, TextEditMixin):
  ''' TextEditMixin allows any column to be edited. '''

  # ----------------------------------------------------------------------
  def __init__(self, parent, ID=wx.ID_ANY, pos=wx.DefaultPosition,
               size=wx.DefaultSize, style=0):
    """Constructor"""
    # The mixin tracks a single current row and swallows clicks on it, so with
    # multiple selection the list's own selection drifts from the mixin's and
    # clicks on other rows stop opening the editor. Single selection keeps the
    # two in step. The list's built-in label editor would compete with the
    # mixin's editor on the first column, so it stays off.
    style = (style | wx.LC_SINGLE_SEL) & ~wx.LC_EDIT_LABELS
    wx.ListCtrl.__init__(self, parent, ID, pos, size, style)
    TextEditMixin.__init__(self)
    self.curRow = -1

  def OnLeftDown(self, evt=None):
    try:
      return super(EdListCtrl, self).OnLeftDown(evt)
    except wx._core.wxAssertionError:
      pass

class BaseDialog(wx.Dialog):
  def __init__(self, parent,
               label_style='bold',
               content_style='normal',
               *args, **kwargs):
    wx.Dialog.__init__(self, parent, *args, **kwargs)

    self.envelope = wx.BoxSizer(wx.VERTICAL)
    self.main_sizer = wx.BoxSizer(wx.VERTICAL)
    self.envelope.Add(self.main_sizer, flag=wx.EXPAND | wx.ALL, border=5)
    self.SetSizer(self.envelope)

    if label_style == 'normal':
      self.font = wx.Font(norm_font_size, wx.DEFAULT, wx.NORMAL, wx.NORMAL)
    elif label_style == 'bold':
      self.font = wx.Font(norm_font_size, wx.DEFAULT, wx.NORMAL, wx.BOLD)
    elif label_style == 'italic':
      self.font = wx.Font(norm_font_size, wx.DEFAULT, wx.ITALIC, wx.NORMAL)
    elif label_style == 'italic_bold':
      self.font = wx.Font(norm_font_size, wx.DEFAULT, wx.ITALIC, wx.BOLD)

    if content_style == 'normal':
      self.cfont = wx.Font(norm_font_size, wx.DEFAULT, wx.NORMAL, wx.NORMAL)
    elif content_style == 'bold':
      self.cfont = wx.Font(norm_font_size, wx.DEFAULT, wx.NORMAL, wx.BOLD)
    elif content_style == 'italic':
      self.cfont = wx.Font(norm_font_size, wx.DEFAULT, wx.ITALIC, wx.NORMAL)
    elif content_style == 'italic_bold':
      self.cfont = wx.Font(norm_font_size, wx.DEFAULT, wx.ITALIC, wx.BOLD)


# --------------------------------- Dialogs ---------------------------------- #

  def fit_to_screen(self, fraction=0.9, client_area=None):
    ''' Size the dialog to its contents, but never beyond the display it is on.
        Returns True if the natural size had to be capped.

        The usable area is asked of the display this dialog is actually on, which
        is not necessarily the primary one, and it is the client area rather than
        the whole screen so the result cannot end up behind a taskbar. Dialogs
        that can overflow put their body in a scrolled panel, so capping the size
        scrolls the content rather than cutting it off; the buttons are outside
        that panel and stay reachable either way.

        client_area is for tests, to stand in for a smaller screen than the one
        actually in use. '''
    self.Fit()
    best = self.GetSize()
    if client_area is None:
      index = wx.Display.GetFromWindow(self)
      if index == wx.NOT_FOUND:
        index = 0
      client_area = wx.Display(index).GetClientArea()
    width = min(best.width, int(client_area.width * fraction))
    height = min(best.height, int(client_area.height * fraction))
    capped = (width, height) != (best.width, best.height)
    if capped:
      # Let the user drag it larger again on a screen where it nearly fits.
      self.SetWindowStyle(self.GetWindowStyle() | wx.RESIZE_BORDER)
      self.SetSize((width, height))
      self.Layout()
    self.Center()
    return capped

class ProjectListDialog(BaseDialog, ColumnSorterMixin):
  ''' Dialog for choosing a project to load. Lists each project's name and
      last-modified time in a two-column report; clicking either column header
      sorts by that column (the time column sorts chronologically). '''

  def __init__(self, parent, current=None, *args, **kwargs):
    BaseDialog.__init__(self, parent, *args, **kwargs)

    from xfel.ui import list_settings_projects, settings_file_for_project

    self.projlist = wx.ListCtrl(self,
                                style=wx.LC_REPORT | wx.LC_SINGLE_SEL |
                                      wx.BORDER_SUNKEN,
                                size=(420, 300))
    self.projlist.InsertColumn(0, 'Project')
    self.projlist.InsertColumn(1, 'Last Modified')

    # ColumnSorterMixin sorts on the values in itemDataMap, keyed by each row's
    # item data. Store the raw mtime (a float) so the time column sorts
    # chronologically rather than as text.
    self.itemDataMap = {}
    for key, name in enumerate(list_settings_projects()):
      mtime = os.path.getmtime(settings_file_for_project(name))
      display = time.strftime('%Y-%m-%d %H:%M:%S', time.localtime(mtime))
      row = self.projlist.InsertItem(self.projlist.GetItemCount(), name)
      self.projlist.SetItem(row, 1, display)
      self.projlist.SetItemData(row, key)
      self.itemDataMap[key] = (name, mtime)

    self.projlist.SetColumnWidth(0, 200)
    self.projlist.SetColumnWidth(1, 200)

    ColumnSorterMixin.__init__(self, 2)
    # Default view: most recently modified first (column 1, descending).
    self.SortListItems(1, 0)

    # Select the current project *after* sorting: SortListItems reorders the
    # physical rows, so the insertion index no longer identifies the row. Match
    # by name against the post-sort order instead.
    if current is not None:
      for row in range(self.projlist.GetItemCount()):
        if self.projlist.GetItemText(row, 0) == current:
          self.projlist.Select(row)
          self.projlist.Focus(row)
          self.projlist.EnsureVisible(row)
          break

    self.main_sizer.Add(self.projlist, 1, flag=wx.EXPAND | wx.ALL, border=10)

    button_sizer = wx.StdDialogButtonSizer()
    self.btn_OK = wx.Button(self, wx.ID_OK)
    self.btn_OK.SetDefault()
    self.btn_cancel = wx.Button(self, wx.ID_CANCEL)
    button_sizer.AddButton(self.btn_OK)
    button_sizer.AddButton(self.btn_cancel)
    button_sizer.Realize()
    self.main_sizer.Add(button_sizer, flag=wx.EXPAND | wx.ALL, border=10)

    # Double-clicking a row accepts the selection.
    self.Bind(wx.EVT_LIST_ITEM_ACTIVATED, self.onItemActivated, self.projlist)

    self.SetTitle('Load Project')
    self.envelope.Fit(self)

  def GetListCtrl(self):
    # Required by ColumnSorterMixin.
    return self.projlist

  def onItemActivated(self, e):
    if self.projlist.GetFirstSelected() != -1:
      self.EndModal(wx.ID_OK)

  def GetSelectedProject(self):
    ''' Return the name of the selected project, or None if none is selected. '''
    row = self.projlist.GetFirstSelected()
    if row == -1:
      return None
    return self.projlist.GetItemText(row, 0)


class SettingsDialog(BaseDialog):
  ''' Initial settings for cctbx.xfel; accepts DB credentials (may be
  separate dialog), populates experiment name / tag, separate dialog for
  multiprocessing and other settings; starts sentinels on OK '''

  def __init__(self, parent, params,
               label_style='bold',
               content_style='normal',
               lock_db=False,
               *args, **kwargs):

    BaseDialog.__init__(self, parent,
                        label_style=label_style,
                        content_style=content_style,
                        size=(600, -1),
                        *args, **kwargs)

    self.params = params
    self.drop_tables = False
    # When True (i.e. the GUI is already running and connected), the database
    # connection and experiment tag must not change, as that would require a
    # full GUI refresh. This disables the relevant controls and project
    # loading, since a project is a whole configuration.
    self.lock_db = lock_db

    self.main_sizer = wx.BoxSizer(wx.VERTICAL)

    # Which project these settings belong to, since the default is chosen
    # silently by modification time
    project_sizer = wx.BoxSizer(wx.HORIZONTAL)
    project_label = wx.StaticText(self, label='Project', size=(150, -1))
    project_label.SetFont(project_label.GetFont().Bold())
    self.project_name = wx.StaticText(self, label='')
    project_sizer.Add(project_label, flag=wx.ALIGN_CENTER_VERTICAL)
    project_sizer.Add(self.project_name, flag=wx.ALIGN_CENTER_VERTICAL)
    self.main_sizer.Add(project_sizer, flag=wx.EXPAND | wx.ALL, border=10)
    self.show_project()

    # Experiment tag and DB Credentials button
    exp_tag = self.params.experiment_tag if self.params.experiment_tag is not None else ""
    self.db_cred = gctr.TextButtonCtrl(self,
                                       name='db_cred',
                                       label='Experiment Tag',
                                       label_style='bold',
                                       label_size=(150, -1),
                                       big_button=True,
                                       big_button_label='DB Credentials...',
                                       big_button_size=(130, -1),
                                       value=exp_tag)
    self.main_sizer.Add(self.db_cred, flag=wx.EXPAND | wx.ALL, border=10)
    if self.lock_db:
      # Cannot change DB credentials or experiment tag while connected.
      self.db_cred.btn_big.Disable()
      self.db_cred.ctr.Disable()

    # Facility control
    self.facility_sizer = wx.BoxSizer(wx.HORIZONTAL)

    choices = ['LCLS', 'Standalone']
    lower_choices = [f.lower() for f in choices]
    self.facility = gctr.ChoiceCtrl(self,
                                    name = 'facility',
                                    label='Facility',
                                    label_size=(150, -1),
                                    ctrl_size=(180, -1),
                                    label_style='bold',
                                    choices=choices)
    self.facility_sizer.Add(self.facility, flag=wx.EXPAND | wx.ALL, border=10)
    try:
      self.facility.ctr.SetSelection(lower_choices.index(params.facility.name))
    except ValueError:
      pass

    self.btn_facility_options = gctr.Button(self, name = 'btn_facility_options', label='Options...')
    self.facility_sizer.Add(self.btn_facility_options, flag=wx.EXPAND | wx.ALL, border=10)

    self.main_sizer.Add(self.facility_sizer, flag=wx.EXPAND | wx.ALL)

    # Experiment name control
    experiment = None
    if self.params.facility.name == 'lcls': experiment = self.params.facility.lcls.experiment
    if experiment is None: experiment = ''
    self.experiment = gctr.TextButtonCtrl(self,
                                          name='experiment',
                                          label='Experiment',
                                          label_style='bold',
                                          label_size=(150, -1),
                                          big_button_size=(130, -1),
                                          value=experiment)
    self.main_sizer.Add(self.experiment,
                        flag=wx.EXPAND | wx.ALL,
                        border=10)

    # Output folder text control w/ Browse / magnifying glass button
    if self.params.output_folder == '':
      current_folder = os.path.abspath(os.curdir)
    else:
      current_folder = self.params.output_folder
    self.output = gctr.TextButtonCtrl(self,
                                      name='output',
                                      label='Output',
                                      label_style='bold',
                                      label_size=(150, -1),
                                      big_button=True,
                                      big_button_label='Browse...',
                                      big_button_size=(120, -1),
                                      value=current_folder)
    self.main_sizer.Add(self.output,
                        flag=wx.EXPAND | wx.ALL,
                        border=10)

    self.btn_load_project = gctr.Button(self, name='load_project', label='Load Project...')
    if self.lock_db:
      # Switching projects means reconnecting: quit and relaunch instead.
      self.btn_load_project.Disable()
    self.btn_save_project = gctr.Button(self, name='save_project', label='Save Project As...')
    self.btn_op = gctr.Button(self, name='advanced', label='Advanced Settings...')
    self.btn_help = gctr.Button(self, name='settings_help', label='Help', id=wx.ID_HELP)
    self.btn_OK = wx.Button(self, label="OK", id=wx.ID_OK)
    self.btn_OK.SetDefault()
    self.btn_cancel = wx.Button(self, label="Cancel", id=wx.ID_CANCEL)

    button_sizer = wx.FlexGridSizer(1, 7, 0, 10)
    button_sizer.AddMany([(self.btn_load_project),
                          (self.btn_save_project),
                          (self.btn_op),
                          (0,0),
                          (self.btn_help),
                          (self.btn_OK),
                          (self.btn_cancel)])

    button_sizer.AddGrowableCol(3)
    self.main_sizer.Add(button_sizer,
                        flag=wx.EXPAND | wx.ALL,
                        border=10)
    self.SetSizerAndFit(self.main_sizer)

    self.Bind(wx.EVT_BUTTON, self.onAdvanced, id=self.btn_op.GetId())
    self.Bind(wx.EVT_BUTTON, self.onOK, id=self.btn_OK.GetId())
    self.Bind(wx.EVT_BUTTON, self.onBrowse, id=self.output.btn_big.GetId())
    self.Bind(wx.EVT_CHOICE, self.onFacilityChoice)
    self.Bind(wx.EVT_BUTTON, self.onFacilityOptions, id=self.btn_facility_options.GetId())
    self.Bind(wx.EVT_BUTTON, self.onDBCredentialsButton, id=self.db_cred.btn_big.GetId())
    self.Bind(wx.EVT_BUTTON, self.onLoadProject, id=self.btn_load_project.GetId())
    self.Bind(wx.EVT_BUTTON, self.onSaveProjectAs, id=self.btn_save_project.GetId())
    self.Bind(wx.EVT_BUTTON, self.onHelp, id=self.btn_help.GetId())

    self.setup_facility_options()

  def onHelp(self, e):
    ''' Open the online documentation for this dialog. '''
    open_help(self, 'Settings')

  def show_project(self):
    ''' Name the project the settings will be saved to, or the file named by
        CCTBX_XFEL_SETTINGS when that overrides the projects. '''
    from xfel.ui import get_current_project
    settings_file = os.environ.get('CCTBX_XFEL_SETTINGS')
    project = get_current_project()
    if settings_file is not None:
      text = settings_file
    elif project is not None:
      text = project
    else:
      text = 'none (use Save Project As...)'
    self.project_name.SetLabel(text)

  def onBrowse(self, e):
    dlg = wx.DirDialog(self, "Choose the input directory:",
                       style=wx.DD_DEFAULT_STYLE)

    if dlg.ShowModal() == wx.ID_OK:
      self.output.ctr.SetValue(dlg.GetPath())
    dlg.Destroy()

  def onFacilityChoice(self, e):
    self.params.facility.name = self.facility.ctr.GetStringSelection().lower()
    self.setup_facility_options()

  def setup_facility_options(self):
    if self.params.facility.name in ['lcls']:
      self.experiment.Enable()
    else:
      self.experiment.Disable()

  def onFacilityOptions(self, e):
    if self.params.facility.name == 'lcls':
      opts = LCLSFacilityOptions(self, self.params)
      opts.Fit()
      opts.Center()
      opts.ShowModal()
    elif self.params.facility.name == 'standalone':
      opts = StandaloneOptions(self, self.params)
      opts.Fit()
      opts.Center()
      opts.ShowModal()

  def onAdvanced(self, e):
    adv = AdvancedSettingsDialog(self, self.params)
    adv.Fit()
    adv.Center()

    adv.ShowModal()

  def onDBCredentialsButton(self, e):
    self.update_settings()
    creds = DBCredentialsDialog(self, self.params)
    creds.Center()
    if (creds.ShowModal() == wx.ID_OK):
      self.params.db.host     = creds.db_host.ctr.GetValue()
      self.params.db.port     = int(creds.db_port.ctr.GetValue())
      self.params.db.name     = creds.db_name.ctr.GetValue()
      self.params.db.user     = creds.db_user.ctr.GetValue()
      self.params.db.password = creds.db_password.ctr.GetValue()
      if self.params.facility.name == 'lcls':
        self.params.facility.lcls.web.location = creds.web_location.ctr.GetValue()

      self.drop_tables = creds.chk_drop_tables.GetValue()

  def update_settings(self):
    self.params.facility.name = self.facility.ctr.GetStringSelection().lower()
    self.params.experiment_tag = self.db_cred.ctr.GetValue()
    self.params.output_folder = self.output.ctr.GetValue()
    if self.params.facility.name == 'lcls':
      self.params.facility.lcls.experiment = self.experiment.ctr.GetValue()

  def onOK(self, e):
    from xfel.ui import cached_settings_file
    self.update_settings()
    # Settings are persisted to the current project's bundle, or to the file
    # CCTBX_XFEL_SETTINGS names. If there is neither (e.g. a fresh setup),
    # require the user to name a project before closing, otherwise there is
    # nowhere to save.
    if cached_settings_file() is None:
      wx.MessageBox('Please name a project to save these settings.',
                    'Save Project', wx.OK | wx.ICON_INFORMATION)
      if self.save_project_as() is None:
        return  # cancelled; keep the dialog open
    e.Skip()

  def fill_fields_from_params(self):
    ''' Push the current self.params into every widget on the dialog. Used after
        loading a settings bundle so switching projects refreshes the whole UI.
        The mp / db / facility-option sub-dialogs read self.params directly, so
        replacing self.params is enough for those. '''
    lower_choices = ['lcls', 'standalone']
    try:
      self.facility.ctr.SetSelection(lower_choices.index(self.params.facility.name))
    except ValueError:
      pass

    experiment = None
    if self.params.facility.name == 'lcls':
      experiment = self.params.facility.lcls.experiment
    self.experiment.ctr.SetValue(experiment if experiment is not None else '')

    if self.params.output_folder in (None, ''):
      self.output.ctr.SetValue(os.path.abspath(os.curdir))
    else:
      self.output.ctr.SetValue(self.params.output_folder)

    self.db_cred.ctr.SetValue(
      self.params.experiment_tag if self.params.experiment_tag is not None else '')

    self.setup_facility_options()

  def onLoadProject(self, e):
    from xfel.ui import list_settings_projects, load_project_settings, get_current_project, set_current_project
    if not list_settings_projects():
      wx.MessageBox('No saved projects found in the settings directory.',
                    'Load Project', wx.OK | wx.ICON_INFORMATION)
      return

    dlg = ProjectListDialog(self, current=get_current_project())
    dlg.Center()
    accepted = dlg.ShowModal() == wx.ID_OK
    name = dlg.GetSelectedProject() if accepted else None
    dlg.Destroy()
    if name is None:
      return

    try:
      new_params = load_project_settings(name)
    except Exception as exc:
      wx.MessageBox('Unable to load project "%s":\n%s' % (name, str(exc)),
                    'Load Project', wx.OK | wx.ICON_ERROR)
      return
    set_current_project(name)
    # Mutate the existing params object in place rather than rebinding, so the
    # MainWindow and the OnInit save path (which share this object) see the
    # newly loaded configuration.
    self.params.__dict__.update(new_params.__dict__)
    self.fill_fields_from_params()
    self.show_project()

  def onSaveProjectAs(self, e):
    self.save_project_as()

  def save_project_as(self):
    ''' Prompt for a project name and save the current params to its bundle.
        Returns the saved name, or None if the user cancelled or the save
        failed. '''
    from xfel.ui import save_project_settings, get_current_project, set_current_project, \
                        list_settings_projects
    self.update_settings()
    current = get_current_project()
    dlg = wx.TextEntryDialog(self, 'Project name (saved as settings_<name>.phil):',
                             'Save Project As', current or '')
    saved = None
    if dlg.ShowModal() == wx.ID_OK:
      name = dlg.GetValue().strip()
      # Saving under the current name is the normal save; another existing
      # name is someone else's project until the user says so.
      overwrite = name != current and name in list_settings_projects()
      if not overwrite or \
         wx.MessageBox('Project "%s" already exists. Overwrite it?' % name,
                       'Save Project As', wx.YES_NO | wx.NO_DEFAULT | wx.ICON_QUESTION) == wx.YES:
        try:
          save_project_settings(self.params, name)
          set_current_project(name)
          saved = name
          self.show_project()
        except Exception as exc:
          wx.MessageBox('Unable to save project "%s":\n%s' % (name, str(exc)),
                        'Save Project As', wx.OK | wx.ICON_ERROR)
    dlg.Destroy()
    return saved


class DBCredentialsDialog(BaseDialog):
  ''' DB credentials entry '''

  def __init__(self, parent, params,
               label_style='bold',
               content_style='normal',
               *args, **kwargs):

    self.params = params
    BaseDialog.__init__(self, parent,
                        label_style=label_style,
                        content_style=content_style,
                        style=wx.NO_BORDER,
                        *args, **kwargs)

    # Host name
    self.db_host = gctr.TextButtonCtrl(self,
                                       name='db_host',
                                       label='DB Host name',
                                       label_style='bold',
                                       label_size=(150, -1),
                                       big_button_size=(130, -1),
                                       value=params.db.host)
    self.main_sizer.Add(self.db_host, flag=wx.EXPAND | wx.ALL, border=10)

    # Host name
    self.db_port = gctr.TextButtonCtrl(self,
                                       name='db_port',
                                       label='DB Port number',
                                       label_style='bold',
                                       label_size=(150, -1),
                                       big_button_size=(130, -1),
                                       value=str(params.db.port))
    self.main_sizer.Add(self.db_port, flag=wx.EXPAND | wx.ALL, border=10)

    # Database name
    self.db_name = gctr.TextButtonCtrl(self,
                                       name='db_name',
                                       label='DB name',
                                       label_style='bold',
                                       label_size=(150, -1),
                                       big_button_size=(130, -1),
                                       value=params.db.name)
    self.main_sizer.Add(self.db_name, flag=wx.EXPAND | wx.ALL, border=10)

    # User name
    self.db_user = gctr.TextButtonCtrl(self,
                                       name='db_user',
                                       label='DB user name',
                                       label_style='bold',
                                       label_size=(150, -1),
                                       big_button_size=(130, -1),
                                       value=params.db.user)
    self.main_sizer.Add(self.db_user, flag=wx.EXPAND | wx.ALL, border=10)

    # Password
    self.db_password = gctr.TextButtonCtrl(self,
                                           name='db_password',
                                           label='DB Password',
                                           label_style='bold',
                                           label_size=(150, -1),
                                           text_style=wx.TE_PASSWORD,
                                           big_button_size=(130, -1),
                                           value=params.db.password)
    self.main_sizer.Add(self.db_password, flag=wx.EXPAND | wx.ALL, border=10)



    # Drop tables button
    self.chk_drop_tables = wx.CheckBox(self,
                                       label='Delete and regenerate all tables')
    self.main_sizer.Add(self.chk_drop_tables, flag=wx.ALL, border=10)

    if params.facility.name == 'lcls':
      self.main_sizer.Add(wx.StaticLine(self), flag=wx.EXPAND | wx.ALL, border=10)
      # LCLS user name
      self.web_location = gctr.TextButtonCtrl(self,
                                              name='web_location',
                                              label='XTC stream location\n(SLAC or NERSC)',
                                              label_style='bold',
                                              label_size=(150, -1),
                                              big_button_size=(130, -1),
                                              value=params.facility.lcls.web.location)
      self.main_sizer.Add(self.web_location, flag=wx.EXPAND | wx.ALL, border=10)

    # Dialog control

    self.btn_db_start = gctr.Button(self, name='start_db', label='Start DB Server')
    self.db_btn_OK = wx.Button(self, name='db_OK', label="OK", id=wx.ID_OK)
    self.db_btn_OK.SetDefault()
    self.db_btn_cancel = wx.Button(self, label="Cancel", id=wx.ID_CANCEL)
    self.button_sizer = wx.BoxSizer(wx.HORIZONTAL)
    self.button_sizer.Add(self.btn_db_start)
    self.button_sizer.Add(-1,-1, proportion=1)
    self.button_sizer.Add(self.db_btn_OK)
    self.button_sizer.Add(self.db_btn_cancel)
    self.main_sizer.Add(self.button_sizer,flag=wx.EXPAND | wx.ALL, border=10)


    self.Bind(wx.EVT_CHECKBOX, self.onDropTables, self.chk_drop_tables)
    self.Bind(wx.EVT_BUTTON, self.onStartDB, self.btn_db_start)

    self.Fit()
    self.SetTitle('Database Credentials')

  def onDropTables(self, e):
    if self.chk_drop_tables.GetValue():
      msg = wx.MessageDialog(self,
                             message='Are you sure?',
                             caption='Warning',
                             style=wx.YES_NO |  wx.ICON_EXCLAMATION)

      if (msg.ShowModal() == wx.ID_NO):
        self.chk_drop_tables.SetValue(False)
    e.Skip()

  def _wait_for_server(self, submission_id, timeout=120):
    ''' Poll a freshly launched local server until the configured account can
        log in to the configured database, or until the server dies. Returns None
        on success, or a message describing the failure. Note it is not enough to
        wait for the port to open: when the server initializes a new database it
        goes on to create the database and the account afterwards, so a client
        that connects as soon as the port answers is rejected. '''
    from xfel.ui.db import get_db_connection
    interrogator = QueueInterrogator(self.params.mp.method)
    deadline = time.time() + timeout
    last_error = None
    busy = wx.BusyInfo('Waiting for the database server to start...')
    try:
      while time.time() < deadline:
        try:
          # block=False so this loop, not the connector, controls the retries
          get_db_connection(self.params, block=False).close()
          return None
        except Exception as exc:
          last_error = exc
        if interrogator.query(str(submission_id)) == 'DONE':
          return 'The server process exited before it started accepting connections.'
        time.sleep(1)
        wx.GetApp().Yield()
    finally:
      del busy
    return 'Timed out after %d seconds waiting for the server to accept connections. ' \
           'Last error was: %s' % (timeout, str(last_error))

  def _server_error_log(self):
    ''' Tail of the launched server's stderr, for reporting startup failures. '''
    try:
      with open(os.path.join(self.params.output_folder, 'submit.err')) as f:
        lines = f.read().strip().split('\n')
    except IOError:
      return ''
    return '\n'.join(lines[-20:])

  def onStartDB(self, e):
    self.start_db_dialog = StartDBDialog(self, self.params)
    if (self.start_db_dialog.ShowModal() != wx.ID_OK):
      return

    # The server is launched from self.params, but the credentials it should
    # create the database with are whatever is currently typed into this dialog,
    # which is only copied back to self.params when this dialog is accepted. Pull
    # them across now so that starting the server and pressing OK afterwards
    # agree on which database is being talked to.
    self.params.db.name = self.db_name.ctr.GetValue()
    self.params.db.user = self.db_user.ctr.GetValue()
    self.params.db.password = self.db_password.ctr.GetValue()
    try:
      self.params.db.port = int(self.db_port.ctr.GetValue())
    except ValueError:
      wx.MessageBox('DB port number must be an integer.', 'Start Database',
                    wx.OK | wx.ICON_ERROR)
      return
    if self.params.mp.method == 'local':
      # A locally launched server is reached over the loopback interface. The
      # client library treats 'localhost' as a request for a unix socket, whose
      # path it would not know, so be explicit about the address.
      self.params.db.host = '127.0.0.1'
    else:
      self.params.db.host = self.db_host.ctr.GetValue()
    self.db_host.ctr.SetValue(self.params.db.host)

    self.params.db.server.root_password = self.start_db_dialog.get_db_root_psswd.ctr.GetValue()
    self.params.db.server.basedir = self.start_db_dialog.get_db_basedir.ctr.GetValue()

    missing = [label for label, value in
               [('DB name', self.params.db.name),
                ('DB user name', self.params.db.user),
                ('DB password', self.params.db.password),
                ('DB base directory', self.params.db.server.basedir)]
               if not value]
    # The root password is only consulted when the database is initialized, so
    # only insist on it if this is a new base directory.
    if not os.path.exists(self.params.db.server.basedir) and \
       not self.params.db.server.root_password:
      missing.append('DB root password')
    if missing:
      wx.MessageBox('Cannot start the server, the following are not set:\n  %s'
                    % '\n  '.join(missing), 'Start Database', wx.OK | wx.ICON_ERROR)
      return

    if not self.params.output_folder:
      wx.MessageBox('Cannot start the server, no output folder is set.',
                    'Start Database', wx.OK | wx.ICON_ERROR)
      return
    if not os.path.exists(self.params.output_folder):
      os.makedirs(self.params.output_folder)

    submit_path = os.path.join(self.params.output_folder, "launch_server_submit.sh")
    encapsulated_path = os.path.join(self.params.output_folder, "launch_server_submit_submit.sh")

    def _submit_start_server_job(params):
      from xfel.command_line.submit_job import do_submit
      import copy
      new_params = copy.deepcopy(params)
      new_params.mp.use_mpi = False
      # The server is a single process: the multiprocessing settings configured
      # for processing jobs are not meaningful for it.
      new_params.mp.nproc = 1
      # db.password has to be included: when the server initializes a new
      # database it creates this account, and without it the account would be
      # created with an empty password and the GUI could not then log in.
      new_params.mp.extra_args = ["db.port=%d db.server.basedir=%s db.user=%s db.password=%s db.name=%s db.server.root_password=%s" %(params.db.port, params.db.server.basedir, params.db.user, params.db.password, params.db.name, params.db.server.root_password)]
      return do_submit('cctbx.xfel.ui_server',
                       submit_path,
                       new_params.output_folder,
                       new_params.mp,
                       log_name="my_SQL.log",
                       err_name="my_SQL.err",
                       job_name='cctbx_start_mysql'
                      )

    def _cleanup_submit_scripts():
      ''' The submission scripts carry the root password on the command line, so
          they are removed once they have served their purpose. '''
      for path in (submit_path, encapsulated_path):
        try:
          os.remove(path)
        except OSError:
          pass

    try:
      submission_id = _submit_start_server_job(self.params)
    except Exception as exc:
      _cleanup_submit_scripts()
      wx.MessageBox('Could not start the MySQL server:\n%s\n\n%s'
                    % (str(exc), self._server_error_log()),
                    'Start Database', wx.OK | wx.ICON_ERROR)
      return

    if not submission_id:
      _cleanup_submit_scripts()
      wx.MessageBox('Could not submit the job to start the MySQL server.',
                    'Start Database', wx.OK | wx.ICON_ERROR)
      return

    # In local mode the spawned shell reads the submission script as it runs, so
    # it cannot be deleted yet. Take away everyone else's access to the password
    # it contains immediately, and delete it once the server is up.
    try:
      os.chmod(submit_path, 0o700)
    except OSError:
      pass
    try:
      os.remove(encapsulated_path)
    except OSError:
      pass

    if self.params.mp.method == 'local':
      error = self._wait_for_server(submission_id)
    else:
      error = None
      if (self.params.mp.method == 'slurm') or (self.params.mp.method == 'shifter'):
        attempts = 10
        q = QueueInterrogator(self.params.mp.method)
        for i in range(attempts):
          status = q.query(submission_id)
          if status == 'RUN':
            hostname = q.get_mysql_server_hostname(submission_id)
            if hostname:
              self.params.db.host = hostname
              self.db_host.ctr.SetValue(hostname)
            else:
              print("Unable to find hostname running MySQL server from SLURM. Submission ID: ", submission_id)
            break
          else:
            print("Waiting for job to start. Submission ID: %s, status: %s"%(submission_id, status))
            time.sleep(1)
      else:
        print("Unable to find hostname running MySQL server on ", self.params.mp.method)
        print("Submission ID: ", submission_id)

    self.params.db.server.root_password = ''
    _cleanup_submit_scripts()

    if error:
      wx.MessageBox('The MySQL server did not start.\n%s\n\n%s'
                    % (error, self._server_error_log()),
                    'Start Database', wx.OK | wx.ICON_ERROR)
      return

    wx.MessageBox("DB will be located in\n" + str(self.params.db.server.basedir),
                  "DB Info", wx.OK | wx.ICON_INFORMATION)
    print("Started DB")
    self.Close()

class StartDBDialog(BaseDialog):
  ''' Dialog to start DB '''

  def __init__(self, parent, params,
               label_style='bold',
               content_style='normal',
               *args, **kwargs):

    self.params = params
    self.start_db_sizer = wx.BoxSizer(wx.HORIZONTAL)
    self.start_db_sizer2 = wx.BoxSizer(wx.HORIZONTAL)
    self.start_db_sizer3 = wx.BoxSizer(wx.HORIZONTAL)
    # Each of these rows goes into main_sizer at the bottom of this function, and
    # nowhere else. A sizer added to a parent sizer is owned by that parent and
    # deleted with it, so adding one to two parents double frees it when the
    # dialog is torn down, which aborts the process in wxSizerItem::Free.
    BaseDialog.__init__(self, parent,
                        label_style=label_style,
                        content_style=content_style,
                        style=wx.DEFAULT_FRAME_STYLE,
                        *args, **kwargs)
    warn_icon = wx.ArtProvider.GetBitmap(wx.ART_WARNING, wx.ART_OTHER, (50, 50))
    self.staticbmp = wx.StaticBitmap(self, -1, warn_icon, pos=(1, 1))
    self.start_db_sizer.Add(self.staticbmp, flag=wx.ALL)
    font = wx.Font(10, wx.FONTFAMILY_DEFAULT, wx.NORMAL, wx.FONTWEIGHT_NORMAL, False)
    warning_label1 = wx.StaticText(self, wx.ID_STATIC, 'This will start the server! Make sure the server is not already running!')
    warning_label1.SetFont(font)
    self.start_db_sizer.Add(warning_label1, 0, wx.ALL | wx.RIGHT)
    self.get_db_basedir = gctr.TextButtonCtrl(self,
                                              name='basedir',
                                              label='DB Base Directory',
                                              label_style='bold',
                                              label_size=(150, -1),
                                              big_button_size=(130, -1),
                                              value=os.path.join(self.params.output_folder, 'MySql')
                                              )
    self.start_db_sizer2.Add(self.get_db_basedir)
    self.get_db_root_psswd = gctr.TextButtonCtrl(self,
                                                 name='db_root_password',
                                                 label='DB Root Password',
                                                 label_style='bold',
                                                 label_size=(150, -1),
                                                 text_style=wx.TE_PASSWORD,
                                                )

    self.start_db_sizer3.Add(self.get_db_root_psswd)
    self.start_db_sizer3.Add(-1, -1, proportion=1)
    self.start_db_cancel_btn = wx.Button(self, label="Cancel", id=wx.ID_CANCEL)
    self.start_db_OK_btn = wx.Button(self, label="OK", id=wx.ID_OK)
    self.start_db_sizer3.Add(self.start_db_cancel_btn)
    self.start_db_sizer3.Add(self.start_db_OK_btn)
    self.main_sizer.Add(self.start_db_sizer, flag=wx.EXPAND | wx.ALL, border=10)
    self.main_sizer.Add(self.start_db_sizer2, flag=wx.EXPAND | wx.ALL, border=10)
    self.main_sizer.Add(self.start_db_sizer3, flag=wx.EXPAND | wx.ALL, border=10)

    self.Fit()
    self.Center()
    self.SetTitle('Start Database')

class LCLSFacilityOptions(BaseDialog):
  ''' Options settings specific to LCLS'''
  def __init__(self, parent, params,
               label_style='bold',
               content_style='normal',
               *args, **kwargs):

    self.params = params
    BaseDialog.__init__(self, parent, label_style=label_style,
                        content_style=content_style, *args, **kwargs)

    self.main_sizer = wx.BoxSizer(wx.VERTICAL)

    self.chk_use_ffb = wx.CheckBox(self,
                                   label='Use ffb (fast feedback) file system. Active experiment only, on hiprio or prio queues')
    self.chk_use_ffb.SetValue(params.facility.lcls.use_ffb)

    self.chk_dump_shots = wx.CheckBox(self,
                                      label='Dump all images to disk. Useful for tuning spotfinding and indexing parameters')
    self.chk_dump_shots.SetValue(params.facility.lcls.dump_shots)

    self.chk_enforce80 = wx.CheckBox(self,
                                     label='Require stream 80 (FEE spectrometer) before processing')
    self.chk_enforce80.SetValue(params.facility.lcls.web.enforce80)


    self.chk_enforce81 = wx.CheckBox(self,
                                     label='Require stream 81 (FEE spectrometer) before processing')
    self.chk_enforce81.SetValue(params.facility.lcls.web.enforce81)

    self.main_sizer.Add(self.chk_use_ffb, flag=wx.ALL, border=10)
    self.main_sizer.Add(self.chk_dump_shots, flag=wx.ALL, border=10)
    self.main_sizer.Add(self.chk_enforce80, flag=wx.ALL, border=10)
    self.main_sizer.Add(self.chk_enforce81, flag=wx.ALL, border=10)
    self.SetSizer(self.main_sizer)

    # Dialog control
    dialog_box = self.CreateSeparatedButtonSizer(wx.OK | wx.CANCEL)
    self.main_sizer.Add(dialog_box,
                        flag=wx.EXPAND | wx.ALL,
                        border=10)

    self.SetTitle('LCLS Settings')

    self.Bind(wx.EVT_BUTTON, self.onOK, id=wx.ID_OK)

  def onOK(self, e):
    self.params.facility.lcls.use_ffb = bool(self.chk_use_ffb.GetValue())
    self.params.facility.lcls.dump_shots = bool(self.chk_dump_shots.GetValue())
    self.params.facility.lcls.web.enforce80 = bool(self.chk_enforce80.GetValue())
    self.params.facility.lcls.web.enforce81 = bool(self.chk_enforce81.GetValue())
    e.Skip()

class StandaloneOptions(BaseDialog):
  ''' Options settings specific to standalone GUI '''
  def __init__(self, parent, params,
               label_style='bold',
               content_style='normal',
               *args, **kwargs):

    self.params = params
    BaseDialog.__init__(self, parent, label_style=label_style,
                        content_style=content_style, *args, **kwargs)

    self.main_sizer = wx.BoxSizer(wx.VERTICAL)

    # Output folder text control w/ Browse / magnifying glass button
    if self.params.facility.standalone.data_dir is None:
      current_folder = os.path.abspath(os.curdir)
    else:
      current_folder = self.params.facility.standalone.data_dir
    self.data_dir = gctr.TextButtonCtrl(self,
                                        name='data_dir',
                                        label='Folder to monitor',
                                        label_style='bold',
                                        label_size=(300, -1),
                                        big_button=True,
                                        big_button_label='Browse...',
                                        big_button_size=(120, -1),
                                        value=current_folder)
    self.main_sizer.Add(self.data_dir,
                        flag=wx.EXPAND | wx.ALL,
                        border=10)

    self.SetSizer(self.main_sizer)

    # Raw image options
    self.monitor_for = gctr.RadioCtrl(self,
                                      name='monitor_for',
                                      label='Monitor for',
                                      label_style='bold',
                                      label_size=(-1, -1),
                                      direction='horizontal',
                                      items={'files':'files',
                                            'folders':'folders'})
    getattr(self.monitor_for, self.params.facility.standalone.monitor_for).SetValue(1)

    self.main_sizer.Add(self.monitor_for, flag=wx.EXPAND | wx.ALL, border=10)

    self.folders_options = gctr.RadioCtrl(self,
                                          name='folders_options',
                                          label='Run complete criteria',
                                          label_style='bold',
                                          label_size=(-1, -1),
                                          direction='horizontal',
                                          items={'status_file':'Status file',
                                            'n_files':'Number of files'})
    getattr(self.folders_options, self.params.facility.standalone.folders.method).SetValue(1)

    self.main_sizer.Add(self.folders_options, flag=wx.EXPAND | wx.ALL, border=10)

    self.n_files_needed = gctr.TextButtonCtrl(self,
                                              name='n_files_needed',
                                              label='Number of files per run\n(status files, with that criterion)',
                                              label_style='normal',
                                              label_size=(-1, -1),
                                              value=str(self.params.facility.standalone.folders.n_files_needed))
    self.main_sizer.Add(self.n_files_needed, flag=wx.EXPAND | wx.ALL, border=10)

    self.last_modified = gctr.TextButtonCtrl(self,
                                             name='last_modified',
                                             label='Minimum time since last modified\n(in seconds)',
                                             label_style='normal',
                                             label_size=(-1, -1),
                                             value=str(self.params.facility.standalone.files.last_modified))
    self.main_sizer.Add(self.last_modified, flag=wx.EXPAND | wx.ALL, border=10)

    self.minimum_file_size = gctr.TextButtonCtrl(self,
                                                 name='minimum_file_size',
                                                 label='Minimum file size\n(in bytes)',
                                                 label_style='normal',
                                                 label_size=(-1, -1),
                                                 value=str(self.params.facility.standalone.files.minimum_file_size))
    self.main_sizer.Add(self.minimum_file_size, flag=wx.EXPAND | wx.ALL, border=10)

    # File matching template control
    if self.params.facility.standalone.template is None:
      self.params.facility.standalone.template = ''
    self.template = gctr.TextButtonCtrl(self,
                                        name='template',
                                        label='File matching template\n(example *.h5, or 118####-*/run*.h5\nwith # per run number digit)',
                                        label_style='bold',
                                        label_size=(300, -1),
                                        value=self.params.facility.standalone.template)
    self.main_sizer.Add(self.template,
                        flag=wx.EXPAND | wx.ALL,
                        border=10)

    # Composite check
    self.chk_composite = wx.CheckBox(self,
                                   label='Files are composite (like HDF5, files are submitted as individual runs.\nOtherwise, groups of files are submitted as single runs)')
    self.chk_composite.SetValue(params.facility.standalone.composite_files)
    self.main_sizer.Add(self.chk_composite,
                        flag=wx.EXPAND | wx.ALL,
                        border=10)

    self.SetTitle('Standalone settings')

    # Dialog control
    dialog_box = self.CreateSeparatedButtonSizer(wx.OK | wx.CANCEL)
    self.main_sizer.Add(dialog_box,
                        flag=wx.EXPAND | wx.ALL,
                        border=10)

    self.Bind(wx.EVT_BUTTON, self.onOK, id=wx.ID_OK)
    self.Bind(wx.EVT_BUTTON, self.onBrowse, id=self.data_dir.btn_big.GetId())
    self.Bind(wx.EVT_RADIOBUTTON, self.onOptionsChanged, self.monitor_for.files)
    self.Bind(wx.EVT_RADIOBUTTON, self.onOptionsChanged, self.monitor_for.folders)
    self.Bind(wx.EVT_RADIOBUTTON, self.onOptionsChanged, self.folders_options.status_file)
    self.Bind(wx.EVT_RADIOBUTTON, self.onOptionsChanged, self.folders_options.n_files)
    self.Bind(wx.EVT_CHECKBOX, self.onOptionsChanged, self.chk_composite)
    self.update_options()

  def onOK(self, e):
    self.params.facility.standalone.data_dir = self.data_dir.ctr.GetValue()
    if self.monitor_for.files.GetValue():
      self.params.facility.standalone.monitor_for = 'files'
      self.params.facility.standalone.files.last_modified = float(self.last_modified.ctr.GetValue())
      self.params.facility.standalone.files.minimum_file_size = int(self.minimum_file_size.ctr.GetValue())
    else:
      self.params.facility.standalone.monitor_for = 'folders'
    if self.folders_options.status_file.GetValue():
      self.params.facility.standalone.folders.method = 'status_file'
    elif self.folders_options.n_files.GetValue():
      self.params.facility.standalone.folders.method = 'n_files'
    self.params.facility.standalone.folders.n_files_needed = int(self.n_files_needed.ctr.GetValue())
    self.params.facility.standalone.template = self.template.ctr.GetValue()
    self.params.facility.standalone.composite_files = self.chk_composite.GetValue()
    e.Skip()

  def onBrowse(self, e):
    dlg = wx.DirDialog(self, "Choose the input directory:",
                       style=wx.DD_DEFAULT_STYLE)

    if dlg.ShowModal() == wx.ID_OK:
      self.data_dir.ctr.SetValue(dlg.GetPath())
    dlg.Destroy()

  def onOptionsChanged(self, e):
    self.update_options()

  def update_options(self):
    if self.monitor_for.files.GetValue():
      self.folders_options.Disable()
      self.n_files_needed.Disable()
      self.last_modified.Enable()
      self.minimum_file_size.Enable()
    else:
      self.folders_options.Enable()
      # Files to count, or status files reporting Finished
      self.n_files_needed.Enable()
      self.last_modified.Disable()
      self.minimum_file_size.Disable()

class AdvancedSettingsDialog(BaseDialog):
  ''' Advanced settings for the cctbx.xfel front end '''
  def __init__(self, parent, params,
               label_style='bold',
               content_style='normal',
               *args, **kwargs):

    self.params = params
    BaseDialog.__init__(self, parent, label_style=label_style,
                        content_style=content_style, *args, **kwargs)

    # Multiprocessing settings
    mp_box = wx.StaticBox(self, label='Multiprocessing Options')
    self.mp_sizer = wx.StaticBoxSizer(mp_box, wx.VERTICAL)

    choices = ['local', 'lsf', 'slurm', 'shifter', 'sge', 'pbs', 'htcondor', 'custom']
    self.mp_option = gctr.ChoiceCtrl(self,
                                     name='mp_option',
                                     label='Multiprocessing:',
                                     label_size=(200, -1),
                                     label_style='bold',
                                     choices=choices)
    self.mp_sizer.Add(self.mp_option, flag=wx.EXPAND | wx.ALL, border=10)
    try:
      self.mp_option.ctr.SetSelection(choices.index(params.mp.method))
    except ValueError:
      pass
    self.Bind(wx.EVT_CHOICE, self.onMultiprocessingChoice, self.mp_option.ctr)

    # Queue
    queues = ['psanaq', 'psanaq', 'psdebugq','psanaidleq', 'psnehhiprioq',
              'psnehprioq', 'psnehq', 'psfehhiprioq', 'psfehprioq', 'psfehq']
    self.queue_choice = gctr.ChoiceCtrl(self,
                                        name='queue',
                                        label='Queue:',
                                        label_size=(200, -1),
                                        label_style='bold',
                                        choices=queues)
    self.Bind(wx.EVT_CHOICE, self.onQueueChoice, self.queue_choice.ctr)
    self.mp_sizer.Add(self.queue_choice, flag=wx.EXPAND | wx.ALL, border=10)
    try:
      self.queue_choice.ctr.SetSelection(queues.index(params.mp.queue))
    except ValueError:
      pass


    self.queue_text = gctr.TextButtonCtrl(self,
                                          name='queue',
                                          label='Queue:',
                                          label_style='bold',
                                          label_size=(200, -1),
                                          value=self.params.mp.queue \
                                                if params.mp.queue is not None else '')
    self.mp_sizer.Add(self.queue_text, flag=wx.EXPAND | wx.ALL, border=10)

    self.nproc = gctr.SpinCtrl(self,
                               name='nproc',
                               label='Total number of processors:',
                               label_size=(240, -1),
                               label_style='normal',
                               ctrl_size=(150, -1),
                               ctrl_value='%d'%params.mp.nproc,
                               ctrl_min=1,
                               ctrl_max=1000)
    self.mp_sizer.Add(self.nproc, flag=wx.EXPAND | wx.ALL, border=10)

    self.nnodes = gctr.SpinCtrl(self,
                                name='nnodes',
                                label='Total number of nodes:',
                                label_size=(150, -1),
                                label_style='normal',
                                ctrl_size=(100, -1),
                                ctrl_value='%d'%params.mp.nnodes,
                                ctrl_min=1,
                                ctrl_max=1000)
    self.mp_sizer.Add(self.nnodes, flag=wx.EXPAND | wx.ALL, border=10)

    self.nppn_box = gctr.CtrlBase(self)
    nppn_txt = wx.StaticText(self.nppn_box, label="Number of processors per node:")
    self.chk_auto_nproc_per_node = wx.CheckBox(self.nppn_box, label='Auto')
    self.chk_auto_nproc_per_node.SetValue(params.mp.nproc_per_node is None)
    self.nproc_per_node = gctr.SpinCtrl(self.nppn_box,
                                        name='nproc_per_node',
                                        ctrl_value='%d'%params.mp.nproc_per_node if params.mp.nproc_per_node else 1,
                                        ctrl_min = 1, ctrl_max = 1000, label_size=(-1,-1), ctrl_size=(150,-1))
    if not params.mp.nproc_per_node: self.nproc_per_node.Disable()

    nppn_sizer = wx.FlexGridSizer(1, 3, 0, 10)
    nppn_sizer.Add(nppn_txt, flag=wx.ALL, border=10)
    nppn_sizer.Add(self.chk_auto_nproc_per_node, flag=wx.ALL, border=10)
    nppn_sizer.Add(self.nproc_per_node, flag=wx.EXPAND | wx.ALL, border=10)
    self.nppn_box.SetSizer(nppn_sizer)
    self.mp_sizer.Add(self.nppn_box, flag=wx.EXPAND | wx.RIGHT | wx.TOP | wx.BOTTOM, border=10)

    self.wall_time = gctr.SpinCtrl(self,
                                   name='wall_time',
                                   label='Max Walltime (mins):',
                                   label_size=(240, -1),
                                   label_style='normal',
                                   ctrl_size=(150, -1),
                                   ctrl_value='%d'%params.mp.wall_time if params.mp.wall_time is not None else 1,
                                   ctrl_min=1,
                                   ctrl_max=2880)
    self.mp_sizer.Add(self.wall_time, flag=wx.EXPAND | wx.ALL, border=10)

    self.mpi_command = gctr.TextButtonCtrl(self,
                                           name='mpi_command',
                                           label='MPI command:',
                                           label_style='bold',
                                           label_size=(200, -1),
                                           value=self.params.mp.mpi_command)
    self.mp_sizer.Add(self.mpi_command, flag=wx.EXPAND | wx.ALL, border=10)

    self.env_script = gctr.TextButtonCtrl(self,
                                          name='env_script',
                                          label='Environment setup script:',
                                          label_style='bold',
                                          label_size=(200, -1),
                                          value=params.mp.env_script[0] \
                                                if len(params.mp.env_script) > 0 and \
                                                params.mp.env_script[0] is not None else '')
    self.mp_sizer.Add(self.env_script, flag=wx.EXPAND | wx.ALL, border=10)

    self.phenix_script = gctr.TextButtonCtrl(self,
                                             name='phenix_script',
                                             label='Phenix setup script:',
                                             label_style='bold',
                                             label_size=(200, -1),
                                             value=params.mp.phenix_script[0] \
                                                   if len(params.mp.phenix_script) > 0 and \
                                                   params.mp.phenix_script[0] is not None else '')
    self.mp_sizer.Add(self.phenix_script, flag=wx.EXPAND | wx.ALL, border=10)

    self.htcondor_executable_path = gctr.TextButtonCtrl(self,
                                                        name='htcondor_executable_path',
                                                        label='MPI executable path (mp2script or openmpiscript):',
                                                        label_style='bold',
                                                        label_size=(200, -1),
                                                        value=params.mp.htcondor.executable_path \
                                                        if params.mp.htcondor.executable_path is not None else '')
    self.mp_sizer.Add(self.htcondor_executable_path, flag=wx.EXPAND | wx.ALL, border=10)

    self.htcondor_filesystemdomain = gctr.TextButtonCtrl(self,
                                                        name='htcondor_filesystemdomain',
                                                        label='Shared filesystem domain:',
                                                        label_style='bold',
                                                        label_size=(200, -1),
                                                        value=params.mp.htcondor.filesystemdomain \
                                                        if params.mp.htcondor.filesystemdomain is not None else '')
    self.mp_sizer.Add(self.htcondor_filesystemdomain, flag=wx.EXPAND | wx.ALL, border=10)

    self.main_sizer.Add(self.mp_sizer, flag=wx.EXPAND | wx.ALL, border=10)

    # Different nnodes per job type. Implemented for shifter and slurm

    self.jobtype_nnodes_box = wx.StaticBox(self, label='Nodes per job')
    self.jobtype_nnodes_sizer = wx.StaticBoxSizer(self.jobtype_nnodes_box, wx.HORIZONTAL)

    self.nnodes_index = gctr.SpinCtrl(self,
                                      name='nnodes_index',
                                      label='Indexing:',
                                      label_size=(60, -1),
                                      label_style='normal',
                                      ctrl_size=(150, -1),
                                      ctrl_value='%d'%(params.mp.nnodes_index or 1),
                                      ctrl_min=1,
                                      ctrl_max=1000)
    self.jobtype_nnodes_sizer.Add(self.nnodes_index, flag=wx.EXPAND | wx.ALL, border=10)

    self.nnodes_tder = gctr.SpinCtrl(self,
                                      name='nnodes_tder',
                                      label='TDER:',
                                      label_size=(60, -1),
                                      label_style='normal',
                                      ctrl_size=(150, -1),
                                      ctrl_value='%d'%(params.mp.nnodes_tder or 1),
                                      ctrl_min=1,
                                      ctrl_max=1000)
    setup_tooltip(self.nnodes_tder)
    self.jobtype_nnodes_sizer.Add(self.nnodes_tder, flag=wx.EXPAND | wx.ALL, border=10)

    self.nnodes_scale = gctr.SpinCtrl(self,
                                      name='nnodes_scale',
                                      label='Scaling:',
                                      label_size=(60, -1),
                                      label_style='normal',
                                      ctrl_size=(150, -1),
                                      ctrl_value='%d'%(params.mp.nnodes_scale or 1),
                                      ctrl_min=1,
                                      ctrl_max=1000)
    self.jobtype_nnodes_sizer.Add(self.nnodes_scale, flag=wx.EXPAND | wx.ALL, border=10)

    self.nnodes_merge = gctr.SpinCtrl(self,
                                      name='nnodes_merge',
                                      label='Merging:',
                                      label_size=(60, -1),
                                      label_style='normal',
                                      ctrl_size=(150, -1),
                                      ctrl_value='%d'%(params.mp.nnodes_merge or 1),
                                      ctrl_min=1,
                                      ctrl_max=1000)
    self.jobtype_nnodes_sizer.Add(self.nnodes_merge, flag=wx.EXPAND | wx.ALL, border=10)

    self.mp_sizer.Add(self.jobtype_nnodes_sizer, flag=wx.EXPAND | wx.ALL, border=10)

    self.extra_box = gctr.CtrlBase(self)
    extra_txt = wx.StaticText(self.extra_box, label="Extra submission arguments")
    self.extra_options = gctr.RichTextCtrl(self.extra_box,
                                           name='extra_options',
                                           size=(-1, 60),
                                           style=wx.VSCROLL,
                                           value="\n".join(self.params.mp.extra_options)
                                                 if any(self.params.mp.extra_options) else "")
    extra_sizer = wx.FlexGridSizer(1, 2, 0, 10)
    extra_sizer.Add(extra_txt, flag=wx.ALL, border=10)
    extra_sizer.Add(self.extra_options, flag=wx.EXPAND | wx.ALL, border=10)
    extra_sizer.AddGrowableCol(1)
    self.extra_box.SetSizer(extra_sizer)
    self.mp_sizer.Add(self.extra_box, flag=wx.EXPAND | wx.ALL, border=10)

    # Shifter-specific settings

    self.shifter_image = gctr.TextButtonCtrl(self,
                                             name='shifter_image',
                                             label='Shifter image:',
                                             label_style='bold',
                                             label_size=(200, -1),
                                             value=params.mp.shifter.shifter_image \
                                             if params.mp.shifter.shifter_image is not None else '')
    self.mp_sizer.Add(self.shifter_image, flag=wx.EXPAND | wx.ALL, border=10)

    self.shifter_srun_template = gctr.TextButtonCtrl(self,
                                                     name='shifter_srun_template',
                                                     label='Srun Script Template Path:',
                                                     label_style='bold',
                                                     label_size=(200, -1),
                                                     value=params.mp.shifter.srun_script_template \
                                                     if params.mp.shifter.srun_script_template is not None else '')
    self.mp_sizer.Add(self.shifter_srun_template, flag=wx.EXPAND | wx.ALL, border=10)

    self.shifter_sbatch_template = gctr.TextButtonCtrl(self,
                                                       name='shifter_sbatch_template',
                                                       label='Sbatch Script Template Path:',
                                                       label_style='bold',
                                                       label_size=(200, -1),
                                                       value=params.mp.shifter.sbatch_script_template \
                                                       if params.mp.shifter.sbatch_script_template is not None else '')
    self.mp_sizer.Add(self.shifter_sbatch_template, flag=wx.EXPAND | wx.ALL, border=10)

    self.shifter_jobname = gctr.TextButtonCtrl(self,
                                               name='shifter_jobname',
                                               label='Job Name:',
                                               label_style='bold',
                                               label_size=(200, -1),
                                               value=params.mp.shifter.jobname \
                                               if params.mp.shifter.jobname is not None else '')
    self.mp_sizer.Add(self.shifter_jobname, flag=wx.EXPAND | wx.ALL, border=10)

    self.shifter_project = gctr.TextButtonCtrl(self,
                                               name='shifter_project',
                                               label='NERSC Project (-A):',
                                               label_style='bold',
                                               label_size=(200, -1),
                                               value=params.mp.shifter.project \
                                               if params.mp.shifter.project is not None else '')
    self.mp_sizer.Add(self.shifter_project, flag=wx.EXPAND | wx.ALL, border=10)

    self.shifter_reservation = gctr.TextButtonCtrl(self,
                                                   name='shifter_reservation',
                                                   label='NERSC Reservation:',
                                                   label_style='bold',
                                                   label_size=(200, -1),
                                                   value=params.mp.shifter.reservation \
                                                   if params.mp.shifter.reservation is not None else '')
    self.mp_sizer.Add(self.shifter_reservation, flag=wx.EXPAND | wx.ALL, border=10)

    self.shifter_constraint = gctr.TextButtonCtrl(self,
                                                  name='shifter_constraint',
                                                  label='Job Constraint:',
                                                  label_style='bold',
                                                  label_size=(200, -1),
                                                  value=params.mp.shifter.constraint \
                                                  if params.mp.shifter.constraint is not None else '')
    self.mp_sizer.Add(self.shifter_constraint, flag=wx.EXPAND | wx.ALL, border=10)

    self.staging_methods = ["DataWarp", "None"]
    self.staging_descriptions = [
        'Stage logs to the DataWarp burst buffer. WARNING: Only when writing to Cori cscratch. Otherwise logs will be lost.',
        'Write logs directly to disk.']
    self.log_staging = gctr.ChoiceCtrl(self,
                                       name='staging',
                                       label="Log staging",
                                       label_size=(240, -1),
                                       label_style='bold',
                                       ctrl_size=(-1, -1),
                                       choices=self.staging_methods)
    self.log_staging.ctr.SetSelection(
        self.staging_methods.index(params.mp.shifter.staging))
    self.Bind(wx.EVT_CHOICE, self.onStagingChoice, self.log_staging.ctr)
    self.mp_sizer.Add(self.log_staging, flag=wx.EXPAND | wx.ALL, border=10)
    self.staging_help = wx.StaticText(self, label=self.staging_descriptions[self.log_staging.ctr.GetSelection()], size=(600,30))
    self.staging_help.Wrap(600)
    self.mp_sizer.Add(self.staging_help, flag=wx.EXPAND | wx.ALL, border=10)


    # Data analysis settings
    analysis_box = wx.StaticBox(self, label='Data Analysis Options')
    self.analysis_sizer = wx.StaticBoxSizer(analysis_box, wx.VERTICAL)

    # Processing back-ends
    self.dispatchers_sizer = wx.BoxSizer(wx.HORIZONTAL)
    self.back_ends = ['cctbx.xfel', 'Small cell', 'custom']
    self.dispatchers = ['cctbx.xfel.process', 'cctbx.xfel.small_cell_process', 'custom']
    # Legacy dispatchers disabled 12/14/22
    #self.back_ends = ['cctbx.xfel (LCLS mode)', 'cctbx.xfel (standalone mode)', 'Ha14', 'Small cell', 'custom']
    #self.dispatchers = ['cctbx.xfel.xtc_process', 'cctbx.xfel.process', 'cxi.xtc_process', 'cctbx.xfel.small_cell_process', 'custom']
    self.dispatcher_descriptions = [
      #'Process the data according to Brewster 2018, using DIALS for indexing, refinement and integration, with stills-specific defaults. Converts XTC into CBF in memory and optionally provides dumping of CBFs.',
      'Process the data according to Brewster 2018, using DIALS for indexing, refinement and integration, with stills-specific defaults. Reads image files directly.',
      #'Process the data according to Hattne 2014, using LABELIT for initial indexing and stills-specific refinement and integration code implemented in the package cctbx.rstbx.',
      'Process the data according to Brewster 2015, using small cell for initial indexing and using DIALS for refinement and integration, with stills-specific defaults.',
      'Provide a custom program. See authors for details.']

    self.back_end = gctr.ChoiceCtrl(self,
                                    name='back_end',
                                    label='Processing back end:',
                                    label_size=(240, -1),
                                    label_style='bold',
                                    ctrl_size=(-1, -1),
                                    choices=self.back_ends)
    self.Bind(wx.EVT_CHOICE, self.onBackendChoice, self.back_end.ctr)
    self.dispatchers_sizer.Add(self.back_end, flag=wx.ALIGN_LEFT)

    self.custom_dispatcher = gctr.PanelTextCtrl(self,
                                                ctrl_size=(300, -1),
                                                value="")
    self.dispatchers_sizer.Add(self.custom_dispatcher, flag=wx.EXPAND | wx.ALL)

    try:
      self.back_end.ctr.SetSelection(self.dispatchers.index(params.dispatcher))
      self.custom_dispatcher.Hide()
    except ValueError:
      self.back_end.ctr.SetSelection(len(self.dispatchers)-1)
      self.custom_dispatcher.ctr.SetValue(params.dispatcher)

    self.analysis_sizer.Add(self.dispatchers_sizer, flag=wx.EXPAND | wx.ALL, border=10)

    self.dispatcher_help = wx.StaticText(self, label=self.dispatcher_descriptions[self.back_end.ctr.GetSelection()], size=(600,80))
    self.dispatcher_help.Wrap(600)
    self.analysis_sizer.Add(self.dispatcher_help, flag=wx.EXPAND | wx.ALL, border=10)

    self.main_sizer.Add(self.analysis_sizer, flag=wx.EXPAND | wx.ALL, border=10)

    # Dialog control
    dialog_box = self.CreateSeparatedButtonSizer(wx.OK | wx.CANCEL)
    self.main_sizer.Add(dialog_box,
                        flag=wx.EXPAND | wx.ALL,
                        border=10)

    self.SetTitle('Advanced Settings')

    self.Bind(wx.EVT_CHECKBOX, self.onChkNppnAuto, self.chk_auto_nproc_per_node)
    self.Bind(wx.EVT_BUTTON, self.onOK, id=wx.ID_OK)

    self.updateMultiprocessing()

  def onChkNppnAuto(self, e):
    if self.chk_auto_nproc_per_node.GetValue():
      self.nproc_per_node.Disable()
    else:
      self.nproc_per_node.Enable()

  def onMultiprocessingChoice(self, e):
    self.updateMultiprocessing()

  def updateMultiprocessing(self):
    if self.mp_option.ctr.GetStringSelection() == 'local':
      self.queue_choice.Hide()
      self.queue_text.Show()
      self.nnodes.Hide()
      self.nproc.Show()
      self.nppn_box.Hide()
      self.wall_time.Hide()
      self.mpi_command.Hide()
      self.env_script.Hide()
      self.phenix_script.Hide()
      self.htcondor_executable_path.Hide()
      self.htcondor_filesystemdomain.Hide()
      self.jobtype_nnodes_box.Hide()
      self.nnodes_index.Hide()
      self.nnodes_tder.Hide()
      self.nnodes_scale.Hide()
      self.nnodes_merge.Hide()
      self.extra_box.Hide()
      self.shifter_image.Hide()
      self.shifter_srun_template.Hide()
      self.shifter_sbatch_template.Hide()
      self.shifter_jobname.Hide()
      self.shifter_project.Hide()
      self.shifter_reservation.Hide()
      self.shifter_constraint.Hide()
      self.log_staging.Hide()
      self.staging_help.Hide()
    elif self.mp_option.ctr.GetStringSelection() == 'shifter':
      self.queue_choice.Hide()
      self.queue_text.Show()
      self.nproc.Hide()
      self.nnodes.Show()
      self.nppn_box.Show()
      self.wall_time.Show()
      self.mpi_command.Hide()
      self.env_script.Hide()
      self.phenix_script.Hide()
      self.htcondor_executable_path.Hide()
      self.htcondor_filesystemdomain.Hide()
      self.nnodes_index.Show()
      self.nnodes_tder.Show()
      self.nnodes_scale.Show()
      self.nnodes_merge.Show()
      self.extra_box.Show()
      self.jobtype_nnodes_box.Show()
      self.shifter_image.Show()
      self.shifter_srun_template.Show()
      self.shifter_sbatch_template.Show()
      self.shifter_jobname.Show()
      self.shifter_project.Show()
      self.shifter_reservation.Show()
      self.shifter_constraint.Show()
      self.log_staging.Show()
      self.staging_help.Show()
    elif self.mp_option.ctr.GetStringSelection() == 'htcondor':
      self.queue_choice.Hide()
      self.queue_text.Show()
      self.nproc.Show()
      self.nnodes.Hide()
      self.nppn_box.Hide()
      self.wall_time.Hide()
      self.mpi_command.Hide()
      self.env_script.Show()
      self.phenix_script.Show()
      self.htcondor_executable_path.Show()
      self.htcondor_filesystemdomain.Show()
      self.nnodes_index.Hide()
      self.nnodes_tder.Hide()
      self.nnodes_scale.Hide()
      self.nnodes_merge.Hide()
      self.extra_box.Hide()
      self.jobtype_nnodes_box.Hide()
      self.shifter_image.Hide()
      self.shifter_srun_template.Hide()
      self.shifter_sbatch_template.Hide()
      self.shifter_jobname.Hide()
      self.shifter_project.Hide()
      self.shifter_reservation.Hide()
      self.shifter_constraint.Hide()
      self.log_staging.Hide()
      self.staging_help.Hide()
    elif self.mp_option.ctr.GetStringSelection() in ['slurm','pbs']:
      self.queue_choice.Hide()
      self.queue_text.Show()
      self.nproc.Hide()
      self.nnodes.Hide()
      self.nppn_box.Show()
      self.wall_time.Hide()
      self.mpi_command.Show()
      self.env_script.Show()
      self.phenix_script.Show()
      self.htcondor_executable_path.Hide()
      self.htcondor_filesystemdomain.Hide()
      self.nnodes_index.Show()
      self.nnodes_tder.Show()
      self.nnodes_scale.Show()
      self.nnodes_merge.Show()
      self.extra_box.Show()
      self.jobtype_nnodes_box.Show()
      self.shifter_image.Hide()
      self.shifter_srun_template.Hide()
      self.shifter_sbatch_template.Hide()
      self.shifter_jobname.Hide()
      self.shifter_project.Hide()
      self.shifter_reservation.Hide()
      self.shifter_constraint.Hide()
      self.log_staging.Hide()
      self.staging_help.Hide()
    else :
      if self.params.facility.name == 'lcls' and self.mp_option.ctr.GetStringSelection() == 'lsf':
        self.queue_choice.Show()
        self.queue_text.Hide()
      else:
        self.queue_choice.Hide()
        self.queue_text.Show()
      self.nproc.Show()
      self.nnodes.Hide()
      self.nppn_box.Hide()
      self.wall_time.Hide()
      self.mpi_command.Show()
      self.env_script.Show()
      self.phenix_script.Show()
      self.htcondor_executable_path.Hide()
      self.htcondor_filesystemdomain.Hide()
      self.nnodes_index.Hide()
      self.nnodes_tder.Hide()
      self.nnodes_scale.Hide()
      self.nnodes_merge.Hide()
      self.extra_box.Show()
      self.jobtype_nnodes_box.Hide()
      self.shifter_image.Hide()
      self.shifter_srun_template.Hide()
      self.shifter_sbatch_template.Hide()
      self.shifter_jobname.Hide()
      self.shifter_project.Hide()
      self.shifter_reservation.Hide()
      self.shifter_constraint.Hide()
      self.log_staging.Hide()
      self.staging_help.Hide()

    self.Fit()

  def onQueueChoice(self, e):
    queue = self.queue_choice.ctr.GetString(self.queue_choice.ctr.GetSelection())
    if 'neh' in queue or 'feh' in queue:
      self.nproc.ctr.SetValue(16)
      self.nproc.ctr.SetIncrement(16)
    elif 'psana' in queue or 'debug' in queue:
      self.nproc.ctr.SetValue(12)
      self.nproc.ctr.SetIncrement(12)
    else:
      self.nproc.ctr.SetValue(1)
      self.nproc.ctr.SetIncrement(1)

  def onStagingChoice(self, e):
    self.params.mp.shifter.staging = self.staging_methods[self.log_staging.ctr.GetSelection()]
    self.staging_help.SetLabel(self.staging_descriptions[self.log_staging.ctr.GetSelection()])
    self.staging_help.Wrap(600)


  def onBackendChoice(self, e):
    self.params.dispatcher = self.dispatchers[self.back_end.ctr.GetSelection()]
    self.dispatcher_help.SetLabel(self.dispatcher_descriptions[self.back_end.ctr.GetSelection()])
    self.dispatcher_help.Wrap(600)
    if self.params.dispatcher == 'custom':
      self.custom_dispatcher.Show()
      self.Layout()
    else:
      self.custom_dispatcher.Hide()
      self.Layout()


  def onOK(self, e):
    self.params.dispatcher = self.dispatchers[self.back_end.ctr.GetSelection()]

    if self.params.dispatcher == 'custom':
      self.params.dispatcher = self.custom_dispatcher.ctr.GetValue()

    self.params.mp.method = self.mp_option.ctr.GetStringSelection()
    self.params.mp.nproc = int(self.nproc.ctr.GetValue())

    if self.params.facility.name == 'lcls' and self.params.mp.method == "lsf":
      self.params.mp.queue = self.queue_choice.ctr.GetStringSelection()
    else:
      if self.chk_auto_nproc_per_node.GetValue():
        self.params.mp.nproc_per_node = None
      else:
        self.params.mp.nproc_per_node = int(self.nproc_per_node.ctr.GetValue())
      self.params.mp.queue = self.queue_text.ctr.GetValue()
      if self.mp_option.ctr.GetStringSelection() in ['shifter', 'slurm', 'pbs']:
        self.params.mp.nnodes_index = int(self.nnodes_index.ctr.GetValue())
        self.params.mp.nnodes_tder = int(self.nnodes_tder.ctr.GetValue())
        self.params.mp.nnodes_scale = int(self.nnodes_scale.ctr.GetValue())
        self.params.mp.nnodes_merge = int(self.nnodes_merge.ctr.GetValue())
      if self.mp_option.ctr.GetStringSelection() == 'shifter':
        self.params.mp.nnodes = int(self.nnodes.ctr.GetValue())
        self.params.mp.wall_time = int(self.wall_time.ctr.GetValue())
      else:
        self.params.mp.env_script = [self.env_script.ctr.GetValue()]
        self.params.mp.phenix_script = [self.phenix_script.ctr.GetValue()]
        self.params.mp.nproc = int(self.nproc.ctr.GetValue())

    self.params.mp.mpi_command = self.mpi_command.ctr.GetValue() \
      if len(self.mpi_command.ctr.GetValue()) > 0 else None
    if len(self.extra_options.GetValue()) > 0:
      self.params.mp.extra_options = self.extra_options.GetValue().split('\n')
    else:
      self.params.mp.extra_options = []

    # Copy htcondor settings into the htcondor phil
    self.params.mp.htcondor.executable_path = self.htcondor_executable_path.ctr.GetValue() \
      if len(self.htcondor_executable_path.ctr.GetValue()) > 0 else None
    self.params.mp.htcondor.filesystemdomain = self.htcondor_filesystemdomain.ctr.GetValue() \
      if len(self.htcondor_filesystemdomain.ctr.GetValue()) > 0 else None

    # Copy shfiter settings into the shifter phil
    self.params.mp.shifter.sbatch_script_template = self.shifter_sbatch_template.ctr.GetValue() \
      if len(self.shifter_sbatch_template.ctr.GetValue()) > 0 else None
    self.params.mp.shifter.shifter_image = self.shifter_image.ctr.GetValue() \
      if len(self.shifter_image.ctr.GetValue()) > 0 else None
    self.params.mp.shifter.srun_script_template = self.shifter_srun_template.ctr.GetValue() \
      if len(self.shifter_srun_template.ctr.GetValue()) > 0 else None
    self.params.mp.shifter.jobname=self.shifter_jobname.ctr.GetValue() \
      if len(self.shifter_jobname.ctr.GetValue()) > 0 else None
    self.params.mp.shifter.project=self.shifter_project.ctr.GetValue() \
      if len(self.shifter_project.ctr.GetValue()) > 0 else None
    self.params.mp.shifter.reservation=self.shifter_reservation.ctr.GetValue() \
      if len(self.shifter_reservation.ctr.GetValue()) > 0 else None
    self.params.mp.shifter.constraint =self.shifter_constraint.ctr.GetValue() \
      if len(self.shifter_constraint.ctr.GetValue()) > 0 else None

    e.Skip()


class CalibrationDialog(BaseDialog):
  def __init__(self, parent,
               label_style='bold',
               content_style='normal',
               db=None,
               *args, **kwargs):

    self.parent = parent
    BaseDialog.__init__(self, parent, label_style=label_style,
                        content_style=content_style, *args, **kwargs)

    self.db = db

    # Metrology version name
    self.version_name = gctr.TextButtonCtrl(self,
                                            label='Metrology Version Name:',
                                            label_size=(180, -1),
                                            label_style='bold',
                                            value='cspad')
    self.main_sizer.Add(self.version_name, flag=wx.EXPAND | wx.ALL, border=10)

    # Reflection type and number of images in subset
    self.top_sizer = wx.FlexGridSizer(1, 2, 0, 20)
    self.top_sizer.AddGrowableCol(1, 1)
    choices = ['indexed', 'reindexed strong', 'integrated']
    self.reflections = gctr.ChoiceCtrl(self,
                                       label='Reflections:',
                                       label_size=(100, -1),
                                       label_style='bold',
                                       choices=choices)
    self.n_subset = gctr.SpinCtrl(self,
                                  label='Images in subset:',
                                  label_size=(120, -1),
                                  label_style='normal',
                                  ctrl_value='1000',
                                  ctrl_max=10000,
                                  ctrl_min=10)
    self.top_sizer.Add(self.reflections)
    self.top_sizer.Add(self.n_subset, wx.ALIGN_RIGHT)

    #Trial & runs
    self.trial_sizer = wx.FlexGridSizer(1, 2, 0, 20)
    self.trial_sizer.AddGrowableCol(1, 1)
    trials = [str(i.trial) for i in self.db.get_all_trials()]
    self.trial_number = gctr.ChoiceCtrl(self,
                                        label='Trial:',
                                        label_size=(40, -1),
                                        label_style='normal',
                                        ctrl_size=(200, -1),
                                        choices=trials)
    self.trial_runs = gctr.CheckListCtrl(self,
                                         label='Runs:',
                                         label_size=(40, -1),
                                         label_style='normal',
                                         ctrl_size=(200, -1),
                                         choices=[])
    self.trial_sizer.Add(self.trial_number)
    self.trial_sizer.Add(self.trial_runs, wx.ALIGN_RIGHT)

    #Phil blob
    self.phil_text = gctr.RichTextCtrl(self, size=(550, 300), style=wx.VSCROLL)
    self.phil_path = gctr.TwoButtonCtrl(self,
                                        label='PHIL path:',
                                        label_size=(80, -1),
                                        label_style='normal',
                                        button1=True,
                                        button1_label='Browse...',
                                        button2=True,
                                        button2_label='Default PHIL')

    self.main_sizer.Add(self.top_sizer, flag=wx.EXPAND | wx.ALL, border=10)
    self.main_sizer.Add(self.trial_sizer, flag=wx.EXPAND | wx.ALL, border=10)
    self.main_sizer.Add(self.phil_text, flag=wx.EXPAND | wx.ALL, border=10)
    self.main_sizer.Add(self.phil_path, flag=wx.EXPAND | wx.ALL, border=10)

    self.chk_split_dataset = wx.CheckBox(self,
                                         label='Split dataset into 2 halves (outputs statistics, double runtime, uses 2x number of images')
    self.chk_split_dataset.SetValue(True)

    self.main_sizer.Add(self.chk_split_dataset, flag=wx.ALL, border=10)

    # Dialog control
    dialog_box = self.CreateSeparatedButtonSizer(wx.OK | wx.CANCEL)
    self.main_sizer.Add(dialog_box,
                        flag=wx.EXPAND | wx.ALL,
                        border=10)
    # Bindings
    self.Bind(wx.EVT_CHOICE, self.onTrialChoice,
              id=self.trial_number.ctr.GetId())
    self.Bind(wx.EVT_CHECKLISTBOX, self.onRunsChecked, self.trial_runs.ctr)
    self.Bind(wx.EVT_BUTTON, self.onBrowse, self.phil_path.button1)
    self.Bind(wx.EVT_BUTTON, self.onDefault, self.phil_path.button2)
    self.Bind(wx.EVT_BUTTON, self.onOK, id=wx.ID_OK)
    self.Bind(wx.EVT_BUTTON, self.onCancel, id=wx.ID_CANCEL)

    self.SetTitle('Calibration Settings')
    # Cached values read by FramesSentinel from its background thread
    self.selected_trial_number = trials[0] if trials else ''
    self.selected_run_numbers = []
    self.find_runs()

    self.frames_sentinel = None
    self.start_frames_sentinel()

  def start_frames_sentinel(self):
    if self.frames_sentinel is None:
      from xfel.ui.components.xfel_gui_init import FramesSentinel
      self.frames_sentinel = FramesSentinel(self)
    self.frames_sentinel.active = True
    self.frames_sentinel.start()

  def stop_frames_sentinel(self):
    if self.frames_sentinel is not None:
      self.frames_sentinel.active = False
      self.frames_sentinel.join()

  def onOK(self, e):
    from xfel.ui.db import get_run_path
    from xfel.util.mp import get_lsf_submit_command
    from xfel.ui import settings_dir
    from libtbx import easy_run
    import copy
    params = copy.deepcopy(self.parent.params)
    params.mp.nproc = 1

    version_str = self.version_name.ctr.GetValue()
    working_dir = os.path.join(params.output_folder, "metrology", version_str)
    if os.path.exists(working_dir):
      wx.MessageBox('Version name %s already used'%version_str, 'Warning!',
                    wx.ICON_EXCLAMATION)
      return

    self.stop_frames_sentinel()

    runs = [self.db.get_run(run_number=int(r)) for r in self.trial_runs.ctr.GetCheckedStrings()]
    run_ids = [r.id for r in runs]
    command = "cspad.cbf_metrology reflections=%s tag=%s split_dataset=%s n_subset=%d "% (
      self.reflections.ctr.GetStringSelection(), self.version_name.ctr.GetValue(),
      self.chk_split_dataset.GetValue(), self.n_subset.ctr.GetValue())

    phil_file = os.path.join(settings_dir, "cfgs", "%s.phil"%version_str)
    f = open(phil_file, 'w')
    f.write(self.phil_text.GetValue())
    f.close()
    command += phil_file + " "

    trial = self.db.get_trial(trial_number=int(self.trial_number.ctr.GetStringSelection()))
    runs_found = []
    run_paths = []
    for rungroup in trial.rungroups:
      for run in rungroup.runs:
        if run.id in runs_found:
          continue
        if run.id in run_ids:
          run_ids.pop(run_ids.index(run.id))
          runs_found.append(run.id)
          run_paths.append(os.path.join(get_run_path(params.output_folder, trial, rungroup, run), 'out'))
    assert len(run_ids) == 0

    command += " ".join(run_paths)

    submit_path = os.path.join(settings_dir, "%s.sh"%version_str)
    command = str(get_lsf_submit_command(command, submit_path, working_dir, params.mp)()) # comes back as unicode which throws off easy_run
    cwd = os.getcwd()
    os.makedirs(working_dir)
    os.chdir(working_dir)

    print("Submitting metrology refinement. Command:")
    print(command)
    try:
      results = easy_run.fully_buffered(command=command)
      results.show_stdout()
      results.show_stderr()
      results.raise_if_errors()
    except Exception as exc:
      if not "Warning: job being submitted without an AFS token." in str(exc):
        raise exc
    os.chdir(cwd)
    print("Output will be in", working_dir)

    e.Skip()

  def onTrialChoice(self, e):
    self.find_runs()
    self.selected_trial_number = self.trial_number.ctr.GetStringSelection()
    self.selected_run_numbers = []

  def onRunsChecked(self, e):
    self.selected_run_numbers = list(self.trial_runs.ctr.GetCheckedStrings())

  def find_runs(self):
    self.trial_runs.ctr.Clear()
    trial = self.db.get_all_trials()[self.trial_number.ctr.GetSelection()]
    runs = [str(i.run) for i in trial.runs]
    if runs:
      self.trial_runs.ctr.InsertItems(items=runs, pos=0)

  def onBrowse(self, e):
    ''' Open dialog for selecting PHIL file '''
    load_dlg = wx.FileDialog(self,
                             message="Load PHIL file",
                             defaultDir=os.curdir,
                             defaultFile="*.phil",
                             wildcard="*.phil",
                             style=wx.FD_OPEN | wx.FD_FILE_MUST_EXIST,
                             )
    if load_dlg.ShowModal() == wx.ID_OK:
      target_file = load_dlg.GetPaths()[0]
      with open(target_file, 'r') as phil_file:
        phil_file_contents = phil_file.read()
      self.phil_text.SetValue(phil_file_contents)
      self.phil_path.ctr.SetValue(target_file)
    load_dlg.Destroy()

  def onDefault(self, e):
    # TODO: Generate default PHIL parameters
    pass

  def onCancel(self, e):
    self.stop_frames_sentinel()
    e.Skip()

class AveragingDialog(BaseDialog):
  def __init__(self, parent, run, params,
               label_style='bold',
               content_style='normal',
               *args, **kwargs):
    self.run = run
    self.params = params

    # Looks for a rungroup to use as a template
    # The averaging job is not assigned a rungroup
    run_rungroups = run.get_rungroups()
    if len(run_rungroups) == 0:
      # If this run has not been included in any rungroups try to use the rungroup
      # with the closest run
      all_rungroups = run.app.get_all_rungroups()
      if len(all_rungroups) == 0:
        self.template_rungroup = None
      else:
        distance = np.zeros(len(all_rungroups))
        for index, rungroup in enumerate(all_rungroups):
          first_run, last_run = rungroup.get_first_and_last_runs()
          distance[index] = min([
            abs(int(first_run.run) - int(run.run)),
            abs(int(last_run.run) - int(run.run))
          ])
        template_rungroup_id = all_rungroups[np.argmin(distance)].rungroup_id
        self.template_rungroup = run.app.get_rungroup(rungroup_id=template_rungroup_id)
    else:
      # If this run has been included in any rungroups - use that
      self.template_rungroup = run_rungroups[-1]

    BaseDialog.__init__(self, parent, label_style=label_style,
                        content_style=content_style, *args, **kwargs)

    # Image Average Options
    self.skip_images = gctr.SpinCtrl(self,
                                   name='skip_images',
                                   label='Skip Images:',
                                   label_style='bold',
                                   label_size=(150, -1),
                                   ctrl_value=0,
                                   ctrl_min=0,
                                   ctrl_size=(150, -1),
                                   ctrl_max=None)
    self.num_images_type = gctr.RadioCtrl(self,
                                   name='Use All Images',
                                   label='',
                                   label_style='normal',
                                   label_size=(100, -1),
                                   direction='vertical',
                                   items={'all': 'Use all images',
                                          'specify': 'Specify total images'})
    self.num_images = gctr.SpinCtrl(self,
                                   name='num_images',
                                   label='Number Images:',
                                   label_style='bold',
                                   label_size=(150, -1),
                                   ctrl_value=0,
                                   ctrl_min=0,
                                   ctrl_size=(150, -1),
                                   ctrl_max=None)
    self.main_sizer.Add(self.skip_images, flag=wx.EXPAND | wx.ALL, border=10)
    self.main_sizer.Add(self.num_images_type, flag=wx.EXPAND | wx.ALL, border=10)
    self.main_sizer.Add(self.num_images, flag=wx.EXPAND | wx.ALL, border=10)
    self.Bind(wx.EVT_RADIOBUTTON, self.onAllImages, self.num_images_type.all)
    self.Bind(wx.EVT_RADIOBUTTON, self.onSpecifyImages, self.num_images_type.specify)
    self.num_images.Disable()

    # Dialog control
    dialog_box = self.CreateSeparatedButtonSizer(wx.OK | wx.CANCEL)
    self.main_sizer.Add(dialog_box, flag=wx.EXPAND | wx.ALL, border=10)
    self.Bind(wx.EVT_BUTTON, self.onOK, id=wx.ID_OK)

  def onAllImages(self, e):
    self.num_images.Disable()

  def onSpecifyImages(self, e):
    self.num_images.Enable()

  def onOK(self, e):
    if self.template_rungroup is None:
      wx.MessageBox('Add this run to a rungroup in the Trials tab first!', 'Warning', wx.ICON_EXCLAMATION)
      return

    skip_images = self.skip_images.ctr.GetValue()
    if self.num_images_type.all.GetValue():
      num_images = 0
    else:
      num_images = self.num_images.ctr.GetValue()
    if num_images == 1:
      print("Average Aborted.\nNeed more than one image to average.")
      return
    else:
      from xfel.ui.db.job import AveragingJob
      job = AveragingJob(self.run.app)
      job.run = self.run
      job.rungroup = self.template_rungroup
      job.skip_images = skip_images
      job.num_images = num_images
      job.submit()
      self.Destroy()

class TrialTagSelectionDialog(BaseDialog):
  def __init__(self, parent,
               label_style='bold',
               content_style='normal',
               db=None,
               *args, **kwargs):
    BaseDialog.__init__(self, parent, label_style=label_style,
                        content_style=content_style, *args, **kwargs)
    self.db = db
    self.parent = parent
    self.run_paths = []
    self.tags = []
    self.tag_names = []

    self.trials = db.get_all_trials()
    trial_numbers = ["%d"%trial.trial for trial in self.trials]
    self.trials_ctrl = gctr.ChoiceCtrl(self,
                                       label='Trial number:',
                                       label_size=(120, -1),
                                       label_style='bold',
                                       choices=trial_numbers)
    self.main_sizer.Add(self.trials_ctrl, flag=wx.EXPAND | wx.ALL, border=10)


    self.trial_tags = gctr.CheckListCtrl(self,
                                         label='Tags (optional):',
                                         label_size=(40, -1),
                                         label_style='normal',
                                         ctrl_size=(200, -1),
                                         choices=[])
    self.main_sizer.Add(self.trial_tags, flag=wx.EXPAND | wx.ALL, border=10)

    # Dialog control
    dialog_box = self.CreateSeparatedButtonSizer(wx.OK | wx.CANCEL)
    self.main_sizer.Add(dialog_box,
                        flag=wx.EXPAND | wx.ALL,
                        border=10)

    self.SetTitle('Pick a trial and optionally some tags from that trial')

    self.Bind(wx.EVT_CHOICE, self.onTrialSelect, id=self.trials_ctrl.ctr.GetId())
    self.Bind(wx.EVT_BUTTON, self.onOK, id=wx.ID_OK)
    wx.CallAfter(self.refresh_tags)

  def onTrialSelect(self, e):
    self.refresh_tags()

  def refresh_tags(self):
    self.trial_tags.ctr.Clear()
    trial = self.trials[self.trials_ctrl.ctr.GetSelection()]
    self.tags = []
    self.tag_names = []
    tag_ids = []
    for run in trial.runs:
      for tag in run.tags:
        if tag.id not in tag_ids:
          self.tags.append(tag)
          tag_ids.append(tag.id)
          self.tag_names.append(tag.name)

    if self.tag_names:
      self.trial_tags.ctr.InsertItems(items=self.tag_names, pos=0)

  def onOK(self, e):
    from xfel.ui.db import get_run_path
    self.run_paths = []

    trial = self.trials[self.trials_ctrl.ctr.GetSelection()]
    tags = [self.tags[self.tag_names.index(t)] for t in self.trial_tags.ctr.GetCheckedStrings()]
    tag_ids = [t.id for t in tags]

    run_ids = []
    for rungroup in trial.rungroups:
      for run in rungroup.runs:
        if run.id not in run_ids:
          if len(tags) == 0:
            self.run_paths.append(os.path.join(
              get_run_path(self.parent.main.params.output_folder, trial, rungroup, run),
              'out'))
          else:
            run_tag_ids = [t.id for t in run.tags]
            for tag_id in tag_ids:
              if tag_id in run_tag_ids:
                run_ids.append(run.id)
                self.run_paths.append(os.path.join(
                  get_run_path(self.parent.main.params.output_folder, trial, rungroup, run),
                  'out'))
                break
    e.Skip()

class MultiRunTagDialog(BaseDialog):
  def __init__(self, parent,
               label_style='bold',
               content_style='normal',
               db=None,
               *args, **kwargs):
    BaseDialog.__init__(self, parent, label_style=label_style,
                        content_style=content_style, *args, **kwargs)
    self.parent = parent
    self.db = db
    self.db_tags = self.db.get_all_tags()
    self.db_tag_names = [t.name for t in self.db_tags]
    self.db_tags_selected_sort = self.db_tag_names
    # Ranges compare run numbers where the facility numbers its runs, and
    # database ids otherwise, as run blocks do; the list is in the same order
    from xfel.ui import runs_are_numbered
    from xfel.ui.db.run import run_sort_key
    self.use_ids = not runs_are_numbered(self.db.params)
    self.db_runs = self.db.get_all_runs()
    if not self.use_ids:
      self.db_runs = sorted(self.db_runs, key=lambda r: run_sort_key(r.run))
    self.db_run_numbers = [str(r.run) for r in self.db_runs]

    self.multiruntag_sizer = wx.BoxSizer(wx.VERTICAL)

    # A range of runs to tick, on top of whatever is ticked already
    unit = 'run id' if self.use_ids else 'run'
    self.range_panel = wx.Panel(self)
    self.range_sizer = wx.BoxSizer(wx.HORIZONTAL)
    self.range_from = gctr.TextButtonCtrl(self.range_panel, name='multirun_range_from',
                                          label='From %s:' % unit, label_size=(-1, -1),
                                          label_style='normal', ctrl_size=(80, -1),
                                          ghost_button=False)
    self.range_to = gctr.TextButtonCtrl(self.range_panel, name='multirun_range_to',
                                        label='to:', label_size=(-1, -1),
                                        label_style='normal', ctrl_size=(80, -1),
                                        ghost_button=False)
    self.btn_select_range = wx.Button(self.range_panel, name='multirun_select_range', label='Select range')
    setup_tooltip(self.btn_select_range)
    self.btn_clear = wx.Button(self.range_panel, name='multirun_clear', label='Clear selection')
    setup_tooltip(self.btn_clear)
    for ctrl in (self.range_from, self.range_to, self.btn_select_range, self.btn_clear):
      self.range_sizer.Add(ctrl, flag=wx.ALIGN_CENTER_VERTICAL | wx.LEFT | wx.TOP, border=10)
    self.range_panel.SetSizer(self.range_sizer)

    self.select_runs_panel = wx.Panel(self)
    self.select_runs_sizer = wx.BoxSizer(wx.VERTICAL)
    self.select_runs =  gctr.CheckListCtrl(self.select_runs_panel,
                                           label='Selected runs:',
                                           label_size=(200, -1),
                                           label_style='normal',
                                           ctrl_size=(240, 300),
                                           direction='vertical',
                                           choices=self.db_run_numbers)
    self.select_runs_sizer.Add(self.select_runs, proportion=1,
                               flag=wx.EXPAND | wx.LEFT | wx.RIGHT | wx.TOP,
                               border=10)
    self.count_label = wx.StaticText(self.select_runs_panel, label='')
    self.select_runs_sizer.Add(self.count_label, flag=wx.LEFT | wx.RIGHT | wx.TOP, border=10)
    self.select_runs_panel.SetSizer(self.select_runs_sizer)
    self.update_count()

    self.sort_type_panel = wx.Panel(self)
    self.sort_type_sizer = wx.BoxSizer(wx.VERTICAL)
    self.radio_sort = gctr.RadioCtrl(self.sort_type_panel,
                                     label='Sort tags by',
                                     label_style='normal',
                                     label_size=(80, -1),
                                     direction='horizontal',
                                     items={'id':'DB ID',
                                            'alpha':'name'})
    self.sort_type_sizer.Add(self.radio_sort,
                             flag=wx.EXPAND | wx.LEFT | wx.RIGHT | wx.TOP,
                             border=5)
    self.sort_type_panel.SetSizer(self.sort_type_sizer)

    self.button_panel = wx.Panel(self)
    self.button_sizer = wx.BoxSizer(wx.HORIZONTAL)
    self.btn_add_tags    = wx.Button(self.button_panel, size=(115, -1),
                                     label='Add tags')
    self.btn_remove_tags = wx.Button(self.button_panel, size=(115, -1),
                                     label='Remove tags')
    self.button_sizer.Add(self.btn_add_tags,
                          flag=wx.EXPAND | wx.LEFT | wx.RIGHT | wx.TOP,
                          border=5)
    self.button_sizer.Add(self.btn_remove_tags,
                          flag=wx.EXPAND | wx.LEFT | wx.RIGHT | wx.TOP,
                          border=5)
    self.button_panel.SetSizer(self.button_sizer)

    # Add panels to main sizer
    self.multiruntag_sizer.Add(self.range_panel,
                               flag=wx.EXPAND | wx.LEFT | wx.RIGHT)
    self.multiruntag_sizer.Add(self.select_runs_panel, proportion=1,
                               flag=wx.EXPAND | wx.LEFT | wx.RIGHT)
    self.multiruntag_sizer.Add(self.sort_type_panel,
                               flag=wx.EXPAND | wx.BOTTOM | wx.TOP)
    self.multiruntag_sizer.Add(self.button_panel,
                               flag=wx.EXPAND | wx.BOTTOM | wx.TOP)
    self.main_sizer.Add(self.multiruntag_sizer, proportion=1,
                        flag=wx.EXPAND | wx.RIGHT | wx.LEFT)

    # Dialog control
    dialog_box = self.CreateSeparatedButtonSizer(wx.OK | wx.CANCEL)
    self.main_sizer.Add(dialog_box,
                        flag=wx.EXPAND | wx.ALL,
                        border=10)

    self.Layout()
    self.SetTitle('Manage multiple runs')

    self.Bind(wx.EVT_CHECKLISTBOX, self.onRunChoice, self.select_runs.ctr)
    self.Bind(wx.EVT_BUTTON, self.onSelectRange, self.btn_select_range)
    self.Bind(wx.EVT_BUTTON, self.onClear, self.btn_clear)
    self.Bind(wx.EVT_RADIOBUTTON, self.onSortDefault, self.radio_sort.id)
    self.Bind(wx.EVT_RADIOBUTTON, self.onSortAlphanum, self.radio_sort.alpha)
    self.Bind(wx.EVT_BUTTON, self.onAddTags, self.btn_add_tags)
    self.Bind(wx.EVT_BUTTON, self.onRemoveTags, self.btn_remove_tags)
    self.Bind(wx.EVT_BUTTON, self.onOK, id=wx.ID_OK)

  def run_key(self, run):
    ''' What a range compares: the run's id, or its number; None for a run
        without one. '''
    if self.use_ids:
      return run.id
    try:
      return int(run.run)
    except ValueError:
      return None

  def selected_runs(self):
    ''' (run, tag button on the Runs tab) for every ticked run, read from the
        list when needed. '''
    checked = set(self.select_runs.ctr.GetCheckedStrings())
    buttons = {b.run.run: b for b in self.parent.all_tag_buttons}
    return [(r, buttons.get(r.run)) for r in self.db_runs if r.run in checked]

  def update_count(self):
    self.count_label.SetLabel('%d runs selected' % len(self.select_runs.ctr.GetCheckedItems()))

  def onRunChoice(self, e):
    self.update_count()

  def onSelectRange(self, e):
    ''' Tick every run from the first number to the last, or from the first on
        when the last is blank, keeping what was ticked before. '''
    try:
      first = int(self.range_from.ctr.GetValue())
      last_text = self.range_to.ctr.GetValue().strip()
      last = int(last_text) if last_text else None
    except ValueError:
      wx.MessageBox('Enter whole numbers for the range.', 'Select range', wx.OK | wx.ICON_ERROR, self)
      return
    hits = 0
    for i, run in enumerate(self.db_runs):
      key = self.run_key(run)
      if key is not None and first <= key and (last is None or key <= last):
        self.select_runs.ctr.Check(i, True)
        hits += 1
    if hits == 0:
      wx.MessageBox('No runs in that range.', 'Select range', wx.OK | wx.ICON_INFORMATION, self)
    self.update_count()

  def onClear(self, e):
    for i in self.select_runs.ctr.GetCheckedItems():
      self.select_runs.ctr.Check(i, False)
    self.update_count()

  def onSortDefault(self, e):
    self.db_tags_selected_sort = self.db_tag_names

  def onSortAlphanum(self, e):
    self.db_tags_selected_sort = sorted(self.db_tag_names)

  def onAddTags(self, e):
    tag_dlg = wx.MultiChoiceDialog(self,
                                   message='Add these tags to selected runs',
                                   caption='Add tags to multiple runs',
                                   choices=self.db_tags_selected_sort)
    tag_dlg.Fit()

    if (tag_dlg.ShowModal() == wx.ID_OK):
      tag_indices = tag_dlg.GetSelections()
      add_tags = [t for t in self.db_tags if self.db_tag_names.index(t.name) in tag_indices]

      for tag in add_tags:
        for run, button in self.selected_runs():
          run_tags = run.app.get_run_tags(run.run_id)
          run_tag_ids = [t.tag_id for t in run_tags]
          if tag.tag_id not in run_tag_ids:
            run.add_tag(tag)
            if button is not None:
              button.tags.append(tag)
              button.update_label()


  def onRemoveTags(self, e):
    tag_dlg = wx.MultiChoiceDialog(self,
                                   message='Remove these tags from selected runs',
                                   caption='Remove tags from multiple runs',
                                   choices=self.db_tags_selected_sort)
    tag_dlg.Fit()

    if (tag_dlg.ShowModal() == wx.ID_OK):
      tag_indices = tag_dlg.GetSelections()
      remove_tags = [t for t in self.db_tags if self.db_tag_names.index(t.name) in tag_indices]

      for tag in remove_tags:
        for run, button in self.selected_runs():
          run_tags = run.app.get_run_tags(run.run_id)
          run_tag_ids = [t.tag_id for t in run_tags]
          if tag.tag_id in run_tag_ids:
            run.remove_tag(tag)
            if button is not None:
              # proxy tag =/= other proxy tag
              button.tags = [t for t in button.tags if t.tag_id != tag.tag_id]
              button.update_label()

  def onOK(self, e):
    e.Skip()

class TagDialog(BaseDialog):
  def __init__(self, parent,
               label_style='bold',
               content_style='normal',
               db=None,
               *args, **kwargs):
    BaseDialog.__init__(self, parent, label_style=label_style,
                        content_style=content_style, *args, **kwargs)

    self.db = db
    self.db_tags = self.db.get_all_tags()
    self.deleted_tags = []
    self.new_tags = []
    self.edited_tags =[]
    self.index = 0

    self.top_sizer = wx.BoxSizer(wx.HORIZONTAL)

    self.button_panel = wx.Panel(self)
    self.button_sizer = wx.BoxSizer(wx.VERTICAL)
    self.btn_add = wx.Button(self.button_panel, size=(120, -1),
                             label='Add Tag')
    self.btn_rmv = wx.Button(self.button_panel, size=(120, -1),
                             label='Remove Tags')
    self.btn_clr = wx.Button(self.button_panel, size=(120, -1),
                             label='Clear All')
    self.button_sizer.Add(self.btn_add)
    self.button_sizer.Add(self.btn_rmv)
    self.button_sizer.Add(self.btn_clr)
    self.button_panel.SetSizer(self.button_sizer)

    self.tag_panel = ScrolledPanel(self, size=(500, 400))
    self.tag_list = EdListCtrl(self.tag_panel,
                               style=wx.LC_REPORT | wx.SUNKEN_BORDER)
    self.tag_sizer = wx.BoxSizer(wx.VERTICAL)
    self.tag_panel.SetSizer(self.tag_sizer)

    self.tag_list.InsertColumn(0, 'Sample Tag', width=200)
    self.tag_list.InsertColumn(1, 'Comments', width=300)

    # Populate tags with current values from db
    if len(self.db_tags) > 0:
      for tag in self.db_tags:
        self.tag_list.InsertItem(self.index, str(tag.name))
        self.tag_list.SetItem(self.index, 1, str(tag.comment))
        self.tag_list.SetItemData(self.index, tag.tag_id)
        self.index += 1

    self.tag_sizer.Add(self.tag_list, 1, flag=wx.EXPAND)

    # Add panels to main sizer
    self.top_sizer.Add(self.button_panel,
                       flag=wx.LEFT, border=10)
    self.top_sizer.Add(self.tag_panel,
                       flag=wx.EXPAND | wx.RIGHT | wx.LEFT, border=10)
    self.main_sizer.Add(self.top_sizer,
                        flag=wx.EXPAND| wx.TOP | wx.BOTTOM, border=10)
    # Dialog control
    dialog_box = self.CreateSeparatedButtonSizer(wx.OK | wx.CANCEL)
    self.main_sizer.Add(dialog_box,
                   flag=wx.EXPAND | wx.ALL,
                   border=10)

    self.Layout()
    self.SetTitle('Manage Tags')

    # Button bindings
    self.Bind(wx.EVT_BUTTON, self.onAdd, self.btn_add)
    self.Bind(wx.EVT_BUTTON, self.onRemove, self.btn_rmv)
    self.Bind(wx.EVT_BUTTON, self.onClear, self.btn_clr)
    self.Bind(wx.EVT_BUTTON, self.onOK, id=wx.ID_OK)

  def onAdd(self, e):
    ''' Add a string item to list; focus on item & provide default tag name'''
    new_tag = ('default tag {}'.format(self.index), '', self.index)
    self.new_tags.append(new_tag)
    self.tag_list.InsertItem(self.index, new_tag[0])
    self.tag_list.SetItem(self.index, 1, new_tag[1])
    self.tag_list.SetItemData(self.index, -1)
    #self.tag_list.Select(self.index)
    #self.tag_list.Focus(self.index)
    self.index += 1

  def onRemove(self, e):
    selected_indices = getListCtrlSelection(self.tag_list)
    tag_ids = [self.tag_list.GetItemData(i) for i in selected_indices]
    self.deleted_tags = [i for i in self.db_tags if i.tag_id in tag_ids]

    for i in range(len(selected_indices)):
      to_delete = getListCtrlSelection(self.tag_list)
      self.tag_list.DeleteItem(to_delete[0])

  def onClear(self, e):
    warning = wx.MessageDialog(self,
                               message='Are you sure you want to delete all '
                                       'tags? \n This cannot be reversed!',
                               caption='Warning',
                               style=wx.YES_NO | wx.ICON_EXCLAMATION)
    if (warning.ShowModal() == wx.ID_YES):
      self.deleted_tags = self.db_tags
      self.tag_list.DeleteAllItems()
      self.index = 0
      self.db_tags = []

  def onOK(self, e):
    try:
      # Delete tags from DB
      for tag in self.deleted_tags:
        self.db.delete_tag(tag=tag)

      # Update names for edited tags
      all_items = [(self.tag_list.GetItemData(i),
                    self.tag_list.GetItem(itemIdx=i, col=0),
                    self.tag_list.GetItem(itemIdx=i, col=1))
                    for i in range(self.tag_list.GetItemCount())]

      self.db_tags = self.db.get_all_tags()
      tag_ids = [i.tag_id for i in self.db_tags]
      new_tag_names = [i[1].GetText() for i in all_items]

      if len([i for i in new_tag_names if new_tag_names.count(i) > 1]) != 0:
        wx.MessageBox('Need a unique tag name!', 'Warning',
                       wx.ICON_EXCLAMATION)
      else:
        for item in all_items:
          if item[0] in tag_ids:
            tag = self.db.get_tag(tag_id=item[0])
            tag.name = item[1].GetText()
            tag.comment = item[2].GetText()
          elif item[0] == -1:
            self.db.create_tag(name=item[1].GetText(), comment=item[2].GetText())

    except Exception as exception:
      print(str(exception))

    e.Skip()


# The Energy tab's results, handed to the run group dialog as an immutable
# record when it opens. wavelength_offset is None until the ebeam comparison
# has run.
EnergyCalibration = collections.namedtuple('EnergyCalibration',
                                           ['spectrum_eV_per_pixel', 'spectrum_eV_offset', 'wavelength_offset'])

def read_calibration_phil(path):
  ''' Read a file written by the Energy tab's Save calibration button: one
      key=value per line. Returns an EnergyCalibration; raises ValueError if
      the spectrometer constants are missing or not numbers. '''
  values = {}
  with open(path) as f:
    for line in f:
      if '=' not in line:
        continue
      key, value = line.split('=', 1)
      values[key.strip()] = value.strip()
  try:
    per_pixel = float(values['spectrum_eV_per_pixel'])
    offset = float(values['spectrum_eV_offset'])
    wavelength_offset = float(values['wavelength_offset']) if 'wavelength_offset' in values else None
  except (KeyError, ValueError) as e:
    raise ValueError('%s does not hold a spectrometer calibration (%s)' % (path, e))
  return EnergyCalibration(per_pixel, offset, wavelength_offset)

# psana aliases offered for the detector address; any of them selects the
# matching dxtbx FormatXTC class, which looks for these names in the address
DETECTOR_ALIASES = ['Jungfrau', 'Rayonix', 'ePix', 'CSPAD']

class RunBlockDialog(BaseDialog):
  ''' Comes up when individual run block button is clicked; allows for run
  block settings to be manipulated by user '''

  def __init__(self, parent, db,
               block=None, trial=None,
               calibration=None,
               label_style='bold',
               content_style='normal',
               *args, **kwargs):

    self.parent = parent
    self.block = block
    self.all_blocks = []
    self.db = db
    self.calibration = calibration # EnergyCalibration from the Energy tab, or None
    from xfel.ui import runs_are_numbered
    self.use_ids = not runs_are_numbered(db.params)
    self.is_lcls = db.params.facility.name == 'lcls'

    all_runs = db.get_all_runs()
    if self.use_ids:
      runs_available = sorted([i.id for i in all_runs])
    else:
      runs_available = sorted([int(i.run) for i in all_runs])
    self.first_avail = min(runs_available)
    self.last_avail = max(runs_available)

    if block is None:
      runs = self.db.get_all_runs()
      if self.use_ids:
        run_numbers = [r.id for r in runs]
      else:
        run_numbers = list(sorted([int(r.run) for r in runs]))
      assert len(set(run_numbers)) == len(run_numbers)

      if trial is not None:
        self.all_blocks = trial.rungroups

      if len(runs) == 0:
        wx.MessageBox("No runs found", "Error", wx.OK | wx.ICON_EXCLAMATION)
        assert False # Close and destroy dialog properly here

      self.first_run = min(run_numbers)
      self.last_run = None

      class defaults(object):
        def __getattr__(self, item):
          if item == "detector_address":
            return 'CxiDs2.0:Cspad.0'
          elif item == "detz_parameter":
            return 580
          elif item == "format":
            return "cbf"
          elif item == "two_theta_low":
            return 12.5 # Defaults are from kapton tape experiments (this is kapton ring)
          elif item == "two_theta_high":
            return 22.8 # Defaults are from kapton tape experiments (this is water ring)
          elif item in ["extra_phil_str", "calib_dir", "dark_avg_path", "dark_stddev_path",
            "gain_map_path", "beamx", "beamy", "gain_mask_level", "untrusted_pixel_mask_path",
            "binning", "energy", "wavelength_offset", "spectrum_eV_per_pixel", "spectrum_eV_offset",
            "comment", "extra_format_str"]:
            return None
          else:
            raise AttributeError(item)
      block = defaults()

    else:
      db = block.app
      self.first_run, self.last_run = block.get_first_and_last_runs()
      if self.first_run is None:
        self.first_run = self.first_avail
      else:
        if self.use_ids:
          if self.first_run is not None: self.first_run = self.first_run.id
          if self.last_run is not None: self.last_run = self.last_run.id
        else:
          if self.first_run is not None: self.first_run = int(self.first_run.run)
          if self.last_run is not None: self.last_run = int(self.last_run.run)

    self.orig_first_run = self.first_run
    self.orig_last_run = self.last_run

    kwargs.setdefault('style', wx.DEFAULT_DIALOG_STYLE | wx.RESIZE_BORDER)
    BaseDialog.__init__(self, parent,
                        label_style=label_style,
                        content_style=content_style,
                        *args, **kwargs)

    # Load dispatcher phil scope and initialise working scope from stored extra_phil_str
    from xfel.ui import load_phil_scope_from_dispatcher
    self.phil_scope = load_phil_scope_from_dispatcher(db.params.dispatcher)
    self.working_phil_scope = self.phil_scope.fetch(
      parse(block.extra_phil_str or ''))

    if self.is_lcls:
      self.format_panel = wx.Panel(self)
      format_box = wx.StaticBox(self.format_panel, label='Extra XTC format parameters')
      self.format_sizer = wx.StaticBoxSizer(format_box)
      self.format_panel.SetSizer(self.format_sizer)

    runblock_box = wx.StaticBox(self, label='Options')
    self.runblock_box_sizer = wx.StaticBoxSizer(runblock_box, wx.VERTICAL)
    self.runblock_panel = ScrolledPanel(self)
    self.runblock_sizer = wx.BoxSizer(wx.VERTICAL)
    self.runblock_panel.SetSizer(self.runblock_sizer)

    if self.is_lcls:
      # Extra format options text ctrl (user can put in anything they want)
      self.format = gctr.PHILBox(self.format_panel,
                                 btn_import=True,
                                 btn_import_label='Import PHIL',
                                 btn_export=False,
                                 btn_default=False,
                                 ctr_size=(-1, 100),
                                 ctr_value=str(block.extra_format_str))
      self.format_sizer.Add(self.format, 1, flag=wx.EXPAND | wx.ALL, border=10)

    self.start_stop_sizer = wx.FlexGridSizer(2, 2, 20, 20)

    self.runblocks_start = gctr.SpinCtrl(self.runblock_panel,
                                   label='Start run:',
                                   label_style='bold',
                                   label_size=(120, -1),
                                   ctrl_value=(self.first_run or self.last_avail),
                                   ctrl_min=self.first_avail,
                                   ctrl_max=self.last_avail,
                                   ctrl_size=(150,-1))
    self.end_type = gctr.RadioCtrl(self.runblock_panel,
                                   name='rg_end_type',
                                   label='',
                                   label_style='normal',
                                   label_size=(120, -1),
                                   direction='vertical',
                                   items={'auto':'Auto add runs',
                                          'specify':'Specify end run'})
    self.runblocks_end = gctr.SpinCtrl(self.runblock_panel,
                                   label='End run:',
                                   label_style='bold',
                                   label_size=(120, -1),
                                   ctrl_value=(self.last_run or self.last_avail),
                                   ctrl_min=self.first_avail,
                                   ctrl_max=self.last_avail,
                                   ctrl_size=(150,-1))

    self.start_stop_sizer.AddMany([self.runblocks_start,
                                   wx.StaticText(self.runblock_panel, -1, ''),
                                   self.runblocks_end,
                                   self.end_type])
    self.runblock_sizer.Add(self.start_stop_sizer, flag=wx.EXPAND | wx.ALL, border=10)

    if self.is_lcls:
      # Detector address: an alias from the list, or anything else typed in.
      # A stored address that is not in the list is shown as it is.
      self.address = gctr.ComboTextCtrl(self.runblock_panel,
                                        name='rg_address',
                                        label='Detector:',
                                        label_style='bold',
                                        label_size=(120, -1),
                                        choices=DETECTOR_ALIASES,
                                        value=str(block.detector_address))
      self.runblock_sizer.Add(self.address, flag=wx.EXPAND | wx.ALL, border=10)


      # Beam XYZ (X, Y - pickle only)
      self.beam_xyz = gctr.OptionCtrl(self.runblock_panel,
                                      name='rg_beam_xyz',
                                      label='Beam:',
                                      label_style='bold',
                                      label_size=(120, -1),
                                      ctrl_size=(60, -1),
                                      items=[('X', block.beamx),
                                             ('Y', block.beamy),
                                             ('DetZ', block.detz_parameter)])
      self.runblock_sizer.Add(self.beam_xyz, flag=wx.EXPAND | wx.ALL, border=10)

    # Binning, energy, gain mask level
    if self.is_lcls:
      items = [('binning', block.binning),
               ('energy', block.energy)]
      self.bin_nrg_gain = gctr.OptionCtrl(self.runblock_panel,
                                          name='rg_bin_nrg_gain',
                                          label='Overrides:',
                                          label_style='bold',
                                          label_size=(120, -1),
                                          ctrl_size=(110, -1),
                                          items=items,
                                          sub_labels=('Rayonix binning', 'Energy (eV)'))
      self.runblock_sizer.Add(self.bin_nrg_gain, flag=wx.EXPAND | wx.ALL, border=10)
      self.wavelength_offset = gctr.OptionCtrl(self.runblock_panel,
                                               name='rg_wavelength_offset',
                                               label='Wavelength:',
                                               label_style='bold',
                                               label_size=(120, -1),
                                               ctrl_size=(110, -1),
                                               items=[('wavelength_offset', block.wavelength_offset)],
                                               sub_labels=(u'Offset (\u212b)',))
      self.runblock_sizer.Add(self.wavelength_offset, flag=wx.EXPAND | wx.ALL, border=10)
      self.spectrum_calibration = gctr.OptionCtrl(self.runblock_panel,
                                                  name='rg_spectrum_calibration',
                                                  label='Spectrum:',
                                                  label_style='bold',
                                                  label_size=(120, -1),
                                                  ctrl_size=(110, -1),
                                                  items=[('spectrum_eV_per_pixel', block.spectrum_eV_per_pixel),
                                                         ('spectrum_eV_offset', block.spectrum_eV_offset)],
                                                  sub_labels=('eV per pixel', 'eV offset'))
      self.runblock_sizer.Add(self.spectrum_calibration, flag=wx.EXPAND | wx.ALL, border=10)

      # Fill the spectrometer fields from the Energy tab or from a file it saved
      self.btn_use_calibration = gctr.Button(self.runblock_panel, name='rg_use_calibration',
                                             label='Use Energy tab calibration')
      self.btn_use_calibration.Enable(self.calibration is not None)
      self.btn_load_calibration = gctr.Button(self.runblock_panel, name='rg_load_calibration',
                                              label='Load calibration file...')
      calibration_sizer = wx.BoxSizer(wx.HORIZONTAL)
      calibration_sizer.Add((130, -1)) # past the row labels
      calibration_sizer.Add(self.btn_use_calibration, flag=wx.RIGHT, border=10)
      calibration_sizer.Add(self.btn_load_calibration)
      self.runblock_sizer.Add(calibration_sizer, flag=wx.LEFT | wx.RIGHT | wx.BOTTOM, border=10)
      setup_tooltip(self.btn_use_calibration)
      setup_tooltip(self.btn_load_calibration)
    else:
      self.energy = gctr.TextButtonCtrl(self.runblock_panel,
                                        name='rg_energy',
                                        label='Energy override',
                                        label_size=(150, -1))
      self.energy.ctr.SetValue(str(block.energy))
      self.runblock_sizer.Add(self.energy, flag=wx.EXPAND | wx.ALL, border=10)

    # Two theta values for the solvent finder (droplet hit finding)
    self.two_thetas = gctr.OptionCtrl(self.runblock_panel,
                                      name='rg_two_thetas',
                                      label='Solvent finder:',
                                      label_style='bold',
                                      label_size=(120, -1),
                                      ctrl_size=(110, -1),
                                      items=[('two_theta_low', block.two_theta_low),
                                             ('two_theta_high', block.two_theta_high)],
                                      sub_labels=(u'Low 2\u03b8 (deg)', u'High 2\u03b8 (deg)'))
    self.runblock_sizer.Add(self.two_thetas, flag=wx.EXPAND | wx.ALL, border=10)


    # Untrusted pixel mask path
    self.untrusted_path = gctr.TextButtonCtrl(self.runblock_panel,
                                              label='Untrusted Pixel Mask:',
                                              label_style='normal',
                                              label_size=(180, -1),
                                              big_button=True,
                                              value=str(block.untrusted_pixel_mask_path))
    self.runblock_sizer.Add(self.untrusted_path, flag=wx.EXPAND | wx.ALL,
                            border=10)

    # Reference geometry
    self.reference_geometry = gctr.TextButtonCtrl(
      self.runblock_panel,
      label='Reference geometry:',
      label_style='normal',
      label_size=(160, -1),
      big_button=True,
      big_button_label='Browse...',
      value='')
    self.runblock_sizer.Add(self.reference_geometry, flag=wx.EXPAND | wx.ALL,
                            border=10)

    # Comment
    self.comment = gctr.TextButtonCtrl(self.runblock_panel,
                                       label='Comment:',
                                       label_style='normal',
                                       label_size=(100, -1))
    self.comment.ctr.SetValue(str(block.comment))
    self.runblock_sizer.Add(self.comment, flag=wx.EXPAND | wx.ALL,
                            border=10)

    if self.is_lcls:
      self.main_sizer.Add(self.format_panel, flag=wx.EXPAND | wx.ALL, border=10)
    self.runblock_box_sizer.Add(self.runblock_panel, 1, flag=wx.EXPAND)
    self.main_sizer.Add(self.runblock_box_sizer, 1, flag=wx.EXPAND | wx.ALL,
                        border=10)

    # Edit PHIL button
    self.btn_edit_phil = wx.Button(self, label='Edit PHIL')
    self.main_sizer.Add(self.btn_edit_phil, flag=wx.ALIGN_RIGHT | wx.RIGHT | wx.BOTTOM,
                        border=10)

    # Dialog control
    dialog_box = self.CreateSeparatedButtonSizer(wx.OK | wx.CANCEL)
    self.main_sizer.Add(dialog_box,
                        flag=wx.EXPAND | wx.ALL,
                        border=10)

    self.Bind(wx.EVT_RADIOBUTTON, self.onAutoEnd, self.end_type.auto)
    self.Bind(wx.EVT_RADIOBUTTON, self.onSpecifyEnd, self.end_type.specify)
    self.Bind(wx.EVT_BUTTON, self.onEditPhil, self.btn_edit_phil)
    if self.is_lcls:
      self.Bind(wx.EVT_BUTTON, self.onImportFormat, self.format.btn_import)
      self.Bind(wx.EVT_BUTTON, self.onUseCalibration, self.btn_use_calibration)
      self.Bind(wx.EVT_BUTTON, self.onLoadCalibration, self.btn_load_calibration)
    self.Bind(wx.EVT_BUTTON, self.onUntrustedBrowse,
              id=self.untrusted_path.btn_big.GetId())
    self.Bind(wx.EVT_BUTTON, self.onReferenceGeometryBrowse,
              id=self.reference_geometry.btn_big.GetId())
    self.Bind(wx.EVT_BUTTON, self.onOK, id=wx.ID_OK)

    self.fill_in_fields()
    self.sync_controls()
    self.configure_controls()
    # The options panel takes the dialog's spare height (BaseDialog adds
    # main_sizer to its envelope at proportion 0, so stretch it first). The
    # panel's minimum size is what its content wants, so fit_to_screen opens
    # the dialog at its natural size; when the dialog is smaller the panel
    # scrolls.
    self.envelope.GetItem(self.main_sizer).SetProportion(1)
    self.runblock_panel.SetMinSize(self.runblock_sizer.CalcMin())
    self.runblock_panel.SetupScrolling()
    self.Layout()
    self.SetTitle('Run Block Settings')

  def apply_calibration(self, calibration):
    ''' Copy an EnergyCalibration into the spectrometer fields. The wavelength
        offset is left alone when the calibration has none. '''
    self.spectrum_calibration.spectrum_eV_per_pixel.SetValue(str(calibration.spectrum_eV_per_pixel))
    self.spectrum_calibration.spectrum_eV_offset.SetValue(str(calibration.spectrum_eV_offset))
    if calibration.wavelength_offset is not None:
      self.wavelength_offset.wavelength_offset.SetValue(str(calibration.wavelength_offset))

  def onUseCalibration(self, e):
    if self.calibration is not None:
      self.apply_calibration(self.calibration)

  def onLoadCalibration(self, e):
    load_dlg = wx.FileDialog(self,
                             message='Load FEE calibration',
                             defaultDir=os.path.join(str(self.db.params.output_folder), '..', 'fee'),
                             defaultFile='fee_calib.phil',
                             wildcard='*.phil',
                             style=wx.FD_OPEN | wx.FD_FILE_MUST_EXIST)
    if load_dlg.ShowModal() == wx.ID_OK:
      try:
        calibration = read_calibration_phil(load_dlg.GetPath())
      except Exception as err:
        wx.MessageBox(str(err), 'Error', wx.OK | wx.ICON_ERROR)
      else:
        self.apply_calibration(calibration)
    load_dlg.Destroy()

  def onAutoEnd(self, e):
    self.last_run = None
    self.runblocks_end.Disable()

  def onSpecifyEnd(self, e):
    self.runblocks_end.Enable()

  def onEditPhil(self, e):
    edit_dlg = EditPhilDialog(self, db=self.db,
                              read_only=False,
                              phil_scope=self.phil_scope,
                              working_phil_scope=self.working_phil_scope)
    edit_dlg.Fit()
    if edit_dlg.ShowModal() == wx.ID_OK:
      new_str = edit_dlg.phil_box.GetValue()
      self.working_phil_scope = self.phil_scope.fetch(parse(new_str))
      self.sync_controls()
    edit_dlg.Destroy()

  def onReferenceGeometryBrowse(self, e):
    dlg = wx.FileDialog(self,
                        message='Select reference geometry file',
                        defaultDir=os.curdir,
                        style=wx.FD_OPEN | wx.FD_FILE_MUST_EXIST)
    if dlg.ShowModal() == wx.ID_OK:
      self.reference_geometry.ctr.SetValue(dlg.GetPaths()[0])
    dlg.Destroy()

  def onImportFormat(self, e):
    phil_dlg = wx.FileDialog(self,
                             message="Load phil file",
                             defaultDir=os.curdir,
                             defaultFile="*",
                             wildcard="*.phil",
                             style=wx.FD_OPEN | wx.FD_FILE_MUST_EXIST,
                             )
    if phil_dlg.ShowModal() == wx.ID_OK:
      phil_file = phil_dlg.GetPaths()[0]
      with open(phil_file, 'r') as phil:
        phil_contents = phil.read()
      self.format.ctr.SetValue(phil_contents)
    phil_dlg.Destroy()

  def onOK(self, e):
    try:
      first = int(self.runblocks_start.ctr.GetValue())
      assert first > 0 and first >= self.first_avail
      self.first_run = first
    except (ValueError, AssertionError) as e:
      wx.MessageBox("Please select a contiguous runs between %d and %d." % (self.first_avail, self.last_avail),
                    'Warning!', wx.ICON_EXCLAMATION)
      return
    if self.end_type.specify.GetValue() == 1:
      try:
        last = int(self.runblocks_end.ctr.GetValue())
        assert last > 0 and last <= self.last_avail and last >= first
        self.last_run = last
      except (ValueError, AssertionError) as e:
        wx.MessageBox("Please select contiguous runs between %d and %d." % (self.first_avail, self.last_avail),
                      'Warning!', wx.ICON_EXCLAMATION)
        return
    elif self.end_type.specify.GetValue() == 0:
      self.last_run = None
    else:
      assert False
    rg_open = self.last_run is None

    if self.is_lcls:
      # Validation
      address = self.address.ctr.GetValue()
      if not any(alias.lower() in address.lower() for alias in DETECTOR_ALIASES):
        answer = wx.MessageBox("Detector address '%s' does not name a %s detector, so no dxtbx "
                               "XTC format will read it. Save anyway?" % (address, ', '.join(DETECTOR_ALIASES)),
                               'Warning!', wx.YES_NO | wx.ICON_EXCLAMATION)
        if answer != wx.YES:
          return
      if 'rayonix' in self.address.ctr.GetValue().lower():
        def is_none(string):
          return string is None or string in ['', 'None']
        if is_none(self.beam_xyz.X.GetValue()) or is_none(self.beam_xyz.Y.GetValue()) or \
             is_none(self.beam_xyz.DetZ.GetValue()):
          wx.MessageBox("For Rayonix, beam x, y, and DetZ are required, even if reference_geometry is specified. reference_geometry will take precedence.",
                        'Warning!', wx.ICON_EXCLAMATION)
          return

    # Merge reference_geometry widget value into working scope, then compute diff
    ref_geom = self.reference_geometry.ctr.GetValue().strip()
    if ref_geom and ref_geom != 'None':
      self.working_phil_scope = self.working_phil_scope.fetch(
        parse('input.reference_geometry = %s' % ref_geom))
    extra_phil_str = self.phil_scope.fetch_diff(self.working_phil_scope).as_str() or None

    rg_dict = dict(active=True,
                   open=rg_open,
                   extra_phil_str=extra_phil_str,
                   untrusted_pixel_mask_path=self.untrusted_path.ctr.GetValue().strip(),
                   two_theta_low=self.two_thetas.two_theta_low.GetValue(),
                   two_theta_high=self.two_thetas.two_theta_high.GetValue(),
                   comment=self.comment.ctr.GetValue())

    if self.is_lcls:
      rg_dict['detz_parameter']=self.beam_xyz.DetZ.GetValue()
      rg_dict['beamx']=self.beam_xyz.X.GetValue()
      rg_dict['beamy']=self.beam_xyz.Y.GetValue()
      rg_dict['energy']=self.bin_nrg_gain.energy.GetValue()
      rg_dict['wavelength_offset']=self.wavelength_offset.wavelength_offset.GetValue()
      rg_dict['binning']=self.bin_nrg_gain.binning.GetValue()
      rg_dict['detector_address']=self.address.ctr.GetValue()
      rg_dict['extra_format_str']=self.format.ctr.GetValue()
      rg_dict['spectrum_eV_per_pixel']=self.spectrum_calibration.spectrum_eV_per_pixel.GetValue()
      rg_dict['spectrum_eV_offset']=self.spectrum_calibration.spectrum_eV_offset.GetValue()
    else:
      rg_dict['energy']=self.energy.ctr.GetValue()

    for key, value in six.iteritems(rg_dict):
      if str(value) == 'None' or str(value) == '':
        rg_dict[key] = None
      elif type(value) == bool:
        rg_dict[key] = int(value)

    # Decide what this save means: a new run group, an unchanged one (nothing
    # to do), one whose open flag, comment or run range moves (kept, runs
    # re-synced), or one changed enough to be replaced by a new run group.
    if self.block is None:
      action = 'new'
    else:
      def unchanged(key):
        old = getattr(self.block, key)
        if key == 'extra_phil_str':
          # Stored text written by older versions of this dialog is the user's
          # input verbatim; normalize it the way extra_phil_str above was
          # derived so the settings are compared, not their formatting.
          try:
            old = self.phil_scope.fetch_diff(self.phil_scope.fetch(parse(old or ''))).as_str() or None
          except Exception:
            pass
        return str(rg_dict[key]).strip() == str(old).strip()
      all_the_same = all(unchanged(key) for key in rg_dict)
      all_the_same &= self.first_run == self.orig_first_run and self.last_run == self.orig_last_run
      keep_old_run_group = all(unchanged(key) for key in rg_dict if key not in ['open', 'comment'])
      if all_the_same:
        action = 'none'
      elif keep_old_run_group:
        action = 'update'
      else:
        action = 'replace'

    # An active trial starts processing the run group's runs as soon as it is
    # saved, and so do the active datasets on the trial: ask first if that is
    # a lot of jobs. A replaced run group reprocesses every run it covers. The
    # count is what this save adds, over the jobs the trial's current run
    # groups would submit anyway, such as a tagged run still indexing.
    trial = self.parent.trial
    if action != 'none' and trial.active:
      from xfel.ui.db.job import predict_trial_jobs, job_count_delta
      from xfel.ui.db.rungroup import runs_in_range
      new_runs = runs_in_range(self.db.get_all_runs(), self.first_run, self.last_run, self.use_ids)
      current = [(rg, rg.runs) for rg in trial.rungroups]
      revised = [(rg, runs) for rg, runs in current
                 if self.block is None or rg.id != self.block.id]
      revised.append((self.block if action == 'update' else None, new_runs))
      counts = job_count_delta(predict_trial_jobs(self.db, trial, rungroups=revised),
                               predict_trial_jobs(self.db, trial, rungroups=current))
      if not confirm_job_count(self, self.db, counts, 'Saving this run block'):
        return

    if action == 'new':
      self.block = self.db.create_rungroup(**rg_dict)
      self.block.sync_runs(self.first_run, self.last_run, self.use_ids)
      trial.add_rungroup(self.block)
    elif action == 'update':
      main = self.parent.parent.GetParent().main
      running = main.job_sentinel is not None and main.job_sentinel.active
      if running:
        main.stop_job_sentinel()

      self.block.open = rg_open
      self.block.comment = rg_dict['comment']
      self.block.sync_runs(self.first_run, self.last_run, self.use_ids)

      if running:
        main.start_job_sentinel()
    elif action == 'replace':
      self.block.active = False
      self.block = self.db.create_rungroup(**rg_dict)
      self.block.sync_runs(self.first_run, self.last_run, self.use_ids)
      trial.add_rungroup(self.block)

    e.Skip()

  def sync_controls(self):
    ''' Populate widgets from the current working_phil_scope. '''
    try:
      params = self.working_phil_scope.extract()
      ref_geom = params.input.reference_geometry
      self.reference_geometry.ctr.SetValue(str(ref_geom) if ref_geom and ref_geom != 'None' else '')
    except Exception:
      self.reference_geometry.ctr.SetValue('')

  def fill_in_fields(self):
    ''' If previous rungroups exist in trial, fill in fields in nascent block '''
    if len(self.all_blocks) > 0:
      last = self.all_blocks[-1]
      self.working_phil_scope = self.phil_scope.fetch(parse(last.extra_phil_str or ''))
      if self.is_lcls:
        self.address.ctr.SetValue(str(last.detector_address))
        self.format.ctr.SetValue(str(last.extra_format_str))
        self.beam_xyz.DetZ.SetValue(str(last.detz_parameter))
        self.beam_xyz.X.SetValue(str(last.beamx))
        self.beam_xyz.Y.SetValue(str(last.beamy))
        self.bin_nrg_gain.binning.SetValue(str(last.binning))
        self.bin_nrg_gain.energy.SetValue(str(last.energy))
        self.wavelength_offset.wavelength_offset.SetValue(str(last.wavelength_offset))
        self.spectrum_calibration.spectrum_eV_per_pixel.SetValue(str(last.spectrum_eV_per_pixel))
        self.spectrum_calibration.spectrum_eV_offset.SetValue(str(last.spectrum_eV_offset))
      self.two_thetas.two_theta_low.SetValue(str(last.two_theta_low))
      self.two_thetas.two_theta_high.SetValue(str(last.two_theta_high))
      self.untrusted_path.ctr.SetValue(str(last.untrusted_pixel_mask_path))
      self.comment.ctr.SetValue(str(last.comment))

  def configure_controls(self):
    if self.last_run is None:
      self.runblocks_end.Disable()
      self.end_type.auto.SetValue(1)
    else:
      self.runblocks_end.Enable()
      self.end_type.specify.SetValue(1)

  def onDarkAvgBrowse(self, e):
    dark_dlg = wx.FileDialog(self,
                             message="Load dark average file",
                             defaultDir=os.curdir,
                             defaultFile="*.cbf",
                             wildcard="*.cbf",
                             style=wx.FD_OPEN | wx.FD_FILE_MUST_EXIST,
                             )

    if dark_dlg.ShowModal() == wx.ID_OK:
      self.dark_avg_path.ctr.SetValue(dark_dlg.GetPaths()[0])
    dark_dlg.Destroy()

  def onDarkMapBrowse(self, e):
    dark_dlg = wx.FileDialog(self,
                             message="Load dark map file",
                             defaultDir=os.curdir,
                             defaultFile="*.cbf",
                             wildcard="*.cbf",
                             style=wx.FD_OPEN | wx.FD_FILE_MUST_EXIST,
                             )

    if dark_dlg.ShowModal() == wx.ID_OK:
      self.gain_map_path.ctr.SetValue(dark_dlg.GetPaths()[0])
    dark_dlg.Destroy()

  def onDarkStdBrowse(self, e):
    dark_dlg = wx.FileDialog(self,
                             message="Load dark stddev file",
                             defaultDir=os.curdir,
                             defaultFile="*.cbf",
                             wildcard="*.cbf",
                             style=wx.FD_OPEN | wx.FD_FILE_MUST_EXIST,
                             )

    if dark_dlg.ShowModal() == wx.ID_OK:
      self.dark_stddev_path.ctr.SetValue(dark_dlg.GetPaths()[0])
    dark_dlg.Destroy()

  def onUntrustedBrowse(self, e):
    dlg = wx.FileDialog(self,
                             message="Load untrusted pixel mask",
                             defaultDir=os.curdir,
                             defaultFile="*.mask",
                             wildcard="*.mask",
                             style=wx.FD_OPEN | wx.FD_FILE_MUST_EXIST,
                             )

    if dlg.ShowModal() == wx.ID_OK:
      self.untrusted_path.ctr.SetValue(dlg.GetPaths()[0])
    dlg.Destroy()

  def onCalibDirBrowse(self, e):
    dlg = wx.DirDialog(self, "Choose calibration directory:",
                       style=wx.DD_DEFAULT_STYLE)

    if dlg.ShowModal() == wx.ID_OK:
      self.calib_dir.ctr.SetValue(dlg.GetPath())
    dlg.Destroy()
    e.Skip()

class SelectRunBlocksDialog(BaseDialog):
  def __init__(self, parent, trial,
               label_style='bold',
               content_style='normal',
               db=None,
               *args, **kwargs):
    BaseDialog.__init__(self, parent, label_style=label_style,
                        content_style=content_style, *args, **kwargs)

    self.db = db
    self.trial = trial

    self.top_sizer = wx.BoxSizer(wx.HORIZONTAL)

    self.button_panel = wx.Panel(self)
    self.button_sizer = wx.BoxSizer(wx.VERTICAL)
    self.button_panel.SetSizer(self.button_sizer)

    self.runblocks_panel = ScrolledPanel(self, size=(500, 400))

    # Populate rungroups with current values from db
    self.trial_rungroups = [t.id for t in trial.rungroups]
    self.all_rungroups = self.db.get_all_rungroups()
    choices = []
    selected = []
    use_ids = db.params.facility.name not in ['lcls']
    for rungroup in self.all_rungroups:
      selected.append(rungroup.id in self.trial_rungroups)
      first_run, last_run = rungroup.get_first_and_last_runs()
      if last_run is None:
        if first_run is None:
          desc = "[%d]"%(rungroup.id)
        else:
          desc = "[%d] %d+"%(rungroup.id, int(first_run.id) if use_ids else int(first_run.run))
      else:
        desc = "[%d] %d-%d"%(rungroup.id, int(first_run.id) if use_ids else int(first_run.run), \
                                          int(last_run.id) if use_ids else int(last_run.run))
      if rungroup.comment is not None:
        desc += " " + rungroup.comment

      choices.append(desc)

    self.runblocks_list = gctr.CheckListCtrl(self.runblocks_panel,
                                             label='Select runblocks',
                                             label_size=(40, -1),
                                             label_style='normal',
                                             ctrl_size=(450, 350),
                                             direction='vertical',
                                             choices=choices)
    for i in range(len(selected)):
      self.runblocks_list.ctr.Check(i, selected[i])

    self.runblocks_sizer = wx.BoxSizer(wx.VERTICAL)
    self.runblocks_panel.SetSizer(self.runblocks_sizer)

    self.runblocks_sizer.Add(self.runblocks_list, 1, flag=wx.EXPAND)

    # Add panels to main sizer
    self.top_sizer.Add(self.button_panel,
                       flag=wx.LEFT, border=10)
    self.top_sizer.Add(self.runblocks_panel,
                       flag=wx.EXPAND | wx.RIGHT | wx.LEFT, border=10)
    self.main_sizer.Add(self.top_sizer,
                        flag=wx.EXPAND| wx.TOP | wx.BOTTOM, border=10)
    # Dialog control
    dialog_box = self.CreateSeparatedButtonSizer(wx.OK | wx.CANCEL)
    self.main_sizer.Add(dialog_box,
                   flag=wx.EXPAND | wx.ALL,
                   border=10)

    self.Layout()
    self.SetTitle('Select run blocks')

    # Button bindings
    self.Bind(wx.EVT_BUTTON, self.onOK, id=wx.ID_OK)

  def onOK(self, e):
    trial_rungroups = [t.id for t in self.db.get_trial_rungroups(self.trial.id, only_active=False)]
    trials = self.db.get_all_trials()

    # The selected run groups are processed as soon as they are on an active
    # trial, so ask first if that is a lot of jobs: the ones this selection
    # adds over what the trial's current run groups would submit anyway.
    if self.trial.active:
      from xfel.ui.db.job import predict_trial_jobs, job_count_delta
      selected = [(rg, rg.runs) for i, rg in enumerate(self.all_rungroups)
                  if self.runblocks_list.ctr.IsChecked(i)]
      current = [(rg, rg.runs) for rg in self.trial.rungroups]
      counts = job_count_delta(predict_trial_jobs(self.db, self.trial, rungroups=selected),
                               predict_trial_jobs(self.db, self.trial, rungroups=current))
      if not confirm_job_count(self, self.db, counts, 'Selecting these run blocks'):
        return

    for i, rungroup in enumerate(self.all_rungroups):
      if self.runblocks_list.ctr.IsChecked(i):
        if not rungroup.id in trial_rungroups:
          self.trial.add_rungroup(rungroup)
        rungroup.active = True
      else:
        if rungroup.id in trial_rungroups:
          self.trial.remove_rungroup(rungroup)
        if not any([rungroup.id in [rg.id for rg in t.rungroups] for t in trials]):
          rungroup.active = False

    e.Skip()

class TrialDialog(BaseDialog):
  def __init__(self, parent, db,
               new=True,
               trial=None,
               label_style='normal',
               content_style='normal',
               *args, **kwargs):

    self.db = db
    self.new = new
    self.trial = trial
    self.all_trials = db.get_all_trials()

    BaseDialog.__init__(self, parent,
                        label_style=label_style,
                        content_style=content_style,
                        size=(600, 600),
                        *args, **kwargs)

    if trial is None:
      trials = [t.trial for t in self.all_trials]
      if len(trials) == 0:
        trial_number = 0
      else:
        trial_number = max(trials) + 1
      d_min = 1.5
    else:
      trial_number = trial.trial
      d_min = trial.d_min if trial.d_min is not None else 1.5

    # Everything except the buttons lives in a scrolled body, so that the dialog
    # can be capped to the display on a small screen and the content scrolled
    # rather than cut off. The buttons stay on the dialog itself, where they
    # cannot be scrolled out of reach.
    self.scroll = ScrolledPanel(self)
    self.scroll_sizer = wx.BoxSizer(wx.VERTICAL)
    self.scroll.SetSizer(self.scroll_sizer)

    self.trial_info = gctr.TwoButtonCtrl(self.scroll,
                                         name='trial_info',
                                         label='Trial number:',
                                         label_size=(100, -1),
                                         label_style='normal',
                                         button1=True,
                                         button1_label='Import PHIL',
                                         button1_size=(120, -1),
                                         button2=True,
                                         button2_label='Edit PHIL' if new else 'Show PHIL',
                                         button2_size=(120, -1),
                                         value="{}".format(trial_number))
    self.trial_comment = gctr.TextButtonCtrl(self.scroll,
                                             name='trial_comment',
                                             label='Comment:',
                                             label_size=(100, -1),
                                             label_style='normal',
                                             ghost_button=False)

    self.overall_panel = wx.Panel(self.scroll)
    overall_box = wx.StaticBox(self.overall_panel, label='Overall parameters')
    self.overall_sizer = wx.StaticBoxSizer(overall_box)
    self.overall_panel.SetSizer(self.overall_sizer)

    self.chk_find_spots = wx.CheckBox(self.overall_panel,
                                      label='Find spots')
    self.chk_index = wx.CheckBox(self.overall_panel,
                                 label='Index')
    self.chk_integrate = wx.CheckBox(self.overall_panel,
                                     label='Integrate')
    self.min_spots = gctr.TextButtonCtrl(self.overall_panel,
                                         name='min_spots',
                                         label='Min spots',
                                         label_size=(-1, -1),
                                         label_style='normal',
                                         ghost_button=False)
    self.overall_ctrl_sizer = wx.FlexGridSizer(1, 4, 10, 20)
    self.overall_ctrl_sizer.Add(self.chk_find_spots, flag=wx.ALL, border=10)
    self.overall_ctrl_sizer.Add(self.chk_index, flag=wx.ALL, border=10)
    self.overall_ctrl_sizer.Add(self.chk_integrate, flag=wx.ALL, border=10)
    self.overall_ctrl_sizer.Add(self.min_spots, flag=wx.ALL, border=10)
    self.overall_sizer.Add(self.overall_ctrl_sizer)

    self.spotfinding_panel = wx.Panel(self.scroll)
    spotfinding_box = wx.StaticBox(self.spotfinding_panel, label='Spotfinding parameters')
    self.spotfinding_sizer = wx.StaticBoxSizer(spotfinding_box)
    self.spotfinding_panel.SetSizer(self.spotfinding_sizer)

    self.min_spot_size = gctr.TextButtonCtrl(self.spotfinding_panel,
                                             name='min_spot_size',
                                             label='Min spot size',
                                             label_size=(-1, -1),
                                             label_style='normal',
                                             ghost_button=False)
    self.max_spot_size = gctr.TextButtonCtrl(self.spotfinding_panel,
                                             name='max_spot_size',
                                             label='Max spot size',
                                             label_size=(-1, -1),
                                             label_style='normal',
                                             ghost_button=False)
    self.sigma_background = gctr.TextButtonCtrl(self.spotfinding_panel,
                                               name='sigma_background',
                                               label='Sigma background',
                                               label_size=(-1, -1),
                                               label_style='normal',
                                               ghost_button=False)
    self.sigma_strong = gctr.TextButtonCtrl(self.spotfinding_panel,
                                            name='sigma_strong',
                                            label='Sigma strong',
                                            label_size=(-1, -1),
                                            label_style='normal',
                                            ghost_button=False)
    self.global_threshold = gctr.TextButtonCtrl(self.spotfinding_panel,
                                                name='global_threshold',
                                                label='Global threshold',
                                                label_size=(-1, -1),
                                                label_style='normal',
                                                ghost_button=False)
    self.gain = gctr.TextButtonCtrl(self.spotfinding_panel,
                                    name='gain',
                                    label='Gain',
                                    label_size=(-1, -1),
                                    label_style='normal',
                                    ghost_button=False)
    self.kernel_size = gctr.TextButtonCtrl(self.spotfinding_panel,
                                          name='kernel_size',
                                          label='Kernel size',
                                          label_size=(-1, -1),
                                          label_style='normal',
                                          ghost_button=False)
    self.threshold_algorithm = gctr.ChoiceCtrl(self.spotfinding_panel,
                                               name='threshold_algorithm',
                                               label='Threshold algorithm:',
                                               label_size=(200, -1),
                                               label_style='normal',
                                               ctrl_size=(200, -1),
                                               choices=['dispersion', 'dispersion_extended', 'radial_profile'])

    self.spotfinding_ctrl_sizer = wx.FlexGridSizer(4, 2, 10, 10)
    self.spotfinding_ctrl_sizer.Add(self.min_spot_size, flag=wx.ALL, border=10)
    self.spotfinding_ctrl_sizer.Add(self.max_spot_size, flag=wx.ALL, border=10)
    self.spotfinding_ctrl_sizer.Add(self.sigma_background, flag=wx.ALL, border=10)
    self.spotfinding_ctrl_sizer.Add(self.sigma_strong, flag=wx.ALL, border=10)
    self.spotfinding_ctrl_sizer.Add(self.global_threshold, flag=wx.ALL, border=10)
    self.spotfinding_ctrl_sizer.Add(self.gain, flag=wx.ALL, border=10)
    self.spotfinding_ctrl_sizer.Add(self.kernel_size, flag=wx.ALL, border=10)
    self.spotfinding_ctrl_sizer.Add(self.threshold_algorithm, flag=wx.ALL, border=10)
    self.spotfinding_sizer.Add(self.spotfinding_ctrl_sizer)

    self.indexing_panel = wx.Panel(self.scroll)
    indexing_box = wx.StaticBox(self.indexing_panel, label='Indexing parameters')
    self.indexing_sizer = wx.StaticBoxSizer(indexing_box)
    self.indexing_panel.SetSizer(self.indexing_sizer)
    self.indexing_ctrl_sizer = wx.FlexGridSizer(4, 2, 10, 10)

    self.unit_cell = gctr.TextButtonCtrl(self.indexing_panel,
                                         name='unit_cell',
                                         label='Unit cell:',
                                         label_size=(100, -1),
                                         label_style='normal',
                                         ghost_button=False)
    self.space_group = gctr.TextButtonCtrl(self.indexing_panel,
                                           name='space_group',
                                           label='Space group:',
                                           label_size=(150, -1),
                                           label_style='normal',
                                           ghost_button=False)
    self.d_min_indexing = gctr.TextButtonCtrl(self.indexing_panel,
                                              name='d_min_indexing',
                                              label='d_min indexing:',
                                              label_size=(150, -1),
                                              label_style='normal',
                                              ghost_button=False)
    self.max_lattices = gctr.TextButtonCtrl(self.indexing_panel,
                                            name='max_lattices',
                                            label='Max lattices:',
                                            label_size=(150, -1),
                                            label_style='normal',
                                            ghost_button=False)
    self.chk_subsampling = wx.CheckBox(self.indexing_panel,
                                       label='Reflection subsampling')

    self.indexing_ctrl_sizer.Add(self.unit_cell, flag=wx.ALL, border=10)
    self.indexing_ctrl_sizer.Add(self.space_group, flag=wx.ALL, border=10)
    self.indexing_ctrl_sizer.Add(self.d_min_indexing, flag=wx.ALL, border=10)
    self.indexing_ctrl_sizer.Add(self.max_lattices, flag=wx.ALL, border=10)
    self.indexing_ctrl_sizer.Add(self.chk_subsampling, flag=wx.ALL, border=10)
    self.indexing_sizer.Add(self.indexing_ctrl_sizer)

    choices = [('None', None)] + \
              [('Trial {}'.format(t.trial), t.trial) for t in self.all_trials]
    self.copy_runblocks = gctr.ChoiceCtrl(self.scroll,
                                          name='copy_runblocks',
                                          label='Copy runblocks from',
                                          label_style='normal',
                                          label_size=(180, -1),
                                          ctrl_size=(80, -1),
                                          choices=choices)
    self.copy_runblocks.ctr.SetSelection(0)
    self.throttle = gctr.SpinCtrl(self.scroll,
                                  name='trial_throttle',
                                  label='Percent events processed:',
                                  label_size=(180, -1),
                                  label_style='normal',
                                  ctrl_size=(150, -1),
                                  ctrl_value='100',
                                  ctrl_min=1,
                                  ctrl_max=100)
    self.num_bins = gctr.SpinCtrl(self.scroll,
                                  name='trial_num_bins',
                                  label='Number of bins:',
                                  label_size=(180, -1),
                                  label_style='normal',
                                  ctrl_size=(150, -1),
                                  ctrl_value='20',
                                  ctrl_min=1,
                                  ctrl_max=100,
                                  ctrl_step=1)
    self.d_min = gctr.SpinCtrl(self.scroll,
                               name='trial_d_min',
                               label='High res. limit ({}):'
                               ''.format(u'\N{ANGSTROM SIGN}'.encode('utf-8')),
                               label_size=(180, -1),
                               label_style='normal',
                               ctrl_size=(150, -1),
                               ctrl_value=str(d_min),
                               ctrl_min=0.1,
                               ctrl_max=100,
                               ctrl_step=0.1,
                               ctrl_digits=1)

    self.option_sizer = wx.FlexGridSizer(3, 2, 10, 20)
    self.option_sizer.AddMany([(self.copy_runblocks),
                               (0, 0),
                               (self.throttle),
                               (0, 0),
                               (self.num_bins),
                               (self.d_min)])

    self.scroll_sizer.Add(self.trial_info,
                        flag=wx.EXPAND | wx.TOP | wx.LEFT | wx.RIGHT,
                        border=10)
    self.scroll_sizer.Add(self.trial_comment,
                        flag=wx.EXPAND | wx.TOP | wx.LEFT | wx.RIGHT,
                        border=10)
    self.scroll_sizer.Add(self.overall_panel, flag=wx.EXPAND | wx.ALL, border=10)
    self.scroll_sizer.Add(self.spotfinding_panel, flag=wx.EXPAND | wx.ALL, border=10)
    self.scroll_sizer.Add(self.indexing_panel, flag=wx.EXPAND | wx.ALL, border=10)
    self.scroll_sizer.Add(self.option_sizer, flag=wx.EXPAND | wx.ALL, border=10)


    # Dialog control
    if self.new:
      dialog_box = self.CreateSeparatedButtonSizer(wx.OK | wx.CANCEL)
    else:
      dialog_box = self.CreateSeparatedButtonSizer(wx.OK)
    self.main_sizer.Add(self.scroll, 1, flag=wx.EXPAND | wx.ALL, border=5)
    self.main_sizer.Add(dialog_box,
                        flag=wx.EXPAND | wx.ALL,
                        border=10)

    self.Layout()

    if self.new:
      self.SetTitle('New Trial Settings')

      # If previous trials exist, propagate previous settings from them
      if len(self.all_trials) > 0:
        self.last_trial = self.all_trials[-1]
        target_phil_str = self.last_trial.target_phil_str
        self.trial_comment.ctr.SetValue(str(self.last_trial.comment))
        process_percent = self.last_trial.process_percent

      else:
        target_phil_str = ''
        process_percent = 100

    else:
      self.SetTitle('Trial {}'.format(self.trial.trial))
      target_phil_str = self.trial.target_phil_str
      self.trial_comment.ctr.SetValue(str(self.trial.comment))
      process_percent = self.trial.process_percent

      # Disable controls for viewing
      self.trial_info.button1.Disable()
      self.trial_info.ctr.SetEditable(False)
      self.copy_runblocks.Hide()
      self.throttle.ctr.Disable()
      self.num_bins.ctr.Disable()
      self.d_min.ctr.Disable()

    if target_phil_str is None:
      target_phil_str = ""
    if process_percent is None:
      process_percent = 100

    dispatcher = self.db.params.dispatcher
    from xfel.ui import load_phil_scope_from_dispatcher
    self.phil_scope = load_phil_scope_from_dispatcher(dispatcher)
    self.working_phil_scope = self.phil_scope.fetch(parse(target_phil_str))

    self.sync_controls()

    self.throttle.ctr.SetValue(process_percent)

    # Bindings
    # An unsized ScrolledPanel reports a tiny best size, which would collapse the
    # dialog on Fit(). Give it the size its content wants, so the dialog's
    # natural size is what it was before the body became scrollable, and let
    # fit_to_screen cap it from there.
    self.scroll.SetMinSize(self.scroll_sizer.CalcMin())
    self.scroll.SetupScrolling(scrollToTop=True)

    self.Bind(wx.EVT_BUTTON, self.onBrowse, self.trial_info.button1)
    self.Bind(wx.EVT_BUTTON, self.onEdit, self.trial_info.button2)
    self.Bind(wx.EVT_BUTTON, self.onOK, id=wx.ID_OK)

  def sync_controls(self):
    def set_value(control, value):
      # use for parameters that could be None
      if value is None:
        control.SetValue("")
      else:
        control.SetValue(str(value))

    params = self.working_phil_scope.extract()
    self.chk_find_spots.SetValue(params.dispatch.find_spots)
    self.chk_index.SetValue(params.dispatch.index)
    self.chk_integrate.SetValue(params.dispatch.integrate)
    set_value(self.min_spots.ctr, params.dispatch.hit_finder.minimum_number_of_reflections)

    self.max_spot_size.ctr.SetValue(str(params.spotfinder.filter.max_spot_size))
    self.threshold_algorithm.ctr.SetSelection(self.threshold_algorithm.ctr.GetStrings().index(params.spotfinder.threshold.algorithm))
    self.kernel_size.ctr.SetValue(" ".join(str(k) for k in params.spotfinder.threshold.dispersion.kernel_size))

    # Gain drives the spotfinder and the integration multiplier together. Prefer
    # the spotfinder value; fall back to the integration one only when it is away
    # from its default of 1, so a trial that never set a gain still shows an empty
    # box rather than a 1 that would then be written back as a real gain.
    gain = params.spotfinder.threshold.dispersion.gain
    if gain is None:
      detector_gain = params.integration.summation.detector_gain
      if detector_gain is not None and detector_gain != 1:
        gain = detector_gain
    set_value(self.gain.ctr, gain)
    set_value(self.min_spot_size.ctr, params.spotfinder.filter.min_spot_size)
    set_value(self.sigma_background.ctr, params.spotfinder.threshold.dispersion.sigma_background)
    set_value(self.sigma_strong.ctr, params.spotfinder.threshold.dispersion.sigma_strong)
    set_value(self.global_threshold.ctr, params.spotfinder.threshold.dispersion.global_threshold)

    if params.indexing.known_symmetry.unit_cell:
      self.unit_cell.ctr.SetValue(str(params.indexing.known_symmetry.unit_cell).strip('()'))
    else:
      self.unit_cell.ctr.SetValue("")
    if params.indexing.known_symmetry.space_group:
      self.space_group.ctr.SetValue(str(params.indexing.known_symmetry.space_group))
    else:
      self.space_group.ctr.SetValue("")

    set_value(self.d_min_indexing.ctr, params.indexing.refinement_protocol.d_min_start)
    set_value(self.max_lattices.ctr, params.indexing.multiple_lattice_search.max_lattices)

    self.chk_subsampling.SetValue(params.indexing.stills.reflection_subsampling.enable)

  def sync_phil_scope(self):
    def str_or_none(control):
      return control.GetValue() if control.GetValue() else "None"

    # The gain is a property of the detector, so it applies to spotfinding and to
    # integration alike, and dials reads whichever of the two is set (see the
    # gain mismatch check in dials stills_process). The two differ in what an
    # unset gain means: the spotfinder falls back to the gain from the format
    # class, written as None, whereas the integration multiplier has no such
    # option and takes its default of 1. Integration only reads it when it runs,
    # so leave the parameter alone unless integration is switched on.
    integration_phil = ""
    if self.chk_integrate.GetValue():
      integration_phil = f"""
    integration {{
      summation {{
        detector_gain = {self.gain.ctr.GetValue() or 1}
      }}
    }}"""

    trial_phil = f"""
    dispatch {{
      find_spots = {self.chk_find_spots.GetValue()}
      index = {self.chk_index.GetValue()}
      integrate = {self.chk_integrate.GetValue()}
      hit_finder {{
        minimum_number_of_reflections = {str_or_none(self.min_spots.ctr)}
      }}
    }}
    spotfinder {{
      filter {{
        min_spot_size = {str_or_none(self.min_spot_size.ctr)}
        max_spot_size = {str_or_none(self.max_spot_size.ctr)}
      }}
      threshold {{
        algorithm = {self.threshold_algorithm.ctr.GetString(self.threshold_algorithm.ctr.GetSelection())}
        dispersion {{
          gain = {str_or_none(self.gain.ctr)}
          kernel_size = {self.kernel_size.ctr.GetValue()}
          sigma_background = {str_or_none(self.sigma_background.ctr)}
          sigma_strong = {str_or_none(self.sigma_strong.ctr)}
          global_threshold = {str_or_none(self.global_threshold.ctr)}
        }}
      }}
    }}
    indexing {{
      known_symmetry {{
        unit_cell = {str_or_none(self.unit_cell.ctr)}
        space_group = {str_or_none(self.space_group.ctr)}
      }}
      refinement_protocol {{
        d_min_start = {str_or_none(self.d_min_indexing.ctr)}
      }}
      multiple_lattice_search {{
        max_lattices = {str_or_none(self.max_lattices.ctr)}
      }}
      stills {{
        reflection_subsampling {{
          enable = {self.chk_subsampling.GetValue()}
        }}
      }}
    }}{integration_phil}
    """
    params, msg = self.parse_trial_phil(trial_phil)

    if msg is None:
      unit_cell = params.indexing.known_symmetry.unit_cell
      space_group = params.indexing.known_symmetry.space_group
      if unit_cell and space_group:
        if space_group.group().is_compatible_unit_cell(unit_cell, absolute_angle_tolerance=0.1):
          return True
        else:
          msg = "Unit cell is incompatible with space group"
      else:
        return True

    msg += '\nFix the parameters and try again'
    msgdlg = wx.MessageDialog(self,
                              message=msg,
                              caption='Warning',
                              style=wx.OK |  wx.ICON_EXCLAMATION)
    msgdlg.ShowModal()
    return False

  def onBrowse(self, e):
    ''' Open dialog for selecting PHIL file '''

    load_dlg = wx.FileDialog(self,
                             message="Load PHIL file",
                             defaultDir=os.curdir,
                             defaultFile="*.phil",
                             wildcard="*.phil",
                             style=wx.FD_OPEN | wx.FD_FILE_MUST_EXIST,
                             )
    if load_dlg.ShowModal() == wx.ID_OK:
      target_file = load_dlg.GetPaths()[0]
      with open(target_file, 'r') as phil_file:
        phil_file_contents = phil_file.read()
      _, msg = self.parse_trial_phil(phil_file_contents)

      if msg is None:
        self.sync_controls()
      else:
        msg += '\nFix the parameters in the file and reload'
        msgdlg = wx.MessageDialog(self,
                                  message=msg,
                                  caption='Warning',
                                  style=wx.OK |  wx.ICON_EXCLAMATION)
        msgdlg.ShowModal()

    load_dlg.Destroy()

  def onEdit(self, e):
    if self.new and not self.sync_phil_scope():
      return
    edit_phil_dlg = EditPhilDialog(self,
                                   db=self.db,
                                   read_only=not self.new,
                                   phil_scope=self.phil_scope,
                                   working_phil_scope=self.working_phil_scope)
    edit_phil_dlg.Fit()

    if edit_phil_dlg.ShowModal() == wx.ID_OK:
      _, msg = self.parse_trial_phil(edit_phil_dlg.phil_box.GetValue())
      if msg is None:
        self.sync_controls()

  def parse_trial_phil(self, target_phil_str):
    # Parameter validation
    params = None
    msg = None
    try:
      working_phil_scope, unused = self.working_phil_scope.fetch(parse(target_phil_str), track_unused_definitions = True)
    except Exception as e:
      msg = '\nParameters incompatible with %s dispatcher:\n%s\n' % (self.db.params.dispatcher, str(e))
    else:
      if len(unused) > 0:
        msg = [str(item) for item in unused]
        msg = '\n'.join(['  %s' % line for line in msg])
        msg = 'The following definitions were not recognized:\n%s\n' % msg

      try:
        params = working_phil_scope.extract()
      except Exception as e:
        if msg is None: msg = ""
        msg += '\nOne or more values could not be parsed:\n%s\n' % str(e)
      else:
        self.working_phil_scope = working_phil_scope
    return params, msg

  def onOK(self, e):
    if self.new:
      if not self.sync_phil_scope():
        return
      target_phil_str = self.phil_scope.fetch_diff(self.working_phil_scope).as_str()

      comment = self.trial_comment.ctr.GetValue()
      process_percent = int(self.throttle.ctr.GetValue())
      d_min = float(self.d_min.ctr.GetValue())
      n_bins = int(self.num_bins.ctr.GetValue())
      if process_percent == 100:
        process_percent = None

      if self.trial is None:
        self.db.create_trial(
          trial = int(self.trial_info.ctr.GetValue()),
          active = False,
          target_phil_str = target_phil_str,
          comment = comment,
          process_percent = process_percent,
          d_min = d_min,
          n_bins = n_bins)
        self.trial = self.db.get_trial(trial_number=int(self.trial_info.ctr.GetValue()))

        template_trial_number = self.copy_runblocks.ctr.GetClientData(
          self.copy_runblocks.ctr.GetSelection())

        if template_trial_number is not None:
          template_trial = self.db.get_trial(trial_number=template_trial_number)
          for block in template_trial.rungroups:
            self.trial.add_rungroup(block)

      else:
        self.trial.target_phil_str = target_phil_str
        self.trial.comment = comment
    else:
      if self.trial.comment != self.trial_comment.ctr.GetValue():
        self.trial.comment = self.trial_comment.ctr.GetValue()
    e.Skip()

class EditPhilDialog(BaseDialog):
  def __init__(self, parent, db,
               read_only=False,
               phil_scope=None,
               working_phil_scope=None,
               label_style='normal',
               content_style='normal',
               *args, **kwargs):

    self.db = db
    self.read_only = read_only
    self.phil_scope = phil_scope
    self.working_phil_scope = working_phil_scope

    BaseDialog.__init__(self, parent,
                        label_style=label_style,
                        content_style=content_style,
                        size=(600, 600),
                        *args, **kwargs)

    self.phil_box = gctr.RichTextCtrl(self, style=wx.VSCROLL, size=(400, 400))

    self.main_sizer.Add(self.phil_box, 1,
                        flag=wx.EXPAND | wx.TOP | wx.LEFT | wx.RIGHT,
                        border=10)

    # Dialog control
    if self.read_only:
      dialog_box = self.CreateSeparatedButtonSizer(wx.OK)
    else:
      dialog_box = self.CreateSeparatedButtonSizer(wx.OK | wx.CANCEL)

    self.main_sizer.Add(dialog_box,
                        flag=wx.EXPAND | wx.ALL,
                        border=10)

    self.Layout()

    self.SetTitle('Settings')
    if self.read_only:
      # Disable controls for viewing
      self.phil_box.SetEditable(False)

    self.phil_box.SetValue(phil_scope.fetch_diff(working_phil_scope).as_str())

    # Bindings
    self.Bind(wx.EVT_BUTTON, self.onOK, id=wx.ID_OK)

  def parse_trial_phil(self, target_phil_str):
    # Parameter validation
    params = None
    msg = None
    try:
      working_phil_scope, unused = self.working_phil_scope.fetch(parse(target_phil_str), track_unused_definitions = True)
    except Exception as e:
      msg = '\nParameters incompatible with %s dispatcher:\n%s\n' % (self.db.params.dispatcher, str(e))
    else:
      if len(unused) > 0:
        msg = [str(item) for item in unused]
        msg = '\n'.join(['  %s' % line for line in msg])
        msg = 'The following definitions were not recognized:\n%s\n' % msg

      try:
        params = working_phil_scope.extract()
      except Exception as e:
        if msg is None: msg = ""
        msg += '\nOne or more values could not be parsed:\n%s\n' % str(e)
      else:
        self.working_phil_scope = working_phil_scope
    return params, msg

  def onOK(self, e):
    if not self.read_only:
      target_phil_str = self.phil_box.GetValue()
      _, msg = self.parse_trial_phil(target_phil_str)

      if msg is not None:
        msg += '\nFix the parameters and press OK again'
        msgdlg = wx.MessageDialog(self,
                                  message=msg,
                                  caption='Warning',
                                  style=wx.OK |  wx.ICON_EXCLAMATION)
        msgdlg.ShowModal()
        return
    e.Skip()

# ---------------------------------------------------------------------------
# Dataset pipeline dialog
#
# A dataset is (still) composed of an ordered list of Task rows. Rather than
# forcing the user to hand-assemble those tasks one raw-PHIL dialog at a time,
# the DatasetDialog below presents the whole pipeline at once: identity + run
# selection (single trial + tags) + a small set of shared parameters + a stack
# of pipeline "stages". Each stage maps to one Task and exposes a handful of
# friendly controls, with a per-stage "Edit PHIL" escape hatch (mirroring the
# TrialDialog pattern) for the guts. On save the dialog creates/updates the
# underlying Task rows and assigns their pipeline order via dataset_task.sequence
# so submit_all_jobs (which chains strictly by task order) is unaffected.
#
# The friendly-control values, plus the shared parameters, are the source of
# truth for the parameters they map. Everything else (dispatch.step_list,
# filter.algorithm, and anything the user adds through Edit PHIL) rides along in
# each stage's working_phil_scope and is preserved via fetch_diff, so hand
# authored datasets round-trip losslessly.
# ---------------------------------------------------------------------------

DATASET_STAGE_LABELS = {
  'indexing'            : 'Indexing',
  'ensemble_refinement' : 'Ensemble refinement',
  'scaling'             : 'Scaling',
  'merging'             : 'Merging',
  'phenix'              : 'Phenix',
}

# Default non-default parameters for a brand new stage (from phil/new/*). These
# seed the friendly controls (and carry the fixed dispatch.step_list etc.).
DATASET_SHARED_MODEL_DEFAULT = '/global/cfs/cdirs/m5149/als_2026_06/pdb/8P1C.pdb'

DATASET_ENSEMBLE_DEFAULT_PHIL = """
time_varying_refinement.pre_split = True
reintegration.integration.recruitment.expand_nave_parameters = True
"""

DATASET_SCALING_DEFAULT_PHIL = """
dispatch.step_list = input balance model_scaling modify filter scale postrefine statistics_unitcell statistics_beam model_statistics statistics_resolution
filter.outlier.min_corr = -1
filter.algorithm = unit_cell
filter.unit_cell.value.relative_length_tolerance = 0.1
select.algorithm = significance_filter
select.significance_filter.sigma = 0.1
scaling.model = None
scaling.resolution_scalar = 0.96
merging.d_min = 1.5
merging.merge_anomalous = True
statistics.n_bins = 20
output.save_experiments_and_reflections = True
"""

DATASET_MERGING_DEFAULT_PHIL = """
dispatch.step_list = input model_scaling statistics_unitcell statistics_beam model_statistics statistics_resolution group errors_merge statistics_intensity merge statistics_intensity_cxi
scaling.model = None
scaling.resolution_scalar = 0.96
statistics.n_bins = 20
merging.d_min = 1.5
merging.merge_anomalous = True
"""

DATASET_PHENIX_TEMPLATE = """phenix.command <PREVIOUS_TASK_MTZ>
# The first line above is the command to run (edit it). These keywords are
# substituted at runtime: <PREVIOUS_TASK_MTZ>, <DATASET_NAME>, <DATASET_VERSION>.
# Add any PHIL parameters for the command on the lines below.
"""

DATASET_STAGE_DEFAULT_PHIL = {
  'ensemble_refinement' : DATASET_ENSEMBLE_DEFAULT_PHIL,
  'scaling'             : DATASET_SCALING_DEFAULT_PHIL,
  'merging'             : DATASET_MERGING_DEFAULT_PHIL,
}


def get_trial_symmetry(db, trial):
  ''' Return (unit_cell_str, space_group_str) from a trial's known symmetry, or
      (None, None) if unavailable. Shared by the dataset dialog and wizard. '''
  if trial is None or not trial.target_phil_str:
    return None, None
  try:
    from xfel.ui import load_phil_scope_from_dispatcher
    phil_scope = load_phil_scope_from_dispatcher(db.params.dispatcher)
    params = phil_scope.fetch(parse(trial.target_phil_str)).extract()
    uc = params.indexing.known_symmetry.unit_cell
    sg = params.indexing.known_symmetry.space_group
    return (str(uc).strip('()') if uc else None,
            str(sg) if sg else None)
  except Exception:
    return None, None


def reference_model_symmetry(path):
  ''' Return the crystal.symmetry of a reference model file, or None if the
      file cannot be read. Accepts what cctbx.xfel.merge accepts as
      scaling.model: a PDB or mmCIF model (CRYST1 / cell items), or an MTZ or
      structure factor CIF (header symmetry). '''
  try:
    p = str(path or '').strip()
    if not p or not os.path.exists(p):
      return None
    low = p.lower()
    if low.endswith('.mtz') or low.endswith('sf.cif'):
      from iotbx import reflection_file_reader
      arrays = reflection_file_reader.any_reflection_file(file_name=p).as_miller_arrays()
      return arrays[0].crystal_symmetry() if arrays else None
    import iotbx.pdb
    return iotbx.pdb.input(file_name=p).crystal_symmetry()
  except Exception:
    return None


def trial_reference_symmetry_mismatch(db, trial, model_path,
                                      relative_length_tolerance=0.1,
                                      absolute_angle_tolerance=2.0):
  ''' Return a message when the trial's known symmetry would not survive
      merging against the reference model, or None when it would (or when
      nothing can be judged, e.g. the model file cannot be read).

      Mirrors the merge's unit cell filter, which takes its target from the
      reference model and rejects every experiment whose Patterson group differs
      from the target's or whose cell is not similar to it within the filter
      tolerances (filter.unit_cell.value). A trial indexed in the wrong space
      group, or without a known symmetry at all, is rejected wholesale by that
      filter, so a dataset built on it runs to completion with no data. The
      check reads the trial's indexing parameters, as the pipeline does, not the
      indexed experiments themselves. '''
  from cctbx import sgtbx, uctbx
  model = reference_model_symmetry(model_path)
  if model is None or model.space_group() is None or model.unit_cell() is None:
    return None
  model_pg = model.space_group().build_derived_patterson_group().info()
  model_desc = '%s, cell %s' % (model.space_group_info(), model.unit_cell())
  try:
    uc_str, sg_str = get_trial_symmetry(db, trial)
    trial_uc = uctbx.unit_cell(uc_str) if uc_str else None
    trial_sg = sgtbx.space_group_info(sg_str) if sg_str else None
  except Exception:
    return None
  trial_no = getattr(trial, 'trial', '?')
  if trial_sg is None:
    return ('Trial %s has no known space group in its indexing parameters, so '
            'its lattices carry P1 symmetry.\nThe reference model is %s.\n'
            'Merging filters experiments against the reference and would '
            'reject every image.' % (trial_no, model_desc))
  trial_pg = trial_sg.group().build_derived_patterson_group().info()
  if trial_pg.symbol_and_number() != model_pg.symbol_and_number():
    return ('Trial %s was indexed in %s (Laue group %s).\nThe reference model '
            'is %s (Laue group %s).\nMerging filters experiments against the '
            'reference and would reject every image.'
            % (trial_no, trial_sg, trial_pg, model_desc, model_pg))
  if trial_uc is not None and not trial_uc.is_similar_to(
      model.unit_cell(), relative_length_tolerance=relative_length_tolerance,
      absolute_angle_tolerance=absolute_angle_tolerance):
    return ('Trial %s was indexed with cell %s.\nThe reference model is %s.\n'
            'The cells differ by more than the merge filter allows (%g relative '
            'in length, %g degrees in angle), so merging would reject most or '
            'all images.' % (trial_no, trial_uc, model_desc,
                             relative_length_tolerance, absolute_angle_tolerance))
  return None


# Tolerance in degrees when asking whether the unit cell metric supports a higher
# symmetry than the space group does (the Le Page delta). This matches the
# default that cosym itself uses, dials lattice_symmetry_max_delta, so that the
# ambiguity reported here is the one cosym will go on to find. A cell with strong
# pseudo-symmetry can be flagged at this tolerance, so what this feeds is a
# suggestion to the user, never a silent decision.
LATTICE_SYMMETRY_MAX_DELTA = 5.0

IndexingAmbiguity = collections.namedtuple(
  'IndexingAmbiguity', ['n_cosets', 'space_group', 'max_delta', 'lattice_symmetry'])

def get_trial_indexing_ambiguity(db, trial, max_delta=LATTICE_SYMMETRY_MAX_DELTA):
  ''' Report whether the trial's symmetry has an indexing ambiguity, as an
      IndexingAmbiguity(n_cosets, space_group, max_delta, lattice_symmetry).

      max_delta is how far the cell actually is from the lattice symmetry that
      produced the count, in degrees, and it is the number that says how much to
      trust it. Zero means the metric symmetry is exact and the ambiguity is a
      certainty. A non-zero value means the cell is only pseudo-symmetric and the
      count is an inference from the tolerance: a cell 1.5 degrees from hexagonal
      reports six indexing modes at the default tolerance, two at a tolerance of
      one degree, and none below that. Which is right depends on whether indexing
      actually spread the images across those settings, which the cell cannot
      say, so report the deviation alongside the count and let the user judge.

      An ambiguity exists when the lattice metric supports more symmetry than the
      space group has, so a lattice can be indexed in more than one way and only
      the intensities can tell the settings apart. The number of ways is the
      number of cosets of the crystal point group in the lattice point group, and
      it is what modify.cosym wants for its number of dimensions. The symmorphic
      group in the same point group, keeping the centring, is what it wants for
      modify.cosym.space_group.

      n_cosets is 1 with everything else None when there is no ambiguity, and
      also when the trial has no known symmetry or anything else goes wrong, so
      that callers treat an unanswerable question the same as "no ambiguity" and
      simply do not offer cosym. '''
  no_ambiguity = IndexingAmbiguity(1, None, None, None)
  if trial is None or not trial.target_phil_str:
    return no_ambiguity
  try:
    from xfel.ui import load_phil_scope_from_dispatcher
    from cctbx import crystal, sgtbx
    from cctbx.sgtbx import cosets
    from cctbx.sgtbx.lattice_symmetry import group as lattice_group, find_max_delta

    phil_scope = load_phil_scope_from_dispatcher(db.params.dispatcher)
    params = phil_scope.fetch(parse(trial.target_phil_str)).extract()
    unit_cell = params.indexing.known_symmetry.unit_cell
    space_group = params.indexing.known_symmetry.space_group
    if unit_cell is None or space_group is None:
      return no_ambiguity
    space_group = space_group.group()

    # Count the cosets in the minimum cell, where the lattice group and the
    # space group share a basis.
    symmetry = crystal.symmetry(unit_cell=unit_cell, space_group=space_group)
    minimum = symmetry.change_basis(symmetry.change_of_basis_op_to_minimum_cell())
    lattice = lattice_group(minimum.unit_cell(), max_delta=max_delta)
    crystal_pg = minimum.space_group().build_derived_point_group()
    n_cosets = len(cosets.left_decomposition(lattice.build_derived_point_group(),
                                             crystal_pg).partitions)
    if n_cosets <= 1:
      return no_ambiguity
    delta = find_max_delta(reduced_cell=minimum.unit_cell(), space_group=lattice)
    lattice_symbol = str(sgtbx.space_group_info(group=lattice)).split('(')[0].strip()

    # The symmorphic group is quoted in the input setting, not the minimum cell.
    # Note build_derived_point_group() drops the centring, which would turn R 3
    # into P 3, so put the conventional centring back.
    symmorphic = sgtbx.space_group(space_group.build_derived_point_group())
    symmorphic.expand_conventional_centring_type(
      space_group.conventional_centring_type_symbol())
    return IndexingAmbiguity(n_cosets, str(sgtbx.space_group_info(group=symmorphic)),
                             delta, lattice_symbol)
  except Exception:
    return no_ambiguity


def apply_cosym_to_step_list(task_type, step_list, mark0=True):
  ''' Return step_list rewritten for an unresolved indexing ambiguity.

      Scaling only prepares the data: until the ambiguity is broken, scaling and
      postrefining against the model are not meaningful, so those steps come out.
      Merging then runs modify_cosym to break it and, in a mark0 merge, scales
      and postrefines against the reference once it has. A mark1 merge has no
      reference: the scale and postrefine workers are no-ops under mark1, and
      cosym's result cannot be anchored to anything, so merging gains only
      modify_cosym and averages the mutually aligned patterns as they are.
      Derived from the list passed in rather than hardcoded, so the stage
      defaults stay the single source of truth. '''
  steps = list(step_list or [])
  if 'modify_cosym' in steps:
    return steps                      # already a cosym step list, leave it alone
  if task_type == 'scaling':
    return [step for step in steps if step not in ('scale', 'postrefine')]
  if task_type == 'merging':
    rewritten = []
    for step in steps:
      rewritten.append(step)
      if step == 'model_scaling':
        rewritten.append('modify_cosym')
        if mark0:
          rewritten.extend(['scale', 'postrefine'])
    return rewritten
  return steps


# The cosym settings the worker's README prescribes for stills (xfel/merging/
# application/modify/README.md), in place of the dials defaults they override.
# The dials defaults suit rotation data and defeat the stills case: d_min=Auto
# picks the resolution where pooled I/sigma exceeds 4 and CC1/2 exceeds 0.6,
# which on sparse stills falls to low resolution and discards most of the
# reflections two images could have in common, and ml_iso normalisation fits a
# Wilson scale and B to each image's thousand-odd partial intensities, which is
# noise. The symptom of either is an embedding plot that is one blob instead of
# two clusters, after which the composite-tranche consensus vote drops most of
# the images. min_reflections is the README's per-image floor. The resolution
# limit itself is the dataset's shared high resolution limit, since the README
# wants the outermost resolution that still carries real signal and the scaling
# task has already cut the data there.
COSYM_STILLS_PHIL = """
modify.cosym.normalisation = None
modify.cosym.min_reflections = 15
"""


def scaling_filter_tolerances(phil_scope):
  ''' Return (relative_length_tolerance, absolute_angle_tolerance) of the unit
      cell filter in a scaling stage's scope, or (None, None) if unreadable.

      cosym reduces every lattice in a tranche to a common minimum cell, and
      does so with one shared operator only while every cell is within its own
      tolerances of the tranche median (dials defaults: 5% in length, 2 degrees
      in angle). A lattice outside them switches the tranche to per-lattice
      operators, which can then differ for lattices on either side of a
      pseudo-symmetric metric, and the merging worker refuses to continue. The
      scaling stage's unit cell filter is what decides how far from the target
      cell a lattice may be and still reach merging, so its tolerances are the
      ones cosym should reduce with. '''
  try:
    value = phil_scope.extract().filter.unit_cell.value
    return value.relative_length_tolerance, value.absolute_angle_tolerance
  except Exception:
    return None, None


def get_trial_integration_phil(db, trial):
  ''' Return the trial's integration parameters, re-expressed under the
      reintegration scope, or "" if the trial sets none. Ensemble refinement
      re-integrates the images as a sub step, so it should integrate them the way
      the trial did; the gain in particular scales the integrated intensity
      variances, and a mismatch silently changes the sigmas that reach merging. '''
  if trial is None or not trial.target_phil_str:
    return ""
  try:
    from xfel.ui import load_phil_scope_from_dispatcher
    phil_scope = load_phil_scope_from_dispatcher(db.params.dispatcher)
    diff = phil_scope.fetch_diff(phil_scope.fetch(parse(trial.target_phil_str)))
    integration = diff.get('integration').as_str()
  except Exception:
    return ""
  if not integration.strip():
    return ""
  return "reintegration {\n%s}\n" % integration


def confirm_job_count(parent, db, counts, action):
  ''' Ask before an action that would submit at least job_count_warning jobs.
      counts is predict_dataset_jobs' result; action completes "<action> will
      submit about N jobs". Returns True to go ahead. '''
  limit = db.params.job_count_warning
  total = sum(counts.values())
  if limit is None or total < limit:
    return True
  lines = '\n'.join('    %s: %d' % (DATASET_STAGE_LABELS.get(t, t), n)
                    for t, n in counts.items() if n)
  msg = ('%s will submit about %d jobs:\n%s\n\n'
         'Global stages are counted once; how the local jobs finish may add '
         'more. Go ahead?' % (action, total, lines))
  msg_dlg = wx.MessageDialog(parent, message=msg, caption='Many jobs',
                             style=wx.YES_NO | wx.NO_DEFAULT | wx.ICON_WARNING)
  result = msg_dlg.ShowModal()
  msg_dlg.Destroy()
  return result == wx.ID_YES


class DatasetStagePanel(wx.Panel):
  ''' One pipeline stage. Holds friendly controls for its task type plus (for
      PHIL-backed types) a working_phil_scope and an Edit PHIL button. The
      task the stage was loaded from, if any, only seeds the controls: on OK
      the dialog resolves each stage's parameters to a task afresh. '''

  def __init__(self, parent, dialog, task_type,
               task=None, enabled=True, removable=False):
    wx.Panel.__init__(self, parent)
    from xfel.ui.db.task import Task, task_scope, task_types as _task_types

    self.dialog = dialog
    self.db = dialog.db
    self.task_type = task_type
    self.task = task
    self.removable = removable
    self.scope = task_scope[_task_types.index(task_type)]
    self.toggle_ctrls = []

    box = wx.StaticBox(self, label=DATASET_STAGE_LABELS.get(task_type, task_type))
    self.sizer = wx.StaticBoxSizer(box, wx.VERTICAL)
    self.SetSizer(self.sizer)

    # Header: include checkbox (+ Edit PHIL / Remove buttons)
    header = wx.BoxSizer(wx.HORIZONTAL)
    if task_type == 'indexing':
      self.enable_chk = None
    else:
      chk_panel, self.enable_chk = self._shielded(
        lambda p: wx.CheckBox(p, label='Include this stage'))
      self.enable_chk.SetValue(enabled)
      self.enable_chk.SetToolTip(tooltips.get('enable_chk'))
      header.Add(chk_panel, flag=wx.ALL | wx.ALIGN_CENTER_VERTICAL, border=5)
      self.Bind(wx.EVT_CHECKBOX, lambda e: self._update_enabled_state(), self.enable_chk)
    header.AddStretchSpacer()

    self.btn_edit = None
    if task_type not in ('indexing', 'phenix'):
      self.btn_edit = gctr.Button(self, label='Edit PHIL', size=(110, -1))
      header.Add(self.btn_edit, flag=wx.ALL, border=5)
      self.Bind(wx.EVT_BUTTON, self.onEditPhil, self.btn_edit)
    self.btn_import = None
    if task_type == 'merging':
      self.import_txt = wx.StaticText(self, label='')
      header.Add(self.import_txt, flag=wx.ALL | wx.ALIGN_CENTER_VERTICAL, border=5)
      self.btn_import = gctr.Button(self, name='dataset_import_data', label='Import data...', size=(130, -1))
      header.Add(self.btn_import, flag=wx.ALL, border=5)
      self.Bind(wx.EVT_BUTTON, self.onImportData, self.btn_import)
    if removable:
      self.btn_remove = gctr.Button(self, label='Remove', size=(90, -1))
      header.Add(self.btn_remove, flag=wx.ALL, border=5)
      self.Bind(wx.EVT_BUTTON, self.onRemove, self.btn_remove)
    self.sizer.Add(header, flag=wx.EXPAND)

    # PHIL scope (skip for indexing, which inherits the trial, and phenix, which
    # is raw text with no dispatcher scope).
    self.phil_scope = None
    self.working_phil_scope = None
    if task_type not in ('indexing', 'phenix'):
      _, self.phil_scope = Task.get_phil_scope(self.db, task_type)
      default_seed = DATASET_STAGE_DEFAULT_PHIL.get(task_type, "")
      if task is not None and task.parameters:
        seed = task.parameters
      else:
        seed = default_seed
      try:
        self.working_phil_scope = self.phil_scope.fetch(parse(seed))
      except Exception:
        # Stored parameters may be corrupt: a long "strings"-type value (e.g.
        # dispatch.step_list) is emitted by as_str() with a backslash
        # line-continuation, and the DB round-trip (db_proxy uses string
        # interpolation, so MySQL treats "\" as an escape char) can eat the
        # backslash, leaving a bare continuation line that fails to parse.
        # Repair by rejoining continuation lines onto the previous line; if that
        # still fails, fall back to the stage defaults so the dialog opens
        # instead of crashing.
        try:
          self.working_phil_scope = self.phil_scope.fetch(
            parse(_repair_phil_str(seed)))
        except Exception:
          self.working_phil_scope = self.phil_scope.fetch(parse(default_seed))

    self.body = wx.BoxSizer(wx.VERTICAL)
    self.sizer.Add(self.body, flag=wx.EXPAND | wx.ALL, border=5)
    self._build_controls()
    self.sync_controls()
    self.show_input_paths()
    self._update_enabled_state()

  # -- input paths from other projects ---------------------------------------
  # The merging stage's parameters may carry input.path entries, on top of the
  # ones the merging job writes for the dataset's own runs. They are plain
  # parameters: copied in once by Import data, and not tracked after that.
  def input_paths(self):
    ''' The input.path entries in working_phil_scope '''
    try:
      paths = self.working_phil_scope.extract().input.path
    except Exception:
      return []
    return [p for p in paths if p is not None]

  def set_input_paths(self, paths):
    ''' Make paths the input.path entries of working_phil_scope. Fetching onto
        the working scope can only add to a multiple definition like this one,
        so the scope is rebuilt from its diff with the old entries taken out. '''
    diff = self.phil_scope.fetch_diff(self.working_phil_scope)
    for obj in diff.objects:
      if obj.is_scope and obj.name == 'input':
        obj.objects = [o for o in obj.objects if not (o.is_definition and o.name == 'path')]
    lines = ''.join('input.path = "%s"\n' % p.replace('\\', '\\\\').replace('"', '\\"') for p in paths)
    self.working_phil_scope = self.phil_scope.fetch(sources=[diff, parse(lines)])

  def show_input_paths(self):
    ''' Say beside the Import data button how many paths the stage carries '''
    if self.btn_import is None:
      return
    n = len(self.input_paths())
    self.import_txt.SetLabel('%d imported path%s' % (n, '' if n == 1 else 's') if n else '')
    self.Layout()

  # -- construction helpers --------------------------------------------------
  def _add_body(self, ctrl, toggle=True):
    self.body.Add(ctrl, flag=wx.EXPAND | wx.TOP | wx.BOTTOM, border=4)
    if toggle:
      self.toggle_ctrls.append(ctrl)

  def _shielded(self, factory):
    # Bare native controls (wx.CheckBox etc.) lose their tooltips on wxGTK when
    # placed directly in this panel's StaticBoxSizer region: the StaticBox
    # overlay swallows their hover events. Parenting them to the StaticBox fixes
    # the tooltip but offsets them by the box border when a nested sizer
    # positions them. Housing the control in an intermediate wx.Panel (parented
    # to self) avoids both problems -- the same approach as cluster_file_panel.
    # factory(parent) builds the control; returns (wrapper_panel, control).
    panel = wx.Panel(self)
    sizer = wx.BoxSizer(wx.VERTICAL)
    ctrl = factory(panel)
    sizer.Add(ctrl, flag=wx.EXPAND)
    panel.SetSizer(sizer)
    return panel, ctrl

  def _build_controls(self):
    t = self.task_type
    if t == 'indexing':
      note = wx.StaticText(self, label='Uses the selected trial\'s processing '
                                       'parameters. No extra settings.')
      self.body.Add(note, flag=wx.ALL, border=4)
    elif t == 'ensemble_refinement':
      pre_panel, self.chk_pre_split = self._shielded(
        lambda p: wx.CheckBox(p, label='Pre-split experiments'))
      nave_panel, self.chk_expand_nave = self._shielded(
        lambda p: wx.CheckBox(p, label='Expand Nave parameters on reintegration'))
      self.chk_pre_split.SetToolTip(tooltips.get('chk_pre_split'))
      self.chk_expand_nave.SetToolTip(tooltips.get('chk_expand_nave'))
      self._add_body(pre_panel)
      self._add_body(nave_panel)
    elif t == 'scaling':
      self.min_corr = gctr.TextButtonCtrl(self, name='scale_min_corr',
                                           label='Min. correlation:',
                                           label_size=(220, -1), label_style='normal',
                                           ghost_button=False)
      self.rel_tol = gctr.TextButtonCtrl(self, name='scale_rel_tol',
                                          label='Unit cell rel. length tol.:',
                                          label_size=(220, -1), label_style='normal',
                                          ghost_button=False)
      self.sigma = gctr.TextButtonCtrl(self, name='scale_sigma',
                                        label='Significance filter sigma:',
                                        label_size=(220, -1), label_style='normal',
                                        ghost_button=False)
      # Unit-cell cluster filter (consumes the covariance pickle written by the
      # Unit Cells tab). When enabled it drives filter.unit_cell.algorithm =
      # cluster; when disabled the plain relative-tolerance (value) filter above
      # is used instead. The two modes are mutually exclusive.
      cluster_chk_panel, self.chk_use_cluster = self._shielded(
        lambda p: wx.CheckBox(
          p, label='Filter by unit-cell cluster (from Unit Cells tab)'))
      self.cluster_file_panel = wx.Panel(self)
      cf_sizer = wx.BoxSizer(wx.HORIZONTAL)
      cf_label = wx.StaticText(self.cluster_file_panel, label='Cluster file:',
                               size=(220, -1))
      self.cluster_file = wx.Choice(self.cluster_file_panel, choices=[])
      self.btn_browse_cluster = gctr.Button(self.cluster_file_panel,
                                             name='browse_cluster', label='Browse...')
      cf_sizer.Add(cf_label, flag=wx.ALIGN_CENTER_VERTICAL)
      cf_sizer.Add(self.cluster_file, proportion=1,
                   flag=wx.EXPAND | wx.LEFT | wx.RIGHT, border=5)
      cf_sizer.Add(self.btn_browse_cluster, flag=wx.ALIGN_CENTER_VERTICAL)
      self.cluster_file_panel.SetSizer(cf_sizer)
      self.cluster_component = gctr.TextButtonCtrl(self, name='cluster_component',
                                                   label='Cluster component:',
                                                   label_size=(220, -1), label_style='normal',
                                                   ghost_button=False)
      self.cluster_mahalanobis = gctr.TextButtonCtrl(self, name='cluster_mahalanobis',
                                                     label='Mahalanobis cutoff:',
                                                     label_size=(220, -1), label_style='normal',
                                                     ghost_button=False)
      self._cluster_paths = []
      self._populate_cluster_choices()
      self._add_body(self.min_corr)
      self._add_body(self.rel_tol)
      self._add_body(cluster_chk_panel)
      self._add_body(self.cluster_file_panel)
      self._add_body(self.cluster_component)
      self._add_body(self.cluster_mahalanobis)
      self._add_body(self.sigma)
      self.chk_use_cluster.SetToolTip(tooltips.get('chk_use_cluster'))
      self.cluster_file.SetToolTip(tooltips.get('cluster_file'))
      self.Bind(wx.EVT_CHECKBOX, lambda e: self._sync_cluster_enabled(),
                self.chk_use_cluster)
      self.Bind(wx.EVT_BUTTON, self.onBrowseCluster, self.btn_browse_cluster)
    elif t == 'merging':
      note = wx.StaticText(self, label='Uses the shared parameters above '
                                       '(model, d_min, resolution scalar, bins, '
                                       'merge anomalous).')
      self.body.Add(note, flag=wx.ALL, border=4)
    elif t == 'phenix':
      hint = wx.StaticText(self, label='Command + PHIL. Keywords: '
                                       '<PREVIOUS_TASK_MTZ>, <DATASET_NAME>, '
                                       '<DATASET_VERSION>')
      self.body.Add(hint, flag=wx.ALL, border=4)
      self.phenix_box = gctr.RichTextCtrl(self, style=wx.VSCROLL, size=(550, 150))
      if self.task is not None and self.task.parameters:
        self.phenix_box.SetValue(self.task.parameters)
      else:
        self.phenix_box.SetValue(DATASET_PHENIX_TEMPLATE)
      self._add_body(self.phenix_box)

  # -- cluster filter helpers (scaling stage only) ---------------------------
  def _discover_cluster_files(self):
    ''' Cluster covariance pickles written by the Unit Cells tab, i.e.
        <output_folder>/cluster/cluster_*.pickle. '''
    import glob
    out = self.db.params.output_folder
    if not out:
      return []
    return sorted(glob.glob(os.path.join(out, 'cluster', 'cluster_*.pickle')))

  def _populate_cluster_choices(self, extra=None):
    ''' (Re)fill the cluster-file dropdown, keeping full paths in _cluster_paths.
        extra lets an out-of-tree path (e.g. one already stored on the task, or
        chosen via Browse) appear in the list even if it is not under
        output_folder/cluster. '''
    paths = self._discover_cluster_files()
    if extra not in (None, 'None', '') and extra not in paths:
      paths.append(extra)
    self._cluster_paths = paths
    self.cluster_file.Set([os.path.basename(p) for p in paths])

  def _selected_cluster_path(self):
    idx = self.cluster_file.GetSelection()
    if idx == wx.NOT_FOUND or idx >= len(self._cluster_paths):
      return None
    return self._cluster_paths[idx]

  def _select_cluster_path(self, path):
    self._populate_cluster_choices(extra=path)
    if path not in (None, 'None', '') and path in self._cluster_paths:
      self.cluster_file.SetSelection(self._cluster_paths.index(path))

  def _sync_cluster_enabled(self):
    ''' Enable exactly one of the two unit-cell filter modes. Assumes the stage
        itself is enabled (only called in that case). '''
    use = self.chk_use_cluster.GetValue()
    self.rel_tol.Enable(not use)
    for w in (self.cluster_file_panel, self.cluster_component,
              self.cluster_mahalanobis):
      w.Enable(use)

  def onBrowseCluster(self, e):
    out = self.db.params.output_folder
    cluster_dir = os.path.join(out, 'cluster') if out else None
    if cluster_dir and os.path.isdir(cluster_dir):
      default_dir = cluster_dir
    else:
      default_dir = out or os.getcwd()
    dlg = wx.FileDialog(self, message='Select cluster covariance pickle',
                        defaultDir=default_dir,
                        wildcard='Pickle files (*.pickle)|*.pickle|All files (*)|*',
                        style=wx.FD_OPEN | wx.FD_FILE_MUST_EXIST)
    if dlg.ShowModal() == wx.ID_OK:
      self._select_cluster_path(dlg.GetPath())
    dlg.Destroy()

  # -- state -----------------------------------------------------------------
  def is_enabled(self):
    return True if self.enable_chk is None else self.enable_chk.GetValue()

  def _update_enabled_state(self):
    if self.enable_chk is None:
      return
    state = self.enable_chk.GetValue()
    for w in self.toggle_ctrls:
      w.Enable(state)
    if self.btn_edit is not None:
      self.btn_edit.Enable(state)
    # Within an enabled scaling stage, only one unit-cell filter mode is active.
    if state and self.task_type == 'scaling' and \
       getattr(self, 'chk_use_cluster', None) is not None:
      self._sync_cluster_enabled()

  # -- PHIL sync (mirrors TrialDialog) ---------------------------------------
  def sync_controls(self):
    ''' working_phil_scope -> friendly controls '''
    if self.working_phil_scope is None:
      return
    def sv(ctrl, val):
      ctrl.SetValue("" if val is None else str(val))
    p = self.working_phil_scope.extract()
    t = self.task_type
    if t == 'ensemble_refinement':
      self.chk_pre_split.SetValue(bool(p.time_varying_refinement.pre_split))
      self.chk_expand_nave.SetValue(
        bool(p.reintegration.integration.recruitment.expand_nave_parameters))
    elif t == 'scaling':
      sv(self.min_corr.ctr, p.filter.outlier.min_corr)
      sv(self.rel_tol.ctr, p.filter.unit_cell.value.relative_length_tolerance)
      sv(self.sigma.ctr, p.select.significance_filter.sigma)
      # unit-cell cluster filter mode
      cov = p.filter.unit_cell.cluster.covariance
      self.chk_use_cluster.SetValue(p.filter.unit_cell.algorithm == 'cluster')
      self._select_cluster_path(cov.file)
      sv(self.cluster_component.ctr, cov.component)
      sv(self.cluster_mahalanobis.ctr, cov.mahalanobis)

  def _build_phil_str(self):
    ''' friendly controls (+ shared params) -> PHIL string fragment '''
    def str_or_none(ctrl):
      return ctrl.GetValue() if ctrl.GetValue() else "None"
    t = self.task_type
    if t == 'ensemble_refinement':
      return ("time_varying_refinement.pre_split = %s\n"
              "reintegration.integration.recruitment.expand_nave_parameters = %s\n"
              % (self.chk_pre_split.GetValue(), self.chk_expand_nave.GetValue()))
    s = self.dialog.get_shared_values()
    # cctbx.xfel.merge wants exactly one of: a reference model, or a unit cell
    # plus space group. Emit both keys either way so switching modes clears the
    # other in the working scope.
    #
    # The mode also decides the scaling algorithm. Without a reference there is
    # nothing to scale against, so "no reference model" is a mark1 merge: a
    # plain average of the data, with scale and postrefine skipped (see the
    # "Merging without a reference" recipe in xfel/merging/README.md). Left at
    # the mark0 default, the scale step fails looking for the model intensities.
    if s['model_mode'] == 'unknown':
      model_lines = ("scaling.model = None\n"
                     "scaling.unit_cell = %s\n"
                     "scaling.space_group = %s\n"
                     "scaling.algorithm = mark1"
                     % (s['unit_cell'] or 'None', s['space_group'] or 'None'))
      # The mm24 error model parameterizes sadd by the per-image correlation to
      # the reference, a column that only mark0 scaling (and postrefinement)
      # writes. In a mark1 merge it would fail at the errors_merge step with an
      # unknown-column error, so swap in the error model the README recommends
      # for this case. Any other error model the user has chosen is left alone.
      try:
        err = self.working_phil_scope.extract().merging.error
        mm24_needs_correlation = (err.model == 'mm24' and not err.mm24.constant_sadd)
      except Exception:
        mm24_needs_correlation = False
      if mm24_needs_correlation:
        model_lines += "\nmerging.error.model = errors_from_sample_residuals"
    else:
      # A blank shared model means each stage keeps its own scaling.model, set
      # with Edit PHIL; stages may then use different references, say when one
      # of them reindexes to abc.
      model_lines = ("scaling.unit_cell = None\n"
                     "scaling.space_group = None\n"
                     "scaling.algorithm = mark0")
      if s['model']:
        model_lines = "scaling.model = %s\n" % s['model'] + model_lines
    if t == 'scaling':
      # Two mutually exclusive unit-cell filter modes. Emit both algorithm keys
      # either way so switching modes overwrites the other in the working scope.
      if self.chk_use_cluster.GetValue():
        filter_lines = ("filter.algorithm = unit_cell\n"
                        "      filter.unit_cell.algorithm = cluster\n"
                        "      filter.unit_cell.cluster.algorithm = covariance\n"
                        "      filter.unit_cell.cluster.covariance.file = %s\n"
                        "      filter.unit_cell.cluster.covariance.component = %s\n"
                        "      filter.unit_cell.cluster.covariance.mahalanobis = %s"
                        % (self._selected_cluster_path() or 'None',
                           str_or_none(self.cluster_component.ctr),
                           str_or_none(self.cluster_mahalanobis.ctr)))
      else:
        filter_lines = ("filter.algorithm = unit_cell\n"
                        "      filter.unit_cell.algorithm = value\n"
                        "      filter.unit_cell.value.relative_length_tolerance = %s"
                        % str_or_none(self.rel_tol.ctr))
      return ("""
      filter.outlier.min_corr = %s
      %s
      select.significance_filter.sigma = %s
      %s
      scaling.resolution_scalar = %s
      merging.d_min = %s
      merging.merge_anomalous = %s
      statistics.n_bins = %s
      output.save_experiments_and_reflections = True
      """ % (str_or_none(self.min_corr.ctr),
             filter_lines,
             str_or_none(self.sigma.ctr),
             model_lines, s['resolution_scalar'], s['d_min'],
             s['merge_anomalous'], s['n_bins']))
    if t == 'merging':
      return ("""
      %s
      scaling.resolution_scalar = %s
      merging.d_min = %s
      merging.merge_anomalous = %s
      statistics.n_bins = %s
      """ % (model_lines, s['resolution_scalar'], s['d_min'],
             s['merge_anomalous'], s['n_bins']))
    return ""

  def _fetch(self, phil_str):
    ''' fetch phil_str onto working_phil_scope, tracking unused definitions '''
    params = None
    msg = None
    try:
      working, unused = self.working_phil_scope.fetch(
        parse(phil_str), track_unused_definitions=True)
    except Exception as e:
      msg = '\n%s parameters could not be parsed:\n%s\n' % (self.task_type, str(e))
    else:
      if len(unused) > 0:
        lines = '\n'.join(['  %s' % str(u) for u in unused])
        msg = 'The following %s definitions were not recognized:\n%s\n' % (
          self.task_type, lines)
      try:
        params = working.extract()
      except Exception as e:
        if msg is None: msg = ""
        msg += '\nOne or more %s values could not be parsed:\n%s\n' % (
          self.task_type, str(e))
      else:
        self.working_phil_scope = working
    return params, msg

  def push_scope(self):
    ''' Push friendly control values into working_phil_scope. Returns an error
        message string, or None on success. '''
    if self.task_type in ('indexing', 'phenix'):
      return None
    _, msg = self._fetch(self._build_phil_str())
    return msg

  def get_parameters(self):
    ''' The parameters string to store on the Task. Assumes push_scope() has
        already run for PHIL-backed stages. '''
    if self.task_type == 'indexing':
      return self.task.parameters if (self.task is not None and self.task.parameters) else ""
    if self.task_type == 'phenix':
      return self.phenix_box.GetValue()
    # Use a very large print_width so long "strings"-type values (e.g.
    # dispatch.step_list) are emitted on a single line rather than wrapped with
    # a backslash line-continuation. The DB layer (db_proxy) stores values via
    # string interpolation, so MySQL consumes the backslash on the round-trip,
    # corrupting the continuation and breaking re-parse on reload.
    return self.phil_scope.fetch_diff(self.working_phil_scope).as_str(print_width=100000)

  # -- events ----------------------------------------------------------------
  def onEditPhil(self, e):
    msg = self.push_scope()
    if msg is not None:
      self.dialog._warn(msg + '\nFix the parameters and try again')
      return
    edit_dlg = EditPhilDialog(self.dialog, db=self.db, read_only=False,
                              phil_scope=self.phil_scope,
                              working_phil_scope=self.working_phil_scope)
    edit_dlg.Fit()
    if edit_dlg.ShowModal() == wx.ID_OK:
      text = edit_dlg.phil_box.GetValue()
      _, msg = self._fetch(text)
      if msg is None:
        if self.btn_import is not None:
          # input.path entries deleted in the editor are to go: the fetch above
          # leaves them in, see set_input_paths
          edited = self.phil_scope.fetch(parse(text)).extract().input.path
          self.set_input_paths([p for p in edited if p is not None])
          self.show_input_paths()
        self.sync_controls()
    edit_dlg.Destroy()

  def onImportData(self, e):
    msg = self.push_scope()
    if msg is not None:
      self.dialog._warn(msg + '\nFix the parameters and try again')
      return
    import_dlg = ImportDataDialog(self.dialog)
    if import_dlg.ShowModal() == wx.ID_OK:
      paths = self.input_paths()
      paths.extend(p for p in import_dlg.paths if p not in paths)
      self.set_input_paths(paths)
      self.show_input_paths()
      self.sync_controls()
    import_dlg.Destroy()

  def onRemove(self, e):
    self.dialog.remove_stage(self)


def dataset_task_input_paths(app, dataset, task):
  ''' Where the latest version of a dataset keeps the output of one of its
      tasks, as (version, paths); (None, []) for a dataset with no version yet.
      app is the database application the dataset and task came from.

      A version is linked to the jobs of its last local task, one per run,
      and to its global jobs (merging, phenix). So a global task's output is
      that of its job in the version, and the last local task's is those of
      the linked jobs; for an earlier local task, the jobs are looked up by
      the trial, rungroup and run of the linked ones. Nothing is checked:
      a path is listed whatever its job's status and whether or not it
      exists. '''
  version = dataset.latest_version
  if version is None:
    return None, []
  jobs = version.jobs
  if task.scope == 'global':
    found = [j for j in jobs if j.task_id == task.id]
  else:
    # indexing jobs belong to the trial and carry no task
    task_id = None if task.type == 'indexing' else task.id
    local = [j for j in jobs if j.task is None or j.task.scope == 'local']
    if all(j.task_id == task_id for j in local):
      found = local
    else:
      order = {(j.trial_id, j.rungroup_id, j.run_id): i for i, j in enumerate(local)}
      where = "WHERE job.task_id IS NULL" if task_id is None else "WHERE job.task_id = %d" % task_id
      found = [j for j in app.get_all_jobs(where = where)
               if (j.trial_id, j.rungroup_id, j.run_id) in order]
      found.sort(key=lambda j: order[(j.trial_id, j.rungroup_id, j.run_id)])
  paths = []
  for job in found:
    path = job.get_output_files()[0]
    if path is not None and path not in paths:
      paths.append(path)
  return version, paths

class ImportDataDialog(BaseDialog):
  ''' Choose data processed in another project to add to a merge: a project,
      one of its datasets, and the task of that dataset whose output to take.
      On OK, paths holds where the dataset's latest version keeps that task's
      output (see dataset_task_input_paths). This only reads the other
      project's database, and keeps no connection to it. '''

  def __init__(self, parent,
               label_style='bold',
               content_style='normal',
               *args, **kwargs):
    from xfel.ui import list_settings_projects

    BaseDialog.__init__(self, parent,
                        label_style=label_style,
                        content_style=content_style,
                        *args, **kwargs)

    self.paths = []
    self.app = None       # the chosen project's database
    self.datasets = []
    self.tasks = []

    grid = wx.FlexGridSizer(3, 2, 10, 10)
    grid.AddGrowableCol(1)
    self.project_choice = wx.Choice(self, choices=list_settings_projects())
    self.dataset_choice = wx.Choice(self, choices=[])
    self.task_choice = wx.Choice(self, choices=[])
    for label, choice in (('Project:', self.project_choice),
                          ('Dataset:', self.dataset_choice),
                          ('Output of task:', self.task_choice)):
      txt = wx.StaticText(self, label=label)
      txt.SetFont(self.font)
      grid.Add(txt, flag=wx.ALIGN_CENTER_VERTICAL)
      grid.Add(choice, flag=wx.EXPAND)
    self.main_sizer.Add(grid, flag=wx.EXPAND | wx.ALL, border=10)

    self.status = wx.StaticText(self, label='Choose a project.')
    self.main_sizer.Add(self.status, flag=wx.LEFT | wx.RIGHT, border=10)
    self.path_box = wx.TextCtrl(self, style=wx.TE_MULTILINE | wx.TE_READONLY | wx.TE_DONTWRAP, size=(560, 200))
    self.main_sizer.Add(self.path_box, 1, flag=wx.EXPAND | wx.ALL, border=10)
    note = wx.StaticText(self, label='These paths are added to the merging parameters as they stand. '
                                     'Nothing is checked: the unit cell, space group and file suffixes '
                                     'have to suit this merge.')
    note.Wrap(560)
    self.main_sizer.Add(note, flag=wx.LEFT | wx.RIGHT, border=10)

    dialog_box = self.CreateSeparatedButtonSizer(wx.OK | wx.CANCEL)
    self.main_sizer.Add(dialog_box, flag=wx.EXPAND | wx.ALL, border=10)

    self.SetTitle('Import data from another project')
    self.show_paths()
    self.Fit()

    self.Bind(wx.EVT_CHOICE, self.onProject, self.project_choice)
    self.Bind(wx.EVT_CHOICE, self.onDataset, self.dataset_choice)
    self.Bind(wx.EVT_CHOICE, self.onTask, self.task_choice)

  def show_paths(self, status=None):
    self.path_box.SetValue('\n'.join(self.paths))
    if status is not None:
      self.status.SetLabel(status)
    self.FindWindowById(wx.ID_OK).Enable(len(self.paths) > 0)

  def onProject(self, e):
    from xfel.ui import load_project_settings
    from xfel.ui.db.xfel_db import xfel_db_application
    name = self.project_choice.GetStringSelection()
    self.app = None
    self.datasets = []
    self.tasks = []
    self.paths = []
    self.dataset_choice.Clear()
    self.task_choice.Clear()
    try:
      with wx.BusyCursor():
        app = xfel_db_application(load_project_settings(name))
        datasets = app.get_all_datasets()
    except Exception as error:
      self.show_paths('Could not read project %s.' % name)
      wx.MessageBox('Could not read the database of project %s:\n%s' % (name, str(error)),
                    'Warning!', wx.ICON_EXCLAMATION)
      return
    self.app = app
    self.datasets = datasets
    self.dataset_choice.AppendItems([d.name for d in datasets])
    self.show_paths('Choose a dataset.' if datasets else 'Project %s has no datasets.' % name)

  def onDataset(self, e):
    dataset = self.datasets[self.dataset_choice.GetSelection()]
    self.tasks = dataset.tasks
    self.paths = []
    self.task_choice.Clear()
    self.task_choice.AppendItems(['%s (task %d)' % (DATASET_STAGE_LABELS.get(t.type, t.type), t.id)
                                  for t in self.tasks])
    # offer what the dataset itself merges: the output of its last local task
    local = [i for i, t in enumerate(self.tasks) if t.scope == 'local']
    if local:
      self.task_choice.SetSelection(local[-1])
      self.onTask(None)
    else:
      self.show_paths('Choose a task.' if self.tasks else 'Dataset %s has no tasks.' % dataset.name)

  def onTask(self, e):
    dataset = self.datasets[self.dataset_choice.GetSelection()]
    task = self.tasks[self.task_choice.GetSelection()]
    try:
      with wx.BusyCursor():
        version, self.paths = dataset_task_input_paths(self.app, dataset, task)
    except Exception as error:
      self.paths = []
      self.show_paths('Could not read the jobs of dataset %s: %s' % (dataset.name, str(error)))
      return
    if version is None:
      self.show_paths('Dataset %s has no versions yet.' % dataset.name)
    else:
      n = len(self.paths)
      self.show_paths('%d path%s from version %d of dataset %s:' % (n, '' if n == 1 else 's', version.version, dataset.name))

class DatasetDialog(BaseDialog):
  def __init__(self, parent, db,
               new=True,
               dataset=None,
               label_style='bold',
               content_style='normal',
               *args, **kwargs):

    self.db = db
    self.new = new
    self.dataset = dataset
    self.stages = []

    kwargs.setdefault('style', wx.DEFAULT_DIALOG_STYLE | wx.RESIZE_BORDER)
    BaseDialog.__init__(self, parent,
                        label_style=label_style,
                        content_style=content_style,
                        *args, **kwargs)

    self.all_trials = db.get_all_trials()
    self.all_trial_numbers = [str(t.trial) for t in self.all_trials]

    # Scrolling body (the pipeline stack can get tall)
    self.scroll = ScrolledPanel(self)
    self.scroll_sizer = wx.BoxSizer(wx.VERTICAL)
    self.scroll.SetSizer(self.scroll_sizer)

    # --- identity ---
    self.name = gctr.TextButtonCtrl(self.scroll, label='Name:',
                                    label_size=(100, -1), label_style='bold',
                                    ghost_button=False)
    self.comment = gctr.TextButtonCtrl(self.scroll, label='Comment:',
                                       label_size=(100, -1), label_style='bold',
                                       ghost_button=False)
    # When a new dataset version, and so a merging job, is cut as runs finish
    self.merge_mode = gctr.ChoiceCtrl(self.scroll, name='merge_mode', label='Merging:',
                                      label_size=(100, -1), label_style='bold',
                                      ctrl_size=(260, -1), choices=list(MERGE_MODE_LABELS.values()))
    self.merge_mode.ctr.SetSelection(0)
    self.scroll_sizer.Add(self.name, flag=wx.EXPAND | wx.ALL, border=8)
    self.scroll_sizer.Add(self.comment, flag=wx.EXPAND | wx.ALL, border=8)
    self.scroll_sizer.Add(self.merge_mode, flag=wx.EXPAND | wx.ALL, border=8)

    # --- run selection ---
    run_box = wx.StaticBox(self.scroll, label='Run selection')
    run_sizer = wx.StaticBoxSizer(run_box, wx.VERTICAL)
    self.trial = gctr.ChoiceCtrl(self.scroll, label='Trial:',
                                 label_size=(100, -1), ctrl_size=(150, -1),
                                 choices=self.all_trial_numbers)
    self.tag_checklist = gctr.CheckListCtrl(self.scroll, label='Tags:',
                                            label_size=(100, -1),
                                            label_style='normal',
                                            ctrl_size=(200, 100),
                                            direction='vertical', choices=[])
    self.selection_type_radio = gctr.RadioCtrl(self.scroll, name='selection_type_radio',
                                               label='Tag operator:',
                                               label_style='normal',
                                               label_size=(100, -1),
                                               direction='horizontal',
                                               items={'inter': 'intersection',
                                                      'union': 'union'})
    run_sizer.Add(self.trial, flag=wx.EXPAND | wx.ALL, border=5)
    run_sizer.Add(self.tag_checklist, flag=wx.EXPAND | wx.ALL, border=5)
    run_sizer.Add(self.selection_type_radio, flag=wx.EXPAND | wx.ALL, border=5)
    self.scroll_sizer.Add(run_sizer, flag=wx.EXPAND | wx.ALL, border=8)

    # --- shared parameters (used by scaling + merging) ---
    # Controls in a StaticBoxSizer must be parented to the StaticBox itself (not
    # the surrounding panel). On wxGTK, mixing parents breaks the box layout, and
    # a bare native control parented to the panel has its hover events swallowed
    # by the StaticBox overlay (suppressing its tooltip).
    shared_box = wx.StaticBox(self.scroll, label='Shared parameters (scaling + merging)')
    shared_sizer = wx.StaticBoxSizer(shared_box, wx.VERTICAL)
    self.model_mode_radio = gctr.RadioCtrl(shared_box, name='model_mode_radio',
                                           label='Reference:',
                                           label_style='normal', label_size=(160, -1),
                                           direction='horizontal',
                                           items={'known': 'Known reference model',
                                                  'unknown': 'No reference model'})
    self.shared_model = gctr.TextButtonCtrl(shared_box, name='shared_model', label='Reference model:',
                                            label_size=(160, -1), label_style='normal',
                                            ctrl_size=(360, -1),
                                            big_button=True, big_button_label='Browse...',
                                            ghost_button=False)
    self.shared_unit_cell = gctr.TextButtonCtrl(shared_box, name='shared_unit_cell', label='Unit cell:',
                                                label_size=(160, -1), label_style='normal',
                                                ctrl_size=(360, -1), ghost_button=False)
    self.shared_space_group = gctr.TextButtonCtrl(shared_box, name='shared_space_group', label='Space group:',
                                                  label_size=(160, -1), label_style='normal',
                                                  ctrl_size=(360, -1), ghost_button=False)
    self.shared_d_min = gctr.SpinCtrl(shared_box, name='shared_d_min', label='High res. limit (d_min):',
                                      label_size=(200, -1), label_style='normal',
                                      ctrl_size=(150, -1), ctrl_value='1.5',
                                      ctrl_min=0.1, ctrl_max=100.0, ctrl_step=0.1,
                                      ctrl_digits=2)
    self.shared_resolution_scalar = gctr.SpinCtrl(shared_box, name='shared_resolution_scalar',
                                      label='Resolution scalar:',
                                      label_size=(200, -1), label_style='normal',
                                      ctrl_size=(150, -1), ctrl_value='0.96',
                                      ctrl_min=0.0, ctrl_max=2.0, ctrl_step=0.01,
                                      ctrl_digits=3)
    self.shared_n_bins = gctr.SpinCtrl(shared_box, name='shared_n_bins', label='Number of bins:',
                                       label_size=(200, -1), label_style='normal',
                                       ctrl_size=(150, -1), ctrl_value='20',
                                       ctrl_min=1, ctrl_max=1000, ctrl_step=1,
                                       ctrl_digits=0)
    self.shared_merge_anomalous = wx.CheckBox(shared_box, label='Merge anomalous')
    self.shared_merge_anomalous.SetToolTip(tooltips.get('shared_merge_anomalous'))
    shared_sizer.Add(self.model_mode_radio, flag=wx.EXPAND | wx.ALL, border=5)
    shared_sizer.Add(self.shared_model, flag=wx.EXPAND | wx.ALL, border=5)
    shared_sizer.Add(self.shared_unit_cell, flag=wx.EXPAND | wx.ALL, border=5)
    shared_sizer.Add(self.shared_space_group, flag=wx.EXPAND | wx.ALL, border=5)
    shared_sizer.Add(self.shared_d_min, flag=wx.ALL, border=5)
    shared_sizer.Add(self.shared_resolution_scalar, flag=wx.ALL, border=5)
    shared_sizer.Add(self.shared_n_bins, flag=wx.ALL, border=5)
    shared_sizer.Add(self.shared_merge_anomalous, flag=wx.ALL, border=5)
    self.scroll_sizer.Add(shared_sizer, flag=wx.EXPAND | wx.ALL, border=8)
    self.Bind(wx.EVT_BUTTON, self.onBrowseModel, self.shared_model.btn_big)
    self.Bind(wx.EVT_RADIOBUTTON, self._update_model_mode, self.model_mode_radio.known)
    self.Bind(wx.EVT_RADIOBUTTON, self._update_model_mode, self.model_mode_radio.unknown)
    self.Bind(wx.EVT_CHOICE, self.onTrialChoice, self.trial.ctr)

    # --- pipeline ---
    pipeline_box = wx.StaticBox(self.scroll, label='Pipeline')
    self.pipeline_static_sizer = wx.StaticBoxSizer(pipeline_box, wx.VERTICAL)
    self.pipeline_sizer = wx.BoxSizer(wx.VERTICAL)
    self.pipeline_static_sizer.Add(self.pipeline_sizer, flag=wx.EXPAND)

    add_row = wx.BoxSizer(wx.HORIZONTAL)
    self.add_choice = gctr.ChoiceCtrl(self.scroll, label='Add stage:',
                                      label_size=(80, -1), ctrl_size=(150, -1),
                                      choices=['scaling', 'phenix'])
    self.add_choice.ctr.SetSelection(0)
    self.btn_add_stage = gctr.Button(self.scroll, label='Add', size=(80, -1))
    add_row.Add(self.add_choice, flag=wx.ALL | wx.ALIGN_CENTER_VERTICAL, border=5)
    add_row.Add(self.btn_add_stage, flag=wx.ALL | wx.ALIGN_CENTER_VERTICAL, border=5)
    self.pipeline_static_sizer.Add(add_row, flag=wx.EXPAND | wx.TOP, border=5)
    self.scroll_sizer.Add(self.pipeline_static_sizer, flag=wx.EXPAND | wx.ALL, border=8)
    self.Bind(wx.EVT_BUTTON, self.onAddStage, self.btn_add_stage)

    self.main_sizer.Add(self.scroll, 1, flag=wx.EXPAND | wx.ALL, border=5)

    # Dialog control
    dialog_box = self.CreateSeparatedButtonSizer(wx.OK | wx.CANCEL)
    self.main_sizer.Add(dialog_box, flag=wx.EXPAND | wx.ALL, border=10)
    self.Bind(wx.EVT_BUTTON, self.onOK, id=wx.ID_OK)

    # --- populate ---
    if self.new:
      self.SetTitle('New Dataset Settings')
      self.selection_type_radio.inter.SetValue(1)
      if self.all_trial_numbers:
        self.trial.ctr.SetSelection(len(self.all_trial_numbers) - 1)
    else:
      self.SetTitle('Dataset Settings')
      self.name.ctr.SetValue(str(self.dataset.name))
      self.comment.ctr.SetValue(str(self.dataset.comment))
      self.merge_mode.ctr.SetSelection(
        list(MERGE_MODE_LABELS).index(self.dataset.merge_mode) if self.dataset.merge_mode in MERGE_MODE_LABELS else 0)
      if self.dataset.tag_operator == "union":
        self.selection_type_radio.union.SetValue(1)
      elif self.dataset.tag_operator == "intersection":
        self.selection_type_radio.inter.SetValue(1)
      else:
        self.selection_type_radio.inter.SetValue(1)

    # tag list
    self.all_tags = db.get_all_tags()
    tag_names = [t.name for t in self.all_tags]
    self.dataset_tagnames = [t.name for t in self.dataset.tags] if self.dataset is not None else []
    if tag_names:
      self.tag_checklist.ctr.InsertItems(items=tag_names, pos=0)
      checked = [i for i, n in enumerate(tag_names) if n in self.dataset_tagnames]
      self.tag_checklist.ctr.SetCheckedItems(checked)

    self._build_stages()
    self._select_initial_trial()
    self._populate_integration_from_trial(overwrite=False)
    self.sync_shared_controls()
    self._rebuild_pipeline()

    # The body takes the dialog's spare height (BaseDialog adds main_sizer to
    # its envelope at proportion 0, so stretch it first). Its minimum size is
    # its natural size for fit_to_screen; the body scrolls when the dialog is
    # smaller than that.
    self.envelope.GetItem(self.main_sizer).SetProportion(1)
    self.scroll.SetMinSize(self.scroll_sizer.CalcMin())
    self.scroll.SetupScrolling(scrollToTop=True)
    self.Layout()

  # -- shared params ---------------------------------------------------------
  def get_shared_values(self):
    known = self.model_mode_radio.known.GetValue()
    return {
      'model_mode'        : 'known' if known else 'unknown',
      'model'             : self.shared_model.ctr.GetValue().strip() if known else '',
      'unit_cell'         : self.shared_unit_cell.ctr.GetValue().strip(),
      'space_group'       : self.shared_space_group.ctr.GetValue().strip(),
      'resolution_scalar' : self.shared_resolution_scalar.ctr.GetValue(),
      'd_min'             : self.shared_d_min.ctr.GetValue(),
      'merge_anomalous'   : self.shared_merge_anomalous.GetValue(),
      'n_bins'            : self.shared_n_bins.ctr.GetValue(),
    }

  def _selected_trial(self):
    if not self.all_trials:
      return None
    sel = self.trial.ctr.GetStringSelection()
    if not sel or sel not in self.all_trial_numbers:
      return None
    return self.all_trials[self.all_trial_numbers.index(sel)]

  def _trial_symmetry(self):
    ''' Return (unit_cell_str, space_group_str) from the selected trial's known
        symmetry, or (None, None) if unavailable. '''
    return get_trial_symmetry(self.db, self._selected_trial())

  def _populate_integration_from_trial(self, overwrite=False):
    ''' Copy the selected trial's integration parameters into the ensemble
        refinement stage, whose re-integration step would otherwise run with the
        dispatcher defaults. They land in that stage's scope, so Edit PHIL shows
        them and the user can change them there. With overwrite=False a stage
        that already has stored parameters is left alone, so this only seeds new
        stages; an explicit change of trial passes overwrite=True. Parameters the
        reintegration scope does not define are dropped rather than rejected. '''
    phil_str = get_trial_integration_phil(self.db, self._selected_trial())
    if not phil_str:
      return
    for stage in self.stages:
      if stage.task_type != 'ensemble_refinement' or stage.working_phil_scope is None:
        continue
      if not overwrite and stage.task is not None and stage.task.parameters:
        continue
      try:
        stage.working_phil_scope, _ = stage.working_phil_scope.fetch(
          parse(phil_str), track_unused_definitions=True)
      except Exception:
        continue

  def _apply_cosym_from_trial(self, enabled, max_delta=LATTICE_SYMMETRY_MAX_DELTA):
    ''' Set the scaling and merging stages up to resolve an indexing ambiguity
        with cosym, or leave them alone if there is nothing to resolve. The
        ambiguity is judged at the lattice symmetry tolerance max_delta, which
        is also handed to cosym so it finds the same symmetry the count rests on.

        Scaling drops the steps that cannot mean anything until the ambiguity is
        broken, and merging gains modify_cosym followed by those steps. The cosym
        parameters that follow from the symmetry are filled in too: the symmorphic
        space group, the number of dimensions to embed in (the coset count, as the
        cosym README prescribes), whether to anchor the result to the reference
        model, which is only possible when one was given, the unit cell
        tolerances cosym reduces the lattices with, copied from the scaling
        stage's unit cell filter so that whatever that filter lets through,
        cosym maps to a common cell with one operator (see
        scaling_filter_tolerances), and the README's stills settings in place
        of the dials defaults, with the dataset's high resolution limit as the
        cosym resolution limit (see COSYM_STILLS_PHIL). Everything lands in the
        stage scopes, so Edit PHIL shows it all and the user can tune any of
        it. '''
    if not enabled:
      return
    ambiguity = get_trial_indexing_ambiguity(self.db, self._selected_trial(), max_delta=max_delta)
    if ambiguity.n_cosets <= 1:
      return
    # The filter tolerances come from the scaling stage. Its friendly control for
    # the length tolerance may hold a value not yet pushed to the scope, so the
    # control wins where it is set; the angle tolerance has no control.
    rel_tol = ang_tol = None
    for stage in self.stages:
      if stage.task_type == 'scaling' and stage.working_phil_scope is not None:
        rel_tol, ang_tol = scaling_filter_tolerances(stage.working_phil_scope)
        try:
          text = stage.rel_tol.ctr.GetValue().strip()
          if text:
            rel_tol = float(text)
        except Exception:
          pass
        break
    # Anchoring flips the mutually aligned patterns to match a reference; without
    # a model there is nothing to anchor to. The cosym README notes this is
    # mandatory for mark0 merging with postrefinement but is not enforced.
    # "No reference model" is a mark1 merge (see DatasetStagePanel.get_phil):
    # cosym then settles the ambiguity up to an arbitrary overall choice, the
    # plain average is taken in that frame, and the resulting mtz carries the
    # frame forward as the reference for the mark0 merges that follow it.
    mark0 = self.model_mode_radio.known.GetValue()
    anchor = mark0 and bool(self.shared_model.ctr.GetValue().strip())
    for stage in self.stages:
      if stage.task_type not in ('scaling', 'merging') or stage.working_phil_scope is None:
        continue
      try:
        step_list = stage.working_phil_scope.extract().dispatch.step_list
      except Exception:
        continue
      if not step_list:
        continue
      phil_str = "dispatch.step_list = %s\n" % " ".join(
        apply_cosym_to_step_list(stage.task_type, step_list, mark0=mark0))
      if stage.task_type == 'merging':
        phil_str += ('modify.cosym.space_group = "%s"\n'
                     'modify.cosym.dimensions = %d\n'
                     'modify.cosym.anchor = %s\n'
                     'modify.cosym.lattice_symmetry_max_delta = %s\n'
                     % (ambiguity.space_group, ambiguity.n_cosets, anchor, max_delta))
        if rel_tol is not None:
          phil_str += 'modify.cosym.relative_length_tolerance = %s\n' % rel_tol
        if ang_tol is not None:
          phil_str += 'modify.cosym.absolute_angle_tolerance = %s\n' % ang_tol
        phil_str += COSYM_STILLS_PHIL
        d_min = self.get_shared_values().get('d_min')
        if d_min:
          phil_str += 'modify.cosym.d_min = %s\n' % d_min
      try:
        stage.working_phil_scope, _ = stage.working_phil_scope.fetch(
          parse(phil_str), track_unused_definitions=True)
      except Exception:
        continue

  def _populate_symmetry_from_trial(self, overwrite=False):
    ''' Fill the shared unit cell / space group from the selected trial. With
        overwrite=False only empty fields are filled. '''
    uc, sg = self._trial_symmetry()
    if uc and (overwrite or not self.shared_unit_cell.ctr.GetValue().strip()):
      self.shared_unit_cell.ctr.SetValue(uc)
    if sg and (overwrite or not self.shared_space_group.ctr.GetValue().strip()):
      self.shared_space_group.ctr.SetValue(sg)

  def _update_model_mode(self, e=None):
    ''' Enable the model field for "known", or the cell / space group fields for
        "unknown". '''
    known = self.model_mode_radio.known.GetValue()
    self.shared_model.Enable(known)
    self.shared_unit_cell.Enable(not known)
    self.shared_space_group.Enable(not known)
    if not known:
      self._populate_symmetry_from_trial(overwrite=False)
    if e is not None:
      e.Skip()

  def onTrialChoice(self, e):
    self._populate_symmetry_from_trial(overwrite=True)
    self._populate_integration_from_trial(overwrite=True)
    e.Skip()

  def sync_shared_controls(self):
    ''' Seed the shared controls from the scaling stage (preferred) or merging
        stage working scope, falling back to the built-in defaults. Then
        pre-populate the unit cell / space group from the trial if not already
        provided. '''
    src = None
    for s in self.stages:
      if s.task_type == 'scaling' and s.working_phil_scope is not None:
        src = s
        break
    if src is None:
      for s in self.stages:
        if s.task_type == 'merging' and s.working_phil_scope is not None:
          src = s
          break
    if src is None:
      self.shared_model.ctr.SetValue(DATASET_SHARED_MODEL_DEFAULT)
      self.model_mode_radio.known.SetValue(1)
      self._populate_symmetry_from_trial(overwrite=False)
      self._update_model_mode()
      return
    p = src.working_phil_scope.extract()
    model = p.scaling.model
    uc = p.scaling.unit_cell
    sg = p.scaling.space_group
    # Stages that disagree on the model keep their own: show the shared field
    # blank so that committing does not overwrite them with one of them.
    models = set()
    for s in self.stages:
      if s.task_type in ('scaling', 'merging') and s.working_phil_scope is not None:
        try:
          models.add(s.working_phil_scope.extract().scaling.model or None)
        except Exception:
          pass
    if len(models) > 1:
      model = ''
    elif not model and uc is None and src.task is None:
      model = DATASET_SHARED_MODEL_DEFAULT  # stages seeded from the defaults carry no model
    self.shared_model.ctr.SetValue(model or "")
    if uc is not None:
      self.shared_unit_cell.ctr.SetValue(str(uc).strip('()'))
    if sg is not None:
      self.shared_space_group.ctr.SetValue(str(sg))
    # A stored model means "known"; a stored cell with no model means "unknown".
    if model or len(models) > 1:
      self.model_mode_radio.known.SetValue(1)
    elif uc is not None:
      self.model_mode_radio.unknown.SetValue(1)
    else:
      self.model_mode_radio.known.SetValue(1)
    if p.scaling.resolution_scalar is not None:
      self.shared_resolution_scalar.ctr.SetValue(float(p.scaling.resolution_scalar))
    if p.merging.d_min is not None:
      self.shared_d_min.ctr.SetValue(float(p.merging.d_min))
    if p.statistics.n_bins is not None:
      self.shared_n_bins.ctr.SetValue(int(p.statistics.n_bins))
    self.shared_merge_anomalous.SetValue(bool(p.merging.merge_anomalous))
    self._populate_symmetry_from_trial(overwrite=False)
    self._update_model_mode()

  def onBrowseModel(self, e):
    dlg = wx.FileDialog(self, message="Select reference model",
                        defaultDir=os.curdir, wildcard="*",
                        style=wx.FD_OPEN | wx.FD_FILE_MUST_EXIST)
    if dlg.ShowModal() == wx.ID_OK:
      self.shared_model.ctr.SetValue(dlg.GetPaths()[0])
    dlg.Destroy()

  def populate_from_wizard(self, values):
    ''' Set every control from a plain dict produced by the new-dataset wizard,
        so that commit() creates the dataset exactly as if the user had filled
        in this full dialog. Unspecified fields keep the dialog defaults. '''
    if 'name' in values:
      self.name.ctr.SetValue(values['name'] or '')
    if 'comment' in values:
      self.comment.ctr.SetValue(values['comment'] or '')
    if values.get('merge_mode') in MERGE_MODE_LABELS:
      self.merge_mode.ctr.SetSelection(list(MERGE_MODE_LABELS).index(values['merge_mode']))

    tnum = values.get('trial_number')
    if tnum is not None and str(tnum) in self.all_trial_numbers:
      self.trial.ctr.SetSelection(self.all_trial_numbers.index(str(tnum)))

    wanted_tags = set(values.get('tags', []))
    checked = [i for i in range(self.tag_checklist.ctr.GetCount())
               if self.tag_checklist.ctr.GetString(i) in wanted_tags]
    self.tag_checklist.ctr.SetCheckedItems(checked)

    if values.get('tag_operator') == 'union':
      self.selection_type_radio.union.SetValue(1)
    else:
      self.selection_type_radio.inter.SetValue(1)

    if values.get('model_mode') == 'unknown':
      self.model_mode_radio.unknown.SetValue(1)
      self.shared_unit_cell.ctr.SetValue(values.get('unit_cell', '') or '')
      self.shared_space_group.ctr.SetValue(values.get('space_group', '') or '')
    else:
      self.model_mode_radio.known.SetValue(1)
      self.shared_model.ctr.SetValue(values.get('model', '') or '')
    self._update_model_mode()

    if values.get('d_min') is not None:
      self.shared_d_min.ctr.SetValue(float(values['d_min']))
    if values.get('n_bins') is not None:
      self.shared_n_bins.ctr.SetValue(int(values['n_bins']))

    for s in self.stages:
      if s.task_type == 'ensemble_refinement' and s.enable_chk is not None:
        s.enable_chk.SetValue(bool(values.get('ensemble_refinement', False)))
        s._update_enabled_state()

    # The trial is only chosen above, after __init__ seeded the stages from
    # whichever trial the control happened to start on, and setting a choice
    # control in code does not raise EVT_CHOICE. Re-seed against the trial the
    # wizard actually picked. Cosym goes last: it reads the trial for the
    # symmetry and the model controls for whether it can anchor.
    self._populate_integration_from_trial(overwrite=True)
    self._apply_cosym_from_trial(values.get('cosym', False),
                                 max_delta=values.get('cosym_max_delta', LATTICE_SYMMETRY_MAX_DELTA))

  # -- stage management ------------------------------------------------------
  def _append_stage(self, task_type, task=None, enabled=True, removable=False):
    stage = DatasetStagePanel(self.scroll, self, task_type,
                              task=task, enabled=enabled, removable=removable)
    self.stages.append(stage)
    return stage

  def _build_stages(self):
    if self.new:
      self._append_stage('indexing', enabled=True)
      self._append_stage('ensemble_refinement', enabled=True)
      self._append_stage('scaling', enabled=True)
      self._append_stage('merging', enabled=True)
      return

    # Existing dataset: group tasks by type (dataset.tasks is already ordered),
    # then lay stages out in canonical order (locals then globals) so the
    # local-before-global invariant submit_all_jobs assumes always holds.
    by_type = {}
    for t in self.dataset.tasks:
      by_type.setdefault(t.type, []).append(t)

    idx = by_type.get('indexing', [])
    self._append_stage('indexing', task=(idx[0] if idx else None), enabled=True)

    ens = by_type.get('ensemble_refinement', [])
    self._append_stage('ensemble_refinement',
                       task=(ens[0] if ens else None), enabled=bool(ens))

    scals = by_type.get('scaling', [])
    if scals:
      for j, t in enumerate(scals):
        self._append_stage('scaling', task=t, enabled=True, removable=(j > 0))
    else:
      self._append_stage('scaling', enabled=False)

    mrgs = by_type.get('merging', [])
    if mrgs:
      for j, t in enumerate(mrgs):
        self._append_stage('merging', task=t, enabled=True, removable=(j > 0))
    else:
      self._append_stage('merging', enabled=False)

    for t in by_type.get('phenix', []):
      self._append_stage('phenix', task=t, enabled=True, removable=True)

  def _first_global_index(self):
    for i, s in enumerate(self.stages):
      if s.scope == 'global':
        return i
    return len(self.stages)

  def onAddStage(self, e):
    t = self.add_choice.ctr.GetStringSelection()
    if t == 'scaling':
      scaling_positions = [i for i, s in enumerate(self.stages)
                           if s.task_type == 'scaling']
      pos = (scaling_positions[-1] + 1) if scaling_positions else self._first_global_index()
      stage = DatasetStagePanel(self.scroll, self, 'scaling',
                                enabled=True, removable=True)
      self.stages.insert(pos, stage)
    elif t == 'phenix':
      self._append_stage('phenix', enabled=True, removable=True)
    self.sync_shared_controls()
    self._rebuild_pipeline()

  def remove_stage(self, stage):
    self.pipeline_sizer.Detach(stage)
    self.stages.remove(stage)
    stage.Destroy()
    self._rebuild_pipeline()

  def _rebuild_pipeline(self):
    self.pipeline_sizer.Clear(delete_windows=False)
    for s in self.stages:
      self.pipeline_sizer.Add(s, flag=wx.EXPAND | wx.ALL, border=5)
    self.scroll.Layout()
    self.scroll.SetupScrolling(scrollToTop=False)
    self.scroll.FitInside()
    self.Layout()

  def _select_initial_trial(self):
    if not self.all_trial_numbers:
      return
    if not self.new:
      for s in self.stages:
        if s.task is not None and s.task.trial is not None:
          num = str(s.task.trial.trial)
          if num in self.all_trial_numbers:
            self.trial.ctr.SetSelection(self.all_trial_numbers.index(num))
          return

  # -- helpers ---------------------------------------------------------------
  def _warn(self, msg):
    dlg = wx.MessageDialog(self, message=msg, caption='Warning',
                           style=wx.OK | wx.ICON_EXCLAMATION)
    dlg.ShowModal()
    dlg.Destroy()

  def onOK(self, e):
    msg = self.commit()
    if msg is not None:
      if msg:
        self._warn(msg)
      return   # an empty message means the user declined; keep the dialog open
    e.Skip()

  def commit(self):
    ''' Validate the dialog and create/update the dataset + its tasks. Returns
        an error message string on failure (nothing written), an empty string
        if the user declined to go ahead (nothing written), or None on success.
        Callable programmatically (e.g. from the new-dataset wizard).

        Tasks are content-addressed (see find_or_create_task): each enabled
        stage resolves to the existing task with the same type, trial,
        parameters and predecessor, or to a new one. Datasets whose pipelines
        agree up to a stage therefore share that stage's task and its jobs,
        and editing a stage's parameters moves the dataset to a different task
        rather than rewriting one other datasets may use. '''
    name = self.name.ctr.GetValue().strip()
    comment = self.comment.ctr.GetValue()
    mode = 'union' if self.selection_type_radio.union.GetValue() == 1 else 'intersection'

    if not self.all_trials:
      return 'No trials exist yet. Create a trial before building a dataset.'

    # Dataset names are unique in the database; report a clash here rather
    # than letting the insert fail. When editing, the dataset's own name is fine.
    if not name:
      return 'Enter a name for the dataset.'
    own_id = self.dataset.id if self.dataset is not None else None
    if any(d.name == name and d.id != own_id for d in self.db.get_all_datasets()):
      return 'A dataset named "%s" already exists. Choose another name.' % name
    # An existing dataset with no tasks has no trial to pre-select.
    if self.trial.ctr.GetStringSelection() not in self.all_trial_numbers:
      return 'Select a trial for the dataset.'
    trial = self.all_trials[self.all_trial_numbers.index(self.trial.ctr.GetStringSelection())]

    # Reference model / symmetry: cctbx.xfel.merge requires exactly one of a
    # reference model, or both a unit cell and a space group.
    sv = self.get_shared_values()
    model_stages = [s for s in self.stages
                    if s.is_enabled() and s.task_type in ('scaling', 'merging')]
    if model_stages and sv['model_mode'] == 'unknown' and (
        not sv['unit_cell'] or not sv['space_group']):
      return ('No reference model selected: provide both a unit cell and a '
              'space group (these can be pre-filled from the trial).')

    # Validate every enabled PHIL-backed stage before touching the database.
    for s in self.stages:
      if s.is_enabled():
        msg = s.push_scope()
        if msg is not None:
          return msg + '\nFix the parameters and press OK again'

    # With the shared model left blank every scaling and merging stage must
    # carry its own, set with Edit PHIL.
    if sv['model_mode'] == 'known' and not sv['model']:
      for s in model_stages:
        try:
          model = s.working_phil_scope.extract().scaling.model
        except Exception:
          model = None
        if not model:
          return ('Stage %d (%s) has no reference model.\nEnter a shared '
                  'reference model, set scaling.model for the stage with Edit '
                  'PHIL, or choose "No reference model" and provide a unit cell '
                  'and space group.'
                  % (self.stages.index(s) + 1, DATASET_STAGE_LABELS.get(s.task_type, s.task_type)))

    # Consecutive stages of one type with the same parameters (two identical
    # merging stages, say) would resolve to the same task, which a dataset can
    # hold only once; they would also compute the same thing twice.
    enabled = [s for s in self.stages if s.is_enabled()]
    for a, b in zip(enabled, enabled[1:]):
      if a.task_type == b.task_type and a.get_parameters() == b.get_parameters():
        return ('Two consecutive %s stages have the same parameters. Change one '
                'of them or remove it.' % DATASET_STAGE_LABELS.get(a.task_type, a.task_type))

    # Resolving an indexing ambiguity and then postrefining needs a reference
    # model: cosym aligns the patterns to each other, which fixes the indexing
    # only up to an overall choice, and anchoring that choice to the model is
    # what makes the result meaningful to postrefine against. The cosym README
    # calls this mandatory and notes that nothing enforces it, so enforce it
    # here. Checked against the stage scope rather than the wizard checkbox, so
    # a hand-edited step list is covered too. A mark1 merge is exempt: it has
    # no reference by design, and its postrefine step is a no-op (the worker
    # returns at once unless scaling.algorithm is mark0), so there is nothing
    # the anchor would make meaningful.
    for s in self.stages:
      if not s.is_enabled() or s.task_type != 'merging' or s.working_phil_scope is None:
        continue
      try:
        p = s.working_phil_scope.extract()
        steps = p.dispatch.step_list or []
        mark0 = p.scaling.algorithm == 'mark0'
        anchored = bool(p.modify.cosym.anchor) and bool(p.scaling.model)
      except Exception:
        continue        # cannot read the scope, so cannot judge it
      if mark0 and 'modify_cosym' in steps and 'postrefine' in steps and not anchored:
        return ('The merging stage resolves an indexing ambiguity with cosym and '
                'then postrefines, which needs a reference model to anchor the '
                'aligned patterns to.\nEither choose a reference model, or remove '
                'postrefine from the merging step list.')

    # Pipeline: resolve the enabled stages, in order, to tasks. Each stage's
    # parent is the task resolved for the stage before it, so the identity of
    # a stage covers everything upstream of it. Task rows may be created here;
    # nothing else is written until the user has agreed to the job count.
    checked = self.tag_checklist.ctr.GetCheckedItems()
    tags = [tag for tag_idx, tag in enumerate(self.all_tags) if tag_idx in checked]
    tasks = []
    for s in self.stages:
      if not s.is_enabled():
        continue
      task = self.db.find_or_create_task(s.task_type, trial.id, s.get_parameters(),
                                         parent_task_id=(tasks[-1].id if tasks else None),
                                         phil_scope=s.phil_scope)
      tasks.append(task)
      s.task = task

    # An active dataset starts submitting as soon as it is saved, so ask now if
    # that would be a lot of jobs. New datasets are saved inactive and are
    # asked when activated.
    merge_mode = list(MERGE_MODE_LABELS)[self.merge_mode.ctr.GetSelection()]
    if not self.new and self.dataset.active:
      from xfel.ui.db.job import predict_dataset_jobs
      counts = predict_dataset_jobs(self.db, dataset=self.dataset, trial=trial,
                                    tags=tags, tag_operator=mode, tasks=tasks, merge_mode=merge_mode)
      if not confirm_job_count(self, self.db, counts, 'Saving this dataset'):
        self.db.delete_orphan_tasks()
        return ''

    # Identity
    if self.new:
      self.dataset = self.db.create_dataset(name=name, comment=comment,
                                            active=False, tag_operator=mode,
                                            merge_mode=merge_mode)
    else:
      self.dataset.name = name
      self.dataset.comment = comment
      self.dataset.tag_operator = mode
      self.dataset.merge_mode = merge_mode

    # Tags
    for tag in self.all_tags:
      if tag in tags:
        if tag.name not in self.dataset_tagnames:
          self.dataset.add_tag(tag)
      else:
        if tag.name in self.dataset_tagnames:
          self.dataset.remove_tag(tag)

    old_tasks = self.dataset.tasks
    if [t.id for t in tasks] != [t.id for t in old_tasks]:
      for t in old_tasks:
        self.dataset.remove_task(t)
      for i, t in enumerate(tasks):
        self.dataset.add_task(t, sequence=i)
    # Tasks this dataset no longer uses stay if any job ran them (their
    # output folders are named after the task id); the rest are clutter.
    self.db.delete_orphan_tasks()

    return None


class DatasetWizard(BaseDialog):
  ''' A guided, 3-page front-end for creating a new dataset. It collects only
      the common choices (trial + tags, known/unknown structure, a few merging
      options) and then delegates the actual creation to DatasetDialog.commit(),
      so there is a single source of truth for how datasets + tasks are built.
      The full DatasetDialog remains available for editing afterwards. '''

  def __init__(self, parent, db, label_style='bold', content_style='normal',
               *args, **kwargs):
    self.db = db
    BaseDialog.__init__(self, parent, label_style=label_style,
                        content_style=content_style, size=(720, 560),
                        *args, **kwargs)
    self.SetTitle('New Dataset Wizard')

    # BaseDialog adds main_sizer to its envelope at proportion 0, so main_sizer
    # only claims its minimum height. Stretch it to fill the dialog so the
    # page area can absorb the slack and pin the nav row to the bottom.
    self.envelope.GetItem(self.main_sizer).SetProportion(1)

    self.all_trials = db.get_all_trials()
    self.all_trial_numbers = [str(t.trial) for t in self.all_trials]
    self.all_tags = db.get_all_tags()

    self.pages = []          # list of (title, panel)
    self.page = 0

    # Step title header
    self.step_lbl = wx.StaticText(self, label='')
    f = self.step_lbl.GetFont()
    f.SetWeight(wx.FONTWEIGHT_BOLD)
    f.SetPointSize(f.GetPointSize() + 2)
    self.step_lbl.SetFont(f)
    self.main_sizer.Add(self.step_lbl, flag=wx.ALL, border=12)
    self.main_sizer.Add(wx.StaticLine(self), flag=wx.EXPAND | wx.LEFT | wx.RIGHT,
                        border=8)

    # Page container
    self.page_panel = wx.Panel(self)
    self.page_sizer = wx.BoxSizer(wx.VERTICAL)
    self.page_panel.SetSizer(self.page_sizer)
    self.main_sizer.Add(self.page_panel, 1, flag=wx.EXPAND | wx.ALL, border=12)

    self._build_page1()
    self._build_page2()
    self._build_page3()

    # Navigation buttons, pinned to the bottom under a separator line. The
    # page_panel above takes all the stretch (proportion 1), so this row stays
    # anchored to the bottom edge of the dialog.
    self.main_sizer.Add(wx.StaticLine(self), flag=wx.EXPAND | wx.LEFT | wx.RIGHT,
                        border=8)
    nav = wx.BoxSizer(wx.HORIZONTAL)
    self.btn_cancel = wx.Button(self, wx.ID_CANCEL, 'Cancel')
    self.btn_back = wx.Button(self, label='< Back')
    self.btn_next = wx.Button(self, label='Next >')
    nav.Add(self.btn_cancel, flag=wx.RIGHT, border=5)
    nav.AddStretchSpacer()
    nav.Add(self.btn_back, flag=wx.RIGHT, border=5)
    nav.Add(self.btn_next)
    self.main_sizer.Add(nav, flag=wx.EXPAND | wx.ALL, border=12)
    self.Bind(wx.EVT_BUTTON, self.onBack, self.btn_back)
    self.Bind(wx.EVT_BUTTON, self.onNext, self.btn_next)

    # Fix the window to a size that fits the widest page. We deliberately do NOT
    # Fit() to the current page: page 1 is narrower than page 2, and fitting to
    # it would clip the reference-model row's Browse button on page 2.
    self.SetMinSize((720, 540))
    self.SetSize((720, 560))
    self._show_page(0)

  # ---- page construction ----------------------------------------------------

  def _build_page1(self):
    p = wx.Panel(self.page_panel)
    s = wx.BoxSizer(wx.VERTICAL)
    self.name = gctr.TextButtonCtrl(p, label='Name:', label_size=(120, -1),
                                    label_style='bold', ghost_button=False)
    self.trial = gctr.ChoiceCtrl(p, label='Trial:', label_size=(120, -1),
                                 ctrl_size=(150, -1),
                                 choices=self.all_trial_numbers)
    self.tag_checklist = gctr.CheckListCtrl(p, label='Tags:', label_size=(120, -1),
                                            label_style='normal',
                                            ctrl_size=(240, 160),
                                            direction='vertical', choices=[])
    self.selection_type_radio = gctr.RadioCtrl(p, label='Tag operator:',
                                               label_style='normal',
                                               label_size=(120, -1),
                                               direction='horizontal',
                                               items={'inter': 'intersection',
                                                      'union': 'union'})
    # How many of the trial's runs the ticked tags select under the chosen
    # operator, counted the way the pipeline selects them, so a wrong trial or
    # a tag the trial does not use shows up here rather than as a dataset that
    # runs with no data.
    self.run_count_lbl = wx.StaticText(p, label='')
    tag_names = [t.name for t in self.all_tags]
    if tag_names:
      self.tag_checklist.ctr.InsertItems(items=tag_names, pos=0)
    if self.all_trial_numbers:
      self.trial.ctr.SetSelection(len(self.all_trial_numbers) - 1)
    self.selection_type_radio.inter.SetValue(1)
    for c in (self.name, self.trial, self.tag_checklist, self.selection_type_radio):
      s.Add(c, flag=wx.EXPAND | wx.ALL, border=6)
    s.Add(self.run_count_lbl, flag=wx.LEFT | wx.RIGHT | wx.BOTTOM, border=12)
    p.SetSizer(s)
    self.page_sizer.Add(p, 1, flag=wx.EXPAND)
    self.pages.append(('Trial & tags', p))
    self.Bind(wx.EVT_CHOICE, self._onRunSelectionChanged, self.trial.ctr)
    self.Bind(wx.EVT_CHECKLISTBOX, self._onRunSelectionChanged, self.tag_checklist.ctr)
    self.Bind(wx.EVT_RADIOBUTTON, self._onRunSelectionChanged, self.selection_type_radio.inter)
    self.Bind(wx.EVT_RADIOBUTTON, self._onRunSelectionChanged, self.selection_type_radio.union)
    self._update_run_count()

  def _build_page2(self):
    p = wx.Panel(self.page_panel)
    s = wx.BoxSizer(wx.VERTICAL)
    intro = wx.StaticText(p, label='Will merging use a known reference '
                          'structure, or an unknown structure specified by a '
                          'unit cell and space group?')
    intro.Wrap(560)
    self.model_mode_radio = gctr.RadioCtrl(p, label='Structure:',
                                           label_style='normal', label_size=(120, -1),
                                           direction='vertical',
                                           items={'known': 'Known reference model',
                                                  'unknown': 'Unknown structure '
                                                  '(unit cell + space group)'})
    self.shared_model = gctr.TextButtonCtrl(p, label='Reference model:',
                                            label_size=(120, -1), label_style='normal',
                                            ctrl_size=(320, -1),
                                            big_button=True, big_button_label='Browse...',
                                            big_button_size=(120, -1),
                                            ghost_button=False)
    self.shared_unit_cell = gctr.TextButtonCtrl(p, label='Unit cell:',
                                                label_size=(120, -1), label_style='normal',
                                                ctrl_size=(320, -1), ghost_button=False)
    self.shared_space_group = gctr.TextButtonCtrl(p, label='Space group:',
                                                  label_size=(120, -1), label_style='normal',
                                                  ctrl_size=(320, -1), ghost_button=False)
    s.Add(intro, flag=wx.ALL, border=6)
    for c in (self.model_mode_radio, self.shared_model, self.shared_unit_cell,
              self.shared_space_group):
      s.Add(c, flag=wx.EXPAND | wx.ALL, border=6)
    p.SetSizer(s)
    self.page_sizer.Add(p, 1, flag=wx.EXPAND)
    self.pages.append(('Structure', p))

    self.model_mode_radio.known.SetValue(1)
    self.Bind(wx.EVT_RADIOBUTTON, self._update_model_mode, self.model_mode_radio.known)
    self.Bind(wx.EVT_RADIOBUTTON, self._update_model_mode, self.model_mode_radio.unknown)
    self.Bind(wx.EVT_BUTTON, self.onBrowseModel, self.shared_model.btn_big)

  def _build_page3(self):
    p = wx.Panel(self.page_panel)
    s = wx.BoxSizer(wx.VERTICAL)
    self.chk_ensemble = wx.CheckBox(p, label='Include ensemble refinement')
    self.chk_ensemble.SetValue(True)
    self.merge_mode = gctr.ChoiceCtrl(p, name='merge_mode', label='Merging schedule:',
                                      label_size=(200, -1), label_style='normal',
                                      ctrl_size=(260, -1), choices=list(MERGE_MODE_LABELS.values()))
    self.merge_mode.ctr.SetSelection(0)
    # Ticked for the user when the trial's symmetry has an indexing ambiguity,
    # but always theirs to change: the detection depends on a metric tolerance
    # and can flag a cell that is merely pseudo-symmetric.
    self.chk_cosym = wx.CheckBox(p, label='Resolve indexing ambiguity (cosym)')
    self._cosym_touched = False
    self.Bind(wx.EVT_CHECKBOX, self._onCosymToggle, self.chk_cosym)
    # How far the cell may be from a higher lattice symmetry for that symmetry
    # to count: the Le Page delta cosym itself uses. A pseudo-symmetric cell
    # can pick up extra, spurious indexing modes at a loose tolerance, so the
    # user can tighten it until the count matches what the data show.
    self.cosym_max_delta = gctr.SpinCtrl(p, name='cosym_max_delta',
                                         label='Lattice tolerance (\u00b0):',
                                         label_size=(200, -1), label_style='normal',
                                         ctrl_size=(150, -1), ctrl_value=str(LATTICE_SYMMETRY_MAX_DELTA),
                                         ctrl_min=0.0, ctrl_max=20.0, ctrl_step=0.5,
                                         ctrl_digits=2)
    self.Bind(EVT_FLOATSPIN, self._onCosymMaxDelta, self.cosym_max_delta.ctr)
    self.shared_d_min = gctr.SpinCtrl(p, label='High res. limit (d_min):',
                                      label_size=(200, -1), label_style='normal',
                                      ctrl_size=(150, -1), ctrl_value='1.5',
                                      ctrl_min=0.1, ctrl_max=100.0, ctrl_step=0.1,
                                      ctrl_digits=2)
    self.shared_n_bins = gctr.SpinCtrl(p, label='Number of bins:',
                                       label_size=(200, -1), label_style='normal',
                                       ctrl_size=(150, -1), ctrl_value='20',
                                       ctrl_min=1, ctrl_max=1000, ctrl_step=1,
                                       ctrl_digits=0)
    s.Add(self.merge_mode, flag=wx.EXPAND | wx.ALL, border=6)
    s.Add(self.chk_ensemble, flag=wx.ALL, border=10)
    s.Add(self.chk_cosym, flag=wx.ALL, border=10)
    s.Add(self.cosym_max_delta, flag=wx.EXPAND | wx.LEFT | wx.RIGHT | wx.BOTTOM, border=6)
    s.Add(self.shared_d_min, flag=wx.EXPAND | wx.ALL, border=6)
    s.Add(self.shared_n_bins, flag=wx.EXPAND | wx.ALL, border=6)
    p.SetSizer(s)
    self.page_sizer.Add(p, 1, flag=wx.EXPAND)
    self.pages.append(('Options', p))

  # ---- structure page helpers ----------------------------------------------

  def _selected_trial(self):
    if not self.all_trials:
      return None
    sel = self.trial.ctr.GetStringSelection()
    if not sel or sel not in self.all_trial_numbers:
      return None
    return self.all_trials[self.all_trial_numbers.index(sel)]

  def _selected_tags(self):
    names = set(self.tag_checklist.ctr.GetString(i)
                for i in self.tag_checklist.ctr.GetCheckedItems())
    return [t for t in self.all_tags if t.name in names]

  def _onRunSelectionChanged(self, e):
    self._update_run_count()
    e.Skip()

  def _update_run_count(self):
    ''' Say how many runs the trial, tags and operator select, the way the
        pipeline will select them (predict_dataset_jobs): every ticked tag must
        be one the trial uses, and the runs come from the trial's run groups by
        tag under the operator. '''
    trial = self._selected_trial()
    if trial is None:
      self.run_count_lbl.SetLabel('')
      return
    tags = self._selected_tags()
    try:
      if not tags:
        label = 'Runs selected: none (no tags ticked)'
      else:
        trial_tag_ids = set(t.id for t in trial.tags)
        unused = [t.name for t in tags if t.id not in trial_tag_ids]
        if unused:
          label = ('Runs selected: none (tag%s %s not used by trial %s)'
                   % ('s' if len(unused) > 1 else '', ', '.join(unused), trial.trial))
        else:
          mode = 'union' if self.selection_type_radio.union.GetValue() else 'intersection'
          seen = set()
          for rungroup in trial.rungroups:
            for run in self.db.get_rungroup_runs_by_tags(rungroup, tags, mode):
              seen.add(run.id)
          total = len(self.db.get_trial_runs(trial.id))
          label = ('Runs selected: %d of %d in trial %s (%s of %d tag%s)'
                   % (len(seen), total, trial.trial, mode, len(tags),
                      's' if len(tags) > 1 else ''))
    except Exception as exc:
      label = 'Runs selected: could not be counted (%s)' % exc
    self.run_count_lbl.SetLabel(label)
    self.page_panel.Layout()

  def _confirm_reference_matches_trial(self):
    ''' With a known reference model, warn when the trial's symmetry would be
        rejected by the merge filter against it. Returns False to stay on the
        page. A warning rather than a refusal: the comparison reads the trial's
        indexing parameters, and the user may know better. '''
    if not self.model_mode_radio.known.GetValue():
      return True
    msg = trial_reference_symmetry_mismatch(
      self.db, self._selected_trial(), self.shared_model.ctr.GetValue())
    if msg is None:
      return True
    dlg = wx.MessageDialog(self, message=msg + '\n\nContinue anyway?',
                           caption='Trial and reference symmetry differ',
                           style=wx.YES_NO | wx.NO_DEFAULT | wx.ICON_WARNING)
    answer = dlg.ShowModal()
    dlg.Destroy()
    return answer == wx.ID_YES

  def _onCosymToggle(self, e):
    # Once the user has an opinion, stop overriding it when they navigate back
    # and forth between the pages.
    self._cosym_touched = True
    e.Skip()

  def _onCosymMaxDelta(self, e):
    self._update_cosym_suggestion()
    self.page_panel.Layout()
    e.Skip()

  def _update_cosym_suggestion(self):
    ''' Tick the cosym box, and say what was found, when the trial's symmetry has
        an indexing ambiguity. The label carries how far the cell is from the
        lattice symmetry that implies the ambiguity, because that is what says
        whether to believe the count: an exact metric makes it a certainty, while
        a fraction of a degree makes it an inference from the tolerance that the
        data may or may not bear out. Only ever a suggestion: an explicit choice
        by the user is left alone. '''
    ambiguity = get_trial_indexing_ambiguity(self.db, self._selected_trial(),
                                             max_delta=self.cosym_max_delta.ctr.GetValue())
    if ambiguity.n_cosets > 1:
      if ambiguity.max_delta is not None and ambiguity.max_delta >= 0.005:
        detail = 'lattice %.2f\u00b0 from %s' % (ambiguity.max_delta,
                                                ambiguity.lattice_symmetry)
      else:
        detail = 'lattice is exactly %s' % ambiguity.lattice_symmetry
      label = ('Resolve indexing ambiguity (cosym) \u2014 %d indexing modes, %s'
               % (ambiguity.n_cosets, detail))
      if not self.model_mode_radio.known.GetValue():
        # No reference to anchor to: the aligned frame is arbitrary but
        # self-consistent, and the merged mtz carries it to later merges.
        label += '\n(no reference model: indexing frame will be arbitrary but consistent)'
      self.chk_cosym.SetLabel(label)
    else:
      self.chk_cosym.SetLabel(
        'Resolve indexing ambiguity (cosym) \u2014 none found for this symmetry at this tolerance')
    if not self._cosym_touched:
      self.chk_cosym.SetValue(ambiguity.n_cosets > 1)

  def _update_model_mode(self, e=None):
    known = self.model_mode_radio.known.GetValue()
    self.shared_model.Enable(known)
    self.shared_unit_cell.Enable(not known)
    self.shared_space_group.Enable(not known)
    if not known:
      uc, sg = get_trial_symmetry(self.db, self._selected_trial())
      if uc and not self.shared_unit_cell.ctr.GetValue().strip():
        self.shared_unit_cell.ctr.SetValue(uc)
      if sg and not self.shared_space_group.ctr.GetValue().strip():
        self.shared_space_group.ctr.SetValue(sg)
    if e is not None:
      e.Skip()

  def onBrowseModel(self, e):
    fdlg = wx.FileDialog(self, message="Select reference model",
                         defaultDir=os.curdir, wildcard="*",
                         style=wx.FD_OPEN | wx.FD_FILE_MUST_EXIST)
    if fdlg.ShowModal() == wx.ID_OK:
      self.shared_model.ctr.SetValue(fdlg.GetPaths()[0])
    fdlg.Destroy()

  # ---- navigation -----------------------------------------------------------

  def _show_page(self, i):
    self.page = i
    for j, (title, panel) in enumerate(self.pages):
      self.page_sizer.Show(j, j == i)
    self.step_lbl.SetLabel('Step %d of %d — %s'
                           % (i + 1, len(self.pages), self.pages[i][0]))
    self.btn_back.Enable(i > 0)
    self.btn_next.SetLabel('Finish' if i == len(self.pages) - 1 else 'Next >')
    if i == 0:
      self._update_run_count()
    if i == 1:
      self._update_model_mode()
    if i == 2:
      self._update_cosym_suggestion()
    self.page_panel.Layout()
    self.Layout()

  def onBack(self, e):
    if self.page > 0:
      self._show_page(self.page - 1)

  def onNext(self, e):
    err = self._validate_page(self.page)
    if err:
      wx.MessageBox(err, 'Incomplete', wx.OK | wx.ICON_WARNING, self)
      return
    if self.page == 1 and not self._confirm_reference_matches_trial():
      return
    if self.page < len(self.pages) - 1:
      self._show_page(self.page + 1)
    else:
      self._finish()

  def _validate_page(self, i):
    if i == 0:
      if not self.all_trials:
        return 'No trials exist yet. Create a trial before building a dataset.'
      if not self.name.ctr.GetValue().strip():
        return 'Please enter a name for the dataset.'
    elif i == 1:
      if self.model_mode_radio.known.GetValue():
        if not self.shared_model.ctr.GetValue().strip():
          return 'Select a reference model, or choose the unknown-structure option.'
      else:
        if not self.shared_unit_cell.ctr.GetValue().strip() or \
           not self.shared_space_group.ctr.GetValue().strip():
          return 'Provide both a unit cell and a space group.'
    return None

  # ---- finish ---------------------------------------------------------------

  def _collect_values(self):
    trial = self._selected_trial()
    tags = [self.tag_checklist.ctr.GetString(i)
            for i in self.tag_checklist.ctr.GetCheckedItems()]
    known = self.model_mode_radio.known.GetValue()
    return {
      'name': self.name.ctr.GetValue().strip(),
      'trial_number': trial.trial if trial is not None else None,
      'tags': tags,
      'tag_operator': 'union' if self.selection_type_radio.union.GetValue() == 1
                      else 'intersection',
      'merge_mode': list(MERGE_MODE_LABELS)[self.merge_mode.ctr.GetSelection()],
      'model_mode': 'known' if known else 'unknown',
      'model': self.shared_model.ctr.GetValue().strip(),
      'unit_cell': self.shared_unit_cell.ctr.GetValue().strip(),
      'space_group': self.shared_space_group.ctr.GetValue().strip(),
      'd_min': self.shared_d_min.ctr.GetValue(),
      'n_bins': self.shared_n_bins.ctr.GetValue(),
      'ensemble_refinement': self.chk_ensemble.GetValue(),
      'cosym': self.chk_cosym.GetValue(),
      'cosym_max_delta': self.cosym_max_delta.ctr.GetValue(),
    }

  def _finish(self):
    values = self._collect_values()
    # Delegate creation to the full dialog (built but never shown) so all the
    # PHIL assembly, validation and task wiring stays in one place.
    backing = DatasetDialog(self, self.db)
    backing.populate_from_wizard(values)
    err = backing.commit()
    backing.Destroy()
    if err is not None:
      if err:
        wx.MessageBox(err, 'Could not create dataset', wx.OK | wx.ICON_ERROR, self)
      return
    self.EndModal(wx.ID_OK)


class SelectTasksDialog(BaseDialog):
  def __init__(self, parent, dataset,
               label_style='bold',
               content_style='normal',
               db=None,
               *args, **kwargs):
    BaseDialog.__init__(self, parent, label_style=label_style,
                        content_style=content_style, *args, **kwargs)

    self.db = db
    self.dataset = dataset

    self.top_sizer = wx.BoxSizer(wx.HORIZONTAL)

    self.button_panel = wx.Panel(self)
    self.button_sizer = wx.BoxSizer(wx.VERTICAL)
    self.button_panel.SetSizer(self.button_sizer)

    self.tasks_panel = ScrolledPanel(self, size=(500, 400))

    # Populate tasks with current values from db
    self.dataset_tasks = [t for t in dataset.tasks]
    self.dataset_task_ids = [t.id for t in self.dataset_tasks]
    self.all_tasks = self.db.get_all_tasks()
    choices = []
    selected = []
    for task in self.all_tasks:
      selected.append(task.id in self.dataset_task_ids)
      desc = "[%d] %s"%(task.id, task.type)
      if task.trial is not None:
        desc += " (trial %d)"%task.trial.trial

      choices.append(desc)

    self.tasks_list = gctr.CheckListCtrl(self.tasks_panel,
                                         label='Select tasks',
                                         label_size=(40, -1),
                                         label_style='normal',
                                         ctrl_size=(450, 350),
                                         direction='vertical',
                                         choices=choices)
    for i in range(len(selected)):
      self.tasks_list.ctr.Check(i, selected[i])

    self.tasks_sizer = wx.BoxSizer(wx.VERTICAL)
    self.tasks_panel.SetSizer(self.tasks_sizer)

    self.tasks_sizer.Add(self.tasks_list, 1, flag=wx.EXPAND)

    # Add panels to main sizer
    self.top_sizer.Add(self.button_panel,
                       flag=wx.LEFT, border=10)
    self.top_sizer.Add(self.tasks_panel,
                       flag=wx.EXPAND | wx.RIGHT | wx.LEFT, border=10)
    self.main_sizer.Add(self.top_sizer,
                        flag=wx.EXPAND| wx.TOP | wx.BOTTOM, border=10)
    # Dialog control
    dialog_box = self.CreateSeparatedButtonSizer(wx.OK | wx.CANCEL)
    self.main_sizer.Add(dialog_box,
                   flag=wx.EXPAND | wx.ALL,
                   border=10)

    self.Layout()
    self.SetTitle('Select tasks')

    # Button bindings
    self.Bind(wx.EVT_BUTTON, self.onOK, id=wx.ID_OK)

  def onOK(self, e):
    for task in self.dataset_tasks:
      self.dataset.remove_task(task)

    for i, task in enumerate(self.all_tasks):
      if self.tasks_list.ctr.IsChecked(i):
        self.dataset.add_task(task)

    e.Skip()

# When a dataset cuts a new version, and with it a merging job, as its runs'
# local jobs finish. Keys are what the database stores; the order is the order
# the choice controls offer them, default first.
MERGE_MODE_LABELS = collections.OrderedDict([
  ('incremental', 'Merge as runs finish (default)'),
  ('per_run',     'Merge after every run'),
  ('complete',    'Merge once all runs finish'),
])

# ------------------------------ Cluster Options ----------------------------- #

CELL_PARAMETERS = ('a', 'b', 'c', 'alpha', 'beta', 'gamma')
CELL_PARAMETER_LABELS = dict(zip(CELL_PARAMETERS, ('a', 'b', 'c', u'α', u'β', u'γ')))

def free_cell_parameters(space_group_symbol):
  ''' The unit cell parameters the space group leaves free to vary, in the
      order of CELL_PARAMETERS. They are read off a cell cctbx generates to
      obey the group's symmetry: a length is fixed when the symmetry makes it
      equal to an earlier one, an angle when it is held at 90 or 120 degrees
      or made equal to an earlier free angle. This tells apart settings the
      crystal system alone does not, such as monoclinic unique axis c (gamma
      free rather than beta) or rhombohedral axes (a and alpha free). '''
  from cctbx.sgtbx import space_group_info
  cell = space_group_info(space_group_symbol).any_compatible_unit_cell(volume=1.e6).parameters()
  def same(i, j):
    return abs(cell[i] - cell[j]) < 1.e-6
  free = []
  for i, name in enumerate(CELL_PARAMETERS):
    if i < 3:
      fixed = any(same(i, j) for j in range(i))
    else:
      fixed = abs(cell[i] - 90.) < 1.e-6 or abs(cell[i] - 120.) < 1.e-6 or \
              any(same(i, j) for j in range(3, i))
    if not fixed:
      free.append(name)
  return free

class ClusterOptionsDialog(BaseDialog):
  ''' Settings for clustering the unit cells on the Unit Cell tab: the DBSCAN
      epsilon and which cell parameters make up the feature vector. Parameters
      the trial's space group fixes cannot be chosen. On OK, eps, features,
      plot_all_pairs and side_plot hold the validated values. '''

  SIDE_PLOTS = collections.OrderedDict([('probability', 'Probability plot'),
                                        ('volume', 'Cell volume histogram')])

  def __init__(self, parent, eps, features, space_group, plot_all_pairs=False,
               side_plot='probability',
               label_style='bold',
               content_style='normal',
               *args, **kwargs):

    BaseDialog.__init__(self, parent,
                        label_style=label_style,
                        content_style=content_style,
                        *args, **kwargs)

    self.eps = eps
    self.features = list(features)
    self.plot_all_pairs = plot_all_pairs
    self.side_plot = side_plot
    free = free_cell_parameters(space_group)

    self.plot_eps = gctr.OptionCtrl(self,
                                    name='uc_plot_eps',
                                    label='Cluster epsilon',
                                    sub_labels=[''],
                                    label_size=(160, -1),
                                    ctrl_size=(80, -1),
                                    items=[('eps', eps)])
    self.main_sizer.Add(self.plot_eps, flag=wx.EXPAND | wx.ALL, border=10)

    self.features_box = wx.StaticBox(self, label='Feature vector')
    features_sizer = wx.StaticBoxSizer(self.features_box, wx.VERTICAL)
    note = wx.StaticText(self, label='Unit cell parameters to cluster on. Space group %s fixes the greyed-out ones.' % space_group)
    note.Wrap(360)
    features_sizer.Add(note, flag=wx.ALL, border=5)

    grid = wx.FlexGridSizer(2, 3, 5, 30)
    self.feature_checks = {}
    for name in CELL_PARAMETERS:
      chk = wx.CheckBox(self, name='uc_feature_' + name, label=CELL_PARAMETER_LABELS[name])
      chk.SetValue(name in self.features and name in free)
      chk.Enable(name in free)
      setup_tooltip(chk)
      self.feature_checks[name] = chk
      grid.Add(chk)
    features_sizer.Add(grid, flag=wx.ALL, border=10)
    self.main_sizer.Add(features_sizer, flag=wx.EXPAND | wx.ALL, border=10)

    self.chk_all_pairs = wx.CheckBox(self, name='uc_plot_all_pairs', label='Plot all pairs of features')
    self.chk_all_pairs.SetValue(plot_all_pairs)
    setup_tooltip(self.chk_all_pairs)
    self.main_sizer.Add(self.chk_all_pairs, flag=wx.ALL, border=10)

    self.side_plot_radio = gctr.RadioCtrl(self,
                                          name='uc_side_plot',
                                          label='Beside the projections:',
                                          label_size=(160, -1),
                                          label_style='normal',
                                          direction='horizontal',
                                          items=self.SIDE_PLOTS)
    getattr(self.side_plot_radio, side_plot if side_plot in self.SIDE_PLOTS else 'probability').SetValue(True)
    self.main_sizer.Add(self.side_plot_radio, flag=wx.ALL, border=10)

    dialog_box = self.CreateSeparatedButtonSizer(wx.OK | wx.CANCEL)
    self.main_sizer.Add(dialog_box, flag=wx.EXPAND | wx.ALL, border=10)

    self.SetTitle('Cluster options')
    self.Fit()

    self.Bind(wx.EVT_BUTTON, self.onOK, id=wx.ID_OK)

  def onOK(self, e):
    try:
      eps = float(self.plot_eps.eps.GetValue())
      assert eps > 0
    except (ValueError, AssertionError):
      wx.MessageBox('Cluster epsilon must be a positive number.',
                    'Warning!', wx.ICON_EXCLAMATION)
      return
    features = [name for name in CELL_PARAMETERS if self.feature_checks[name].GetValue()]
    if len(features) < 2:
      wx.MessageBox('Choose at least two unit cell parameters to cluster on.',
                    'Warning!', wx.ICON_EXCLAMATION)
      return
    self.eps = eps
    self.features = features
    self.plot_all_pairs = self.chk_all_pairs.GetValue()
    self.side_plot = [key for key in self.SIDE_PLOTS if getattr(self.side_plot_radio, key).GetValue()][0]
    e.Skip()

class OutlierOptionsDialog(BaseDialog):
  ''' Which unit cells the Unit Cell tab takes as outliers. The histograms
      leave them out; the cluster plot clusters on every cell and then zooms
      in on the rest. mode is one of MODES: 'none' keeps every cell, 'iqr'
      rejects the cells with a parameter more than iqr_ratio interquartile
      ranges outside that parameter's quartiles, and 'ranges' keeps the cells
      within the given limits. ranges is six (low, high) pairs in the order of
      CELL_PARAMETERS, either limit None when left blank, meaning no limit on
      that side. hide_unclustered is whether the cluster plot leaves out the
      cells no cluster claimed. On OK, mode, iqr_ratio, ranges and
      hide_unclustered hold the validated values; the ratio and the ranges are
      kept whichever mode is chosen so they are there on the next visit. '''

  MODES = collections.OrderedDict([('none', 'Keep all cells'),
                                   ('iqr', 'Reject outliers by interquartile range'),
                                   ('ranges', 'Keep only cells within these ranges')])
  UNITS = dict(zip(CELL_PARAMETERS, [u'\u212b'] * 3 + [u'\u00b0'] * 3))

  def __init__(self, parent, mode='iqr', iqr_ratio=1.5, ranges=None, hide_unclustered=True,
               label_style='bold',
               content_style='normal',
               *args, **kwargs):

    BaseDialog.__init__(self, parent,
                        label_style=label_style,
                        content_style=content_style,
                        *args, **kwargs)

    self.mode = mode if mode in self.MODES else 'iqr'
    self.iqr_ratio = iqr_ratio
    self.ranges = tuple(ranges) if ranges is not None else ((None, None),) * len(CELL_PARAMETERS)
    self.hide_unclustered = hide_unclustered
    indent = 25

    self.mode_radios = collections.OrderedDict()
    for i, (key, label) in enumerate(self.MODES.items()):
      self.mode_radios[key] = wx.RadioButton(self, label=label, style=wx.RB_GROUP if i == 0 else 0)
    self.mode_radios[self.mode].SetValue(True)

    self.main_sizer.Add(self.mode_radios['none'], flag=wx.ALL, border=10)

    self.main_sizer.Add(self.mode_radios['iqr'], flag=wx.LEFT | wx.RIGHT | wx.TOP, border=10)
    iqr_sizer = wx.BoxSizer(wx.HORIZONTAL)
    self.iqr_label = wx.StaticText(self, label='IQR ratio:')
    self.iqr_ctrl = wx.TextCtrl(self, name='uc_outlier_iqr_ratio', value='%g' % iqr_ratio, size=(80, -1))
    setup_tooltip(self.iqr_ctrl)
    iqr_sizer.Add(self.iqr_label, flag=wx.ALIGN_CENTER_VERTICAL | wx.RIGHT, border=10)
    iqr_sizer.Add(self.iqr_ctrl, flag=wx.ALIGN_CENTER_VERTICAL)
    self.main_sizer.Add(iqr_sizer, flag=wx.LEFT, border=10 + indent)
    self.main_sizer.AddSpacer(10)

    self.main_sizer.Add(self.mode_radios['ranges'], flag=wx.LEFT | wx.RIGHT | wx.TOP, border=10)
    self.range_note = wx.StaticText(self, label='Leave a limit blank for none on that side.')
    self.main_sizer.Add(self.range_note, flag=wx.LEFT | wx.TOP, border=10 + indent)
    grid = wx.FlexGridSizer(len(CELL_PARAMETERS) + 1, 4, 5, 10)
    self.range_widgets = [self.range_note]
    for label in ('', 'Minimum', 'Maximum', ''):
      header = wx.StaticText(self, label=label)
      self.range_widgets.append(header)
      grid.Add(header)
    self.range_ctrls = collections.OrderedDict()
    for name, (low, high) in zip(CELL_PARAMETERS, self.ranges):
      label = wx.StaticText(self, label=CELL_PARAMETER_LABELS[name])
      ctrls = tuple(wx.TextCtrl(self, value='' if value is None else '%g' % value, size=(90, -1))
                    for value in (low, high))
      unit = wx.StaticText(self, label=self.UNITS[name])
      self.range_ctrls[name] = ctrls
      self.range_widgets.extend((label, unit) + ctrls)
      grid.Add(label, flag=wx.ALIGN_CENTER_VERTICAL)
      grid.Add(ctrls[0])
      grid.Add(ctrls[1])
      grid.Add(unit, flag=wx.ALIGN_CENTER_VERTICAL)
    self.main_sizer.Add(grid, flag=wx.LEFT | wx.RIGHT | wx.TOP, border=10 + indent)
    self.main_sizer.AddSpacer(10)

    self.chk_hide_unclustered = wx.CheckBox(self, name='uc_outlier_hide_unclustered',
                                            label='Hide unclustered cells in the cluster plot')
    self.chk_hide_unclustered.SetValue(hide_unclustered)
    setup_tooltip(self.chk_hide_unclustered)
    self.main_sizer.Add(self.chk_hide_unclustered, flag=wx.ALL, border=10)

    dialog_box = self.CreateSeparatedButtonSizer(wx.OK | wx.CANCEL)
    self.main_sizer.Add(dialog_box, flag=wx.EXPAND | wx.ALL, border=10)

    self.SetTitle('Outlier rejection')
    self.onMode(None)
    self.Fit()

    for radio in self.mode_radios.values():
      self.Bind(wx.EVT_RADIOBUTTON, self.onMode, radio)
    self.Bind(wx.EVT_BUTTON, self.onOK, id=wx.ID_OK)

  def selected_mode(self):
    return [key for key, radio in self.mode_radios.items() if radio.GetValue()][0]

  def onMode(self, e):
    mode = self.selected_mode()
    self.iqr_label.Enable(mode == 'iqr')
    self.iqr_ctrl.Enable(mode == 'iqr')
    for widget in self.range_widgets:
      widget.Enable(mode == 'ranges')

  def onOK(self, e):
    mode = self.selected_mode()
    # A field of the mode not in use that does not parse keeps its old value
    # rather than blocking OK over something greyed out.
    try:
      iqr_ratio = float(self.iqr_ctrl.GetValue())
      assert iqr_ratio >= 0
    except (ValueError, AssertionError):
      if mode == 'iqr':
        wx.MessageBox('IQR ratio must be a number, zero or greater.',
                      'Warning!', wx.ICON_EXCLAMATION)
        return
      iqr_ratio = self.iqr_ratio
    ranges = []
    for name, previous in zip(CELL_PARAMETERS, self.ranges):
      label = CELL_PARAMETER_LABELS[name]
      try:
        low, high = [float(text) if text else None
                     for text in (ctrl.GetValue().strip() for ctrl in self.range_ctrls[name])]
      except ValueError:
        if mode == 'ranges':
          wx.MessageBox(u'The limits on %s must be numbers, or blank for no limit.' % label,
                        'Warning!', wx.ICON_EXCLAMATION)
          return
        low, high = previous
      if low is not None and high is not None and low > high:
        if mode == 'ranges':
          wx.MessageBox(u'The minimum of %s is greater than its maximum.' % label,
                        'Warning!', wx.ICON_EXCLAMATION)
          return
        low, high = previous
      ranges.append((low, high))
    if mode == 'ranges' and all(limit is None for pair in ranges for limit in pair):
      wx.MessageBox('Give at least one limit, or choose to keep all cells.',
                    'Warning!', wx.ICON_EXCLAMATION)
      return
    self.mode = mode
    self.iqr_ratio = iqr_ratio
    self.ranges = tuple(ranges)
    self.hide_unclustered = self.chk_hide_unclustered.GetValue()
    e.Skip()
