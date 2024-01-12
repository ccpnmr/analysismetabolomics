"""
Module Documentation here

A control panel module for overlaying simuations onto sample spectra for quantifying sample components.
This module requires an external NEF database of metabolites to read.
"""
#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (https://www.ccpn.ac.uk) 2014 - 2023"
__credits__ = ("Ed Brooksbank, Joanna Fox, Morgan Hayward, Victoria A Higman, Luca Mureddu",
               "Eliza Płoskoń, Timothy J Ragan, Brian O Smith, Gary S Thompson & Geerten W Vuister")
__licence__ = ("CCPN licence. See https://ccpn.ac.uk/software/licensing/")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, https://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Morgan Hayward $"
__dateModified__ = "$dateModified: 2023-12-12 17:06:49 +0000 (Tue, December 12, 2023) $"
__version__ = "$Revision: 3.2.0 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Morgan Hayward $"
__date__ = "$Date: 2023-05-26 13:40:33 +0000 (Fri, May 26, 2023) $"
#=========================================================================================
# Start of code
#=========================================================================================


import os, copy, json, pprint, math, shutil, pandas, operator, numpy
from collections import OrderedDict as OD

import pandas as pd
import numpy as np
from math import log10
from ccpn.ui.gui.lib.Strip import Strip1d
from ccpn.framework.Current import Strip
from PyQt5 import QtCore, QtGui, QtWidgets
from ccpn.ui.gui.modules.CcpnModule import CcpnModule
from ccpn.framework.lib.Plugin import Plugin
from ccpn.ui.gui.modules.PluginModule import PluginModule
from ccpn.ui.gui.widgets.FileDialog import LineEditButtonDialog
from ccpn.ui.gui.widgets.Label import Label
from ccpn.ui.gui.widgets.LineEdit import LineEdit
from ccpn.ui.gui.widgets.TextEditor import TextEditor
from ccpn.ui.gui.widgets.DoubleSpinbox import DoubleSpinbox
from ccpn.ui.gui.widgets.Spinbox import Spinbox
from ccpn.ui.gui.widgets.RadioButtons import RadioButtons
from ccpn.ui.gui.widgets.Button import Button
from ccpn.ui.gui.widgets.ButtonList import ButtonList
from ccpn.ui.gui.widgets.MessageDialog import showYesNoWarning, showWarning, showMessage, showYesNo, showOkCancel
from ccpn.ui.gui.widgets.ProjectTreeCheckBoxes import ProjectTreeCheckBoxes
from ccpn.ui.gui.widgets.CheckBox import CheckBox
from ccpn.ui.gui.widgets.PulldownList import PulldownList
from ccpn.ui.gui.widgets.Spacer import Spacer
from ccpn.ui.gui.widgets.ScrollArea import ScrollArea
from ccpn.ui.gui.widgets.Frame import Frame
from ccpn.ui.gui.widgets.Slider import Slider
from ccpn.ui.gui.widgets.GuiTable import GuiTable
from ccpn.ui.gui.widgets.table.Table import Table
from ccpn.ui.gui.widgets.FileDialog import NefFileDialog
from ccpn.ui.gui.widgets.MessageDialog import showInfo
from ccpn.util.nef import GenericStarParser, StarIo
from ccpn.util.nef.GenericStarParser import SaveFrame, DataBlock, DataExtent, Loop, LoopRow
from functools import partial
from ccpn.core.lib.ContextManagers import undoBlock
from ccpn.util.decorators import logCommand
from ccpn.core.lib.Notifiers import Notifier
from ccpn.AnalysisMetabolomics.lib.testing.Classes.Simulator import Simulator
from ccpn.AnalysisMetabolomics.lib.testing.Classes.NefDatabaseCaller import NefDatabaseCaller
from ccpn.AnalysisMetabolomics.lib.testing.Functions.LineshapeCreator import createLineshape
from ccpn.plugins.development.pluginAddons import _addRow, _addColumn, _addVerticalSpacer, _setWidth, _setWidgetProperties
from ccpn.util.Colour import hexToRgbRatio
from ccpn.ui.gui.widgets.SettingsWidgets import SpectrumDisplaySelectionWidget, SpectrumGroupSelectionWidget, ObjectSelectionWidget
from ccpn.core.SpectrumGroup import SpectrumGroup
from ccpn.core.Spectrum import Spectrum
from ccpn.core.DataTable import DataTable
from scipy import spatial


############
# Settings #
############

# Widths in pixels for nice widget alignments, length depends on the number of fixed columns in the plugin.
# Variable number of columns will take the last value in the list
columnWidths = [200, 150]
ALL = '<Use all>'
UseCurrent = '<Use active>'
IncludeCurrent = '<Current Strip>'
UseLastOpened = '<Use last opened>'  # used for last opened display
NO_STRIP = 'noStrip'
SelectToAdd = '> select-to-add <'

# Set some tooltip texts
help = {'SpectrumGroup' : 'Select spectrum group',
        'ResultsTable':   'Select the results table to read from and save to.',
        'Spectrum'      : 'Select spectrum',
        'MetaboliteList': 'Select the database to reference from',
        'Metabolite'    : 'Select the metabolite to add to the overlay',
        }
simulationColumns = ('simulation_type',
                     'spectrometer_frequency',
                     'metabolite_concentration',
                     'concentration_units',
                     'sample_pH',
                     'temperature',
                     'original_database',
                     'ccpn_database_relative_path',
                     'spectrum_name',
                     'sample_name',
                     'simulation_origin')


class ProfileByReferenceModule(CcpnModule):
    includeSettingsWidget = True
    maxSettingsState = 2  # states are defined as: 0: invisible, 1: both visible, 2: only settings visible
    settingsPosition = 'left'
    className = 'ProfileByReferenceModule'
    _includeInLastSeen = False

    def __init__(self, mainWindow, databaseDirectoryPath, plugin=None, application=None, **kwds):
        CcpnModule.__init__(self, mainWindow=mainWindow, name='ProfileByReference', )

        # Import some functionality for placing widgets on the grid and setting their properties
        # from .pluginAddons import _addRow, _addColumn, _addVerticalSpacer, _setWidth, _setWidgetProperties

        self.project = mainWindow.project
        self.current = mainWindow.current
        self.scrollArea = ScrollArea(self.mainWidget, grid=(0, 0))
        self.scrollArea.setWidgetResizable(True)
        self.scrollAreaLayout = Frame(None, setLayout=True)
        self.scrollArea.setWidget(self.scrollAreaLayout)
        self.scrollAreaLayout.setContentsMargins(20, 20, 20, 20)

        showInfo('Disclaimer',
                 'The Profile By Reference module is in alpha state, therefore some processes may be slow and have bugs that can effect the quality of data interpretation. As such we do not yet recommend this module for large projects. \n\nSAVING THE PROJECT DOES NOT YET SAVE METABOLITE PROFILING. IF YOU WANT TO USE PROFILING RESULTS FROM Profile By Reference MAKE SURE YOU EXPORT THE deconv_ DATA TABLE BEFORE CLOSING THE PROJECT.')

        # self.resultsTables = OD()
        self.resultsTable = None
        self.profileTable = None
        self.metaboliteSimulations = OD()
        self.simulatedSpectrum = None
        self.sumSpectra = OD()
        self.subSpectra = OD()
        self.expSpectrumGroups = []
        self.expSpecGroup = None
        self.expSpectra = []
        # self.expSpec = None
        # self.expSpecMeanIntensity = 0
        # self.expSpecFreq = 0
        self.refSpecGroup = None
        self.notifiers = []
        self.unsavedChanges = False

        # New layout for storing widgets. Temporary widgets are stored in a dictionary as they are collectively removed
        # when refreshing the simulation type. The core widgets do not need a dictionary to store them.
        self.temporaryLabels = OD()
        self.temporarySpinboxes = OD()
        self.temporaryInfiniteLines = OD()
        self.temporaryButtons = OD()

        self.isSimulation = False

        #### Settings widgets
        self._setSettingsWidgets(databaseDirectoryPath)

        # setup database metabolite tables
        self.simulator = Simulator(self.project)
        self.caller = NefDatabaseCaller(self.project, self.databaseLocationLineEdit.text())
        # metabolites = self.caller.execute_query('select * from metabolites')
        metabolites = self.caller.getDatabaseMetaData()

        if 'DT:metabolites_table' not in [dataTable.pid for dataTable in self.project.dataTables]:
            self.metabolites = self.project.newDataTable(name='metabolites_table', data=metabolites)
        else:
            self.metabolites = self.project.application.get('DT:metabolites_table')

        grid = (0, 4)

        # Widget for selecting the spectrum groups to overlay on.
        grid = _addRow(grid)
        sgText = [sg.pid for sg in self.project.spectrumDisplays]
        # texts = [defaultSpectrum.pid] if (defaultSpectrum and defaultSpectrum is not NO_STRIP) else ([ALL] + displayText)
        self.spectrumGroupWidget = Proton1DSpectrumGroupSelectionWidget(self.scrollAreaLayout,
                                                                        self.mainWindow,
                                                                        grid=grid,
                                                                        gridSpan=(1, 2),
                                                                        standardListItems=[],
                                                                        displayText=[],
                                                                        objectWidgetChangedCallback=self._spectrumGroupWidgetChanged,
                                                                        labelText='Spectrum Group(s) ')

        # Pull down list for choosing the results table to save to
        grid = _addRow(grid)
        labelWidget = Label(self.scrollAreaLayout,
                            text='Profile Table',
                            grid=grid)
        _setWidgetProperties(labelWidget, _setWidth(columnWidths, grid))
        grid = _addColumn(grid)
        resultsTables = []
        self.profileTableWidget = PulldownList(self.scrollAreaLayout,
                                                       grid=grid,
                                                       gridSpan=(1, 2),
                                                       callback=self._selectProfileTable,
                                                       texts=resultsTables,
                                                       headerText='> select-to-choose <',
                                                       headerEnabled=True,
                                                       clickToShowCallback=self._populateProfileTableWidget,
                                                       tipText=help['ResultsTable'])
        _setWidgetProperties(self.profileTableWidget, _setWidth(columnWidths, grid))

        # Button to load state from a profile table
        grid = _addColumn(grid)
        self.loadFromProfileTableButton = Button(parent=self.scrollAreaLayout,
                                                 text='Load',
                                                 grid=grid,
                                                 gridSpan=(1, 1),
                                                 callback=self._chooseProfileTable)

        # Widget for selecting the spectra to overlay on
        grid = _addRow(grid)
        spText = [sp.pid for sp in [sp for sg in self.expSpectrumGroups for sp in sg.spectra]] if self.expSpectrumGroups is not None else []
        self.spectrumWidget = SpectrumFromGroupSelectionWidget(self,
                                                               self.scrollAreaLayout,
                                                               self.mainWindow,
                                                               grid=grid,
                                                               gridSpan=(1, 2),
                                                               texts=([ALL] + spText),
                                                               displayText=[],
                                                               objectWidgetChangedCallback=self._spectrumWidgetChanged,
                                                               labelText='Spectra ')

        # Table widget for selecting the current metabolite by name.
        grid = _addRow(grid)
        labelWidget = Label(self.scrollAreaLayout,
                            text='Substance',
                            grid=grid)
        _setWidgetProperties(labelWidget, _setWidth(columnWidths, grid))

        grid = _addColumn(grid)
        df = self.metabolites.data
        self.metabolitesTableWidget = Table(self.scrollAreaLayout,
                                            df=df,
                                            grid=grid,
                                            gridSpan=(1, 4),
                                            selectionCallback=self._selectMetabolite,
                                            borderWidth=4)
        _setWidgetProperties(self.metabolitesTableWidget, _setWidth([600], grid), 300)
        self.metabolitesTableWidget.setEditable(False)

        # Button widget for creating an unknown signal simulation.
        grid = _addColumn(_addRow(grid))
        self.addUnknownSignalButton = Button(parent=self.scrollAreaLayout,
                                             text='Add Unknown Signal',
                                             grid=grid,
                                             callback=self._addUnknownSignal)
        _setWidgetProperties(self.addUnknownSignalButton, _setWidth([300], grid), heightType='Minimum')
        self.unknownSignalCount = 0

        # Table widget for selecting the simulation of the metabolite.
        grid = _addRow(grid)
        labelWidget = Label(self.scrollAreaLayout,
                            text='Simulation',
                            grid=grid)
        _setWidgetProperties(labelWidget, _setWidth(columnWidths, grid))
        grid = _addColumn(grid)
        self.simulationTableWidget = Table(self.scrollAreaLayout,
                                           df=pd.DataFrame(data=None, columns=simulationColumns),
                                           grid=grid,
                                           gridSpan=(1, 4),
                                           selectionCallback=self._simulationTableSelection,
                                           borderWidth=4)
        _setWidgetProperties(self.simulationTableWidget, _setWidth([600], grid), 300)
        self.simulationTableWidget.setEditable(False)
        self.multipletUpdateStatus = True

        # Adds widgets for the simulated spectrum peak width.
        grid = _addRow(grid)
        labelWidget = Label(self.scrollAreaLayout,
                            text='Width',
                            grid=grid)
        _setWidgetProperties(labelWidget, _setWidth(columnWidths, grid))
        grid = _addColumn(grid)
        self.widthSpinbox = DoubleSpinbox(self.scrollAreaLayout,
                                          value=self.defaultWidthWidget.value(),
                                          decimals=1,
                                          step=0.1,
                                          grid=grid,
                                          gridSpan=(1, 1),
                                          min=0.1,
                                          max=5,
                                          callback=self._widthChange)
        _setWidgetProperties(self.widthSpinbox, _setWidth(columnWidths, grid), hAlign='r')
        self.widthSpinbox.setEnabled(False)
        grid = _addColumn(grid)
        labelWidget = Label(self.scrollAreaLayout,
                            text='Hz',
                            grid=grid)
        _setWidgetProperties(labelWidget, _setWidth(columnWidths, grid))

        # Adds widgets for the simulated spectrum scale.
        grid = _addRow(grid)
        labelWidget = Label(self.scrollAreaLayout, text='Scale (10^n)', grid=grid)
        _setWidgetProperties(labelWidget, _setWidth(columnWidths, grid))
        grid = _addColumn(grid)
        self.scaleSpinbox = DoubleSpinbox(self.scrollAreaLayout,
                                          value=0,
                                          decimals=3,
                                          step=0.001,
                                          grid=grid,
                                          gridSpan=(1, 1),
                                          min=-7,
                                          max=7,
                                          callback=self._scaleChange)
        _setWidgetProperties(self.scaleSpinbox, _setWidth(columnWidths, grid), hAlign='r')
        self.scaleSpinbox.setEnabled(False)
        grid = _addColumn(_addColumn(grid))
        self.autoScaleButton = Button(parent=self.scrollAreaLayout,
                                      text='Auto-Scale',
                                      grid=grid,
                                      callback=self._autoScale)
        _setWidgetProperties(self.autoScaleButton, heightType='Minimum')
        self.autoScaleButton.setEnabled(False)

        # Adds widgets for the simulated spectrum frequency.
        # This widget is disabled unless the simulation is spin-system-based.
        grid = _addRow(grid)
        labelWidget = Label(self.scrollAreaLayout,
                            text='Frequency',
                            grid=grid)
        _setWidgetProperties(labelWidget, _setWidth(columnWidths, grid))
        grid = _addColumn(grid)
        self.frequencySpinbox = DoubleSpinbox(self.scrollAreaLayout,
                                              value=500,
                                              decimals=1,
                                              step=10,
                                              grid=grid,
                                              gridSpan=(1, 1),
                                              min=10,
                                              max=1200,
                                              callback=self._frequencyChange)
        self.frequencySpinbox.setEnabled(False)
        grid = _addColumn(grid)
        labelWidget = Label(self.scrollAreaLayout,
                            text='MHz',
                            grid=grid)
        _setWidgetProperties(labelWidget, _setWidth(columnWidths, grid))

        # Adds widgets for the simulated spectrum global shift.
        grid = _addRow(grid)
        labelWidget = Label(self.scrollAreaLayout,
                            text='Global Shift',
                            grid=grid)
        _setWidgetProperties(labelWidget, _setWidth(columnWidths, grid))
        grid = _addColumn(grid)
        self.globalShiftSpinbox = DoubleSpinbox(self.scrollAreaLayout,
                                                value=0,
                                                decimals=4,
                                                step=0.0001,
                                                grid=grid,
                                                gridSpan=(1, 1),
                                                min=-10,
                                                max=10,
                                                callback=self._globalShiftChange)
        _setWidgetProperties(self.globalShiftSpinbox, _setWidth(columnWidths, grid), hAlign='r')
        self.globalShiftSpinbox.setEnabled(False)
        grid = _addColumn(grid)
        labelWidget = Label(self.scrollAreaLayout,
                            text='ppm',
                            grid=grid)
        _setWidgetProperties(labelWidget, _setWidth(columnWidths, grid))
        grid = _addRow(grid)
        self.grid = grid

        # Setup notifiers
        self._specNameChangeNotifier = Notifier(self.project, [Notifier.RENAME], targetName='Spectrum',
                                               onceOnly=True, callback=self._specNameChange)
        self._spectrumDeletedNotifier = Notifier(self.project, [Notifier.DELETE], targetName='Spectrum',
                                               onceOnly=True, callback=self._spectrumDeleted)
        self._createDisplayNotifier = Notifier(self.project, [Notifier.CREATE], targetName='SpectrumDisplay',
                                               onceOnly=True, callback=self._displayCreated)
        self._createStripNotifier = Notifier(self.project, [Notifier.CREATE], targetName='Strip', onceOnly=True,
                                             callback=self._stripCreated)
        self._createSpectrumViewNotifier = Notifier(self.project, [Notifier.CREATE], targetName='SpectrumView',
                                                    onceOnly=False, callback=self._spectrumViewCreated)
        self._deleteDisplayNotifier = Notifier(self.project, [Notifier.DELETE], targetName='SpectrumDisplay',
                                               onceOnly=True, callback=self._displayDeleted)
        self._deleteStripNotifier = Notifier(self.project, [Notifier.DELETE], targetName='Strip', onceOnly=True,
                                             callback=self._stripDeleted)
        self._deleteSpectrumViewNotifier = Notifier(self.project, [Notifier.DELETE], targetName='SpectrumView',
                                                    onceOnly=True, callback=self._spectrumViewDeleted)
        self.notifiers = [self._specNameChangeNotifier,
                          self._createDisplayNotifier,
                          self._createStripNotifier,
                          self._createSpectrumViewNotifier,
                          self._deleteDisplayNotifier,
                          self._deleteStripNotifier,
                          self._deleteSpectrumViewNotifier]

        Spacer(self.scrollAreaLayout, 5, 5, QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Expanding,
               grid=(grid[0] + 1, 10),
               gridSpan=(1, 1))

    def _setSettingsWidgets(self, databaseDirectoryPath):
        """
        Creates all the settings widgets
        """
        si = 0
        l = Label(self.settingsWidget, 'Default Line Width:', grid=(si, 0))
        self.defaultWidthWidget = DoubleSpinbox(self.settingsWidget, value=1, decimals=1, step=0.1, grid=(si, 1), min=0.1, max=5)

        si += 1
        displayText = [display.pid for display in self.mainWindow.spectrumDisplays]
        # texts = [defaultSpectrum.pid] if (defaultSpectrum and defaultSpectrum is not NO_STRIP) else ([ALL] + displayText)
        self.displaysWidget = SpectrumDisplaySelectionWidget(self.settingsWidget,
                                                             self.mainWindow,
                                                             grid=(si, 0),
                                                             gridSpan=(1, 1),
                                                             texts=([ALL] + displayText),
                                                             displayText=[],
                                                             objectWidgetChangedCallback=self._displayWidgetChanged,
                                                             labelText='Display(s) ')
        self.displaysWidget.listWidget.addItem(ALL)

        si += 1
        labelWidget = Label(self.settingsWidget, 'Database Filepath', grid=(si, 0))
        self.databaseLocationLineEdit = LineEdit(self.settingsWidget, text=databaseDirectoryPath, grid=(si, 1),
                                                 gridSpan=(1, 2))
        self.databaseLocationBrowseButton = Button(parent=self.settingsWidget, text='Browse', grid=(si, 3),
                                                   gridSpan=(1, 1), callback=self._browseForDatabase)

    ##############################
    # Settings Widgets callbacks #
    ##############################

    def _displayWidgetChanged(self):
        """Handle adding/removing items from display selection
        """
        self._clearInfiniteLines()
        for display in self.displaysWidget.getDisplays():
            if self.isSimulation:
                if self.simulatedSpectrum.spectrum in display.strips[0].spectra:
                    self._addInfiniteLinesToDisplay(display)

    def _browseForDatabase(self):
        databaseDirectoryPath = getNefDatabase()
        if databaseDirectoryPath is None:
            return
        self.databaseLocationLineEdit.setText(databaseDirectoryPath)

    ##########################
    # Core Widgets Callbacks #
    ##########################

    def _widthChange(self):
        # Sets the width of the peaks of the current simulation and updates the results table.
        width = self.widthSpinbox.value()
        integration = self.simulatedSpectrum.heightScale * width
        # self.resultsTable.data.at[self.simulatedSpectrum.spectrum.pid, 'intensity'] = integration
        self.simulatedSpectrum.setGlobalWidthScale(width)
        self._refreshSumAndSubSpectrum()
        self._setSaveStatus(False)

    def _scaleChange(self):
        # Sets the scale of the current simulation and updates the results table.
        if self.simulatedSpectrum is not None:
            scale = 10**self.scaleSpinbox.value()
            integration = scale * self.simulatedSpectrum.widthScale
            self.simulatedSpectrum.spectrum.scale = scale
            self._refreshSumAndSubSpectrum()
            self._setSaveStatus(False)

    def _autoScale(self):
        maxScore = 0
        bestScale = 0
        scores = []
        for i in range(701):
            scale = i / 100
            self.scaleSpinbox.setValue(scale)
            score = self._scoreAllMultiplets()
            scores.append(score)
            if score > maxScore:
                maxScore = score
                bestScale = scale
        self.scores = scores
        self.scaleSpinbox.setValue(bestScale)

    def _frequencyChange(self):
        # Sets the frequency of the current simulation.
        # Is not used unless the simulation is spin-system-based.
        if self.simulatedSpectrum is not None:
            frequency = self.frequencySpinbox.value()
            self.simulatedSpectrum.setFrequency(frequency)
            self._refreshSumAndSubSpectrum()
            self._setSaveStatus(False)

    def _globalShiftChange(self):
        """Moves all multiplet signals simultaneously.
        Works by changing the values of each multiplet spinbox.
        Has the multipletUpdateStatus variable to prevent multiple recreations of the same simulation, thus speeding
        up the process."""
        shift = self.globalShiftSpinbox.value()
        difference = shift - self.simulatedSpectrum.globalShift
        multipletWidgetIdList = [widget for widget in self.temporarySpinboxes if widget.endswith('ChemicalShift')]
        if len(multipletWidgetIdList) > 0:
            self.multipletUpdateStatus = False
            for widgetNum, widgetId in enumerate(multipletWidgetIdList):
                # if widgetNum + 1 == len(multipletWidgetList):
                #     self.multipletUpdateStatus = True
                self.temporarySpinboxes[widgetId].setValue(self.temporarySpinboxes[widgetId].value() + difference)
            self.multipletUpdateStatus = True
        else:
            self.simulatedSpectrum.peakList = [(peak[0] + difference, peak[1], peak[2], peak[3]) for peak in self.simulatedSpectrum.peakList]
        if self.simulatedSpectrum.ssm is not None:
            self.simulatedSpectrum.updateLineshapeFromSpinSystem()
        else:
            self.simulatedSpectrum.setSpectrumLineshape()
        self.simulatedSpectrum.globalShift = shift
        self._refreshSumAndSubSpectrum()

    def _spectrumGroupWidgetChanged(self):
        self.expSpectrumGroups = self.spectrumGroupWidget.getSpectrumGroups()
        spectrumPids = [sp.pid for sg in self.spectrumGroupWidget.getSpectrumGroups() for sp in sg.spectra]
        self.spectrumWidget.removeTexts([sp.pid for sp in self.spectrumWidget.getSpectra() if sp.pid not in spectrumPids])

    def _chooseProfileTable(self):
        if self.profileTable is None:
            return
        resultsSpectra = list(set(self.profileTable.data['spectrum']))
        if len(resultsSpectra) > 0:
            self._regenerateSpectraFromResultsTable()
        else:
            showInfo('No Spectrum Group Selected', 'Please select a spectrum group to load data for.')

    def _selectProfileTable(self, profileTablePid):
        if profileTablePid == 'None':
            self.profileTable = None
            return
        self.profileTable = self.project.getByPid(profileTablePid)
        # resultsSpectra = list(set(self.project.getByPid(resultsTablePid).data['spectrum']))
        # resultsSpectra.sort()
        # expSpectraPids = [spectrum.pid for spectrum in self.expSpecGroup.spectra]
        # expSpectraPids.sort()
        # if any([item not in expSpectraPids for item in resultsSpectra]) and resultsSpectra != []:
        #     raise Exception(f'Some spectra are missing from the spectrum group provided.\nMissing spectra are: {[item for item in resultsSpectra if item not in expSpectraPids]}')
        # else:
        #     self.resultsTable = self.project.getByPid(resultsTablePid)
        # if len(resultsSpectra) > 0:
        #     self._regenerateSpectraFromResultsTable()

    def _populateProfileTableWidget(self):
        tableList = [dataTable.pid for dataTable in self.project.dataTables]
        self.profileTableWidget.setData(tableList,
                                                headerText='> select-to-choose <',
                                                headerEnabled=True,)

    def _spectrumWidgetChanged(self):
        self.expSpectra = self.spectrumWidget.getSpectra()
        if len(set([round(spectrum.spectrometerFrequencies[0] / 10) * 10 for spectrum in self.spectrumWidget.getSpectra()])) > 1:
            showInfo('Warning', 'Profile By Reference does not support profiling spectra at different spectrometer frequencies.\nPlease make sure all spectra selected were measured at the same spectrometer frequency.')

    def _selectMetabolite(self, newRow, previousRow, selectedRow, lastRow):
        # Call back for choosing which metabolite to make simulations of.
        if len(self.expSpectra) == 0:
            return
        metaboliteName = selectedRow['name'].iloc[0]
        self.metaboliteName = metaboliteName
        self.metaboliteData = selectedRow
        # metabolite_id = selectedRow.metabolite_id.iloc[0]
        if not metaboliteName.startswith('Unknown'):
            fileData = self.caller.getFileData(f'{metaboliteName}.nef')
            data = self.caller.getSpectraData(fileData)
            self.spectrumData = data
            tableData = data
        else:
            tableData = pd.DataFrame({'simulation_type'            : 'peak_list',
                                      'simulation_origin'          : 'unknown_substance',
                                      'spectrometer_frequency'     : self.expSpecFreq,
                                      'metabolite_concentration'   : None,
                                      'concentration_units'        : None,
                                      'sample_pH'                  : None,
                                      'temperature'                : self.expSpec.temperature,
                                      'original_database_id'       : None,
                                      'ccpn_database_relative_path': None,
                                      'spectrum_name'              : 'pure_unknown_substance',
                                      'sample_name'                : 'pure_unknown_substance'
                                      })

        self.simulationTableWidget.updateDf(tableData)

    def _addUnknownSignal(self):
        # Call back for creating a simulation object to represent an unknown signal.
        # Works as an alternative to _selectMetabolite as the user can't select unknown from the database table.
        # Adds a row to the database table so the user can reselect the unknown signal later.
        self.unknownSignalCount += 1
        self.metaboliteName = f"Unknown_Substance_{self.unknownSignalCount}"
        # Create the provisional placeholder on the simulation table widget.
        tableData = pd.DataFrame({'simulation_type'            : 'peak_list',
                                  'simulation_origin'          : 'unknown_substance',
                                  'spectrometer_frequency'     : self.expSpecFreq,
                                  'metabolite_concentration'   : None,
                                  'concentration_units'        : None,
                                  'sample_pH'                  : None,
                                  'temperature'                : self.expSpec.temperature,
                                  'original_database_id'       : None,
                                  'ccpn_database_relative_path': None,
                                  'spectrum_name'              : 'pure_unknown_substance',
                                  'sample_name'                : 'pure_unknown_substance'
                                  }, index=[0])
        self.simulationTableWidget.updateDf(tableData)
        data = {value: None for value in self.metabolites.data.columns}
        data['name'] = self.metaboliteName
        self.metaboliteData = pd.DataFrame(data, columns=self.metabolites.data.columns, index=[len(self.metabolites.data)])

    def _simulationTableSelection(self, newRow, previousRow, selectedRow, lastRow):
        # Callback from the simulation table widget.
        # Also builds the widgets for overall spectrum modifications, i.e. scale.
        if self.unsavedChanges:
            dialog = showOkCancel('Unsaved Profile', 'This action will set up a new active simulation. Unsaved changes to the current simulation will not be recorded in the profile.\n\nCancel and use the Confirm Simulation button to save to the profile table.')
            if not dialog:
                return
        self.unsavedChanges = False
        spectrumId = selectedRow['spectrum_name'].iloc[0]
        origin = selectedRow['simulation_origin'].iloc[0]
        simulationType = selectedRow['simulation_type'].iloc[0]
        sampleId = selectedRow["sample_name"].iloc[0]
        self.widthSpinbox.setEnabled(True)
        self.scaleSpinbox.setEnabled(True)
        self.autoScaleButton.setEnabled(True)
        self.frequencySpinbox.setEnabled(simulationType == 'spin_system')
        self.globalShiftSpinbox.setEnabled(True)
        for expSpec in self.expSpectra:
            if expSpec.pid not in self.sumSpectra.keys():
                self._generateSubAndSumSpectra(expSpec)
        if self.resultsTable is None:
            self._createNewResultsTable()
        if spectrumId not in self.metaboliteSimulations:  # Generate a new simulation, along with the substance and sample objects.
            self._setupSimulatedSpectrum(spectrumId)
        else:
            # Reconstruct the simulated spectrum based off the old record.
            self.simulatedSpectrum = self.metaboliteSimulations[spectrumId]
            if spectrumId in self.profileTable.columns:
                index = self.resultsTable.data.loc[(self.resultsTable.data['spectrum'] == spectrumId) & (self.resultsTable.data['simulated_spectrum'] == self.simulatedSpectrumId)].index.tolist()[0]
                self.simulatedSpectrum.heightScale = self.resultsTable.data.loc[index, 'intensity']
                self.simulatedSpectrum.widthScale = self.resultsTable.data.loc[index, 'line_width']
                self.simulatedSpectrum.globalShift = self.resultsTable.data.loc[index, 'reference_offset']
                self.simulatedSpectrum.setSpectrumLineshape()
        self._clearSignalWidgets()
        if origin != 'unknown_substance':  # Decision to either generate multiplet widgets or unknown signal widgets.
            for index, multipletId in enumerate(self.simulatedSpectrum.multiplets.index):
                self.grid = (self.grid[0]+index, 0)
                self._createMultipletWidgets(self.grid, index + 1, multipletId, 'database')
        else:
            self.grid = _addColumn(self.grid)
            self.signalCount = 0

            self.temporaryButtons['addSignalFromPeaksButton'] = Button(parent=self.scrollAreaLayout, text='Add Signal From Peaks', grid=self.grid, callback=self._addSignalFromPeaks)
            _setWidgetProperties(self.temporaryButtons['addSignalFromPeaksButton'], heightType='Minimum', width=200)
            if len(self.expSpec.peaks) == 0:
                self.temporaryButtons['addSignalFromPeaksButton'].setEnabled(False)

            self.grid = _addColumn(self.grid)
            self.temporaryButtons['addSignalFromScratchButton'] = Button(parent=self.scrollAreaLayout, text='Add Signal From Scratch', grid=self.grid, callback=self._addSignalFromScratch)
            _setWidgetProperties(self.temporaryButtons['addSignalFromScratchButton'], heightType='Minimum', width=200)

            self.grid = _addRow(self.grid)
            self.grid = _addColumn(self.grid)
            self.temporaryLabels['ChemicalShiftColumnLabel'] = Label(self.scrollAreaLayout, text='Chemical Shift (ppm)', grid=self.grid, width=200)

            self.grid = _addColumn(self.grid)
            self.temporaryLabels['IntensityColumnLabel'] = Label(self.scrollAreaLayout, text='Relative Intensity', grid=self.grid, width=200)

        self.isSimulation = True
        self.grid = _addRow(self.grid)
        self.temporaryButtons['confirmSimulationButton'] = Button(parent=self.scrollAreaLayout,
                                                                  text='Confirm Simulation',
                                                                  grid=self.grid,
                                                                  gridspan=(2, 2),
                                                                  callback=self._confirmSimulation)
        _setWidgetProperties(self.temporaryButtons['confirmSimulationButton'], heightType='Minimum', width=300, height=50)
        self.grid = _addColumn(self.grid)
        self.temporaryLabels['SaveConfirmationLabel'] = Label(self.scrollAreaLayout, text='Saved', grid=self.grid, width=200)
        self.temporaryLabels['SaveConfirmationLabel'].hide()

    def _setupSimulatedSpectrum(self, simId):
        """Call back to create the simulation and all the necessary Analysis objects, including substances and samples."""
        if self.refSpecGroup is None or self.refSpecGroup.isDeleted:
            self.refSpecGroup = self.project.newSpectrumGroup(name='Reference_Spectra')
        self.simulatedSpectrumId = simId
        if simId.startswith('pure_unknown'):
            origin = 'unknown_substance'
        else:
            origin = 'database'
            sampleId = f'pure_{self.metaboliteName}'
        frequency = round(self.expSpectra[0].spectrometerFrequencies[0] / 10) * 10
        self.frequencySpinbox.setValue(int(frequency))
        # Todo: fix datatype problem if there is no recorded frequency
        if origin != 'unknown_substance':  # Generate a new simulation from the database if it is not an unknown substance.
            fileData = self.caller.getFileData(f'{self.metaboliteName}.nef')
            simulationType = fileData[simId]['ccpn_spectrum_type']
            if simulationType != 'spin_system' and origin != 'unknown_substance':
                frequency = round(float(fileData[simId]['nef_spectrum_dimension'].data[0]['spectrometer_frequency']) / 10) * 10
            self.substance = self.caller.nefReader.load_ccpn_substance(self.project, fileData[f'ccpn_substance_{self.metaboliteName}.metabolite'])
            self.sample = self.caller.nefReader.load_ccpn_sample(self.project, fileData[f'ccpn_sample_{sampleId}'])
            multiplets, signals, ssm = self.caller.getSimulationData(fileData, simId)
            points = len(self.expSpectra[0].positions)
            limits = (max(self.expSpectra[0].positions), min(self.expSpectra[0].positions))
            self.simulatedSpectrum = self.simulator.createSimulatedSpectrum(name=f'{self.substance.name}_sim',
                                                                            multiplets=multiplets,
                                                                            signals=signals,
                                                                            ssm=ssm,
                                                                            frequency=frequency,
                                                                            points=points,
                                                                            limits=limits)
            self.substance.referenceSpectra = (self.simulatedSpectrum.spectrum,)
            self.sample.spectra = (self.simulatedSpectrum.spectrum,)
            # Todo: improve assignment of sample-spectra-substance, but not by ceating a sample component as below. This makes a new substance object.
            # sampleComponent = self.sample.newSampleComponent(name=name,
            #                                                  labelling='metabolite',
            #                                                  role='Compound',
            #                                                  concentrationUnit=None,
            #                                                  concentration=None)
            if simulationType == 'spin_system':
                self.simulatedSpectrum.setFrequency(frequency)
        else:  # Generate a new simulation from scratch for an unknown substance.
            self.simulatedSpectrum = self.simulator.spectrumFromScratch(name='unknown_substance',
                                                                        frequency=frequency,
                                                                        points=self.expSpecPoints,
                                                                        limits=self.expSpecLimits)
            self.substance = self.simulator.buildCcpnSubstance(name='unknown_substance')
            self.substance.referenceSpectra = (self.simulatedSpectrum.spectrum,)
            self.sample, sampleComponent = self.simulator.buildCcpnSample(name='unknown_substance')
            self.sample.spectra = (self.simulatedSpectrum.spectrum,)
        # self._scaleChange()
        self.metaboliteSimulations[simId] = self.simulatedSpectrum
        self.refSpecGroup.addSpectrum(self.simulatedSpectrum.spectrum)
        self._refreshSumAndSubSpectrum()

    ###############################
    # Temporary Widgets Callbacks #
    ###############################

    def _addSignalFromScratch(self):
        # Creates a row of spin-box widgets and a vertical infinite line for manipulating a single unknown signal.
        # Also builds the unit labels if it's the first call.
        self.simulatedSpectrum.multiplets.loc[len(self.simulatedSpectrum.multiplets) + 1] = {'center': 0, 'scale': 1, 'ssm_indices': []}
        self.simulatedSpectrum.signals.loc[len(self.simulatedSpectrum.signals) + 1] = {'chemical_shift': 0, 'height': 1, 'width': 1, 'multiplet_id': len(self.simulatedSpectrum.multiplets)}
        self.grid = _addRow(self.grid)
        self.signalCount += 1
        self._createMultipletWidgets(self.grid, self.signalCount, self.signalCount, 'UnknownSignal')
        self.simulatedSpectrum.setSpectrumLineshape()
        self._refreshSumAndSubSpectrum()

    def _addSignalFromPeaks(self):
        """Sets the simulated spectrum peak-list to match the peaks picked in the current real spectrum."""
        peakMax = max([peak.height for peak in self.expSpec.peaks])
        if len(self.expSpec.multiplets) > 0:
            for i, multiplet in enumerate(self.expSpec.multiplets):
                self.signalCount += 1
                peakMean = np.mean([peak.position[0] for peak in multiplet.peaks])
                self.simulatedSpectrum.multiplets.loc[len(self.simulatedSpectrum.multiplets) + 1] = {'center': peakMean, 'scale': 1, 'ssm_indices': []}
                self._createMultipletWidgets(self.grid, i + 1, i, 'UnknownSignal', peak.height / peakMax)
                for peak in multiplet.peaks:
                    self.simulatedSpectrum.signals.loc[len(self.simulatedSpectrum.signals) + 1] = {'chemical_shift': peak.position[0], 'height': peak.height/peakMax, 'width': 1, 'multiplet_id': len(self.simulatedSpectrum.multiplets)}
        else:
            for i, peak in enumerate(self.expSpec.peaks):
                self.signalCount += 1
                self.grid = _addRow(self.grid)
                self.simulatedSpectrum.multiplets.loc[len(self.simulatedSpectrum.multiplets) + 1] = {'center': peak.position[0], 'scale': 1, 'ssm_indices': []}
                self._createMultipletWidgets(self.grid, i + 1, i, 'UnknownSignal', peak.height / peakMax)
                self.simulatedSpectrum.signals.loc[len(self.simulatedSpectrum.signals) + 1] = {'chemical_shift': peak.position[0], 'height': peak.height / peakMax, 'width': 1, 'multiplet_id': len(self.simulatedSpectrum.multiplets)}
        if len(self.expSpec.peaks) < 1:
            raise Exception(f"Please pick at least one peak in spectrum {self.expSpec.pid}")
        self.simulatedSpectrum.setSpectrumLineshape()
        self._refreshSumAndSubSpectrum()

    def _confirmSimulation(self):
        # Check if the record already exists in the table.
        for expSpec in self.expSpectra:
            if len(self.profileTable.data.loc[(self.profileTable.data['spectrum'] == expSpec.pid) & (self.profileTable.data['simulated_spectrum'] == self.simulatedSpectrumId)]) > 0:
                index = self.profileTable.data.loc[(self.profileTable.data['spectrum'] == expSpec.pid) & (self.profileTable.data['simulated_spectrum'] == self.simulatedSpectrumId)].index.tolist()[0]
            else:
                index = len(self.profileTable.data)
            # Add data to the profile table.
            data = {'simulated_spectrum': self.simulatedSpectrumId,
                                                 'spectrum'        : expSpec.pid,
                                                 'substance'       : self.substance.pid,
                                                 'intensity'       : log10(self.simulatedSpectrum.spectrum.scale),
                                                 'reference_offset': self.simulatedSpectrum.globalShift,
                                                 'line_width'      : self.simulatedSpectrum.widthScale}
            for i, multiplet in self.simulatedSpectrum.multiplets.iterrows():
                if f'multiplet_{i + 1}_center' not in self.profileTable.data.columns:
                    self.profileTable.data[f'multiplet_{i + 1}_center'] = None
                if f'multiplet_{i + 1}_width'not in self.profileTable.data.columns:
                    self.profileTable.data[f'multiplet_{i + 1}_width'] = None
                data[f'multiplet_{i + 1}_center'] = multiplet['center']
            self.profileTable.data.loc[index] = data
            # Save the changes in the sum and sub spectra.
            self.sumSpectra[expSpec.pid].storedLineshape = self.sumSpectra[expSpec.pid].spectrum.intensities
        # Add a row to the metabolites table data to allow recovery of unknown signals.
        if self.substance.name not in self.metabolites.data['name']:
            data = {value: None for value in self.metabolites.data.columns}
            data['name'] = self.metaboliteName
            self.metabolites.data = pd.concat([self.metabolites.data, self.metaboliteData])
            df = self.metabolites.data.sort_values('name')[self.metabolites.data.columns]
            self.metabolitesTableWidget.updateDf(df)
        self._updateResultsTable()
        self._setSaveStatus(True)

    ######################
    # Notifier Callbacks #
    ######################

    def _specNameChange(self, data):
        """This callback adapts any objects that are stored in relation to the pid of the spectrum they are associated with."""
        oldPid = data['oldPid']
        expSpecPid = data[Notifier.OBJECT].pid
        if expSpecPid in self.sumSpectra.keys():
            self.sumSpectra[expSpecPid] = self.sumSpectra.pop(oldPid)
            self.subSpectra[expSpecPid] = self.subSpectra.pop(oldPid)
        if expSpecPid in self.resultsTable.data.columns:
            self.resultsTable.data = self.resultsTable.data.rename(columns={oldPid: expSpecPid})
            self.profileTable.data.loc[self.profileTable.data['spectrum'] == oldPid, 'spectrum'] = expSpecPid

    def _spectrumDeleted(self, data):
        """This callback cleans up any simulated spectra if their spectrum is deleted from the project."""
        spectrum = data[Notifier.OBJECT]
        print(data)
        if spectrum == self.simulatedSpectrum.spectrum:
            self.simulatedSpectrum = None
            self._resetControlPanel()
            self._revertSumAndSubSpectra()
        [self.metaboliteSimulations.pop(key) for key in self.metaboliteSimulations.keys() if spectrum == self.metaboliteSimulations[key].spectrum]


    def _displayCreated(self, data):
        """Empty callback method reserved for an instance where creating a display needs to notify"""
        pass

    def _stripCreated(self, data):
        """Empty callback method reserved for an instance where creating a strip needs to notify"""
        pass

    def _spectrumViewCreated(self, data):
        spectrumView = data[Notifier.OBJECT]
        if self.isSimulation:
            if spectrumView.spectrum == self.simulatedSpectrum.spectrum and spectrumView.strip.spectrumDisplay in self.displaysWidget.getDisplays():
                # Todo: remove the if clause and for loop below when the notifier fires for every spectrum view in a
                #  display when a spectrum is added to a display with multiple strips.
                if spectrumView.strip.id.endswith('1'):
                    for strip in spectrumView.strip.spectrumDisplay.strips:
                        self._addInfiniteLinesToStrip(strip)
                else:
                    self._addInfiniteLinesToStrip(spectrumView.strip)

    def _displayDeleted(self, data):
        pass

    def _stripDeleted(self, data):
        # empty callback method reserved for an instance where deleting a strip a display needs to notify
        pass

    def _spectrumViewDeleted(self, data):
        spectrumView = data[Notifier.OBJECT]
        for key in list(self.temporaryInfiniteLines.keys()):
            if self.temporaryInfiniteLines[key] in spectrumView.strip.children():
                line = self.temporaryInfiniteLines.pop(key)
                line.parent()._CcpnGLWidget.removeInfiniteLine(line)
                line.deleteLater()

    ###############
    # Subroutines #
    ###############

    def _createMultipletWidgets(self, grid, index, multipletId, origin, height=1):
        """Method for creating the widgets required to manipulate a simulated multiplet.
        Creates a spinbox, a vertical infinite line, a reset button and a navigate-to button."""
        # Todo: make this method universal for all simulation types
        def valueChange():
            shift = doubleSpinboxWidget.value()
            update = self.multipletUpdateStatus
            self.simulatedSpectrum.moveMultiplet(multipletId, shift, update)
            for lineWidget in [self.temporaryInfiniteLines[key] for key in self.temporaryInfiniteLines.keys() if key.split('-')[-1] == str(index)]:
                lineWidget.setValue(shift)
            self._refreshSumAndSubSpectrum()
            self._setSaveStatus(False)

        def heightChange():
            height = heightWidget.value()
            self.simulatedSpectrum.scaleMultiplet(multipletId, height)
            self._refreshSumAndSubSpectrum()
            self._setSaveStatus(False)

        def resetMultiplet():
            doubleSpinboxWidget.setValue(self.simulatedSpectrum.originalMultiplets.loc[multipletId]['center'] + self.simulatedSpectrum.globalShift)

        def navigateToMultiplet():
            target = doubleSpinboxWidget.value()
            self.project.application.current.strip.navigateToPosition([target])

        def autoFitMultiplet():
            multipletCenter = doubleSpinboxWidget.value()
            minShift, maxShift = (multipletCenter-0.05, multipletCenter+0.05)
            minIndex = (numpy.abs(self.expSpectra[0].positions - minShift)).argmin()
            maxIndex = (numpy.abs(self.expSpectra[0].positions - maxShift)).argmin()
            bestShift = multipletCenter
            bestScore = self._scoreSumSpectrumToReal(minIndex, maxIndex)
            for value in numpy.arange(minShift, maxShift, 0.001):
                doubleSpinboxWidget.setValue(value)
                score = self._scoreSumSpectrumToReal(minIndex, maxIndex)
                if score > bestScore:
                    bestScore = score
                    bestShift = value
            doubleSpinboxWidget.setValue(bestShift)

        if origin != 'UnknownSignal':
            labelName = 'Multiplet'
        else:
            labelName = 'Unknown Signal'
        self.temporaryLabels[f'{labelName.replace(" ", "")}{index}ChemicalShiftLabel'] = Label(self.scrollAreaLayout, text=f'{labelName} {index}', grid=grid)
        _setWidgetProperties(self.temporaryLabels[f'{labelName.replace(" ", "")}{index}ChemicalShiftLabel'], _setWidth(columnWidths, grid))
        grid = _addColumn(grid)
        doubleSpinboxWidget = DoubleSpinbox(self.scrollAreaLayout, value=self.simulatedSpectrum.multiplets.loc[multipletId, 'center'], decimals=4, step=0.0001, grid=grid,
                                            gridSpan=(1, 1), min=0, max=10, callback=valueChange)
        _setWidgetProperties(doubleSpinboxWidget, _setWidth(columnWidths, grid), hAlign='r')
        self.temporarySpinboxes[f'Multiplet{index}ChemicalShift'] = doubleSpinboxWidget

        grid = _addColumn(grid)
        self.temporaryLabels[f'ppm_{index}Label'] = Label(self.scrollAreaLayout, text='ppm', grid=grid)
        _setWidgetProperties(self.temporaryLabels[f'ppm_{index}Label'], _setWidth(columnWidths, grid))

        if origin != 'UnknownSignal':
            grid = _addColumn(grid)
            self.temporaryButtons[f'Multiplet{index}Reset'] = Button(parent=self.scrollAreaLayout, text='Reset', grid=grid, callback=resetMultiplet)
            _setWidgetProperties(self.temporaryButtons[f'Multiplet{index}Reset'], heightType='Minimum')
        else:
            heightWidget = DoubleSpinbox(self.scrollAreaLayout, value=height, decimals=2, step=0.01, grid=grid, gridSpan=(1, 1), min=-7, max=7, callback=heightChange, width=200)
            self.temporarySpinboxes[f'Signal{index}Height'] = heightWidget

        grid = _addColumn(grid)
        self.temporaryButtons[f'Multiplet{index}NavigateTo'] = Button(parent=self.scrollAreaLayout, text='Navigate-to', grid=grid, callback=navigateToMultiplet)
        _setWidgetProperties(self.temporaryButtons[f'Multiplet{index}NavigateTo'], heightType='Minimum')

        if origin != 'UnknownSignal':
            grid = _addColumn(grid)
            self.temporaryButtons[f'Multiplet{index}AutoFit'] = Button(parent=self.scrollAreaLayout, text='Auto-Fit', grid=grid, callback=autoFitMultiplet)
            _setWidgetProperties(self.temporaryButtons[f'Multiplet{index}AutoFit'], heightType='Minimum')

        if origin == 'UnknownSignal':
            for display in self.displaysWidget.getDisplays():
                if self.simulatedSpectrum.spectrum in display.strips[0].spectra:
                    for strip in display.strips:
                        self._addNewInfiniteLine(strip, index, doubleSpinboxWidget)
        return doubleSpinboxWidget

    def _createNewResultsTable(self):
        """Creates data tables for storing the profiling information.
        This makes 2 data tables, one for the background data and one for the output results"""
        profileTableData = pd.DataFrame(data=None, columns=['simulated_spectrum', 'spectrum', 'substance', 'intensity', 'reference_offset', 'line_width'])
        profileTable = self.project.newDataTable(name='Profile_Table', data=profileTableData)
        self.profileTable = profileTable
        resultsTableData = pd.DataFrame(data={'spectrum': [spectrum.id for spectrum in self.expSpectra]})
        resultsTable = self.project.newDataTable(name='Results_Table', data=resultsTableData)
        self.resultsTable = resultsTable

    def _updateResultsTable(self):
        for index, row in self.profileTable.data.iterrows():
            expSpec = row['spectrum'].id
            metabolite = row['substance'].id
            if expSpec not in self.resultsTable.data['spectrum'].to_list():
                self.resultsTable.data.loc[len(self.resultsTable.data)] = {'spectrum': expSpec}
            if metabolite not in self.resultsTable.data.columns:
                self.resultsTable.data[metabolite] = np.nan
            self.resultsTable.data.loc[self.resultsTable.data['spectrum'] == expSpec, metabolite] = row['intensity']

    def _generateSubAndSumSpectra(self, expSpec):
        """Creates the sum and subtraction simulations for the given experimental spectrum. These spectra contain no signals yet."""
        sumSpec = self.simulator.spectrumFromScratch(name=f'{expSpec.id}_profile_sum',
                                                     frequency=expSpec.spectrometerFrequencies[0],
                                                     points=len(expSpec.positions),
                                                     limits=(max(expSpec.positions), min(expSpec.positions)))
        sumSpec.expSpec = expSpec
        sumSpec.storedLineshape = sumSpec.spectrum.intensities
        self.sumSpectra[expSpec.pid] = sumSpec
        subSpec = self.simulator.spectrumFromScratch(name=f'{expSpec.id}_profile_subtraction',
                                                     frequency=expSpec.spectrometerFrequencies[0],
                                                     points=len(expSpec.positions),
                                                     limits=(max(expSpec.positions), min(expSpec.positions)))
        subSpec.expSpec = expSpec
        subSpec.storedLineshape = subSpec.spectrum.intensities
        self.subSpectra[expSpec.pid] = subSpec

    def _refreshSumAndSubSpectrum(self):
        """Adds the current simulated spectrum intensity array to the appropriate sum spectrum arrays.
        A new lineshape of the current simulated spectrum is made for each sum spectrum to make sure the spectum points match.
        Allows real-time updates of the sum and subtraction spectra."""
        # sumIntensities = numpy.zeros(self.expSpecPoints)
        # for simulatedSpectrum in self.metaboliteSimulations.values():
        #     sumIntensities += simulatedSpectrum.spectrum.intensities
        # self.sumSpectra[self.expSpec.pid].intensities = sumIntensities
        # self.subSpectra[self.expSpec.pid].intensities = self.expSpec.intensities - sumIntensities
        for expSpec in self.expSpectra:
            points = len(expSpec.positions)
            limits = (max(expSpec.positions), min(expSpec.positions))
            signalList = [(row['chemical_shift'], row['height']*self.simulatedSpectrum.spectrum.scale, (row['width'] / self.simulatedSpectrum.frequency) * self.simulatedSpectrum.widthScale) for index, row in self.simulatedSpectrum.signals.iterrows()]
            x, y = createLineshape(signalList, points=points, limits=limits)
            self.sumSpectra[expSpec.pid].spectrum.intensities = self.sumSpectra[expSpec.pid].storedLineshape + y
            self.sumSpectra[expSpec.pid].spectrum.setSliceData(self.sumSpectra[expSpec.pid].spectrum.intensities)
            self.subSpectra[expSpec.pid].spectrum.intensities = expSpec.intensities - self.sumSpectra[expSpec.pid].spectrum.intensities
            self.subSpectra[expSpec.pid].spectrum.setSliceData(self.subSpectra[expSpec.pid].spectrum.intensities)

    def _revertSumAndSubSpectra(self):
        """
        Reverts the sum and subtraction spectra to their stored lineshapes.
        Called when the current simulated spectrum is deleted.
        """
        for expSpec in self.expSpectra:
            self.sumSpectra[expSpec.pid].spectrum.intensities = self.sumSpectra[expSpec.pid].storedLineshape
            self.sumSpectra[expSpec.pid].spectrum.setSliceData(self.sumSpectra[expSpec.pid].spectrum.intensities)
            self.subSpectra[expSpec.pid].spectrum.intensities = expSpec.intensities - self.sumSpectra[expSpec.pid].spectrum.intensities
            self.subSpectra[expSpec.pid].spectrum.setSliceData(self.subSpectra[expSpec.pid].spectrum.intensities)

    def _setSaveStatus(self, status):
        if status:
            self.temporaryLabels['SaveConfirmationLabel'].show()
            self.unsavedChanges = False
        else:
            self.temporaryLabels['SaveConfirmationLabel'].hide()
            self.unsavedChanges = True

    def _scoreSumSpectrumToReal(self, minIndex=-1, maxIndex=0):
        spectrumId = self.expSpectra[0].pid
        realSpectrumArray = self.project.getByPid(spectrumId).intensities[maxIndex:minIndex]
        sumSpectrumArray = self.sumSpectra[spectrumId].spectrum.intensities[maxIndex:minIndex]
        score = 1 - spatial.distance.cosine(realSpectrumArray, sumSpectrumArray)
        return score

    def _scoreAllMultiplets(self):
        centers = [multiplet for multiplet in self.simulatedSpectrum.multiplets['center']]
        scores = []
        for center in centers:
            minShift, maxShift = (center - 0.05, center + 0.05)
            minIndex = (numpy.abs(self.expSpectra[0].positions - minShift)).argmin()
            maxIndex = (numpy.abs(self.expSpectra[0].positions - maxShift)).argmin()
            scores.append(self._scoreSumSpectrumToReal(minIndex, maxIndex))
        return sum(scores)/len(scores)

    def _addInfiniteLinesToDisplay(self, display):
        """Adds all the infinite lines to all strips in a display."""
        for strip in display.strips:
            self._addInfiniteLinesToStrip(strip)

    def _addInfiniteLinesToStrip(self, strip):
        """Adds all the infinite lines to a strip."""
        for index, spinbox in enumerate([self.temporarySpinboxes[key] for key in self.temporarySpinboxes if key.endswith('ChemicalShift')]):
            self._addNewInfiniteLine(strip, index + 1, spinbox)

    def _addNewInfiniteLine(self, strip, index, spinbox):
        """Creates a single infinite line in a given strip. Must also be given a spinbox to manipulate. Index refers to
        which multiplet it manipulates and allows the spinbox to find it."""
        def lineValueChange():
            shift = newLineWidget.values
            if spinbox.value() != shift:
                spinbox.setValue(shift)
        brush = hexToRgbRatio(self.simulatedSpectrum.spectrum.sliceColour) + (0.3,)
        newLineWidget = strip._CcpnGLWidget.addInfiniteLine(
            values=spinbox.value(), colour=brush, movable=True, lineStyle='dashed',
            lineWidth=2.0, obj=self.simulatedSpectrum.spectrum, orientation='v')
        newLineWidget.valuesChanged.connect(lineValueChange)
        self.temporaryInfiniteLines[f'Line-{strip.id}-{index}'] = newLineWidget

    def _getValue(self, widget):
        """Get the current value of the widget."""
        if isinstance(widget, str):
            value = widget
        if not isinstance(widget, Button) and not isinstance(widget, ButtonList):
            if hasattr(widget, 'get'):
                value = widget.get()
            elif hasattr(widget, 'isChecked'):
                value = widget.isChecked()
            elif hasattr(widget, 'value'):
                value = widget.value()
        return value

    def _resetControlPanel(self):
        self._clearSignalWidgets()
        self.simulationTableWidget.updateDf(pd.DataFrame(data=None, columns=simulationColumns))
        for widget in [self.widthSpinbox, self.scaleSpinbox, self.frequencySpinbox, self.globalShiftSpinbox]:
            widget.setEnabled(False)

    def _clearSignalWidgets(self):
        """Properly deletes all temporary widgets that control multiplet location and removes them from their respective
        ODs"""
        for dict in [self.temporaryLabels, self.temporarySpinboxes, self.temporaryButtons]:
            for key in list(dict.keys()):
                widget = dict.pop(key)
                widget.deleteLater()
        self._clearInfiniteLines()

    def _clearInfiniteLines(self):
        """Properly deletes all infinite line widgets and removes them from the OD."""
        for key in list(self.temporaryInfiniteLines.keys()):
            line = self.temporaryInfiniteLines.pop(key)
            line.parent()._CcpnGLWidget.removeInfiniteLine(line)
            line.deleteLater()

    def _regenerateSpectraFromResultsTable(self):
        """This method regenerates the simulation state from a dataTable."""
        self.metaboliteSimulations = OD()
        self.refSpecGroup = self.project.newSpectrumGroup(name='Reference_Spectra')
        self._resetControlPanel()
        for index, row in self.profileTable.data.iterrows():
            self.metaboliteName = row['substance'].removeprefix('SU:').removesuffix('.metabolite')
            if row['spectrum'] in [sp.pid for sg in self.spectrumGroupWidget.getSpectrumGroups() for sp in sg.spectra]:
                specId = row['simulated_spectrum']
                expSpec = self.project.getByPid(row['spectrum'])
                if expSpec not in self.expSpectra:
                    self.expSpectra.append(expSpec)
                if expSpec.pid not in self.sumSpectra.keys():
                    self._generateSubAndSumSpectra(expSpec)
                self._setupSimulatedSpectrum(specId)
                # Todo: replace the following reloader. Target the methods from the simulated spectrum classes directly.
                self.widthSpinbox.setValue(row['line_width'])
                self.scaleSpinbox.setValue(row['intensity'])
                for index, multipletId in enumerate(self.simulatedSpectrum.multiplets.index):
                    self.grid = (self.grid[0] + index, 0)
                    self._createMultipletWidgets(self.grid, index + 1, multipletId, 'database')
                for key in [key for key in self.temporarySpinboxes if key.endswith('ChemicalShift')]:
                    self.temporarySpinboxes[key].setValue(row[f"multiplet_{key.removeprefix('Multiplet').removesuffix('ChemicalShift')}_center"])
                self.sumSpectra[expSpec.pid].storedLineshape = self.sumSpectra[expSpec.pid].spectrum.intensities

    def _closeModule(self):
        """
        Re-implementation of closeModule function from CcpnModule to unregister notification.
        Also deletes any simulations as a temporary hack to avoid issues with loading HDF5 spectra.
        """
        for notifier in self.notifiers:
            if notifier is not None:
                notifier.unRegister()
        # for simspec in self.metaboliteSimulations.values():
        #     simspec.spectrum.delete()
        #     self.metaboliteSimulations = OD()
        # for sumspec in self.sumSpectra.values():
        #     sumspec.spectrum.delete()
        #     self.sumSpectra = OD()
        # for subspec in self.subSpectra.values():
        #     subspec.spectrum.delete()
        #     self.subSpectra = OD()
        # if self.refSpecGroup is not None:
        #     self.refSpecGroup.delete()
        #     self.refSpecGroup = None
        super(ProfileByReferenceModule, self)._closeModule()


class Proton1DSpectrumGroupSelectionWidget(SpectrumGroupSelectionWidget):
    def getSpectrumGroups(self):
        """Return list of selected spectrum groups"""
        if not self.application:
            return []

        spectrumGroups = []
        gids = self.getTexts()
        if len(gids) == 0:
            return spectrumGroups
        if ALL in gids:
            return [group for group in self.mainWindow.project.spectrumGroups if not any([spectrum.axisCodes != ['H'] for spectrum in group.spectra])]
        if UseCurrent in gids:
            spectrumGroup = self.application.current.spectrumGroup
            if spectrumGroup:
                return [spectrumGroup]
        if UseLastOpened in gids:
            pass
        else:
            spectrumGroups = self._getObjects()
            if IncludeCurrent in gids:
                if (spectrumGroup := self.application.current.spectrumGroup):
                    spectrumGroups += [spectrumGroup]  # fix for the minute - must check return type
        return spectrumGroups

    def _fillPulldownListWidget(self):
        """Fill the pulldownList with the currently available objects
        """
        ll = [SelectToAdd] + self.standardListItems
        pulldownObjs = [None] * len(ll)
        if self.project:
            objects = [group for group in list(getattr(self.project, self.KLASS._pluralLinkName, [])) if not any([spectrum.axisCodes != ['H'] for spectrum in group.spectra])]
            ll += [obj.pid for obj in objects]
            pulldownObjs += objects
        self.pulldownList.setData(texts=ll, )  # objects=pulldownObjs)

    # def _objRenamedCallback(self, data):
    #     self._spectrumDisplayRenamed(data)
    #
    # def _spectrumDisplayRenamed(self, dataDict, **kwargs):
    #     # This method has been implemented only because
    #     # oldPid argument in data is not yet available for SpectrumDisplay
    #     obj = dataDict.get(Notifier.OBJECT)
    #     currentTexts = self.getTexts()
    #     toRemoveTexts = []
    #     for i in currentTexts:
    #         if i not in self.standardListItems and not self.application.getByGid(i):
    #             toRemoveTexts.append(i)
    #     self.removeTexts(toRemoveTexts)
    #     self.addText(obj.pid)


class SpectrumFromGroupSelectionWidget(ObjectSelectionWidget):
    KLASS = Spectrum

    def __init__(self, pbr, parent=None, mainWindow=None, vAlign='top', stretch=(0, 0), hAlign='left',
                 vPolicy='minimal', fixedWidths=(None, None, None), orientation='left',
                 labelText=None, tipText=None,
                 texts=None, callback=None, objectWidgetChangedCallback=None,
                 defaultListItem=None, displayText=None,
                 standardListItems=None,
                 **kwds):
        super().__init__(parent=parent, mainWindow=mainWindow, vAlign=vAlign, stretch=stretch, hAlign=hAlign,
                 vPolicy=vPolicy, fixedWidths=fixedWidths, orientation=orientation,
                 labelText=labelText, tipText=tipText,
                 texts=texts, callback=callback, objectWidgetChangedCallback=objectWidgetChangedCallback,
                 defaultListItem=defaultListItem, displayText=displayText,
                 standardListItems=standardListItems,
                 **kwds)
        self.pbr = pbr

    def getSpectra(self):
        """Return list of selected spectra."""
        if not self.application:
            return []
        spectra = []
        gids = self.getTexts()
        if len(gids) == 0:
            return spectra
        if ALL in gids:
            return [sp for sg in self.pbr.spectrumGroupWidget.getSpectrumGroups() for sp in sg.spectra]
            # return sum([list(i.spectra) for i in self.pbr.spectrumGroupWidget.getSpectrumGroups()], [])
        else:
            spectra = self._getObjects()
        return spectra

    def _fillPulldownListWidget(self):
        """Fill the pulldownList with the currently available objects
        """
        ll = [SelectToAdd] + self.standardListItems
        pulldownObjs = [None] * len(ll)
        if self.project:
            objects = [sp for sg in self.pbr.spectrumGroupWidget.getSpectrumGroups() for sp in sg.spectra]
            ll += [obj.pid for obj in objects]
            pulldownObjs += objects
        self.pulldownList.setData(texts=ll, )  # objects=pulldownObjs)


if __name__ == '__main__':
    from PyQt5 import QtGui, QtWidgets
    from ccpn.ui.gui.widgets.Application import TestApplication
    from ccpn.ui.gui.widgets.CcpnModuleArea import CcpnModuleArea

    moduleArea = CcpnModuleArea(mainWindow=None)
    module = ProfileByReferenceModule(mainWindow=None, name='My Module')
    moduleArea.addModule(module)

def getNefDatabase():
    dialog = NefFileDialog(_useDirectoryOnly=True)
    dialog.exec_()
    while dialog.selectedFile() is not None and not any([file.endswith('.nef') for file in os.listdir(dialog.selectedFile())]):
        showWarning('Incompatible Directory',
                    'No NEF files were found in the chosen directory.')
        dialog.exec_()
    return dialog.selectedFile()