"""
Module Documentation here

A control panel module for overlaying simuations onto sample spectra for quantifying sample components.
This module requires an external NEF database of metabolites to read.
"""
#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (https://www.ccpn.ac.uk) 2014 - 2025"
__credits__ = ("Ed Brooksbank, Morgan Hayward, Victoria A Higman, Luca Mureddu, Eliza Płoskoń",
               "Timothy J Ragan, Brian O Smith, Daniel Thompson",
               "Gary S Thompson & Geerten W Vuister")
__licence__ = ("CCPN licence. See https://ccpn.ac.uk/software/licensing/")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, https://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Morgan Hayward $"
__dateModified__ = "$dateModified: 2025-10-29 12:59:47 +0000 (Wed, October 29, 2025) $"
__version__ = "$Revision: 3.3.3 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Morgan Hayward $"
__date__ = "$Date: 2023-05-26 13:40:33 +0000 (Fri, May 26, 2023) $"
#=========================================================================================
# Start of code
#=========================================================================================


import os, json, math, statistics
import pandas as pd
import numpy as np
from matplotlib.lines import Line2D
from collections import OrderedDict as OD
from PyQt5 import QtCore, QtWidgets, QtGui
from functools import partial
from scipy import spatial, signal

from ccpn.AnalysisMetabolomics.lib.LineshapeCreator import createLineshape
from ccpn.AnalysisMetabolomics.lib.simulationTools import createSimulatedSpectrum, spectrumFromScratch, buildCcpnSubstance, buildCcpnSample, flatSpectrumFromSpectrum, restoreSimulationLink
from ccpn.AnalysisMetabolomics.lib.SpinSystemMatrixCreator import peakListFromSpinSystemMatrix
from ccpn.AnalysisMetabolomics.lib.NefDatabaseCaller import NefDatabaseCaller
from ccpn.AnalysisMetabolomics.ui.gui.widgets.CompoundWidgets import MultiPathCompoundWidget, Proton1DSpectrumGroupSelectionWidget, SpectrumFromGroupSelectionWidget
from ccpn.AnalysisMetabolomics.ui.gui.widgets.Tables import SimplifiedProfileTable, AdvancedProfileTable, SimulationsInProfileTable
from ccpn.core.lib.ContextManagers import rebuildSidebar, progressHandler
from ccpn.core.lib.Notifiers import Notifier
from ccpn.core.lib.SpectrumLib import getNoiseEstimate
from ccpn.core.Spectrum import Spectrum
from ccpn._old_plugins.development.pluginAddons import _addRow
from ccpn.ui.gui.modules.CcpnModule import CcpnModule
from ccpn.ui.gui.guiSettings import getColours, DIVIDER
from ccpn.ui.gui.popups.DefaultLineWidthPopup import DefaultLineWidthPopup
from ccpn.ui.gui.widgets.Widget import Widget
from ccpn.ui.gui.widgets.FileDialog import LineEditButtonDialog
from ccpn.ui.gui.widgets.Label import Label
from ccpn.ui.gui.widgets.DoubleSpinbox import DoubleSpinbox
from ccpn.ui.gui.widgets.LineEdit import LineEdit
from ccpn.ui.gui.widgets.DoubleSpinbox import DoubleSpinbox as DoubleSpinBox
from ccpn.ui.gui.widgets.Button import Button
from ccpn.ui.gui.widgets.ButtonList import ButtonList
from ccpn.ui.gui.widgets.FileDialog import TablesFileDialog
from ccpn.ui.gui.widgets.MessageDialog import showWarning, showYesNo, showOkCancel, showSaveDiscardCancel
from ccpn.ui.gui.widgets.CheckBox import CheckBox
from ccpn.ui.gui.widgets.PulldownList import PulldownList
from ccpn.ui.gui.widgets.Spacer import Spacer
from ccpn.ui.gui.widgets.ScrollArea import ScrollArea
from ccpn.ui.gui.widgets.Icon import Icon
from ccpn.ui.gui.widgets.Frame import Frame
from ccpn.ui.gui.widgets.MoreLessFrame import MoreLessFrame
from ccpn.ui.gui.widgets.HLine import LabeledHLine
from ccpn.ui.gui.widgets.table.Table import Table
from ccpn.ui.gui.widgets.FileDialog import NefFileDialog
from ccpn.ui.gui.widgets.MessageDialog import showInfo
from ccpn.ui.gui.widgets.Tabs import Tabs
from ccpn.ui.gui.widgets.Splitter import Splitter
from ccpn.ui.gui.widgets.SpeechBalloon import SpeechBalloon
from ccpn.ui.gui.widgets.ListWidget import ListWidget
from ccpn.ui.gui.widgets.PlotterWidget import PlotterWidget
from ccpn.ui.gui.widgets.SettingsWidgets import SpectrumDisplaySelectionWidget, SpectrumGroupSelectionWidget, ObjectSelectionWidget
from ccpn.ui.gui.widgets.CompoundBaseWidget import CompoundBaseWidget
from ccpn.ui.gui.widgets.CompoundWidgets import CheckBoxCompoundWidget, DoubleSpinBoxCompoundWidget
from ccpn.util.Logging import getLogger
from ccpn.util.Colour import hexToRgbRatio
from ccpn.util.Path import aPath
from ccpn.util.decorators import profile

############
# Settings #
############

ALL = '<Use all>'
UseCurrent = '<Use active>'
IncludeCurrent = '<Current Strip>'
UseLastOpened = '<Use last opened>'  # used for last opened display
NO_STRIP = 'noStrip'
SelectToAdd = '> select-to-add <'

# Set some tooltip texts
help = {'SpectrumGroup'         : 'Select spectrum group',
        'ResultsTable'          : 'Select the results table to read from and save to.',
        'Spectrum'              : 'Select spectrum',
        'MetaboliteList'        : 'Select the database to reference from',
        'Metabolite'            : 'Select the metabolite to add to the overlay',
        'FilterBySubstance'     : 'Open filter options for substance-based information',
        'FilterByPeak'          : 'Open filter options to search by chemical shift',
        'AddUnknownSubstance'   : 'Add Unknown Substance; coming soon',
        'Scale'                 : 'Set the scale of the simulated spectrum',
        'ReferenceOffset'       : 'Shift the entire spectrum to accommodate for differences in reference peaks',
        'PeakWidth'             : 'Set the simulated spectrum peak width',
        'MultipletMultiSelect'  : 'Multiselect multiplet',
        'MultipletChemicalShift': 'Multiplet chemical shift',
        'Reset'                 : 'Reset the multiplet chemical shift to the database value',
        'NavigateTo'            : 'Set the active strip to the chemical shift of this multiplet',
        'AutoFit'               : 'Auto-Fit the chemical shift of the multiplet.',
        'RevertAll'             : 'Revert the profile changes of all selected spectra for this substance simulation',
        'CommitAll'             : 'Commit the profile changes of all selected spectra for this substance simulation',
        'RevertEverything'      : 'Revert the profile changes of all selected spectra for all substance simulations',
        'CommitEverything'      : 'Commit the profile changes of all selected spectra for all substance simulations',
        'LoadProfile'           : 'Load a profile from file; coming soon',
        'ExportProfile'         : 'Export the simplified profile table to file',
        'DbDirectoriesRefresh'  : 'Re-check the metadata files for changes'
        }
simulationColumns = ('simulation_type',
                     'simulation_origin',
                     'spectrometer_frequency',
                     'metabolite_concentration',
                     'concentration_units',
                     'sample_pH',
                     'temperature',
                     'original_database_id',
                     'ccpn_database_relative_path',
                     'file_name',
                     'simulation_id',
                     'sample_name')
profileTableColumns = ('simulated_spectrum',
                       'origin',
                       'spectrum',
                       'spectrum_groups',
                       'substance',
                       'intensity',
                       'reference_offset',
                       'line_width',
                       'comment')


class ProfileByReferenceModule(CcpnModule):
    includeSettingsWidget = True
    maxSettingsState = 2  # states are defined as: 0: invisible, 1: both visible, 2: only settings visible
    settingsPosition = 'left'
    className = 'ProfileByReferenceModule'
    _includeInLastSeen = False

    def __init__(self, mainWindow,  plugin=None, application=None, **kwds):
        CcpnModule.__init__(self, mainWindow=mainWindow, name='ProfileByReference', )

        self.notifiers = []
        databaseDirectoryPaths = mainWindow.application.preferences.modules.profileByReference.databasePaths
        if databaseDirectoryPaths == [] or not all([aPath(databaseDirectoryPath).exists() for databaseDirectoryPath in databaseDirectoryPaths]):
            showInfo('Info', 'Select database directory location')
            databaseDirectoryPaths = [getNefDatabase()]
            if databaseDirectoryPaths[0] is None:
                showInfo('Info', 'ProfileByReference requires a Database Directory. The CASMDB can be downloaded from https://ccpn.ac.uk/software/analysismetabolomics/.')
                self._closeModule()
            mainWindow.application.preferences.modules.profileByReference.databasePaths = databaseDirectoryPaths
        databaseDirectoryPaths = [databaseDirectoryPath for databaseDirectoryPath in databaseDirectoryPaths if aPath(databaseDirectoryPath).exists()]

        # Set up the core attributes
        self.project = mainWindow.project
        self.current = mainWindow.current
        self.simulatedSpectra = OD()
        self.sumSpectraSignals = {}
        self.backupSumSpectraSignals = {}   # Nested dict of [sampleSpectrumPid][simulatedSpectrumId]
        self.unsavedChanges = {}            # Nested dict of [simulatedSpectrumId][sampleSpectrumPid]
        self.substanceLinks = {}
        self.currentActiveSimulationId = None
        self.tabFrameLinks = {}             # Dict to retrieve the tabFrame based on simulatedSpectrumId
        self.sumSpectra = OD()
        self.subSpectra = OD()
        self.sumSpectraLinks = {}
        self.subSpectraLinks = {}
        self.expSpectrumGroups = []
        self.defaultLineWidths = {}
        self.defaultLineWidthRegion = (0.1, -0.1)
        self.fitArrays = {}
        self.metabolitesTable = None
        self.profileTable = None
        self.simulationsInProfileTable = None
        self.activeRecordDataFrame = pd.DataFrame(data=None, columns=list(profileTableColumns)) # Data frame to store the data of active simulations. Has the same structure as profile table.
        self.firstCallStatus = True
        self.callBackSuppression = False

        # Set up main tabs for the two halves of the module.
        self.mainTabsWidget = Tabs(self.mainWidget, setLayout=True, grid=(0, 0))

        self.databaseReferenceLayout = Frame(None, setLayout=True)
        self.databaseReferenceArea = ScrollArea(self.mainTabsWidget, grid=(0, 0))
        self.databaseReferenceArea.setWidgetResizable(True)
        self.databaseReferenceArea.setWidget(self.databaseReferenceLayout)
        self.databaseReferenceLayout.setContentsMargins(20, 20, 20, 20)

        self.profileFrame = Frame(self.mainTabsWidget, setLayout=True)

        self.inspectionFrame = Frame(self.mainTabsWidget, setLayout=True)

        self.mainTabsWidget.addTab(self.databaseReferenceArea, 'Database References')
        self.mainTabsWidget.addTab(self.profileFrame, 'Profile Table')
        self.mainTabsWidget.addTab(self.inspectionFrame, 'Fit Inspection')

        # Set supressors for widgets created in the init. Prevents widgets from firing callbacks in the setup.
        self.spectrumWidgetCallbackSuppression = True
        self.spectrumGroupWidgetCallbackSuppression = True

        # Set up placeholders for core widgets
        self.metabolitesTableWidget = None

        # setup database caller
        self.caller = NefDatabaseCaller(self.project, databaseDirectoryPaths)
        # Settings widgets
        self._setSettingsWidgets(databaseDirectoryPaths)

        # Not so elegant way of preventing doubling up on data tables when restoring the project.
        # Used PIDs exclusively to find old data tables. Does not restore if the user changes the name of these data tables.
        # Needs to be done in init bcause restoreWidgetsState happens after init
        if 'DT:Metabolites_Table' not in [dataTable.pid for dataTable in self.project.dataTables]:
            metabolites = self.caller.metaData
            self.metabolitesTable = self.project.newDataTable(name='Metabolites_Table', data=metabolites)
        else:
            self.metabolitesTable = self.project.application.get('DT:Metabolites_Table')
        if 'DT:Profile_Table' not in [dataTable.pid for dataTable in self.project.dataTables]:
            self._createNewProfileTable()
        else:
            self.profileTable = self.project.application.get('DT:Profile_Table')
        if 'DT:Simulations_In_Profile_Table' not in [dataTable.pid for dataTable in self.project.dataTables]:
            self._createNewSimulationsInProfileTable()
        else:
            self.simulationsInProfileTable = self.project.application.get('DT:Simulations_In_Profile_Table')

        grid = (0, 0)

        # Widget for selecting the spectra to overlay on
        mlf = MoreLessFrame(self.databaseReferenceLayout,
                            name='Spectra Selection',
                            grid=grid)
        self.spectrumWidgets = mlf.contentsFrame
        self.spectrumWidgetsLeft = Widget(self.spectrumWidgets,
                                          setLayout=True,
                                          grid=(0, 0))
        self.spectrumWidgetsRight = Widget(self.spectrumWidgets,
                                           setLayout=True,
                                           grid=(0, 1))
        # Spectrum group selection
        spectrumGroupTexts = [group for group in self.mainWindow.project.spectrumGroups if not any([spectrum.axisCodes != ['H'] for spectrum in group.spectra])]
        self.spectrumGroupWidget = Proton1DSpectrumGroupSelectionWidget(self.spectrumWidgetsLeft,
                                                                        self.mainWindow,
                                                                        grid=(0, 0),
                                                                        texts=([ALL] + spectrumGroupTexts),
                                                                        objectWidgetChangedCallback=self._spectrumGroupWidgetChanged,
                                                                        labelText='Spectrum Group(s) for Profiling ',
                                                                        orientation='top',
                                                                        hAlign=None,
                                                                        vPolicy=None,
                                                                        )
        self.spectrumWidget = SpectrumFromGroupSelectionWidget(parent=self.spectrumWidgetsRight,
                                                               mainWindow=self.mainWindow,
                                                               # must be supplied
                                                               pbr=self,
                                                               # other default parameters
                                                               grid=(0, 0),
                                                               displayText=[ALL],
                                                               labelText='Focused Spectra ')
        self.spectrumWidgets.setMinimumHeight(sum([w.height() for w in self.spectrumWidget._widgets]) + 5)

        self.spectrumViewNavigationFrame = Widget(self.spectrumWidgetsRight,
                                                  setLayout=True,
                                                  grid=(0, 1),
                                                  maximumWidth=50)
        self.spectrumViewUpButton = Button(self.spectrumViewNavigationFrame,
                                           icon=Icon('icons/yellow-arrow-up'),
                                           grid=(1, 0),
                                           callback=self.setSpectrumViewsUp,
                                           vAlign='bottom')
        self.spectrumViewUpButton = Button(self.spectrumViewNavigationFrame,
                                           icon=Icon('icons/yellow-arrow-down'),
                                           grid=(2, 0),
                                           callback=self.setSpectrumViewsDown,
                                           vAlign='top')

        # Table widgets for selecting the current metabolite by name.
        grid = _addRow(grid)
        mlf = MoreLessFrame(self.databaseReferenceLayout,
                            name='Simulation Selection',
                            grid=grid)
        self._selectionTableWidgets = mlf.contentsFrame
        tableSplitter = Splitter(horizontal=True, collapsible=False)
        self._selectionTableWidgets.getLayout().addWidget(tableSplitter)
        leftFrame = Widget(self.databaseReferenceLayout,
                           setLayout=True,
                           grid=(0, 0))
        rightFrame = Widget(self.databaseReferenceLayout,
                            setLayout=True,
                            grid=(0, 1))
        labelWidget = Label(leftFrame,
                            text='Substance',
                            grid=(0, 0))
        labelWidget = Label(rightFrame,
                            text='Simulations in Profile',
                            grid=(0, 0))
        # Metabolite table (click to select a metabolite/substance)
        df = self.metabolitesTable.data
        self.metabolitesTableWidget = Table(leftFrame,
                                            multiSelect=False,
                                            df=df,
                                            grid=(1, 0),
                                            gridSpan=(1, 2),
                                            selectionCallbackEnabled=False,
                                            actionCallbackEnabled=False,
                                            borderWidth=4,
                                            minimumHeight=200,
                                            enableSearch=True)
        self.metabolitesTableWidget.setEditable(False)
        self.metabolitesTableWidget.clicked.connect(self._selectMetabolite)

        # Widgets for finding simulations based on peaks
        self.peakFinderWidget = DoubleSpinBoxCompoundWidget(leftFrame,
                                                            labelText=f'Find substance at:',
                                                            value=0,
                                                            decimals=4,
                                                            step=0.0001,
                                                            grid=(3, 0),
                                                            gridSpan=(1, 2),
                                                            min=0,
                                                            max=20,
                                                            hidden=True)
        self.peakFinderWidget._gridding = [(0, 0), (0, 1), (1, 0), (1, 1), (2, 0), (2, 1), (2, 2)]
        rangeLabel = Label(self.peakFinderWidget,
                           'In range (+/-):')
        self.peakFinderWidget._addWidget(rangeLabel)
        rangeLabel.setObjectName(f'RangeSpinbox')
        rangeSpinbox = DoubleSpinbox(self.peakFinderWidget,
                                     value=0,
                                     decimals=4,
                                     step=0.0001,
                                     min=0,
                                     max=1)
        self.peakFinderWidget._addWidget(rangeSpinbox)
        rangeSpinbox.setObjectName(f'RangeSpinbox')
        findButton = Button(self.peakFinderWidget,
                            'Find',
                            callback=self._findMetaboliteFromChemicalShift)
        self.peakFinderWidget._addWidget(findButton)
        findButton.setObjectName(f'FindButton')
        resetButton = Button(self.peakFinderWidget,
                             'Reset Metabolite Table',
                             callback=self._resetMetaboliteTable)
        self.peakFinderWidget._addWidget(resetButton)
        resetButton.setObjectName(f'ResetButton')
        closeButton = Button(self.peakFinderWidget,
                             'Close',
                             callback=self._showFilterByPeakDataFrame)
        self.peakFinderWidget._addWidget(closeButton)
        resetButton.setObjectName(f'CloseButton')

        # Add the filter buttons.
        self.filterByMetaDataButton = Button(parent=leftFrame,
                                             text='Filter by Substance',
                                             tipText=help['FilterBySubstance'],
                                             grid=(4, 0),
                                             callback=self._showFilterByMetadataFrame)
        self.filterByPeakData = Button(parent=leftFrame,
                                       text='Filter by Peak Data',
                                       tipText=help['FilterByPeak'],
                                       grid=(4, 1),
                                       callback=self._showFilterByPeakDataFrame)
        # Button widget for creating an unknown signal simulation.
        self.addUnknownSubstanceButton = Button(parent=leftFrame,
                                                text='Add Unknown Substance',
                                                tipText=help['AddUnknownSubstance'],
                                                grid=(5, 0),
                                                callback=self._addUnknownSignal)
        self.addUnknownSubstanceButton.setEnabled(False)
        self.unknownSignalCount = 0

        # Simulation storage table (stores info of metabolites already added to the profile)
        self.simulationsInProfileWidget = SimulationsInProfileTable(rightFrame,
                                                df=pd.DataFrame(data=None, columns=simulationColumns),
                                                grid=(1, 0),
                                                selectionCallback=self._simulationTableSelection,
                                                borderWidth=4,
                                                minimumHeight=200,
                                                multiSelect=False)
        self.simulationsInProfileWidget.setEditable(False)
        self.simulationsInProfileWidget.pbr = self
        # Simulation selection table (appears when a substance is selected to show subgroups of available simulations)
        self.simulationSpeechBalloon = SpeechBalloon(parent=self.mainWindow)
        self.simulationSpeechBalloon.setWindowFlags(int(self.simulationSpeechBalloon.windowFlags()) | QtCore.Qt.Popup)
        frame = Frame(self.simulationSpeechBalloon, setLayout=True, margins=(10, 10, 10, 10))
        self.simulationSpeechBalloon.setCentralWidget(frame)
        label = Label(frame, text='Simulation', grid=(0, 0))
        self.simulationSpeechBalloon.hide()
        self.simulationTableWidget = Table(frame,
                                           df=pd.DataFrame(data=None, columns=simulationColumns),
                                           grid=(1, 0),
                                           selectionCallback=self._simulationTableSelection,
                                           borderWidth=4,
                                           minimumHeight=200,
                                           minimumWidth=self.width(),
                                           setHeightToRows=True,
                                           multiSelect=False)
        self.simulationTableWidget.setEditable(False)
        self.multipletUpdateStatus = True
        tableSplitter.addWidget(leftFrame)
        tableSplitter.addWidget(rightFrame)

        # Vertical spacer to give space between widget groups.
        grid = _addRow(grid)
        Spacer(self._selectionTableWidgets,
               width=1,
               height=30,
               grid=(4, 0))

        # Simulation parameter tabs.
        grid = _addRow(grid)
        mlf = MoreLessFrame(self.databaseReferenceLayout,
                            name='Active Simulation Parameters',
                            grid=grid)
        self._simParametersFrame = mlf.contentsFrame
        self._specParamTabsWidget = Tabs(self._simParametersFrame, setLayout=True, grid=(0, 0))
        self._specParamTabsWidget.setTabsClosable(True)
        self._specParamTabsWidget.setTabClickCallback(self._changeSimulationTab)
        self._specParamTabsWidget.tabCloseRequested.connect(self._closeTab)
        self._specParamButtonsWidget = Frame(self._simParametersFrame,
                                             setLayout=True,
                                             grid=(1, 0),
                                             hidden=True)
        Spacer(self._specParamButtonsWidget,
               width=1,
               height=1,
               grid=(0, 0))
        self._fitAllSimulationsButton = Button(self._specParamButtonsWidget,
                                               text='Fit All Simulations',
                                               callback=self._autoFitAllActiveSubstances,
                                               grid=(1, 2),
                                               fixedWidth=130,
                                               enabled=True)
        self._revertEverythingButton = Button(self._specParamButtonsWidget,
                                             text='Revert Everything',
                                             tipText=help['RevertEverything'],
                                             callback=self._revertEverything,
                                             grid=(2, 1),
                                             fixedWidth=130,
                                             enabled=False)
        self._commitEverythingButton = Button(self._specParamButtonsWidget,
                                           text='Commit Everything',
                                           tipText=help['CommitEverything'],
                                           callback=self._commitEverything,
                                           grid=(2, 2),
                                           fixedWidth=130)

        # Vertical spacer to give space between widget groups.
        grid = _addRow(grid)
        Spacer(self._simParametersFrame,
               width=1,
               height=20,
               grid=(1, 0))

        grid = _addRow(grid)
        Spacer(self.databaseReferenceLayout,
               width=1,
               height=30,
               grid=grid)

        # Profile table widgets.
        # Set up profile tabs.
        self.profileTableTabsWidget = Tabs(self.profileFrame, setLayout=True, grid=(0, 0))
        self.simplifiedProfileFrame = Frame(self.profileTableTabsWidget, setLayout=True)
        self.advancedProfileFrame = Frame(self.profileTableTabsWidget, setLayout=True)
        self.profileTableTabsWidget.addTab(self.simplifiedProfileFrame, 'Simplified')
        self.profileTableTabsWidget.addTab(self.advancedProfileFrame, 'Advanced')
        # Make a pair of dataframes to store the data in. Widgets are visualisations of these.
        profileTableData = pd.DataFrame(data=None, columns=list(profileTableColumns))
        # Table widgets.
        self.profileTableWidget = AdvancedProfileTable(self.advancedProfileFrame,
                                                       multiSelect=False,
                                                       df=profileTableData,
                                                       grid=(0, 0),
                                                       selectionCallbackEnabled=False,
                                                       actionCallbackEnabled=False,
                                                       borderWidth=4,
                                                       enableSearch=True,
                                                       enableExport=True)
        self.profileTableWidget.pbr = self
        self.simplifiedProfileTableWidget = SimplifiedProfileTable(self.simplifiedProfileFrame,
                                                                   multiSelect=False,
                                                                   df=None,
                                                                   grid=(0, 0),
                                                                   selectionCallbackEnabled=False,
                                                                   actionCallbackEnabled=False,
                                                                   borderWidth=4,
                                                                   enableSearch=True,
                                                                   enableExport=True)
        self.simplifiedProfileTableWidget.setEditable(False)
        self.simplifiedProfileTableWidget.pbr = self
        self.simplifiedProfileTableWidget.setObjectName('ResultsTable')
        # Buttons to load and export profiles.
        self.profileButtons = Frame(self.profileFrame,
                                    grid=(1, 0),
                                    gridSpan=(1, 2),
                                    setLayout=True)
        Spacer(self.profileButtons,
               width=1,
               height=1,
               grid=(0, 0),
               vPolicy='minimum')
        self._importProfileButton = Button(self.profileButtons,
                                           grid=(0, 1),
                                           tipText=help['LoadProfile'],
                                           text='Load Profile',
                                           callback=self._importProfile,
                                           fixedWidth=130,
                                           enabled=False,
                                           hAlign='r')
        self._exportProfileButton = Button(self.profileButtons,
                                           text='Export Profile',
                                           tipText=help['ExportProfile'],
                                           grid=(0, 2),
                                           callback=self._exportProfile,
                                           fixedWidth=130,
                                           enabled=True,
                                           hAlign='r')

        # Fit inspection widgets.
        tableSplitter = Splitter(self.inspectionFrame, horizontal=True, collapsible=False)
        self.inspectionFrame.getLayout().addWidget(tableSplitter)
        # Fit selection table widget.
        self._fitSelectionWidget = ListWidget(self.inspectionFrame, grid=(0, 0), multiSelect=False, callback=self._plotFitInspection)
        # Plotter widget for inspection plots.
        self._fitPlotterWidget = PlotterWidget(self.inspectionFrame, grid=(0, 1))
        tableSplitter.addWidget(self._fitSelectionWidget)
        tableSplitter.addWidget(self._fitPlotterWidget)

        # Needs to be done after other widgets have been built.
        # Populate the spectrum and spectrum group widgets
        self.spectrumGroupWidget.listWidget.addItem(ALL)
        spText = list(dict.fromkeys([sp.pid for sp in [sp for sg in self.expSpectrumGroups for sp in sg.spectra]])) if self.expSpectrumGroups is not None else []
        self.spectrumWidget.pulldownList.setData((['> select-to-add <'] + [ALL] + spText))
        self.spectrumWidget.listWidget.addItem(ALL)
        self.spectrumWidget._objectWidgetChangedCallback = self._spectrumWidgetChanged
        noiselessSpectra = [spectrum for spectrum in self.spectrumGroupWidget.getSpectra() if spectrum.noiseLevel is None or spectrum.negativeNoiseLevel is None]
        with progressHandler(title='Loading',
                             maximum=len(noiselessSpectra),
                             text='Estimating Noise Levels',
                             hideCancelButton=True) as progress:
            for specNum, spectrum in enumerate(noiselessSpectra):
                if spectrum.noiseLevel is None:
                    estimate = getNoiseEstimate(spectrum).noiseLevel
                    spectrum.noiseLevel = estimate
                    spectrum.negativeNoiseLevel = -estimate
                progress.setValue(specNum)
        # Search for a display with everything in. Create one if it can't be found.
        suitableSpecDisplays = [specDisplay for specDisplay in self.mainWindow.spectrumDisplays if all([spec in [specView.spectrum for specView in specDisplay.spectrumViews] for spec in self.spectrumGroupWidget.getSpectra()])]
        if len(suitableSpecDisplays) < 1 and len(self.spectrumGroupWidget.getSpectra()) > 0:
            display = self.mainWindow.newSpectrumDisplay(self.spectrumGroupWidget.getSpectra(),
                                                         axisCodes=('H',),
                                                         stripDirection='Y',
                                                         position='right',
                                                         relativeTo=None)
            display.renameModule('PBR_Spectrum_Display')
            self.displaysWidget.listWidget.addItem(display.pid)
        elif len(suitableSpecDisplays) > 0 and len(self.spectrumGroupWidget.getSpectra()) > 0:
            self.displaysWidget.listWidget.addItem(suitableSpecDisplays[0].pid)

        # Setup notifiers
        self.setNotifier(self.project,
                         Notifier.RENAME,
                         targetName='Spectrum',
                         setterObject=self,
                         callback=self._specNameChange)
        self.setNotifier(self.project,
                         Notifier.DELETE,
                         targetName='Spectrum',
                         setterObject=self,
                         callback=self._spectrumDeleted)
        self.setNotifier(self.project,
                         Notifier.RENAME,
                         targetName='SpectrumGroup',
                         setterObject=self,
                         callback=self._specGroupNameChange)
        self.setNotifier(self.project,
                         Notifier.CREATE,
                         targetName='SpectrumGroup',
                         setterObject=self,
                         callback=self._specGroupCreated)
        self.setNotifier(self.project,
                         Notifier.CHANGE,
                         targetName='SpectrumGroup',
                         setterObject=self,
                         callback=self._specGroupChanged)
        self.setNotifier(self.project,
                         Notifier.DELETE,
                         targetName='SpectrumGroup',
                         setterObject=self,
                         callback=self._specGroupDeleted)
        self.setNotifier(self.project,
                         Notifier.CREATE,
                         targetName='SpectrumDisplay',
                         setterObject=self,
                         callback=self._displayCreated)
        self.setNotifier(self.project,
                         Notifier.CREATE,
                         targetName='Strip',
                         setterObject=self,
                         callback=self._stripCreated)
        self.setNotifier(self.project,
                         Notifier.CREATE,
                         targetName='SpectrumView',
                         setterObject=self,
                         callback=self._spectrumViewCreated)
        self.setNotifier(self.project,
                         Notifier.DELETE,
                         targetName='SpectrumDisplay',
                         setterObject=self,
                         callback=self._displayDeleted)
        self.setNotifier(self.project,
                         Notifier.DELETE,
                         targetName='Strip',
                         setterObject=self,
                         callback=self._stripDeleted)
        self.setNotifier(self.project,
                         Notifier.DELETE,
                         targetName='SpectrumView',
                         setterObject=self,
                         callback=self._spectrumViewDeleted)
        #Remove widget supressors
        self.spectrumWidgetCallbackSuppression = False
        self.spectrumGroupWidgetCallbackSuppression = True

    def _setSettingsWidgets(self, databaseDirectoryPaths):
        """
        Creates all the settings widgets.
        """
        sGrid = (0, 0)
        self.databaseDirectoryWidget = MultiPathCompoundWidget(self.settingsWidget,
                                                               self.mainWindow,
                                                               labelText='Database Directory',
                                                               grid=sGrid,
                                                               compoundKwds={'fileMode': 'directoryOnly'},
                                                               itemsChangedCallback=self._databaseDirectoryWidgetChanged,
                                                               buttonCallback=self._databaseDirectoryWidgetChanged)
        for item in databaseDirectoryPaths:
            self.databaseDirectoryWidget.listWidget.addItem(item)
        self.databaseDirectoryWidget.listWidget.cleared.connect(self._databaseDirectoryWidgetChanged)

        # Spectrum display selection.
        sGrid = _addRow(sGrid)
        displayText = [display.pid for display in self.mainWindow.spectrumDisplays]
        # texts = [defaultSpectrum.pid] if (defaultSpectrum and defaultSpectrum is not NO_STRIP) else ([ALL] + displayText)
        self.displaysWidget = SpectrumDisplaySelectionWidget(parent=self.settingsWidget,
                                                             mainWindow=self.mainWindow,
                                                             grid=sGrid,
                                                             texts=([ALL] + displayText),
                                                             displayText=[],
                                                             labelText='Display(s)',
                                                             hAlign=None,
                                                             vPolicy=None)
        self.displaysWidget._objectWidgetChangedCallback = self._displayWidgetChanged

        # Profile table selection widget
        sGrid = _addRow(sGrid)
        profileTableSelectionFrame = Widget(self.settingsWidget,
                                            setLayout=True,
                                            grid=sGrid)
        labelWidget = Label(profileTableSelectionFrame,
                            text='Load Profile Table:',
                            grid=(0, 0))
        texts = ['> Select <']
        self.profileTableSelectionWidget = PulldownList(profileTableSelectionFrame,
                                                        texts=texts,
                                                        grid=(0, 1),
                                                        clickToShowCallback=self._populateProfileTableSelectionWidget)
        self.loadFromProfileTableButton = Button(profileTableSelectionFrame,
                                                 text='Load',
                                                 grid=(0, 2),
                                                 callback=self._loadFromProfileTable)

        # Default line width spinbox.
        sGrid = _addRow(sGrid)
        widthWidgetFrame = Widget(self.settingsWidget,
                                  setLayout=True,
                                  grid = sGrid)
        labelWidget = Label(widthWidgetFrame,
                            text='Default Line Widths:',
                            grid=(0, 0))
        defaultWidthEditButton = Button(widthWidgetFrame,
                                        text='Edit',
                                        grid=(0, 1),
                                        callback=self._openDefaultLineWidthDialog
                                        )
        # self.defaultWidthWidget = DoubleSpinBoxCompoundWidget(self.settingsWidget,
        #                                                       self.mainWindow,
        #                                                       grid=sGrid,
        #                                                       labelText='Default Line Widths:',
        #                                                       value=1,
        #                                                       decimals=2,
        #                                                       step=0.01,
        #                                                       min=0.01,
        #                                                       max=5)
        # Default reference offset spinbox.
        sGrid = _addRow(sGrid)
        self.defaultReferenceOffsetWidget = DoubleSpinBoxCompoundWidget(self.settingsWidget,
                                                                        self.mainWindow,
                                                                        grid=sGrid,
                                                                        labelText='Default Reference Offset:',
                                                                        value=0,
                                                                        decimals=4,
                                                                        step=0.0001,
                                                                        min=-10,
                                                                        max=10)
        # Autoscale check box.
        sGrid = _addRow(sGrid)
        self.autoScaleHeightWidget = CheckBoxCompoundWidget(self.settingsWidget,
                                                            self.mainWindow,
                                                            grid=sGrid,
                                                            labelText='Auto scale with shift',
                                                            checked=False)

        # Add a spacer
        sGrid = _addRow(sGrid)
        Spacer(self.settingsWidget,
               width=1,
               height=30,
               grid=sGrid)

        # Record keeping widgets
        # These line edit widgets store pids of other objects that are important to the module.
        # These widgets are hidden and are used to reconnect objects to the module upon restoring the module.
        self._activeSimulationsRecordWidget = LineEdit(self.settingsWidget, None, hidden=True)
        self._activeSimulationsRecordWidget.hide()
        self._defaultLineWidthsRecordWidget = LineEdit(self.settingsWidget, None, hidden=True)
        self._defaultLineWidthsRecordWidget.hide()
        self._defaultLineWidthsRegionRecordWidget = LineEdit(self.settingsWidget, None, hidden=True)
        self._defaultLineWidthsRegionRecordWidget.hide()

    ##############################
    # Settings Widgets callbacks #
    ##############################

    def _databaseDirectoryWidgetChanged(self):
        if self.metabolitesTableWidget is None:
            return
        self.caller._setUpData(self.databaseDirectoryWidget.listWidget.getTexts())
        metabolites = self.caller.metaData
        self.metabolitesTable = self.project.newDataTable(name='Metabolites_Table', data=metabolites)
        self._resetMetaboliteTable()
        self.mainWindow.application.preferences.modules.profileByReference.databasePaths = self.databaseDirectoryWidget.listWidget.getTexts()

    def _displayWidgetChanged(self, data=None):
        """Handle adding/removing items from display selection"""
        self._resetAllInfiniteLines()

    def _resetAllInfiniteLines(self):
        """Clears all the infinite line widgets and replaces with new lines. Simpler than tracking which lines to keep/remove."""
        self._clearInfiniteLines()
        for display in self.displaysWidget.getDisplays():
            if any([simulatedSpectrum.spectrum in display.strips[0].spectra for simulatedSpectrum in self.simulatedSpectra.values()]):
                self._addInfiniteLinesToDisplay(display)

    def _populateProfileTableSelectionWidget(self):
        """
        Populates the profileTableSelectionWidget when it is clicked.
        Checks suitability by checking the column titles.
        """
        texts = ['> Select <'] + [dataTable.pid for dataTable in self.project.dataTables if all([value in dataTable.columns for value in profileTableColumns])]
        self.profileTableSelectionWidget.setData(texts)

    def _loadFromProfileTable(self):
        """
        Callback for pressing the load-from-profile-table button..
        Checks if the new data table is appropriate and sets the module accordingly.
        """
        profileTable = self.project.application.get(self.profileTableSelectionWidget.getText())
        # Return if no table is selected.
        if self.profileTableSelectionWidget.text == '< Select >':
            return
        # Return if the project cannot find the profile table.
        if profileTable is None:
            return
        # Create an Ok/Cancel dialog if there is already an active profile table.
        if self.profileTable is not None:
            dialog = showOkCancel(title='Load from profile table?',
                                  message='Loading from a new profile table will discard any changes to the current profile table.\nContinue?')
            if not dialog:
                return
        # Check if the spectra in the profile table are present in the project.
        spectra = [self.project.application.get(spectrumPid) for spectrumPid in list(set(profileTable.data['spectrum']))]
        if any([spectrum is None for spectrum in spectra]):
            showInfo(title='Spectra missing in project.',
                     message='Spectra in the profile table are missing in the project, please ensure all spectra in the selected profile table are in the project.')
            return
        # Set the new profile table.
        self.profileTable = profileTable
        self.profileTableWidget.updateDf(self.profileTable.data)
        self._refreshSimplifiedProfileTable()
        # Reset the module variables.
        for key in self.simulatedSpectra.keys():
            self.simulatedSpectra[key].spectrum.delete()
            self.simulatedSpectra.pop(key)
        self._createNewSimulationsInProfileTable()
        # Execute the load process
        for index, row in self.profileTable.data.iterrows():
            spectrum = self.project.application.get(row['spectrum'])
            # Stop the sidebar from building and generate sum spectra if they are not already present.
            # Create a sum spectrum if not already made.
            with rebuildSidebar():
                # if realSpec.pid not in self.defaultLineWidths.keys():
                #     defaultLineWidth = self.defaultLineWidths[expSpec.pid]
                #     self.defaultLineWidths[expSpec.pid] = defaultLineWidth
                #     self._updateActiveRecordValue(expSpec.pid, simId, 'line_width', defaultLineWidth)
                if spectrum.pid not in self.sumSpectra.keys():
                    self._createSumandSubSpectrum(spectrum)
            # Create the simulated spectrum if not already made.
            if row['simulated_spectrum'] not in self.simulatedSpectra.keys():
                metaboliteName = row['substance'].split('.', 1)[0].removeprefix('SU:')
                if not metaboliteName.startswith('Unknown'):
                    fileData = self.caller.getFileData(metaboliteName)
                    if fileData is None:
                        continue
                    data = self.caller.getSpectraData(fileData)
                    if data is None:
                        continue
                    tableData = data[list(simulationColumns)]
                    tableData = tableData.loc[tableData['simulation_id'] == row['simulated_spectrum']]
                else:
                    tableData = pd.DataFrame({'simulation_type': 'peak_list',
                                              'simulation_origin': 'unknown_substance',
                                              'spectrometer_frequency': self.expSpecFreq,
                                              'metabolite_concentration': None,
                                              'concentration_units': None,
                                              'sample_pH': None,
                                              'temperature': self.expSpec.temperature,
                                              'original_database_id': None,
                                              'ccpn_database_relative_path': None,
                                              'file_name': None,
                                              'simulation_id': 'unknown_substance',
                                              'sample_name': 'unknown_substance'
                                              })
                # Create a simulation.
                simulatedSpectrumId = row['simulated_spectrum']
                with rebuildSidebar():
                    simulatedSpectrum = self._setupSimulatedSpectrum(simulatedSpectrumId, metaboliteName, None)
                    if simulatedSpectrum is None:
                        continue
                self.simulatedSpectra[row['simulated_spectrum']] = simulatedSpectrum
                tableData['spectrum_pid'] = simulatedSpectrum.spectrum.pid
                self.simulationsInProfileTable.data.loc[len(self.simulationsInProfileTable.data)] = tableData.iloc[0]
                self.simulationsInProfileWidget.updateDf(self.simulationsInProfileTable.data)
            else:
                simulatedSpectrum = self.simulatedSpectra[row['simulated_spectrum']]

            # Re-create the simulation line.
            self._setSimulatedSpectrumToProfileValues(spectrum.pid, simulatedSpectrumId)
            self._addToCurrentSignalsRecord(row['spectrum'], row['simulated_spectrum'], simulatedSpectrum.signals)
        # Final actions.
        self._refreshAllSumAndSubSpectra()
        self.simulatedSpectra = OD()

    def _openDefaultLineWidthDialog(self):
        dialog = DefaultLineWidthPopup(self, parent=self.mainWindow)
        dialog.exec()

    ##########################
    # Core Widgets Callbacks #
    ##########################

    def _changeSimulationTab(self, index):
        """
        Placeholder callback function for when the user changes the focused tab.
        """
        pass

    def _closeTab(self, index):
        """
        Callback for the close tab button.
        Creates a dialog if there are uncommited changes in the tab. When dialog is:
        None:   There are no uncommitted changed. No commiting or reverting required.
        True:   There are changes that are to be committed.
        False:  There are changes to be discarded.
        """
        tabFrame = self._specParamTabsWidget.widget(index)
        # Initialise dialog as None to represent the close state with no unsaved changes.
        dialog = None
        # Check if there are any unsaved changes.
        if any([len(value) > 0 for value in self.unsavedChanges[tabFrame.simulatedSpectrumId].values()]):
            dialog = showSaveDiscardCancel(title=f'Unsaved Changes for {tabFrame.simulatedSpectrum.spectrum.id}, for spectra: {list(self.unsavedChanges[tabFrame.simulatedSpectrumId].keys())}',
                                           message='Do you want to commit changes to the profile table?')
            if dialog is None:
                return
        self._closeTabAction(dialog, tabFrame, index)
        if self._specParamTabsWidget.count() == 0:
            self._specParamButtonsWidget.hide()

    def _closeTabAction(self, commitChanges, tabFrame, tabIndex):
        """
        Action for closing a simulation tab.
        When commitChanges is:
        None:   There are no uncommitted changed. No committing or reverting required.
        True:   There are changes that are to be committed.
        False:  There are changes to be discarded.
        Removes any unused infinite lines.
        Updates the active sim record; for module restoration.
        """
        # Interpret the simulation states.
        if commitChanges is not None:
            spectrumPids = [spectrum.pid for spectrum in self.spectrumGroupWidget.getSpectra()]
            # If save is selected.
            if commitChanges:
                self._commit(spectrumPids, [tabFrame.simulatedSpectrumId])
            # If discard is selected.
            else:
                # Update the baseline of the sum spectra if the closed tab was saved.
                if tabFrame.simulatedSpectrumId in self.profileTable.data['simulated_spectrum'].to_list():
                    self._revert(spectrumPids, [tabFrame.simulatedSpectrumId])
                else:
                    self._removeFromAllSpectraSignalsRecord(tabFrame.simulatedSpectrumId)
                self._refreshAllSumAndSubSpectra()
        # Remove the sum spectra signals if there is no record for this sim in the profile table.
        elif not tabFrame.simulatedSpectrumId in self.profileTable.data['simulated_spectrum'].to_list():
            self._removeFromAllSpectraSignalsRecord(tabFrame.simulatedSpectrumId)
        # Remove the lines from the active record data frame
        self.activeRecordDataFrame = self.activeRecordDataFrame.drop(self.activeRecordDataFrame.loc[self.activeRecordDataFrame['simulated_spectrum'] == tabFrame.simulatedSpectrumId].index)
        # Clean up records of the simulation.
        self.simulatedSpectra.pop(tabFrame.simulatedSpectrumId)
        self.tabFrameLinks.pop(tabFrame.simulatedSpectrumId)
        # Remove the spectrum of the simulation from the active displays.
        for spectrumDisplay in self.displaysWidget.getDisplays():
            spectrumDisplay.removeSpectrum(spectrum=tabFrame.simulatedSpectrum.spectrum)
        # Delete the simulation spectrum if it is not saved in the profile table.
        if self.profileTable is None:
            tabFrame.simulatedSpectrum.spectrum.delete()
        elif tabFrame.simulatedSpectrumId not in list(self.profileTable.data['simulated_spectrum']):
            tabFrame.simulatedSpectrum.spectrum.delete()
        # Clean up infinite line associated with the tab.
        for key in list(tabFrame.infiniteLines.keys()):
            line = tabFrame.infiniteLines.pop(key)
            line.parent()._CcpnGLWidget.removeInfiniteLine(line)
            line.deleteLater()
        # Refresh the active simulations record.
        self._specParamTabsWidget.removeTab(tabIndex)
        # Update the hidden record-keeping widget.
        self._activeSimulationsRecordWidget.setText(json.dumps([self._specParamTabsWidget.widget(i).simulatedSpectrumId for i in range(self._specParamTabsWidget.count())]))
        tabFrame.deleteLater()

    def _spectrumGroupWidgetChanged(self):
        """
        Callback for the spectrum group widget in settings.
        """
        # Suppress spectrumWidget callback until this method is done.
        # This is apparently necessary to stop the spectrumWidget callback in Windows OS.
        if self.spectrumGroupWidgetCallbackSuppression:
            return
        self.spectrumWidgetCallbackSuppression = True
        self.expSpectrumGroups = self.spectrumGroupWidget.getSpectrumGroups()
        spectrumPids = [sp.pid for sg in self.spectrumGroupWidget.getSpectrumGroups() for sp in sg.spectra]
        self.spectrumWidget.removeTexts([sp.pid for sp in self.spectrumWidget.getSpectra() if sp.pid not in spectrumPids])
        self.setDisplaysToFocusedSpectra()
        # Create sum and sub spectra for any spectra that don't have any yet.
        sumlessSpectra = [spectrum for spectrum in self.spectrumGroupWidget.getSpectra() if spectrum.pid not in self.sumSpectra.keys()]
        specNum = 0
        for spectrum in self.spectrumGroupWidget.getSpectra():
            if spectrum.pid not in self.defaultLineWidths.keys():
                region = (max(self.defaultLineWidthRegion), min(self.defaultLineWidthRegion))
                self.defaultLineWidths[spectrum.pid] = self._getSpectrumLineWidth(spectrum, region)
        if not (len(self._specParamTabsWidget.tabs) == 0 and self.simulationsInProfileTable.data.empty):
            with rebuildSidebar():
                with progressHandler(title='Loading',
                                     maximum=len(sumlessSpectra),
                                     text='Building Sum and Subtraction Spectra',
                                     hideCancelButton=True) as progress:
                    for spectrum in self.spectrumGroupWidget.getSpectra():
                        if spectrum in sumlessSpectra:
                            for display in self.displaysWidget.getDisplays():
                                display.displaySpectrum(spectrum=spectrum)
                            self._createSumandSubSpectrum(spectrum)
                            progress.setValue(specNum)
                            specNum += 1
                        for simulatedSpectrumId in self.simulatedSpectra.keys():
                            simulatedSpectrum = self.simulatedSpectra[simulatedSpectrumId]
                            scaleValue = self._getSpectrumToSimulationScaleEstimate(spectrum, simulatedSpectrum)
                            # Add the arrays to the record if there was no previous sum spectrum.
                            if len(self.activeRecordDataFrame.loc[(self.activeRecordDataFrame['spectrum'] == spectrum.pid) & (self.activeRecordDataFrame['simulated_spectrum'] == simulatedSpectrumId)]) == 0:
                                initialWidth = simulatedSpectrum.widthScale
                                initialScale = simulatedSpectrum.spectrum.scale
                                simulatedSpectrum.widthScale = self.defaultLineWidths[spectrum.pid]
                                simulatedSpectrum.setSpectrumLineshape()
                                simulatedSpectrum.spectrum.scale = 10**(scaleValue)
                                # Add a value to the unsavedChanges dict
                                self.unsavedChanges[simulatedSpectrumId][spectrum.pid] = ['intensity', 'reference_offset', 'line_width'] + [f'multiplet_{i}_center' for i in simulatedSpectrum.multiplets.index]
                                # Add the signals to the records
                                self._addToCurrentSignalsRecord(spectrum.pid, simulatedSpectrum.simulatedSpectrumId, simulatedSpectrum.signals)
                                self._addToBackupSignalsRecord(spectrum.pid, simulatedSpectrum.simulatedSpectrumId, simulatedSpectrum.signals)
                                # Set other atributes
                                simulatedSpectrum.widthScale = initialWidth
                                simulatedSpectrum.setSpectrumLineshape()
                                simulatedSpectrum.spectrum.scale = initialScale
                                # Add the appropriate values to the active record data frame
                                self._addToActiveRecordDataFrame(spectrum.pid, simulatedSpectrumId, scaleValue, float(simulatedSpectrum.referenceOffset), self.defaultLineWidths[spectrum.pid])
                        self._refreshSumAndSubSpectrum(spectrum)
        # Force the spectrum widget to fire its callback.
        self.spectrumWidgetCallbackSuppression = False
        self._spectrumWidgetChanged()

    def _importProfile(self):
        """Placeholder method for when importing profile tables becomes available."""
        pass

    def _spectrumWidgetChanged(self, data=None):
        """
        Callback for changing the contents of the Focused Spectrum widget.
        """
        if self.spectrumWidgetCallbackSuppression:
            return
        self.spectrumWidgetCallbackSuppression = True
        if len(set([round(spectrum.spectrometerFrequencies[0] / 10) * 10 for spectrum in self.spectrumWidget.getSpectra()])) > 1:
            showInfo('Warning', 'Profile By Reference does not support profiling spectra at different spectrometer frequencies.\nPlease make sure all spectra selected were measured at the same spectrometer frequency.')
        self.setDisplaysToFocusedSpectra()
        self._setTabGuisToFirstFocusedSpectrum()
        self._setSimulatedSpectraToFirstFocusedSpectrum()
        # Set the tooltips for the tabFrames.
        for simulatedSpectrumId, tabFrame in self.tabFrameLinks.items():
            tabFrame.commitFocusedButton.setToolTip(f'Commit the profile changes for {str(self.spectrumWidget.getSpectra())} for this substance')
            tabFrame.revertFocusedButton.setToolTip(f'Revert the profile changes for {str(self.spectrumWidget.getSpectra())} for this substance')
            tabFrame.fitSubstanceButton.setToolTip(f'Fit all multiplets of this substance for {str(self.spectrumWidget.getSpectra())}')
            self._fitAllSimulationsButton.setToolTip(f'Fit all active simulations for {str(self.spectrumWidget.getSpectra())}')
            self._updateTabButtonsStatus(simulatedSpectrumId, tabFrame)
        self.spectrumWidgetCallbackSuppression = False

    def setSpectrumViewsUp(self):
        """Change the focused spectra to the previous spectrum in the group."""
        if len(self.spectrumGroupWidget.getSpectra()) < 1:
            return
        if len(self.spectrumWidget.getSpectra()) > 1:
            text = self.spectrumWidget.getSpectra()[-1].pid
        elif len(self.spectrumWidget.getSpectra()) < 1:
            text = self.spectrumGroupWidget.getSpectra()[-1].pid
        else:
            currentIndex = self.spectrumGroupWidget.getSpectra().index(self.spectrumWidget.getSpectra()[0])
            if currentIndex == 0:
                text = ALL
            else:
                text = self.spectrumGroupWidget.getSpectra()[currentIndex - 1].pid
        self.spectrumWidget.listWidget.clear()
        self.spectrumWidget.addText(text)
        self.setDisplaysToFocusedSpectra()

    def setSpectrumViewsDown(self):
        """Change the focused spectra to the next spectrum in the group."""
        if len(self.spectrumGroupWidget.getSpectra()) < 1:
            return
        if len(self.spectrumWidget.getSpectra()) > 1:
            text = self.spectrumWidget.getSpectra()[0].pid
        elif len(self.spectrumWidget.getSpectra()) < 1:
            text = self.spectrumGroupWidget.getSpectra()[0].pid
        else:
            currentIndex = self.spectrumGroupWidget.getSpectra().index(self.spectrumWidget.getSpectra()[0])
            if currentIndex == len(self.spectrumGroupWidget.getSpectra()) - 1:
                text = ALL
            else:
                text = self.spectrumGroupWidget.getSpectra()[currentIndex + 1].pid
        self.spectrumWidget.listWidget.clear()
        self.spectrumWidget.addText(text)
        self.setDisplaysToFocusedSpectra()

    def setSpectrumViewsToSpectra(self, spectra, allowAllConversion=True):
        """Change the focused spectra to the given spectra."""
        if len(self.spectrumGroupWidget.getSpectra()) < 1:
            return
        spectra = [spectrum for spectrum in spectra if spectrum in self.spectrumGroupWidget.getSpectra()]
        self.spectrumWidget.listWidget.clear()
        # Put ALL if the spectra to include is the same as all possible spectra.
        if spectra == list(dict.fromkeys([sp for sg in self.spectrumGroupWidget.getSpectrumGroups() for sp in sg.spectra])) and allowAllConversion:
            self.spectrumWidget.addText(ALL)
        else:
            for spectrum in spectra:
                self.spectrumWidget.addText(spectrum.pid)

    def setDisplaysToFocusedSpectra(self):
        """
        Iterates through the spectrum displays.
        Sets the biosample spectrum and the related sum spectrum to visible if it is also in the spectrumWidget.
        """
        focusedSpectra = self.spectrumWidget.getSpectra()
        focusedSumSpectra = [self.sumSpectra[key].spectrum for key in self.sumSpectra.keys() if self.project.application.get(key) in focusedSpectra]
        for display in self.displaysWidget.getDisplays():
            for spectrumView in display.spectrumViews:
                if spectrumView.spectrum in focusedSpectra or spectrumView.spectrum in focusedSumSpectra:
                    spectrumView.setVisible(True)
                else:
                    spectrumView.setVisible(False)

    def _setTabGuisToFirstFocusedSpectrum(self):
        """
        Sets the GUI of all the tabs to match the values in the active record for the currently focussed spectra.
        """
        focusedSpectra = self.spectrumWidget.getSpectra()
        # Do nothing if there are no focused spectra.
        if len(focusedSpectra) < 1:
            return
        spectrumPid = focusedSpectra[0].pid
        for key, item in self.tabFrameLinks.items():
            self._setTabGuiToActiveRecord(spectrumPid, simulatedSpectrumId=key)

    def _setTabGuiToActiveRecord(self, spectrumPid, simulatedSpectrumId):
        """
        Changes an active tab GUI to match an active record state.
        For changing the simulated standard spectrum line, see _setSimulatedSpectrumToProfileValues.
        """
        self.callBackSuppression = True
        tabFrame = self.tabFrameLinks[simulatedSpectrumId]
        actrr = self._getRowFromActiveRecord(spectrumPid, simulatedSpectrumId)
        tabFrame.scaleWidget.setValue(actrr['intensity'])
        tabFrame.referenceOffsetWidget.setValue(actrr['reference_offset'])
        tabFrame.widthWidget.setValue(actrr['line_width'])
        # Set the multiplet spinBoxes
        for spinBoxKey in tabFrame.spinBoxes.keys():
            tabFrame.spinBoxes[spinBoxKey].setValue(actrr[spinBoxKey])
            spinBoxNum = spinBoxKey.split('_')[1]
            # Set the infiniteLines
            for lineKey in [lineKey for lineKey in list(tabFrame.infiniteLines.keys()) if lineKey.endswith(spinBoxNum)]:
                tabFrame.infiniteLines[lineKey].setValue(actrr[spinBoxKey])
        self.callBackSuppression = False

    def _setSimulatedSpectraToFirstFocusedSpectrum(self):
        """
        Sets the simulated standards spectra to match the values in the active record for the currently focussed spectra.
        Called when changing focused spectra.
        """
        focusedSpectra = self.spectrumWidget.getSpectra()
        # Do nothing if there are no focused spectra.
        if len(focusedSpectra) < 1:
            return
        spectrumPid = focusedSpectra[0].pid
        for key, item in self.tabFrameLinks.items():
            self._setSimulatedSpectrumToActiveRecordValues(spectrumPid, simulatedSpectrumId=key)

    def _setSimulatedSpectrumToProfileValues(self, spectrumPid, simulatedSpectrumId):
        """Method for setting a simulated standard spectrum line to profile table values."""
        simulatedSpectrum = self.simulatedSpectra[simulatedSpectrumId]
        ptr = self._getRowFromProfileTable(spectrumPid, simulatedSpectrumId)
        self._setSimulatedSpectrumToValues(simulatedSpectrum, valuesRow=ptr)

    def _setSimulatedSpectrumToActiveRecordValues(self, spectrumPid, simulatedSpectrumId):
        """Method for setting a simulated standard spectrum line to the active record values."""
        simulatedSpectrum = self.simulatedSpectra[simulatedSpectrumId]
        actrr = self._getRowFromActiveRecord(spectrumPid, simulatedSpectrumId)
        self._setSimulatedSpectrumToValues(simulatedSpectrum, valuesRow=actrr)

    def _setSimulatedSpectrumToValues(self, simulatedSpectrum, valuesRow):
        """Method for setting a simulated standard spectrum to given values.
        Used by _setSimulatedSpectrumToProfileValues and _setSimulatedSpectrumToActiveRecordValues"""
        simulatedSpectrum.setGlobalWidth(valuesRow['line_width'] / simulatedSpectrum.frequency)
        simulatedSpectrum.setReferenceOffset(valuesRow['reference_offset'])
        for index, multiplet in simulatedSpectrum.multiplets.iterrows():
            simulatedSpectrum.moveMultiplet(index, valuesRow[f'multiplet_{index}_center'], update=False, setLineshape=False)
        simulatedSpectrum.spectrum.scale = 10 ** valuesRow['intensity']
        if simulatedSpectrum.ssm is not None:
            simulatedSpectrum.updateLineshapeFromSpinSystem()
        else:
            simulatedSpectrum.setSpectrumLineshape()

    def _findMetaboliteFromChemicalShift(self):
        peaksData = self.caller.peaksDataDict
        center = self.peakFinderWidget._widgets[1].value()
        range = self.peakFinderWidget._widgets[3].value()
        metaboliteNames = list(set([key for key in peaksData.keys() if np.any(np.where((np.array(peaksData[key]) < center + range) & (np.array(peaksData[key]) > center - range)))]))
        metaboliteNames.sort()
        self.metabolitesTableWidget.updateDf(self.metabolitesTable.data.loc[metaboliteNames])

    def _resetMetaboliteTable(self):
        self.metabolitesTableWidget.updateDf(self.metabolitesTable.data)

    def _selectMetabolite(self, modelIndex: QtCore.QModelIndex):
        """
        Callback for the metabolites table widget.
        Populates the simulation table widget with the simulation options based on the substance chosen.
        Shows the simulation speech balloon at the point of click.
        """
        if len(self.spectrumGroupWidget.getSpectra()) == 0:
            return
        selectedRow = self.metabolitesTableWidget.selectedRows()
        pos = QtGui.QCursor().pos()
        _size = self.simulationSpeechBalloon._central_widget_size() / 2
        self.simulationSpeechBalloon.showAt(pos)

        metaboliteName = selectedRow['name'].iloc[0]
        self.metaboliteName = metaboliteName
        self.metaboliteData = selectedRow
        # metabolite_id = selectedRow.metabolite_id.iloc[0]
        if not metaboliteName.startswith('Unknown'):
            fileData = self.caller.getFileData(metaboliteName)
            data = self.caller.getSpectraData(fileData)
            self.spectrumData = data
            tableData = data[list(simulationColumns)]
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
                                      'file_name'                  : None,
                                      'simulation_id'              : 'unknown_substance',
                                      'sample_name'                : 'unknown_substance'
                                      })

        self.simulationTableWidget.updateDf(tableData)

    def _showFilterByMetadataFrame(self):
        self.metabolitesTableWidget.showSearchSettings()
        self.peakFinderWidget.hide()

    def _showFilterByPeakDataFrame(self):
        if self.peakFinderWidget.isHidden():
            self.peakFinderWidget.show()
        else:
            self.peakFinderWidget.hide()
        if self.metabolitesTableWidget.searchMenu._searchWidget is not None:
            if self.metabolitesTableWidget.searchMenu._searchWidget.isVisible():
                self.metabolitesTableWidget.showSearchSettings()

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
                                  'file_name'                  : None,
                                  'simulation_id'              : 'unknown_substance',
                                  'sample_name'                : 'unknown_substance'
                                  }, index=[0])
        self.simulationTableWidget.updateDf(tableData)
        data = {value: None for value in self.metabolitesTable.data.columns}
        data['name'] = self.metaboliteName
        self.metaboliteData = pd.DataFrame(data, columns=self.metabolitesTable.data.columns, index=[len(self.metabolitesTable.data)])

    def _simulationTableSelection(self, newRow, previousRow, selectedRow, lastRow):
        """
        Callback for selecting a simulation from either the speech balloon or the simulations in profile table.
        This method generates the simulated spectra and calls the _setUpSimulationTab method to build the GUI.
        """
        # Check if there is a place to record current simulation status and create one if not.
        if self.simulationsInProfileTable is None:
            self._createNewSimulationsInProfileTable()

        self.simulationSpeechBalloon.hide()

        # Catch if a non-standard input occurs.
        if len(selectedRow) != 1:
            return
        simTableRow = selectedRow.iloc[0]

        # Read from the table row.
        simulatedSpectrumId = simTableRow['simulation_id']
        fileName = simTableRow['file_name']
        origin = simTableRow['simulation_origin']
        simulationType = simTableRow['simulation_type']
        sampleName = simTableRow["sample_name"]

        # Check if the tab is already open and return if it is.
        if simulatedSpectrumId in [self._specParamTabsWidget.widget(i).simulatedSpectrumId for i in range(self._specParamTabsWidget.count())] or len(simTableRow) == 0:
            return
        # Stop the sidebar from building and generate sum spectra if they are not already present.
        with rebuildSidebar():
            with progressHandler(title='Loading',
                                 maximum=len(self.spectrumGroupWidget.getSpectra()),
                                 text='Building Sum and Subtraction Spectra',
                                 hideCancelButton=True) as progress:
                for expSpecNum, expSpec in enumerate(self.spectrumGroupWidget.getSpectra()):
                    if expSpec.pid not in self.sumSpectra.keys():
                        self._createSumandSubSpectrum(expSpec)
                    progress.setValue(expSpecNum)

            # Make a new simulation or regenerate an existing one, based on if the name is in the simulationsInProfileTable.
            if simulatedSpectrumId not in self.simulationsInProfileTable.data['simulation_id'].tolist():
                simulatedSpectrum = self._createNewSimulatedSpectrum(simTableRow)
            else:
                simSpec = self.project.application.get(self.simulationsInProfileTable.data.loc[self.simulationsInProfileTable.data['simulation_id'] == simulatedSpectrumId, 'spectrum_pid'].tolist()[0])
                simulatedSpectrum = self._restoreSimulatedSpectrumFromSimTable(simTableRow, simSpec)
                self._resetAllInfiniteLines()
            # Return here if there is an error in loading the simulation.
            if simulatedSpectrum is None:
                return
            # Add the new spectra to the active displays
            for display in self.displaysWidget.getDisplays():
                display.displaySpectrum(spectrum=simulatedSpectrum.spectrum)
            # Store the metaData of the active simulation.
            simulatedSpectrum.simulationMetaData = simTableRow
            # Apply the new changes to the sum and sub spectra.
            self._refreshAllSumAndSubSpectra()
            self._specParamButtonsWidget.show()

    def _createNewSimulatedSpectrum(self, simTableRow):
        """Generate a new simulated spectrum."""
        simulatedSpectrumId = simTableRow['simulation_id']
        fileName = simTableRow['file_name']
        metaboliteName = fileName.removesuffix('.nef')
        sampleName = simTableRow['sample_name']
        simulatedSpectrum = self._setupSimulatedSpectrum(simulatedSpectrumId, metaboliteName, sampleName)
        if simulatedSpectrum is None:
            return None
        spectra = self.spectrumGroupWidget.getSpectra()
        self.unsavedChanges[simulatedSpectrumId] = {}
        for spectrum in spectra:
            # Set the width and scale to the appropriate value and then add to the spectra array records.
            spectrumPid = spectrum.pid
            simulatedSpectrum.setGlobalWidth(self.defaultLineWidths[spectrumPid] / simulatedSpectrum.frequency)
            scaleValue = self._getSpectrumToSimulationScaleEstimate(spectrum, simulatedSpectrum)
            simulatedSpectrum.spectrum.scale = 10 ** (scaleValue)
            # Add the signals to the current record
            self._addToCurrentSignalsRecord(spectrum.pid, simulatedSpectrumId, simulatedSpectrum.signals)
            self._addToBackupSignalsRecord(spectrum.pid, simulatedSpectrumId, simulatedSpectrum.signals)
            # Add the appropriate values to the active record data frame
            self._addToActiveRecordDataFrame(spectrumPid, simulatedSpectrumId, scaleValue, float(simulatedSpectrum.referenceOffset), self.defaultLineWidths[spectrumPid])
            # Set up the unsaved changes variable
            self.unsavedChanges[simulatedSpectrumId][spectrumPid] = []
        # Set the simulated spectrum to the values of the first spectrum in the focused spectra.
        spectrumPid = self.spectrumWidget.getSpectra()[0].pid
        self._setSimulatedSpectrumToActiveRecordValues(spectrumPid, simulatedSpectrumId)
        # if origin != 'unknown_substance':  # Decision to either generate multiplet widgets or unknown signal widgets.
        #     for index, multipletId in enumerate(simulatedSpectrum.multiplets.index):
        #         self._createMultipletWidgets(tabFrame, index + 1, multipletId, 'database')
        # else:
        #     pass
        tabFrame = self._setUpSimulationTab(simulatedSpectrumId, simulatedSpectrum, 'database')
        return simulatedSpectrum

    def _addToActiveRecordDataFrame(self, spectrumPid, simulatedSpectrumId, scaleValue, referenceOffset, lineWidth, comment=None):
        simulatedSpectrum = self.simulatedSpectra[simulatedSpectrumId]
        data = {'simulated_spectrum': simulatedSpectrumId,
                'origin'            : simulatedSpectrum.origin,
                'spectrum'          : spectrumPid,
                'spectrum_groups'   : [sg.pid for sg in self.project.application.get(spectrumPid).spectrumGroups],
                'substance'         : self.substanceLinks[simulatedSpectrumId].pid,
                'intensity'         : scaleValue,
                'reference_offset'  : referenceOffset,
                'line_width'        : lineWidth,
                'comment'           : None}
        # Control the variable number of multiplet columns in the temp df.
        for i, multiplet in simulatedSpectrum.multiplets.iterrows():
            if f'multiplet_{i}_center' not in self.activeRecordDataFrame.columns:
                self.activeRecordDataFrame[f'multiplet_{i}_center'] = None
            if f'multiplet_{i}_width' not in self.activeRecordDataFrame.columns:
                self.activeRecordDataFrame[f'multiplet_{i}_width'] = None
            # Add the default values or values from the profile table
            if self.profileTable is None:
                data[f'multiplet_{i}_center'] = multiplet['center']
            elif len(self.profileTable.data.loc[(self.profileTable.data['simulated_spectrum'] == simulatedSpectrumId) & (self.profileTable.data['spectrum'] == spectrumPid)]) > 0:
                data[f'multiplet_{i}_center'] = self.profileTable.data.loc[(self.profileTable.data['simulated_spectrum'] == simulatedSpectrumId) & (self.profileTable.data['spectrum'] == spectrumPid)][f'multiplet_{i}_center'].iloc[0]
            else:
                data[f'multiplet_{i}_center'] = multiplet['center']
        self.activeRecordDataFrame = self.activeRecordDataFrame.reset_index(drop=True)
        self.activeRecordDataFrame.loc[len(self.activeRecordDataFrame)] = data

    def _addToCurrentSignalsRecord(self, spectrumPid, simulatedSpectrumId, signals):
        if spectrumPid not in self.sumSpectraSignals.keys():
            self.sumSpectraSignals[spectrumPid] = {}
        self.sumSpectraSignals[spectrumPid][simulatedSpectrumId] = signals

    def _addToBackupSignalsRecord(self, spectrumPid, simulatedSpectrumId, signals):
        if spectrumPid not in self.backupSumSpectraSignals.keys():
            self.backupSumSpectraSignals[spectrumPid] = {}
        self.backupSumSpectraSignals[spectrumPid][simulatedSpectrumId] = signals

    def _setBackupSignalsToCurrent(self, spectrumPid, simulatedSpectrumId):
        """Method for ongoing record handling. Takes two lists of IDs.
        Typically called when a COMMIT to the profile table occurs."""
        signals = self.sumSpectraSignals[spectrumPid][simulatedSpectrumId]
        self._addToBackupSignalsRecord(spectrumPid, simulatedSpectrumId, signals)

    def _setCurrentSignalsToBackup(self, spectrumPid, simulatedSpectrumId):
        """Method for ongoing record handling. Takes two lists of IDs.
        Typically called when a REVERT to the profile table occurs."""
        signals = self.backupSumSpectraSignals[spectrumPid][simulatedSpectrumId]
        self._addToCurrentSignalsRecord(spectrumPid, simulatedSpectrumId, signals)

    def _removeFromSignalsRecords(self, spectrumPid, simulatedSpectrumId):
        if simulatedSpectrumId in self.sumSpectraSignals[spectrumPid]:
            self.sumSpectraSignals[spectrumPid].pop(simulatedSpectrumId)
        if simulatedSpectrumId in self.backupSumSpectraSignals[spectrumPid]:
            self.backupSumSpectraSignals[spectrumPid].pop(simulatedSpectrumId)

    def _removeFromAllSpectraSignalsRecord(self, simulatedSpectrumId):
        for spectrumPid in self.sumSpectraSignals:
            self._removeFromSignalsRecords(spectrumPid, simulatedSpectrumId)

    def _addToUncommittedChanges(self, spectrumPid, simulatedSpectrumId, column):
        """
        Convenience method for adding values to the nested unsaved changes record.
        Handles the possibilities of missing dictionaries and lists.
        """
        if simulatedSpectrumId not in self.unsavedChanges.keys():
            self.unsavedChanges[simulatedSpectrumId] = {spectrumPid: [column]}
        elif spectrumPid not in self.unsavedChanges[simulatedSpectrumId].keys():
            self.unsavedChanges[simulatedSpectrumId][spectrumPid] = [column]
        else:
            self.unsavedChanges[simulatedSpectrumId][spectrumPid].append(column)

    def _clearUncommittedChanges(self, spectrumPid, simulatedSpectrumId):
        """
        Convenience method for clearing the nested unsaved changes record.
        Handles the possibilities of missing dictionaries and lists.
        """
        if simulatedSpectrumId not in self.unsavedChanges.keys():
            self.unsavedChanges[simulatedSpectrumId] = {spectrumPid: []}
        else:
            self.unsavedChanges[simulatedSpectrumId][spectrumPid] = []


    def _restoreSimulatedSpectrumFromSimTable(self, simTableRow, simSpec=None, restore=True):
        """Recreate the simulated spectrum from its record in the simulationsInProfileTable."""
        # Create a simulation.
        simulatedSpectrumId = simTableRow['simulation_id']
        substanceName = simTableRow['file_name'].removesuffix('.nef')
        sampleName = simTableRow['sample_name']
        simulatedSpectrum = self._setupSimulatedSpectrum(simulatedSpectrumId, substanceName, sampleName, simSpec)
        if simulatedSpectrum is None:
            return None
        # Set up the tab.
        tabFrame = self._setUpSimulationTab(simulatedSpectrumId, simulatedSpectrum, 'database', restore=restore)
        # Create an active record value for all sample spectra in the profile.
        for spectrum in self.spectrumGroupWidget.getSpectra():
            spectrumPid = spectrum.pid
            # Add values to the activeRecordDataFrame using profile table values or defaults if the sample spectrum has no profile record, aka added in the middle of the profiling.
            if self._profileCellExists(spectrumPid, simulatedSpectrumId):
                scaleValue = self._getValueFromProfileTable('intensity', spectrumPid, simulatedSpectrumId)
                referenceOffset = self._getValueFromProfileTable('reference_offset', spectrumPid, simulatedSpectrumId)
                lineWidth = self._getValueFromProfileTable('line_width', spectrumPid, simulatedSpectrumId)
                self._clearUncommittedChanges(spectrumPid, simulatedSpectrumId)
            else:
                scaleValue = self._getSpectrumToSimulationScaleEstimate(spectrum, simulatedSpectrum)
                referenceOffset = float(simulatedSpectrum.referenceOffset)
                lineWidth = self.defaultLineWidths[spectrumPid]
                self._addToUncommittedChanges(spectrumPid, simulatedSpectrumId, 'simulated_spectrum')
            self._addToActiveRecordDataFrame(spectrumPid=spectrumPid,
                                             simulatedSpectrumId=simulatedSpectrumId,
                                             scaleValue=scaleValue,
                                             referenceOffset=referenceOffset,
                                             lineWidth=lineWidth)
        # Set the simulated standards spectrum to match the active record of the first
        spectra = self.spectrumWidget.getSpectra()
        if len(spectra) > 0:
            spectrumPid = spectra[0].pid
            self._setSimulatedSpectrumToActiveRecordValues(spectrumPid, simulatedSpectrumId)
            self._setTabGuiToActiveRecord(spectrumPid, simulatedSpectrumId)
        self._refreshAllSumAndSubSpectra()
        self._updateTabButtonsStatus(simulatedSpectrumId, tabFrame)
        return simulatedSpectrum

    def _getSpectrumLineWidth(self, expSpec, region=(0.05, -0.05)):
        maxIndex = (np.abs(expSpec.positions - region[0])).argmin()
        minIndex = (np.abs(expSpec.positions - region[1])).argmin()
        refSlice = expSpec.intensities[maxIndex:minIndex]
        refIndex = refSlice.argmax()
        widthPoints = signal.peak_widths(refSlice, [refIndex], 0.5)[0][0]
        widthHz = round(widthPoints * expSpec.ppmPerPoints[0] * expSpec.spectrometerFrequencies[0], 2)
        return widthHz

    def _setupSimulatedSpectrum(self, simulatedSpectrumId, metaboliteName, sampleName=None, simSpec=None, expSpec=None):
        """Method to create the simulation and all the necessary Analysis objects, including substances and samples."""
        if expSpec is None and len(self.spectrumGroupWidget.getSpectra()) > 0:
            expSpec = self.spectrumGroupWidget.getSpectra()[0]
        elif len(self.spectrumGroupWidget.getSpectra()) < 1:
            getLogger().warning(f'Simulated spectrum could not be created: No spectra in selected groups.')
            return
        if simulatedSpectrumId.startswith('unknown'):
            origin = 'unknown_substance'
        else:
            origin = 'database'
        frequency = round(self.spectrumGroupWidget.getSpectra()[0].spectrometerFrequencies[0] / 10) * 10
        if origin != 'unknown_substance':  # Generate a new simulation from the database if it is not an unknown substance.
            # Series of try-except blocks to properly handle errors in reading from the database.
            # Read the file.
            fileData = self.caller.getFileData(metaboliteName)
            if fileData is None:
                return None
            # Check for the target simulation.
            try:
                multiplets, signals, ssm = self.caller.getSimulationData(fileData, simulatedSpectrumId)
            except Exception as es:
                getLogger().warning(f'Could not load spectrum parameter data for simulation: {es}')
                return None
            # Make the substance object.
            try:
                self.substance = self.caller.nefReader.load_ccpn_substance(self.project, self.caller.getMetaboliteData(fileData))
            except Exception as es:
                getLogger().warning(f'Could not load substance data for simulation: {es}')
                return None
            # Make the sample object.
            try:
                if sampleName is None:
                    sampleName = fileData[simulatedSpectrumId].get('ccpn_sample').removeprefix('ccpn_sample_')
                self.sample = self.caller.nefReader.load_ccpn_sample(self.project, fileData[f'ccpn_sample_{sampleName}'])
            except Exception as es:
                getLogger().warning(f'Could not load sample data for simulation: {es}')
                return None
            simulationType = fileData[simulatedSpectrumId]['ccpn_spectrum_type']
            if simulationType != 'spin_system' and origin != 'unknown_substance':
                frequency = round(float(fileData[simulatedSpectrumId]['nef_spectrum_dimension'].data[0]['spectrometer_frequency']) / 10) * 10
            points = len(expSpec.positions)
            limits = (max(expSpec.positions), min(expSpec.positions))
            simulatedSpectrum = createSimulatedSpectrum(self.project,
                                                        name=f'{self.substance.name}_sim',
                                                        multiplets=multiplets,
                                                        signals=signals,
                                                        ssm=ssm,
                                                        widthScale=self.defaultLineWidths[expSpec.pid],
                                                        referenceOffset=self.defaultReferenceOffsetWidget.getValue(),
                                                        frequency=frequency,
                                                        temperature=None,
                                                        points=points,
                                                        limits=limits,
                                                        noiseLevel=expSpec.noiseLevel,
                                                        spectrum=simSpec,
                                                        origin=origin)
            self.substanceLinks[simulatedSpectrumId] = self.substance
            self.substance.referenceSpectra = (simulatedSpectrum.spectrum,)
            self.sample.spectra = (simulatedSpectrum.spectrum,)
            # Todo: improve assignment of sample-spectra-substance, but not by ceating a sample component as below. This makes a new substance object.
            # sampleComponent = self.sample.newSampleComponent(name=name,
            #                                                  labelling='metabolite',
            #                                                  role='Compound',
            #                                                  concentrationUnit=None,
            #                                                  concentration=None)
        else:  # Generate a new simulation from scratch for an unknown substance.
            simulatedSpectrum = spectrumFromScratch(self.project,
                                                    name='unknown_substance',
                                                    frequency=frequency,
                                                    points=self.expSpecPoints,
                                                    limits=self.expSpecLimits)
            self.substance = buildCcpnSubstance(self.project,
                                                name='unknown_substance')
            self.substance.referenceSpectra = (simulatedSpectrum.spectrum,)
            self.sample, sampleComponent = buildCcpnSample(self.project,
                                                           name='unknown_substance')
            self.sample.spectra = (simulatedSpectrum.spectrum,)
        self.simulatedSpectra[simulatedSpectrumId] = simulatedSpectrum
        return simulatedSpectrum

    def _addSignalFromScratch(self):
        """
        Creates a row of spin-box widgets and a vertical infinite line for manipulating a single unknown signal.
        Also builds the unit labels if it's the first call.
        """
        pass
        # self.simulatedSpectrum.multiplets.loc[len(self.simulatedSpectrum.multiplets) + 1] = {'center': 0, 'scale': 1, 'ssm_indices': []}
        # self.simulatedSpectrum.signals.loc[len(self.simulatedSpectrum.signals) + 1] = {'chemical_shift': 0, 'height': 1, 'width': 1, 'multiplet_id': len(self.simulatedSpectrum.multiplets)}
        # self.grid = _addRow(self.grid)
        # self.signalCount += 1
        # self._createMultipletWidgets(self.signalCount, self.signalCount, 'UnknownSignal')
        # self.simulatedSpectrum.setSpectrumLineshape()
        # self._refreshAllSumAndSubSpectra()

    def _addSignalFromPeaks(self):
        """Sets the simulated spectrum peak-list to match the peaks picked in the current real spectrum."""
        # peakMax = max([peak.height for peak in self.expSpec.peaks])
        # if len(self.expSpec.multiplets) > 0:
        #     for i, multiplet in enumerate(self.expSpec.multiplets):
        #         self.signalCount += 1
        #         peakMean = np.mean([peak.position[0] for peak in multiplet.peaks])
        #         self.simulatedSpectrum.multiplets.loc[len(self.simulatedSpectrum.multiplets) + 1] = {'center': peakMean, 'scale': 1, 'ssm_indices': []}
        #         self._createMultipletWidgets(i + 1, i, 'UnknownSignal', peak.height / peakMax)
        #         for peak in multiplet.peaks:
        #             self.simulatedSpectrum.signals.loc[len(self.simulatedSpectrum.signals) + 1] = {'chemical_shift': peak.position[0], 'height': peak.height / peakMax, 'width': 1, 'multiplet_id': len(self.simulatedSpectrum.multiplets)}
        # else:
        #     for i, peak in enumerate(self.expSpec.peaks):
        #         self.signalCount += 1
        #         self.grid = _addRow(self.grid)
        #         self.simulatedSpectrum.multiplets.loc[len(self.simulatedSpectrum.multiplets) + 1] = {'center': peak.position[0], 'scale': 1, 'ssm_indices': []}
        #         self._createMultipletWidgets(i + 1, i, 'UnknownSignal', peak.height / peakMax)
        #         self.simulatedSpectrum.signals.loc[len(self.simulatedSpectrum.signals) + 1] = {'chemical_shift': peak.position[0], 'height': peak.height / peakMax, 'width': 1, 'multiplet_id': len(self.simulatedSpectrum.multiplets)}
        # if len(self.expSpec.peaks) < 1:
        #     raise Exception(f"Please pick at least one peak in spectrum {self.expSpec.pid}")
        # self.simulatedSpectrum.setSpectrumLineshape()
        # self._refreshAllSumAndSubSpectra()
        pass

    def _commitEverything(self):
        spectrumPids = [spectrum.pid for spectrum in self.spectrumGroupWidget.getSpectra()]
        simulatedSpectraIds = self.simulatedSpectra.keys()
        self._commit(spectrumPids, simulatedSpectraIds)

    def _commit(self, spectrumPids, simulatedSpectrumIds):
        for index, simulatedSpectrumId in enumerate(simulatedSpectrumIds):
            for spectrumPid in spectrumPids:
                self._addMissingToActiveRecordDataFrame(spectrumPid, simulatedSpectrumId)
                self._setBackupSignalsToCurrent(spectrumPid, simulatedSpectrumId)
                self._commitActiveToProfile(spectrumPid, simulatedSpectrumId)
                # Add a line to the Simulations in Profile table to allow easy simulation recovery, if not already present.
                simulatedSpectrum = self.simulatedSpectra[simulatedSpectrumId]
                simTableRow = simulatedSpectrum.simulationMetaData
                if simTableRow['simulation_id'] not in list(self.simulationsInProfileTable.data['simulation_id']):
                    simTableRow['spectrum_pid'] = simulatedSpectrum.spectrum.pid
                    self.simulationsInProfileTable.data.loc[len(self.simulationsInProfileTable.data)] = simTableRow
                    self.simulationsInProfileWidget.updateDf(self.simulationsInProfileTable.data)
                # Update the unsaved changes record.
                self.unsavedChanges[simulatedSpectrumId][spectrumPid] = []
            # Check and activate/deactivate the commit/revert buttons appropriately.
            tabFrame = self.tabFrameLinks[simulatedSpectrumId]
            self._updateTabButtonsStatus(simulatedSpectrumId, tabFrame)
        self._updateGlobalButtonsStatus()
        # Update the tab widget data.
        self.profileTableWidget.updateDf(self.profileTable.data)
        # Derive the simplified profile table from the advanced profile table.
        self._refreshSimplifiedProfileTable()
        # Recolour the profile tables. Has to be done at the end because updating the tables clears the colours.
        self._colourProfileTables()
        # Save the dictionary of the signal links to internal parameters to allow project restoration.
        self._saveLinksToInternal()

    def _addMissingToActiveRecordDataFrame(self, spectrumPid, simulatedSpectrumId):
        """Checks the active record data frame and adds any missing rows."""
        if self.activeRecordDataFrame.loc[(self.activeRecordDataFrame['simulated_spectrum'] == simulatedSpectrumId) & (self.activeRecordDataFrame['spectrum'] == spectrumPid)].empty:
            simulatedSpectrum = self.simulatedSpectra[simulatedSpectrumId]
            self._addToActiveRecordDataFrame(spectrumPid,
                                             simulatedSpectrumId,
                                             scaleValue=math.log10(simulatedSpectrum.spectrum.scale),
                                             referenceOffset=float(simulatedSpectrum.referenceOffset),
                                             lineWidth=simulatedSpectrum.widthScale)

    def _commitActiveToProfile(self, spectrumPid, simulatedSpectrumId):
        """Method for saving a row from the active profile table into the static profile table."""
        # Initial creation of the profile table is here. This could be made earlier but is not inappropriate here.
        if self.profileTable is None:
            self._createNewProfileTable()
        # Add any new columns to the profile table.
        simulatedSpectrum = self.simulatedSpectra[simulatedSpectrumId]
        for i, multiplet in simulatedSpectrum.multiplets.iterrows():
            if f'multiplet_{i}_center' not in self.profileTable.data.columns:
                self.profileTable.data[f'multiplet_{i}_center'] = None
                self.profileTable.data[f'multiplet_{i}_center'] = self.profileTable.data[f'multiplet_{i}_center'].astype(np.float32)
            if f'multiplet_{i}_width' not in self.profileTable.data.columns:
                self.profileTable.data[f'multiplet_{i}_width'] = None
                self.profileTable.data[f'multiplet_{i}_width'] = self.profileTable.data[f'multiplet_{i}_width'].astype(np.float32)
        # Check if the simulation already has a row in the profile table. Get the index for where to save the data.
        if len(self.profileTable.data.loc[(self.profileTable.data['spectrum'] == spectrumPid) & (self.profileTable.data['simulated_spectrum'] == simulatedSpectrumId)]) > 0:
            index = self.profileTable.data.loc[(self.profileTable.data['spectrum'] == spectrumPid) & (self.profileTable.data['simulated_spectrum'] == simulatedSpectrumId)].index.tolist()[0]
        else:
            index = len(self.profileTable.data)
        data = self.activeRecordDataFrame.loc[(self.activeRecordDataFrame['spectrum'] == spectrumPid) & (self.activeRecordDataFrame['simulated_spectrum'] == simulatedSpectrumId)].iloc[0]
        self.profileTable.data.loc[index] = data
        self.unsavedChanges[simulatedSpectrumId][spectrumPid] = []

    def _removeRecordFromProfile(self, spectrumPid, simulatedSpectrumId, removeSpectrum=False):
        """Action to remove a record (aka a single cell from the simplified profile table) from the profile."""
        indices = self.profileTable.data.loc[(self.profileTable.data['simulated_spectrum'] == simulatedSpectrumId) & (self.profileTable.data['spectrum'] == spectrumPid)].index
        # Catch in case the simplified profile table has a null value -> this is not in the advanced profile table so can't be removed.
        if len(indices) < 1:
            return
        index = indices[0]
        self.profileTable.data = self.profileTable.data.drop(index)
        # Refresh the index.
        self.profileTable.data.index = range(len(self.profileTable.data))
        # Update the widget data.
        self.profileTableWidget.updateDf(self.profileTable.data)
        # Derive the simplified profile table from the advanced profile table.
        self._refreshSimplifiedProfileTable()
        # Set saved statuses if active. Otherwise, remove from the sum spectra.
        # Refresh the profile tables colourings.
        self._colourProfileTables()
        if simulatedSpectrumId in self.tabFrameLinks:
            tabFrame = self.tabFrameLinks[simulatedSpectrumId]
            self.unsavedChanges[simulatedSpectrumId][spectrumPid] = ['intensity', 'reference_offset', 'line_width'] + [f'multiplet_{i}_center' for i in self.simulatedSpectra[simulatedSpectrumId].multiplets.index]
            # Update the tab buttons.
            self._updateTabButtonsStatus(simulatedSpectrumId, tabFrame)
        else:
            self.sumSpectraSignals[spectrumPid].pop(simulationId)
            self._refreshSumAndSubSpectrum(self.project.application.get(spectrumPid))
        # Remove the line from the simulations in profile table if it is no longer in the profile.
        if simulationId not in self.profileTable.data['simulated_spectrum'].to_list():
            index = self.simulationsInProfileTable.data.loc[self.simulationsInProfileTable.data['simulation_id'] == simulationId].index[0]
            self.simulationsInProfileTable.data = self.simulationsInProfileTable.data.drop(index=index)
            self.simulationsInProfileWidget.updateDf(self.simulationsInProfileTable.data)
        # Remove the spectrum form the group if there are no more records for the spectrum in the profile table.
        # if len(self.profileTable.data.loc[self.profileTable.data['spectrum'] == spectrumPid]) < 1 and not self.profileTable.data.empty:
        if removeSpectrum:
            dialog = showYesNo(title='Remove spectrum from spectrum group?',
                               message=f'Do you want to remove {spectrumPid} from the selected spectrum groups?')
            if dialog:
                # Remove the spectrum form the spectrum groups.
                for spectrumGroup in self.spectrumGroupWidget.getSpectrumGroups():
                    if self.project.application.get(spectrumPid) in spectrumGroup.spectra:
                        spectrumGroup.spectra = [spectrum for spectrum in spectrumGroup.spectra if spectrum != self.project.application.get(spectrumPid)]
                for display in self.displaysWidget.getDisplays():
                    display.removeSpectrum(spectrum=spectrumPid)
                # Clean up sum spectra and the related records.
                sumSpectrum = self.sumSpectra.pop(spectrumPid)
                sumSpectrum.spectrum.delete()
                subSpectrum = self.subSpectra.pop(spectrumPid)
                subSpectrum.spectrum.delete()
                self.sumSpectraSignals.pop(spectrumPid)
                # Remove the values from the temporary data frame.
                self.activeRecordDataFrame = self.activeRecordDataFrame.drop(self.activeRecordDataFrame.loc[self.activeRecordDataFrame['spectrum'] == spectrumPid].index)

    def _updateTabButtonsStatus(self, simulatedSpectrumId, tabFrame):
        """
        Method for controlling which buttons in the tab frame should be active at a time.
        If there are any unsaved changes, all buttons are active.
        Unless there is no record in the profile table, wherein the record cannot be reverted.
        """
        # Enable/disable commit all button if any/no unsaved changes.
        tabFrame.commitAllButton.setEnabled(any([len(value) > 0 for value in self.unsavedChanges[simulatedSpectrumId].values()]))
        # Enable/disable the revert all button if there are unsaved changes with values in the profile table.
        tabFrame.revertAllButton.setEnabled(any([len(self.unsavedChanges[simulatedSpectrumId][key]) > 0 and len(self.profileTable.data.loc[(self.profileTable.data['simulated_spectrum'] == simulatedSpectrumId) & (self.profileTable.data['spectrum'] == key)]) > 0 for key in self.unsavedChanges[simulatedSpectrumId].keys()]))
        # Enable/disable commit focused button if the unsaved changes are in the focused spectra.
        tabFrame.commitFocusedButton.setEnabled(any([len(self.unsavedChanges[simulatedSpectrumId][key]) > 0 for key in self.unsavedChanges[simulatedSpectrumId].keys() if key in [spectrum.pid for spectrum in self.spectrumWidget.getSpectra()]]))
        # Enable/disable revert focused button if the unsaved changes are in the focused spectra.
        tabFrame.revertFocusedButton.setEnabled(any([len(self.unsavedChanges[simulatedSpectrumId][key]) > 0 and len(self.profileTable.data.loc[(self.profileTable.data['simulated_spectrum'] == simulatedSpectrumId) & (self.profileTable.data['spectrum'] == key)]) > 0 for key in self.unsavedChanges[simulatedSpectrumId].keys() if
             key in [spectrum.pid for spectrum in self.spectrumWidget.getSpectra()]]))
        self._updateGlobalButtonsStatus()

    def _updateGlobalButtonsStatus(self):
        """
        Method for controlling which buttons of the global commit/revert buttons should be active at a time.
        If there are any unsaved changes, all buttons are active.
        Unless there is no record in the profile table, wherein the record cannot be reverted and so the revert button is disabled.
        """
        # Enable/disable the commit everything button if any/no unsaved changes.
        self._commitEverythingButton.setEnabled(any([any([len(value) > 0 for value in self.unsavedChanges[simulatedSpectrumId].values()]) for simulatedSpectrumId in self.simulatedSpectra.keys()]))
        # Enable/disable the revert everything button if there are any unsaved changes on simulation records that are in the profile table.
        self._revertEverythingButton.setEnabled(any([any([len(self.unsavedChanges[simulatedSpectrumId][key]) < 0 and len(self.profileTable.data.loc[(self.profileTable.data['simulated_spectrum'] == simulatedSpectrumId) & (self.profileTable.data['spectrum'] == key)]) > 0 for key in self.unsavedChanges[simulatedSpectrumId].keys()]) for simulatedSpectrumId in self.simulatedSpectra.keys()]))

    def _revert(self, spectrumPids, simulatedSpectrumIds):
        """Reverts any changes made to all given spectra for the given simulations."""
        simulatedSpectrumReverted = False
        for spectrumPid in spectrumPids:
            for simulatedSpectrumId in simulatedSpectrumIds:
                if self._profileCellExists(spectrumPid, simulatedSpectrumId):
                    self._setCurrentSignalsToBackup(spectrumPid, simulatedSpectrumId)
                    substanceName = self.substanceLinks[simulatedSpectrumId].name
                    self._resetProfileTableRowColour(spectrumPid, simulatedSpectrumId, substanceName)
                    self._revertActiveRecordToProfileState(spectrumPid, simulatedSpectrumId)
                    self.unsavedChanges[simulatedSpectrumId][spectrumPid] = []
                    if not simulatedSpectrumReverted:
                        self._setSimulatedSpectrumToProfileValues(spectrumPid, simulatedSpectrumId)
                        simulatedSpectrumReverted = True
        self._setTabGuisToFirstFocusedSpectrum()
        self._refreshAllSumAndSubSpectra()
        tabFrame = self.tabFrameLinks[simulatedSpectrumId]
        self._updateTabButtonsStatus(simulatedSpectrumId, tabFrame)

    def _revertEverything(self):
        spectrumPids = [spectrum.pid for spectrum in self.spectrumGroupWidget.getSpectra]
        simulatedSpectrumIds = list(self.simulatedSpectra.keys())
        self._revert(spectrumPids, simulatedSpectrumIds)

    def _exportProfile(self):
        """Opens the export dialog for the simplified profile table."""
        simplifiedDataFrame = self.simplifiedProfileTableWidget._df
        profileDataFrame = self.profileTableWidget._df
        if profileDataFrame.empty:
            return
        self.saveDialog = TablesFileDialog(parent=None,
                                           acceptMode='save',
                                           selectFile='profileTable.xlsx',
                                           fileFilter=".xlsx")
        self.saveDialog._show()
        path = self.saveDialog.selectedFile()
        path = aPath(path)
        path = path.assureSuffix('xlsx')
        with pd.ExcelWriter(path) as writer:
            simplifiedDataFrame.to_excel(writer, sheet_name='Simplified')
            profileDataFrame.to_excel(writer, sheet_name='Advanced')

    def _plotFitInspection(self):
        """
        Callback method of the fitSelectionWidget.
        Finds the appropriate info and passes it to the fitPlotterWidget to plot.
        Keys refer, in order, to spectrumPid, simulatedSpectrumId and multipletIndex.
        """
        # If there is already an axis present, remove the old lines.
        first = True
        if len(self._fitPlotterWidget._figure.axes) > 0:
            first = False
            for line in self._fitPlotterWidget._figure.axes[0].lines:
                line.remove()
        text = self._fitSelectionWidget.selectedItems()[0].text()
        keys = text.split('.')
        x = self.fitArrays[keys[0]][keys[1]][keys[2]]['pos']
        specArr = self.fitArrays[keys[0]][keys[1]][keys[2]]['1D1H']
        sumArr = self.fitArrays[keys[0]][keys[1]][keys[2]]['sum']
        simArr = self.fitArrays[keys[0]][keys[1]][keys[2]]['sim']
        jresArr = self.fitArrays[keys[0]][keys[1]][keys[2]]['JRES']
        maxY = max([max(y) for y in [specArr, sumArr, simArr, jresArr]])
        self._fitPlotterWidget.plotLine(x, specArr, colour='b')
        self._fitPlotterWidget.plotLine(x, sumArr, colour='g')
        self._fitPlotterWidget.plotLine(x, simArr, colour='r')
        self._fitPlotterWidget.plotLine(x, jresArr, colour='c')
        self._fitPlotterWidget._figure.axes[0].set_title(text)
        self._fitPlotterWidget._figure.axes[0].set_xlim(min(x), max(x))
        self._fitPlotterWidget._figure.axes[0].set_ylim(-maxY * 0.02, maxY)
        if first:
            self._fitPlotterWidget._figure.axes[0].set_xlabel('Chemical Shift (ppm)')
            # self._fitPlotterWidget._figure.axes[0].set_ylabel('Intensity')
            custom_lines = [Line2D([0], [0], color='blue', lw=4),
                            Line2D([0], [0], color='red', lw=4),
                            Line2D([0], [0], color='green', lw=4),
                            Line2D([0], [0], color='cyan', lw=4)]
            self._fitPlotterWidget._figure.axes[0].legend(custom_lines, ['Sample Spectrum', 'Simulated Reference', 'Simulated Sum Spectrum', 'Supporting JRES Spectrum Slice'], fontsize=8)


    ######################
    # Notifier Callbacks #
    ######################

    def _specNameChange(self, data):
        """This callback adapts any objects that are stored in relation to the pid of the spectrum they are associated with."""
        oldPid = data['oldPid']
        specPid = data[Notifier.OBJECT].pid
        specName = data[Notifier.OBJECT].name
        # Fix keys in the sum and sub spectra dictionaries.
        if oldPid in self.sumSpectra.keys():
            self.sumSpectra[specPid] = self.sumSpectra.pop(oldPid)
            self.subSpectra[specPid] = self.subSpectra.pop(oldPid)
            self.sumSpectraSignals[specPid] = self.sumSpectraSignals.pop(oldPid)
            self.backupSumSpectraSignals[specPid] = self.sumSpectraSignals.pop(oldPid)
            self.sumSpectra[specPid].spectrum.rename(f'{specName}_profile_sum')
            self.subSpectra[specPid].spectrum.rename(f'{specName}_profile_subtraction')
        # Fix keys in the default widths dictionary.
        if oldPid in self.defaultLineWidths.keys():
            self.defaultLineWidths[specPid] = self.defaultLineWidths.pop(oldPid)
        # Fix cells in the temporary profile table if it is built yet.
        if self.activeRecordDataFrame is not None:
            if oldPid in self.activeRecordDataFrame['spectrum'].to_list():
                self.activeRecordDataFrame.loc[self.activeRecordDataFrame['spectrum'] == oldPid, 'spectrum'] = specPid
        # Fix cells in the profile table if it is built yet.
        if self.profileTable is not None:
            if oldPid in self.profileTable.data['spectrum'].to_list():
                self.profileTable.data.loc[self.profileTable.data['spectrum'] == oldPid, 'spectrum'] = specPid
                self.profileTableWidget.updateDf(self.profileTable.data)
                self._refreshSimplifiedProfileTable()
        for key in self.unsavedChanges.keys():
            if oldPid in self.unsavedChanges[key].keys():
                self.unsavedChanges[key][specPid] = self.unsavedChanges.pop(oldPid)

    def _specGroupNameChange(self, data):
        """This callback adapts any objects that are stored in relation to the pid of the spectrum they are associated with."""
        oldPid = data['oldPid']
        specGroupPid = data[Notifier.OBJECT].pid
        specGroupName = data[Notifier.OBJECT].name
        # Fix cells in the temporary profile table if it is built yet.
        if self.activeRecordDataFrame is not None:
            for index, row in self.activeRecordDataFrame.iterrows():
                if oldPid in row['spectrum_groups']:
                    self.activeRecordDataFrame.at[index, 'spectrum_groups'] = [sgpid if sgpid != oldPid else specGroupPid for sgpid in row['spectrum_groups']]
        # Fix cells in the profile table if it is built yet.
        if self.profileTable is not None:
            for index, row in self.profileTable.data.iterrows():
                if oldPid in row['spectrum_groups']:
                    self.profileTable.data.at[index, 'spectrum_groups'] = [sgpid if sgpid != oldPid else specGroupPid for sgpid in row['spectrum_groups']]
            self.profileTableWidget.updateDf(self.profileTable.data)
            self._refreshSimplifiedProfileTable()

    def _specGroupCreated(self, data):
        """
        This callback ensures spectrum-group related changes happen if a spectrum group is created.
        Particularly for generating sum and sub spectra if a new group is made.
        """
        if data['object'] in self.spectrumGroupWidget.getSpectrumGroups():
            self._spectrumGroupWidgetChanged()

    def _specGroupChanged(self, data):
        """
        This cllback ensures spectrum-group related changes happen if a spectrum group is modified.
        Particularly for generating sum and sub spectra if a new spectrum is added to a group.
        """
        if data['object'] in self.spectrumGroupWidget.getSpectrumGroups():
            self._spectrumGroupWidgetChanged()

    def _specGroupDeleted(self, data):
        """Placeholder callback for if a spectrum group is deleted."""
        pass

    def _spectrumDeleted(self, data):
        """This callback cleans up any simulated spectra if their spectrum is deleted from the project."""
        spectrum = data[Notifier.OBJECT]
        for simspec in [simspec for simspec in self.simulatedSpectra.values() if simspec.spectrum == spectrum]:
            self._removeSimulatedSpectrum(simspec)

    def _displayCreated(self, data):
        """Empty callback method reserved for an instance where creating a display needs to notify"""
        pass

    def _stripCreated(self, data):
        """Empty callback method reserved for an instance where creating a strip needs to notify"""
        pass

    def _spectrumViewCreated(self, data):
        spectrumView = data[Notifier.OBJECT]
        QtCore.QTimer.singleShot(0, partial(self._updateSpectrumView, spectrumView))

    def _updateSpectrumView(self, spectrumView):
        if spectrumView.spectrum in [self._specParamTabsWidget.widget(i).simulatedSpectrum.spectrum for i in range(self._specParamTabsWidget.count())] and spectrumView.strip.spectrumDisplay in self.displaysWidget.getDisplays():
            tabFrame = [self._specParamTabsWidget.widget(i) for i in range(self._specParamTabsWidget.count()) if self._specParamTabsWidget.widget(i).simulatedSpectrum.spectrum == spectrumView.spectrum][0]
            # Todo: remove the if clause and for loop below when the notifier fires for every spectrum view in a display when a spectrum is added to a display with multiple strips.
            # Currently the notifier will only fire once if a new spectrum is added to a display with more than one strip.
            # The following if clause checks if the spectrumView's strip is the first in the display.
            # This only happens when we add a new spectrum to the spectrum display and not when creating a new strip.
            if spectrumView.strip == spectrumView.strip.spectrumDisplay.strips[0]:
                for strip in spectrumView.strip.spectrumDisplay.strips:
                    self._addInfiniteLinesToStrip(strip, tabFrame)
            else:
                self._addInfiniteLinesToStrip(spectrumView.strip, tabFrame)

    def _displayDeleted(self, data):
        pass

    def _stripDeleted(self, data):
        # empty callback method reserved for an instance where deleting a strip a display needs to notify
        pass

    def _spectrumViewDeleted(self, data):
        spectrumView = data[Notifier.OBJECT]
        tabFrames = [self._specParamTabsWidget.widget(i) for i in range(self._specParamTabsWidget.count()) if self._specParamTabsWidget.widget(i).simulatedSpectrum.spectrum == spectrumView.spectrum]
        if len(tabFrames) < 1:
            return
        else:
            tabFrame = tabFrames[0]
        # Todo: remove the if clause and for loop below when the notifier fires for every spectrum view in a display when a spectrum is removed from a display with multiple strips. Same for CDR.
        # See _spectrumViewCreated comments for details.
        if spectrumView.strip == spectrumView.strip.spectrumDisplay.strips[0]:
            for strip in spectrumView.strip.spectrumDisplay.strips:
                for key in list(tabFrame.infiniteLines.keys()):
                    if tabFrame.infiniteLines[key] in strip.children():
                        line = tabFrame.infiniteLines.pop(key)
                        line.parent()._CcpnGLWidget.removeInfiniteLine(line)
                        line.deleteLater()
        else:
            for key in list(tabFrame.infiniteLines.keys()):
                if tabFrame.infiniteLines[key] in spectrumView.strip.children():
                    line = tabFrame.infiniteLines.pop(key)
                    line.parent()._CcpnGLWidget.removeInfiniteLine(line)
                    line.deleteLater()

    ###############
    # Subroutines #
    ###############

    def _prepareExperimentalSpectra(self):
        """
        Old method - no longer called.
        Modifies the experimental spectra so that they share the same positions matrix to allow for effective automated comparison.
        Aligns all the spectra by picking a central point on the first spectrum and moving all other spectra so that the closest point matches.
        Then adds zeros to the ends of spectra as appropriate to make all positions arrays have similar limits with the same number of points.
        """
        if len(self.spectrumGroupWidget.getSpectra()) < 1:
            return
        centerTargetPpm = self.spectrumGroupWidget.getSpectra()[0].positions[round(len(self.spectrumGroupWidget.getSpectra()[0].positions) / 2)]
        for spectrum in self.spectrumGroupWidget.getSpectra():
            # Align the spectrum by the center point.
            closestPointVal = spectrum.positions[(np.abs(spectrum.positions - centerTargetPpm)).argmin()]
            diff = closestPointVal - centerTargetPpm
            spectrum.positions = spectrum.positions - diff
            # Add zeros to either end.
            targetMin = min([min(spectrum.positions) for spectrum in self.spectrumGroupWidget.getSpectra()])
            minDiff = min(spectrum.positions) - targetMin
            zerosToAddBehind = round(minDiff / spectrum.ppmPerPoints[0])
            targetMax = max([max(spectrum.positions) for spectrum in self.spectrumGroupWidget.getSpectra()])
            maxDiff = targetMax - max(spectrum.positions)
            zerosToAddFront = round(maxDiff / spectrum.ppmPerPoints[0])
            spectrum.intensities = np.pad(spectrum.intensities, (zerosToAddFront, zerosToAddBehind), 'constant', constant_values=(0, 0))
            spectrum.positions = np.pad(spectrum.positions, (zerosToAddFront, zerosToAddBehind), 'linear_ramp', end_values=(targetMax, targetMin))

    def _setUpSimulationTab(self, simulatedSpectrumId, simulatedSpectrum, origin, restore=False):
        """
        Sets up the tab for the simulation that is being created.
        Adds the simulation-wide variable widgets.
        """
        def widthChange():
            if self.callBackSuppression:
                return
            # Sets the width of the peaks of the current simulation and updates the results table.
            width = frame.widthWidget.value()
            integration = simulatedSpectrum.heightScale * width
            simulatedSpectrum.setGlobalWidth(width / simulatedSpectrum.frequency)
            self._updateActiveRecord(simulatedSpectrumId, 'line_width', width, frame)

        def scaleChange():
            if self.callBackSuppression:
                return
            # Sets the scale of the current simulation and updates the results table.
            if simulatedSpectrum is not None:
                scale = 10**frame.scaleWidget.value()
                integration = scale * simulatedSpectrum.widthScale
                simulatedSpectrum.spectrum.scale = scale
                self._updateActiveRecord(simulatedSpectrumId, 'intensity', frame.scaleWidget.value(), frame)

        def autoScale():
            maxScore = 0
            bestScale = 0
            scores = []
            for i in range(701):
                scale = i / 100
                frame.scaleWidget.setValue(scale)
                score = self._scoreAllMultiplets()
                scores.append(score)
                if score > maxScore:
                    maxScore = score
                    bestScale = scale
            self.scores = scores
            frame.scaleWidget.setValue(bestScale)

        # def frequencyChange():
        #     """Sets the frequency of the current simulation.
        #     Is not used unless the simulation is spin-system-based."""
        #     if self.callBackSuppression:
        #         return
        #     if simulatedSpectrum is not None:
        #         frequency = frame.frequencyWidget.value()
        #         simulatedSpectrum.setFrequency(frequency)
        #         self._refreshAllSumAndSubSpectra()

        def referenceOffsetChange():
            """
            Moves all multiplet signals simultaneously.
            Works by changing the values of each multiplet spinbox.
            Uses SimulationSuppressor to prevent multiple recreations of the same simulation, thus speeding
            up the process.
            """
            if self.callBackSuppression:
                return
            shift = frame.referenceOffsetWidget.value()
            difference = shift - simulatedSpectrum.referenceOffset
            multipletWidgetIdList = [widget for widget in frame.spinBoxes if widget.endswith('center')]
            if len(multipletWidgetIdList) > 0:
                with SimulationSuppressor(simulatedSpectrum):
                    self.firstCallStatus = False
                    for widgetNum, widgetId in enumerate(multipletWidgetIdList):
                        frame.spinBoxes[widgetId].setValue(frame.spinBoxes[widgetId].value() + difference)
                    self.firstCallStatus = True
            else:
                simulatedSpectrum.peakList = [(peak[0] + difference, peak[1], peak[2], peak[3]) for peak in simulatedSpectrum.peakList]
            if simulatedSpectrum.ssm is not None:
                simulatedSpectrum.updateLineshapeFromSpinSystem()
            else:
                simulatedSpectrum.setSpectrumLineshape()
            simulatedSpectrum.referenceOffset = shift
            self._updateActiveRecord(simulatedSpectrumId, 'reference_offset', frame.referenceOffsetWidget.value(), frame)
            self._refreshAllSumAndSubSpectra()

        def fitSubstance():
            """
            Callback from the fit substance button.
            """
            spectrumPids = [spectrum.pid for spectrum in self.spectrumWidget.getSpectra()]
            simulatedSpectrumIdsDict = {simulatedSpectrumId: list(simulatedSpectrum.multiplets.index)}
            self._fitSimulationsToSpectra(spectrumPids, simulatedSpectrumIdsDict)

        def commitFocused():
            spectrumPids = [spectrum.pid for spectrum in self.spectrumWidget.getSpectra()]
            self._commit(spectrumPids, [simulatedSpectrumId])

        def commitAll():
            spectrumPids = [spectrum.pid for spectrum in self.spectrumGroupWidget.getSpectra()]
            self._commit(spectrumPids, [simulatedSpectrumId])

        def revertFocused():
            spectrumPids = [spectrum.pid for spectrum in self.spectrumWidget.getSpectra()]
            self._revert(spectrumPids, [simulatedSpectrumId])

        def revertAll():
            spectrumPids = [spectrum.pid for spectrum in self.spectrumGroupWidget.getSpectra()]
            self._revert(spectrumPids, [simulatedSpectrumId])

        frame = Frame(self.databaseReferenceLayout,
                      setLayout=True)
        self.tabFrameLinks[simulatedSpectrumId] = frame
        frame.simulatedSpectrum = simulatedSpectrum
        frame.simulatedSpectrumId = simulatedSpectrumId
        frame.origin = origin
        frame.checkBoxes = OD()
        frame.spinBoxes = OD()
        frame.infiniteLines = OD()
        frame.substance = self.substance
        frame.updateActiveRecord = True

        # Get the data frame and the first of the focused spectra pid. Needed if restoring the tab from the profile.
        dfLine = None
        if restore:
            df = self.profileTable.data
            focusedSpectraInProfileTable = [spectrum.pid for spectrum in self.spectrumWidget.getSpectra() if spectrum.pid in df.loc[df['simulated_spectrum'] == simulatedSpectrumId]['spectrum'].to_list()]
            if len(focusedSpectraInProfileTable) > 0:
                spectrumPid = focusedSpectraInProfileTable[0]
                dfLine = df.loc[(df['simulated_spectrum'] == simulatedSpectrumId) & (df['spectrum'] == spectrumPid)].iloc[0]
            else:
                restore = False

        # Create the frame to hold the spectrum-wide parameters
        spectrumWideParametersWidget = Frame(frame,
                                             setLayout=True,
                                             grid=(0, 0))
        LabeledHLine(spectrumWideParametersWidget,
                     grid=(0, 0),
                     gridSpan=(1, 2),
                     colour=getColours()[DIVIDER],
                     text='Spectrum-Wide Parameters',
                     bold=True)

        # Adds widgets for the simulated spectrum frequency.
        frequencyLabel = Label(spectrumWideParametersWidget,
                               text='Spectrometer Frequency (MHz)',
                               grid=(1, 0))
        frequencyLabel.setAlignment(QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
        label = Label(spectrumWideParametersWidget,
                      text=f'{simulatedSpectrum.frequency}',
                      grid=(1, 1),
                      hAlign='left')

        # Create the scale widgets
        label = Label(spectrumWideParametersWidget,
                      text='Scale (10^n) ',
                      grid=(2, 0))
        label.setAlignment(QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
        if restore:
            value = dfLine['intensity']
        else:
            value = 0
            if len(self.spectrumWidget.getSpectra()) > 0:
                # Get scale for half the max signal of the spectrum (> 0.1ppm).
                spec = self.spectrumWidget.getSpectra()[0]
                value = self._getSpectrumToSimulationScaleEstimate(spec, frame.simulatedSpectrum)
        frame.scaleWidget = DoubleSpinbox(spectrumWideParametersWidget,
                                          tipText=help['Scale'],
                                          value=value,
                                          decimals=3,
                                          step=0.001,
                                          grid=(2, 1),
                                          min=-10,
                                          max=10,
                                          callback=scaleChange)
        # Set the frequency label to the same hight as the spinboxes so layout is even.
        frequencyLabel.setMinimumHeight(frame.scaleWidget.height())
        # Adds widgets for the simulated spectrum reference offset.
        label = Label(spectrumWideParametersWidget,
                      text='Reference Offset (ppm) ',
                      grid=(3, 0))
        label.setAlignment(QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
        if restore:
            value = dfLine['reference_offset']
        else:
            value = self.defaultReferenceOffsetWidget.getValue()
        frame.referenceOffsetWidget = DoubleSpinbox(spectrumWideParametersWidget,
                                                    tipText=help['ReferenceOffset'],
                                                    value=value,
                                                    decimals=4,
                                                    step=0.0001,
                                                    grid=(3, 1),
                                                    min=-10,
                                                    max=10,
                                                    callback=referenceOffsetChange)

        # Create the peak width widgets
        label = Label(spectrumWideParametersWidget,
                      text='Peak Width (Hz) ',
                      grid=(4, 0))
        label.setAlignment(QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
        if restore:
            value = dfLine['line_width']
        else:
            value = self.defaultLineWidths[self.spectrumWidget.getSpectra()[0].pid]
        frame.widthWidget = DoubleSpinbox(spectrumWideParametersWidget,
                                          tipText=help['PeakWidth'],
                                          value=value,
                                          decimals=2,
                                          step=0.01,
                                          grid=(4, 1),
                                          min=0.01,
                                          max=5,
                                          callback=widthChange,
                                          hPolicy='expanding')
        Spacer(spectrumWideParametersWidget,
               width=1,
               height=1,
               grid=(5, 0))
        frame.layout().setSpacing(20)
        # Create the frame for holding the multiplet and peak-related manipulation widgets.
        frame.multipletsWidget = Frame(frame,
                                       setLayout=True,
                                       grid=(0, 1))

        LabeledHLine(frame.multipletsWidget,
                     grid=(0, 0),
                     gridSpan=(1, 4),
                     colour=getColours()[DIVIDER],
                     text='Multiplets',
                     bold=True)
        label = Label(frame.multipletsWidget,
                      text='Chemical Shift (ppm)',
                      grid=(1, 2))
        label.setMinimumHeight(frame.scaleWidget.height())
        frame.fitSubstanceButton = Button(frame.multipletsWidget,
                                           text='Fit Substance',
                                           callback=fitSubstance,
                                           grid=(1, 3),
                                           fixedWidth=130,
                                           enabled=True,
                                           tipText=f'Fit all multiplets of this substance for {str(self.spectrumWidget.getSpectra())}')
        # Calls _createMultipletWidgets for each multiplet in the given substance spectrum.
        for index, multipletId in enumerate(simulatedSpectrum.multiplets.index):
            self._createMultipletWidgets(frame, index + 1, multipletId, 'database', dfLine)
        Spacer(frame,
               width=1,
               height=10,
               grid=(1, 0),
               gridSpan=(1, 2),
               hPolicy='Minimum',
               vPolicy='Minimum')
        # Add the profiling save buttons.
        frame.buttonsWidget = Frame(frame,
                                    setLayout=True,
                                    grid=(2, 0),
                                    gridSpan=(1, 2))
        Spacer(frame.buttonsWidget,
               width=1,
               height=1,
               grid=(0, 0))
        frame.revertFocusedButton = Button(frame.buttonsWidget,
                                           text='Revert Focused',
                                           callback=revertFocused,
                                           grid=(1, 1),
                                           fixedWidth=130,
                                           enabled=False,
                                           tipText=f'Revert the profile changes for {str(self.spectrumWidget.getSpectra())} for this substance')
        frame.commitFocusedButton = Button(frame.buttonsWidget,
                                         text='Commit Focused',
                                         callback=commitFocused,
                                         grid=(1, 2),
                                         fixedWidth=130,
                                         tipText=f'Commit the profile changes for {str(self.spectrumWidget.getSpectra())} for this substance')
        frame.revertAllButton = Button(frame.buttonsWidget,
                                       text='Revert All',
                                       tipText=help['RevertAll'],
                                       callback=revertAll,
                                       grid=(2, 1),
                                       fixedWidth=130,
                                       enabled=False)
        frame.commitAllButton = Button(frame.buttonsWidget,
                                     text='Commit All',
                                     tipText=help['CommitAll'],
                                     callback=commitAll,
                                     grid=(2, 2),
                                     fixedWidth=130)
        self._specParamTabsWidget.addTab(frame, simulatedSpectrum.spectrum.name)
        self._specParamTabsWidget.setCurrentIndex(self._specParamTabsWidget.count() - 1)
        self._activeSimulationsRecordWidget.setText(json.dumps([self._specParamTabsWidget.widget(i).simulatedSpectrumId for i in range(self._specParamTabsWidget.count())]))

        frame.setContentsMargins(10, 10, 10, 10)
        return frame

    def _getSpectrumToSimulationScaleEstimate(self, spectrum, simulatedSpectrum):
        regionValues = []
        for index, row in simulatedSpectrum.multiplets.iterrows():
            try:
                regionIndex = np.where(spectrum.positions - row.center == min(abs(spectrum.positions - row.center)))[0][0]
            except:
                regionIndex = np.where(spectrum.positions - row.center == -min(abs(spectrum.positions - row.center)))[0][0]
            pointChange = round(0.1 / spectrum.ppmPerPoints[0])
            try:
                value = math.log10(max(spectrum.intensities[regionIndex - pointChange:regionIndex + pointChange]))
            except Exception as es:
                getLogger().debug(f'Could not get region estimate for multiplet at {row.center}: {es}')
                continue
            regionValues.append(value)
        return sum(regionValues)/len(regionValues)

    def _updateActiveRecord(self, simulatedSpectrumId, columnTitle, value, tabFrame):
        """Method that holds all the decision making for active record keeping of the simulation data."""
        simulatedSpectrum = self.simulatedSpectra[simulatedSpectrumId]
        # Update temporary profile table regardless
        for spectrum in self.spectrumWidget.getSpectra():
            spectrumPid = spectrum.pid
            frequency = spectrum.spectrometerFrequencies[0]
            self._updateActiveRecordValue(spectrumPid, simulatedSpectrumId, columnTitle, value)
            signals = simulatedSpectrum.signals.copy()
            signals['width'] = self._getValueFromActiveRecord('line_width', spectrumPid, simulatedSpectrumId) / frequency
            self._addToCurrentSignalsRecord(spectrumPid, simulatedSpectrumId, signals)
            if columnTitle not in self.unsavedChanges[simulatedSpectrumId][spectrumPid]:
                self.unsavedChanges[simulatedSpectrumId][spectrumPid].append(columnTitle)
        self._refreshFocusedSumAndSubSpectra()
        # Return here if the Active Record Suppressor context manager is being used.
        # Such as when simulations are being restored.
        if not tabFrame.updateActiveRecord:
            return
        self._colourProfileTables()
        self._updateTabButtonsStatus(simulatedSpectrumId, tabFrame)

    def _revertActiveRecordToProfileState(self, spectrumPid, simulatedSpectrumId):
        """Method for reverting the active record data frame to the profile table state for a given spectrum and simulated spectrum."""
        profileTableRow = self.profileTable.data.loc[(self.profileTable.data['simulated_spectrum'] == simulatedSpectrumId) & (self.profileTable.data['spectrum'] == spectrumPid)]
        if len(profileTableRow) < 1:
            return
        self._updateActiveRecordValue(spectrumPid, simulatedSpectrumId, 'intensity', profileTableRow['intensity'].iloc[0])
        self._updateActiveRecordValue(spectrumPid, simulatedSpectrumId, 'reference_offset', profileTableRow['reference_offset'].iloc[0])
        self._updateActiveRecordValue(spectrumPid, simulatedSpectrumId, 'line_width', profileTableRow['line_width'].iloc[0])
        simulatedSpectrum = self.simulatedSpectra[simulatedSpectrumId]
        for index in simulatedSpectrum.multiplets.index:
            self._updateActiveRecordValue(spectrumPid, simulatedSpectrumId, f'multiplet_{index}_center', profileTableRow[f'multiplet_{index}_center'].iloc[0])

    def _profileCellExists(self, spectrumPid, simulatedSpectrumId):
        """Tidiness method. Returns True if the profile table has a row for the sample spectrum and the simulated spectrum."""
        return len(self.profileTable.data.loc[(self.profileTable.data['simulated_spectrum'] == simulatedSpectrumId) & (self.profileTable.data['spectrum'] == spectrumPid)]) > 0

    def _activeRecordCellExists(self, spectrumPid, simulatedSpectrumId):
        """Tidiness method. Returns True if the profile table has a row for the sample spectrum and the simulated spectrum."""
        return len(self.activeRecordDataFrame.loc[(self.activeRecordDataFrame['simulated_spectrum'] == simulatedSpectrumId) & (self.activeRecordDataFrame['spectrum'] == spectrumPid)]) > 0

    def _updateActiveRecordValue(self, spectrumPid, simulatedSpectrumId, columnTitle, value):
        """Method for handling the real-time updating of the temporary profile table."""
        # Update the temporary profile table value.
        self.activeRecordDataFrame.loc[(self.activeRecordDataFrame['spectrum'] == spectrumPid) & (self.activeRecordDataFrame['simulated_spectrum'] == simulatedSpectrumId), columnTitle] = value

    def _colourAdvancedProfileTableWidget(self, spectrumPid, simulatedSpectrumId, columnTitle):
        """Colour the first cell and the value cell of the simulation row in the profile table widget."""
        ptri = self.profileTable.data.index[(self.profileTable.data['spectrum'] == spectrumPid) & (self.profileTable.data['simulated_spectrum'] == simulatedSpectrumId)].to_list()[0]
        ptci = self.profileTable.data.columns.get_loc(columnTitle)
        self.profileTableWidget.setBackground(ptri, 0, '#ffbf00')
        self.profileTableWidget.setBackground(ptri, ptci, '#ffbf00')

    def _colourSimplifiedProfileTableWidget(self, spectrumPid, substanceName):
        """Colour the appropriate cell in the simplified profile table widget."""
        ptri = self.simplifiedProfileTableWidget._df.index[self.simplifiedProfileTableWidget._df['spectrum'] == spectrumPid].to_list()[0]
        ptci = self.simplifiedProfileTableWidget._df.columns.get_loc(substanceName)
        self.simplifiedProfileTableWidget.setBackground(ptri, ptci, '#ffbf00')

    def _colourProfileTables(self):
        """
        Set the colours of the profile tables to show where changes are.
        Uses the unsavedChangesCoordinates list of tuples to avoid iterating over the whole table.
        """
        for simulatedSpectrumId in self.unsavedChanges.keys():
            for spectrumPid in self.unsavedChanges[simulatedSpectrumId].keys():
                for columnTitle in self.unsavedChanges[simulatedSpectrumId][spectrumPid]:
                    if len(self.profileTable.data.loc[(self.profileTable.data['simulated_spectrum'] == simulatedSpectrumId) & (self.profileTable.data['spectrum'] == spectrumPid)]) > 0:
                        self._colourAdvancedProfileTableWidget(spectrumPid, simulatedSpectrumId, columnTitle)
                        substanceName = self.substanceLinks[simulatedSpectrumId].name
                        self._colourSimplifiedProfileTableWidget(spectrumPid, substanceName)

    def _resetProfileTableRowColour(self, spectrumPid, simulatedSpectrumId, substanceName):
        """
        Removes the colours from a profile table row.
        This method is only used when reverting. This is because reverting does not require the table to be updated; which would reset the table colours.
        Therefore its needs to be done by this method.
        """
        ptri = self.profileTable.data.index[(self.profileTable.data['simulated_spectrum'] == simulatedSpectrumId) & (self.profileTable.data['spectrum'] == spectrumPid)].to_list()[0]
        for columnIndex in range(self.profileTable.data.shape[-1]):
            self.profileTableWidget.setBackground(ptri, columnIndex, None)
        ptci = self.simplifiedProfileTableWidget._df.columns.get_loc(substanceName)
        ptri = self.simplifiedProfileTableWidget._df.index[self.simplifiedProfileTableWidget._df['spectrum'] == spectrumPid].to_list()[0]
        self.simplifiedProfileTableWidget.setBackground(ptri, ptci, None)

    def _createMultipletWidgets(self, tabFrame, index, multipletId, origin, restoreLine=None, height=1):
        """
        Method for creating the widgets required to manipulate a simulated multiplet.
        Creates a spinbox, a vertical infinite line, a reset button and a navigate-to button.
        """
        # @profile('/Users/mh653/Documents/Research_Associate/Projects/Optimising_Simulations/Signals-based_sum-spectra/Profiles')
        def valueChange(*args, **kwargs):
            if self.callBackSuppression:
                return
            shift = chemicalShiftDoubleSpinboxWidget.value()
            checks = [checkBox.isChecked() for checkBox in tabFrame.checkBoxes.values()]
            indices = [i for i, x in enumerate(checks) if x]
            # check firstCallStatus to prevent a feeback loop when moving multiple multiplets together.
            if self.firstCallStatus and len(indices) > 1 and index -1 in indices:
                self.firstCallStatus = False
                shifts = np.array(tabFrame.simulatedSpectrum.multiplets['center'])
                diffs = np.diff(shifts)
                for i in indices:
                    if i == index - 1:
                        continue
                    difference = sum(diffs[min(index - 1, i):max(index - 1, i)])
                    if index - 1 > i:
                        difference = -difference
                    with SimulationSuppressor(tabFrame.simulatedSpectrum):
                        tabFrame.spinBoxes[f'multiplet_{i + 1}_center'].setValue(shift + difference)
                self.firstCallStatus = True
            tabFrame.simulatedSpectrum.moveMultiplet(multipletId, shift)
            for lineWidget in [tabFrame.infiniteLines[key] for key in tabFrame.infiniteLines.keys() if key.split('-')[-1] == str(index)]:
                lineWidget.setValue(shift, emitValuesChanged=False)
            if self.autoScaleHeightWidget.checkBox.isChecked() and tabFrame.simulatedSpectrum.ssm is None:
                maxPeakId = tabFrame.simulatedSpectrum.signals.loc[tabFrame.simulatedSpectrum.signals['multiplet_id'] == multipletId]['height'].idxmax()
                maxPeakShift = tabFrame.simulatedSpectrum.signals.loc[maxPeakId]['chemical_shift']
                heightTarget = np.interp(maxPeakShift, np.flip(self.spectrumGroupWidget.getSpectra()[0].positions), np.flip(self.spectrumGroupWidget.getSpectra()[0].intensities))
                scale = heightTarget / tabFrame.simulatedSpectrum.originalSignals.loc[maxPeakId, 'height']
                tabFrame.scaleWidget.setValue(math.log10(scale))
            self._updateActiveRecord(tabFrame.simulatedSpectrumId, f'multiplet_{index}_center', shift, tabFrame)

        def resetMultiplet():
            chemicalShiftDoubleSpinboxWidget.setValue(tabFrame.simulatedSpectrum.originalMultiplets.loc[multipletId]['center'] + tabFrame.simulatedSpectrum.referenceOffset)

        def navigateToMultiplet():
            if self.project.application.current.strip is None:
                return
            target = chemicalShiftDoubleSpinboxWidget.value()
            self.project.application.current.strip.navigateToPosition([target])

        def autoFitMultiplet():
            """Callback from the autofit multiplet buttons."""
            spectrumPids = [spectrum.pid for spectrum in self.spectrumWidget.getSpectra()]
            simulatedSpectrumIdsDict = {tabFrame.simulatedSpectrumId: [index]}
            self._fitSimulationsToSpectra(spectrumPids, simulatedSpectrumIdsDict)

        if origin != 'UnknownSignal':
            labelName = 'Multiplet'
        else:
            labelName = 'Unknown Signal'
        multipletCheckbox = CheckBox(tabFrame.multipletsWidget,
                                     tipText=help['MultipletMultiSelect'],
                                     grid=(index + 1, 0),
                                     hAlign='right',
                                     hPolicy='minimum')
        label = Label(tabFrame.multipletsWidget,
                      text=f'{labelName} {index}',
                      grid=(index + 1, 1))
        label.setAlignment(QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)

        # If restoring from profile, we create the widget with a previous value.
        if restoreLine is not None:
            value = restoreLine[f'multiplet_{index}_center']
        else:
            value = tabFrame.simulatedSpectrum.multiplets.loc[multipletId, 'center']
        chemicalShiftDoubleSpinboxWidget = DoubleSpinbox(tabFrame.multipletsWidget,
                                                         value=value,
                                                         decimals=4,
                                                         step=0.0001,
                                                         grid=(index + 1, 2),
                                                         min=0,
                                                         max=10,
                                                         callback=valueChange,
                                                         hPolicy='expanding')
        chemicalShiftDoubleSpinboxWidget.setToolTip(help['MultipletChemicalShift'])
        tabFrame.checkBoxes[f'Multiplet{index}CheckBox'] = multipletCheckbox
        tabFrame.spinBoxes[f'multiplet_{index}_center'] = chemicalShiftDoubleSpinboxWidget
        utilityButtonListWidget = ButtonList(tabFrame.multipletsWidget,
                                             texts=['', '', ''],
                                             icons=[Icon('icons/revert2'), Icon('icons/metabolomics_navigate-to'), Icon('icons/metabolomics_auto-fit')],
                                             tipTexts=[help['Reset'], help['NavigateTo'], help['AutoFit']],
                                             callbacks=[resetMultiplet, navigateToMultiplet, autoFitMultiplet],
                                             grid=(index + 1, 3))
        for button in utilityButtonListWidget.buttons:
            button.setMinimumWidth(30)

    def _autoFitAllActiveSubstances(self):
        """
        Callback method from the fit everything button.
        """
        spectrumPids = [spectrum.pid for spectrum in self.spectrumWidget.getSpectra()]
        if len(spectrumPids) == 0:
            return
        simulatedSpectrumIds = list(self.simulatedSpectra.keys())
        simulatedSpectrumIdsDict = {simulatedSpectrumId:list(self.simulatedSpectra[simulatedSpectrumId].multiplets.index) for simulatedSpectrumId in simulatedSpectrumIds}
        self._fitSimulationsToSpectra(spectrumPids, simulatedSpectrumIdsDict)

    def _fitSimulationsToSpectra(self, spectrumPids, simulatedSpectrumIdsDict):
        """
        Primary method for handling the fitting of the simulated standards to the experimental spectra.

        :param spectrumPids: A list of Spectrum PIDs of the experimental spectra to be fitted against.
        :param simulatedSpectrumIdsDict: A dictionary of simulatedSpectrum IDs as keys and lists of multiplet indices as values.

        Experimental spectra are considered to be independent of each other and are iterated through in order.
        Simulated standards spectra are sorted based on an estimated contribution to the experimental spectrum.
        Multiplets within the simulated spectra are also sorted in order of estimated contribution.

        Uses a progress handler as this method can take a long time.
        Progress is fragmented at each level based on the number of objects in the iteration.
        The progress object is passed down to each layer of iteration as well as a float of the current progress value.
        """
        with (progressHandler(title='Loading',
                             maximum=100,
                            steps=200,
                             text='Fitting References',
                             hideCancelButton=False) as progress):
            spectrumCount = len(spectrumPids)
            spectrumFragVal = 100 / spectrumCount
            progressFloat = 0.0
            progress.setValue(0)
            for specNum, spectrumPid in enumerate(spectrumPids):
                # Set the focused spectrum.
                self.setSpectrumViewsToSpectra([self.project.getByPid(spectrumPid)])
                # Fit.
                self._fitSimulationsToSpectrum(spectrumPid, simulatedSpectrumIdsDict, progress, progressFloat, spectrumFragVal)
                progressFloat = ((specNum + 1) / spectrumCount) * 100
                progress.setValue(int(progressFloat))
            progress.setValue(100)
        if progress.cancelled:
            ...
        # Set the spectrum views at the end. This is because the fitting currently uses the widgets to do the work, as a hack.
        # Results in a nice looking process however as the user can see the fitting in action!
        spectra = [self.project.getByPid(spectrumPid) for spectrumPid in spectrumPids]
        self.setSpectrumViewsToSpectra(spectra)

    def _fitSimulationsToSpectrum(self, spectrumPid, simulatedSpectrumIdsDict, progress, progressFloat, spectrumFragVal):
        """
        The second level of the _fitSimulationsToSpectra method.
        This method fits one or more simulated spectra to a single experimental spectrum.
        Simulation scale is also handled here as it is dependent on all multiplets being fit.
        """
        # Sort the simulated spectra based on estimated contribution.
        sortedsimulatedSpectrumIdsDict = self._sortSimulatedSpectraOnContribution(spectrumPid, simulatedSpectrumIdsDict)
        # Fit.
        simCount = len(simulatedSpectrumIdsDict)
        simFragVal = spectrumFragVal / simCount
        for simulatedSpectrumId, multipletIndices in sortedsimulatedSpectrumIdsDict.items():
            self._fitSimulationMultiplet(spectrumPid, simulatedSpectrumId, multipletIndices, progress, progressFloat, simFragVal)
            self._autoFitSimulatedSpectrumScale(spectrumPid, simulatedSpectrumId, multipletIndices)
            progressFloat += simFragVal
            progress.setValue(int(progressFloat))

    def _fitSimulationMultiplet(self, spectrumPid, simulatedSpectrumId, multipletIndices, progress, progressFloat, simFragVal):
        """
        The lowest level of the _fitSimulationsToSpectra method.
        This method fits one or more multiplets of a simulated spectrum to an experimental spectrum.
        """
        multipletFragVal = simFragVal / len(multipletIndices)
        for multipletIndex in multipletIndices:
            positionCandidates = self._getMultipletPositionCandidates(spectrumPid, simulatedSpectrumId, multipletIndex)
            self._autoFitMultipletChemicalShift(spectrumPid, simulatedSpectrumId, multipletIndex, positionCandidates)
            progressFloat += multipletFragVal
            progress.setValue(int(progressFloat))

    def _sortSimulatedSpectraOnContribution(self, spectrumPid, simulatedSpectrumIdsDict):
        """
        Method to sort the SimulatedSpectra in order of estimated contribution to an experimental spectrum.
        This order can help achieve better fits by fitting the easier to fit simulations first.
        Returns a dict of simulatedSpectrumId:score pairs.
        """
        # Gather candidate scores for all the multiplets of all the reference simulations.
        self.spectrumPid = spectrumPid
        self.simulatedSpectrumIdsDict = simulatedSpectrumIdsDict
        simulatedSpectrumScores = {simulatedSpectrumId: {multipletIndex: max(self._crossCorrelateMultiplet1D1H(spectrumPid, simulatedSpectrumId, multipletIndex)) for multipletIndex in multipletIndices} for simulatedSpectrumId, multipletIndices in simulatedSpectrumIdsDict.items()}
        # Truncate to maximum multiplet scores and sort the reference simulations.
        simulatedSpectrumMaxScores = {simulatedSpectrumId: max(score for score in multipletScores.values()) for simulatedSpectrumId, multipletScores in simulatedSpectrumScores.items()}
        simulatedSpectrumOrder = dict(sorted(simulatedSpectrumMaxScores.items(), key=lambda item: item[1], reverse=True))
        # Use the sorted and truncated scores to return a reordered simulatedSpectrumIdsDict.
        result = simulatedSpectrumOrder.copy()
        for key in result:
            result[key] = simulatedSpectrumIdsDict[key]
        return result

    def _autoFitMultipletChemicalShift(self, spectrumPid, simulatedSpectrumId, multipletIndex, candidates, scoreArraySize=1001):
        """
        Shifts a multiplet to maximise the cosine similarity score between the sum spectrum slice and the sample spectrum slice.
        Uses requires a set of starting candidates for the fitting algorithm.
        Uses an initial coarse step value but reduces to fine steps once a local max value is found.
        Prioritises stepping up.
        Includes a linear distance penalty to reduce score based on how far the multiplet travels from its original center + reference offset.
        """
        simulatedSpectrum = self.simulatedSpectra[simulatedSpectrumId]
        spectrum = self.project.getByPid(spectrumPid)
        multipletKey = f'multiplet_{multipletIndex}_center'
        chemicalShiftDoubleSpinboxWidget = self.tabFrameLinks[simulatedSpectrumId].spinBoxes[multipletKey]
        # Get the value for the original multiplet center from the simulation and temporary profile dataframe.
        originalMultipletCenter = simulatedSpectrum.originalMultiplets.loc[multipletIndex]['center'] + self._getValueFromActiveRecord('reference_offset', spectrumPid, simulatedSpectrumId)
        # Get the boundaries to scan and the peaks within.
        minShift, maxShift = (originalMultipletCenter - 0.05, originalMultipletCenter + 0.05)
        minIndex = (np.abs(spectrum.positions - minShift)).argmin()
        maxIndex = (np.abs(spectrum.positions - maxShift)).argmin()
        if len(candidates) < 1:
            return
        # Set up the score matrix.
        scoreMatrix = np.zeros(scoreArraySize)
        # Set up score variables
        centralIndex = round(scoreArraySize / 2)
        distancePenaltyMultiplier = [min(max(0, (1 / centralIndex) * (scoreArraySize - (2 * abs(xVal - centralIndex)))), 1) for xVal in range(scoreArraySize)]
        bestIndex = centralIndex
        chemicalShiftDoubleSpinboxWidget.setValue(originalMultipletCenter)
        spectrumSection = self._getSpectrumSectionFromIndices(spectrum, minIndex, maxIndex)
        sumSpectrumSection = self._getSpectrumSectionFromIndices(self.sumSpectra[spectrumPid].spectrum, minIndex, maxIndex)
        scoreMatrix[bestIndex] = self._cosineScoreArrays(spectrumSection, sumSpectrumSection)
        # Perform a converging fit on each candidate and record scores.
        for candidateNum, candidate in enumerate(candidates):
            step = 10
            # Set chemical shift index to the closest index of the peak of interest.
            index = round(((candidate[0] - originalMultipletCenter) / 0.0001) + centralIndex)
            end = False
            while not end:
                upIndex = index - step
                downIndex = index + step
                for newIndex in [upIndex, downIndex]:
                    # Check if any index is out of bounds. If so, there is no local minima here.
                    if not 0 < newIndex < scoreArraySize:
                        end = True
                        break
                    if scoreMatrix[newIndex] == 0:
                        newChemicalShift = round(((newIndex - centralIndex) * 0.0001) + originalMultipletCenter, 4)
                        chemicalShiftDoubleSpinboxWidget.setValue(newChemicalShift)
                        spectrumSection = self._getSpectrumSectionFromIndices(spectrum, minIndex, maxIndex)
                        sumSpectrumSection = self._getSpectrumSectionFromIndices(self.sumSpectra[spectrumPid].spectrum, minIndex, maxIndex)
                        directScore = self._cosineScoreArrays(spectrumSection, sumSpectrumSection) * distancePenaltyMultiplier[newIndex]
                        jresSliceScore = 1
                        if spectrum.sample is not None:
                            jresSpectra = [spectrum for spectrum in spectrum.sample.spectra if spectrum.experimentType == 'H[J(HH)]']
                            if len(jresSpectra) > 0:
                                jres = jresSpectra[0]
                                points = jres.pointCounts[1]
                                jresSpectraWidth = jres.spectralWidths[1]
                                jresSlice = jres.getSlice('H_2', [round(jres.ppm2point(newChemicalShift, 'H'))])
                                limits = (newChemicalShift - (jresSpectraWidth / 2), newChemicalShift + (jresSpectraWidth / 2))
                                signalList = list(simulatedSpectrum.signals[['chemical_shift', 'height', 'width']].itertuples(index=False))
                                cutoff = simulatedSpectrum.signals['height'].max() / 1000
                                x, y = createLineshape(signalList, points=points, limits=limits, cutoff=cutoff)
                                jresSliceScore = self._scoreMultipletToJresSlice(multipletArray=y, jresSliceArray=jresSlice)
                        scoreMatrix[newIndex] = directScore * jresSliceScore
                if end:
                    break
                scores = [scoreMatrix[index],
                          scoreMatrix[upIndex],
                          scoreMatrix[downIndex]]
                topScoreIndex = scores.index(max(scores))
                # If we have found a local maximum score.
                # If the step value is 1, end this iteration.
                # Else reduce the step size.
                if topScoreIndex == 0:
                    if scoreMatrix[index] > scoreMatrix[bestIndex]:
                        bestIndex = index
                    if step == 1:
                        end = True
                        break
                    else:
                        step = 1
                # Set the index to the one with the best score for the next iteration.
                index = [index, upIndex, downIndex][topScoreIndex]
        # Get the final values for the optimum for this multiplet.
        bestShift = round(((bestIndex - centralIndex) * 0.0001) + originalMultipletCenter, 4)
        chemicalShiftDoubleSpinboxWidget.setValue(bestShift)
        # collect the arrays of the different spectra or the best score and output for the inspector.
        spectrumSection = self._getSpectrumSectionFromIndices(spectrum, minIndex, maxIndex)
        sumSpectrumSection = self._getSpectrumSectionFromIndices(self.sumSpectra[spectrumPid].spectrum, minIndex, maxIndex)
        signalList = list(simulatedSpectrum.signals[['chemical_shift', 'height', 'width']].itertuples(index=False))
        cutoff = simulatedSpectrum.signals['height'].max() / 1000
        simX, simY = createLineshape(signalList, points=abs(maxIndex - minIndex), limits=(minShift, maxShift), cutoff=cutoff)
        interpolatedJres = np.zeros(len(simX))
        if spectrum.sample is not None:
            jresSpectra = [spectrum for spectrum in spectrum.sample.spectra if spectrum.experimentType == 'H[J(HH)]']
            if len(jresSpectra) > 0:
                jres = jresSpectra[0]
                jresSlice = jres.getSlice('H_2', [round(jres.ppm2point(bestShift, 'H'))])
                jresX = jres.getPpmArray('H_2') + bestShift
                interpolatedJres = self._interpolateArrays(jresX, jresSlice, simX)
        # plotTitle = f'{spectrumPid}_{simulatedSpectrumId}_multiplet{multipletIndex}_fit'
        self._addToFitArrays(spectrumPid, simulatedSpectrumId, multipletIndex, 'pos', simX)
        self._addToFitArrays(spectrumPid, simulatedSpectrumId, multipletIndex, '1D1H', np.flip(spectrumSection))
        self._addToFitArrays(spectrumPid, simulatedSpectrumId, multipletIndex, 'sum', np.flip(sumSpectrumSection))
        self._addToFitArrays(spectrumPid, simulatedSpectrumId, multipletIndex, 'sim', np.flip(simY * simulatedSpectrum.spectrum.scale))
        self._addToFitArrays(spectrumPid, simulatedSpectrumId, multipletIndex, 'JRES', interpolatedJres)
        text = f'{spectrumPid}.{simulatedSpectrumId}.{multipletIndex}'
        if text not in [item.text() for item in self._fitSelectionWidget.selectedItems()]:
            self._fitSelectionWidget.addItem(text)

    def _interpolateArrays(self, x1, y1, x2):
        """
        Interpolates one array to another set of values.
        Assumes that the x arrays are in descending order, as is standard for NMR. This needs to be reversed for interp to work.
        """
        return np.interp(list(reversed(x2)), list(reversed(x1)), y1)

    def _addToFitArrays(self, spectrumPid, simulatedSpectrumId, multipletId, arrayType, array):
        """
        Check if the dictionary for the array exists and make it if it doesn't.
        Add the array to the appropriate dict.
        """
        multipletId = str(multipletId)
        if spectrumPid not in self.fitArrays.keys():
            self.fitArrays[spectrumPid] = {}
        if simulatedSpectrumId not in self.fitArrays[spectrumPid].keys():
            self.fitArrays[spectrumPid][simulatedSpectrumId] = {}
        if multipletId not in self.fitArrays[spectrumPid][simulatedSpectrumId].keys():
            self.fitArrays[spectrumPid][simulatedSpectrumId][multipletId] = {'pos': None, '1D1H': None, 'sum': None, 'sim': None, 'JRES': None}
        self.fitArrays[spectrumPid][simulatedSpectrumId][multipletId][arrayType] = array


    def _scoreMultipletToJresSlice(self, multipletArray, jresSliceArray):
        score = 1 - spatial.distance.cosine(multipletArray, jresSliceArray)
        return score

    def _autoFitMultipletScale(self, tabFrame, expSpec, multipletIndex):
        """
        Method for finding the optimal scale value for a given multiplet.
        Calculates the best scale by minimising the absolute area under the subtraction spectrum curve.
        Progressivly changes and checks subraction spectrum absolute area.
        It needs to be calculated this way because there may be other multiplets involved in the same region.
        """
        # tabFrame = self._specParamTabsWidget.widget(tabIndex)
        spectrumScale = self.activeRecordDataFrame.loc[(self.activeRecordDataFrame['spectrum'] == expSpec.pid) & (self.activeRecordDataFrame['simulated_spectrum'] == tabFrame.simulatedSpectrumId), 'intensity'].iloc[0]
        multipletCenter = self.activeRecordDataFrame.loc[(self.activeRecordDataFrame['spectrum'] == expSpec.pid) & (self.activeRecordDataFrame['simulated_spectrum'] == tabFrame.simulatedSpectrumId), f'multiplet_{multipletIndex}_center'].iloc[0]
        # Get the boundaries to scan and the peaks within.
        minShift, maxShift = (multipletCenter - 0.02, multipletCenter + 0.02)
        minIndex = (np.abs(expSpec.positions - minShift)).argmin()
        maxIndex = (np.abs(expSpec.positions - maxShift)).argmin()
        end = False
        areaMatrix = np.zeros(20001)
        step = 1000
        bestIndex = 10000
        index = 10000
        tabFrame.scaleWidget.setValue(spectrumScale)
        areaMatrix[index] = float(abs(self.subSpectra[expSpec.pid].spectrum.intensities[maxIndex: minIndex]).sum())
        while not end:
            upIndex = index + step
            downIndex = index - step
            for newIndex in [upIndex, downIndex]:
                if not 0 < newIndex < 20001:
                    end = True
                    break
                if areaMatrix[newIndex] == 0:
                    newScale = round(((newIndex - 10000) * 0.001) + spectrumScale, 3)
                    tabFrame.scaleWidget.setValue(newScale)
                    areaMatrix[newIndex] = float(abs(self.subSpectra[expSpec.pid].spectrum.intensities[maxIndex: minIndex]).sum())
            if end:
                break
            areas = [areaMatrix[index], areaMatrix[upIndex], areaMatrix[downIndex]]
            bottomAreaIndex = areas.index(min(areas))
            if bottomAreaIndex == 0:
                if areaMatrix[index] < areaMatrix[bestIndex]:
                    bestIndex = index
                if step == 1:
                    end = True
                    break
                else:
                    step = int(step / 10)
            index = [index, upIndex, downIndex][bottomAreaIndex]
            bestScale = round(((bestIndex - 10000) * 0.001) + spectrumScale, 3)
            tabFrame.scaleWidget.setValue(bestScale)

    def _autoFitSimulatedSpectrumScale(self, spectrumPid, simulatedSpectrumId, multipletIndices):
        """
        Simple scale fitter for a given simulated spectrum to a given experimental spectrum.
        First, the multiplet area (+- 0.02ppm of the multiplet center) with the smallest subtraction area is chosen.
        Then the difference in scale required to increase the multiplet area for the simulated spectrum by this amount is calculated and applied.
        This gets the simulated spectrum to be as large as possible without the sum spectra being too large in any part.
        """
        spectrum = self.project.getByPid(spectrumPid)
        simulatedSpectrum = self.simulatedSpectra[simulatedSpectrumId]
        simSpecSpectrum = simulatedSpectrum.spectrum
        tabFrame = self.tabFrameLinks[simulatedSpectrumId]
        minSubArea = None
        minAreaIndexPair = None
        for multipletIndex in multipletIndices:
            multipletCenter = self._getValueFromActiveRecord(f'multiplet_{multipletIndex}_center', spectrumPid, simulatedSpectrumId)
            # Get the boundaries to scan and the peaks within.
            minShift, maxShift = (multipletCenter - 0.02, multipletCenter + 0.02)
            minIndex = (np.abs(spectrum.positions - minShift)).argmin()
            maxIndex = (np.abs(spectrum.positions - maxShift)).argmin()
            if minSubArea is None:
                minSubArea = float(np.trapz(self.subSpectra[spectrumPid].spectrum.intensities[maxIndex:minIndex]))
                minAreaIndexPair = (maxIndex, minIndex)
            elif float(np.trapz(self.subSpectra[spectrumPid].spectrum.intensities[maxIndex:minIndex])) < minSubArea:
                minSubArea = float(np.trapz(self.subSpectra[spectrumPid].spectrum.intensities[maxIndex:minIndex]))
                minAreaIndexPair = (maxIndex, minIndex)
        simSpecMultArea = float(np.trapz(simSpecSpectrum.intensities[minAreaIndexPair[0]:minAreaIndexPair[1]]))
        areaTarget = simSpecMultArea + minSubArea
        try:
            scaleTarget = math.log10(simSpecSpectrum.scale * (areaTarget/simSpecMultArea))
        except Exception as es:
            scaleTarget = -8
            getLogger().warning(f'Scale set to minimum. {simulatedSpectrumId} could not be fit: {es}')
        tabFrame.scaleWidget.setValue(scaleTarget)

    def _getMultipletPositionCandidates(self, spectrumPid, simulatedSpectrumId, multipletIndex, candidateNum=5):
        """
        Method for quickly determining candidate starting positions for a multiplet chemical shift, for a given spectrum.
        The sample spectrum and reference spectrum are cross correlated and the cross correlation array is used for candidates.
        Uses the best 5 candidate chemical shifts by default.
        Returns a list of (chemical shift, score) paired tuples, including the starting position with a score of 0.
        """
        simulatedSpectrum = self.simulatedSpectra[simulatedSpectrumId]
        spectrum = self.project.getByPid(spectrumPid)
        multipletCenter = simulatedSpectrum.originalMultiplets.loc[multipletIndex]['center'] + self.activeRecordDataFrame.loc[(self.activeRecordDataFrame['spectrum'] == spectrumPid) & (self.activeRecordDataFrame['simulated_spectrum'] == simulatedSpectrumId), 'reference_offset'].iloc[0]
        # Get the boundaries to scan and the peaks within.
        minShift, maxShift = (multipletCenter - 0.05, multipletCenter + 0.05)
        sample = spectrum.sample
        if sample is not None:
            jres = [spec for spec in sample.spectra if spec != spectrum and spec.experimentType == 'H[J(HH)]']
            if len(jres) > 0:
                jresSpec = jres[0]
                candidates = [(multiplet.position[0], 1) for multiplet in jresSpec.multiplets if minShift < multiplet.position[0] < maxShift]
                if len(candidates) > 0:
                    return candidates
        corr = self._crossCorrelateMultiplet1D1H(spectrumPid, simulatedSpectrumId, multipletIndex)
        peaks, properties = signal.find_peaks(corr, height=0)
        if candidateNum > len(peaks):
            candidateNum = len(peaks)
        if candidateNum < 0:
            candidateNum = 0
        peakHeightPairs = [(peaks[i], properties['peak_heights'][i]) for i in range(len(peaks))]
        top5Peaks = sorted(peakHeightPairs, reverse=True, key=lambda pair: pair[1])[:candidateNum]
        candidates = [(((peakPair[0] - len(corr)/2) * spectrum.ppmPerPoints[0]) + multipletCenter, peakPair[1]) for peakPair in top5Peaks] + [(multipletCenter, 0)]
        return candidates

    def _crossCorrelateMultiplet1D1H(self, spectrumPid, simulatedSpectrumId, multipletIndex):
        """Cross correlates a multiplet with the appropriate region in a given 1D1H spectrum."""
        simulatedSpectrum = self.simulatedSpectra[simulatedSpectrumId]
        spectrum = self.project.getByPid(spectrumPid)
        multipletCenter = simulatedSpectrum.originalMultiplets.loc[multipletIndex]['center'] + simulatedSpectrum.referenceOffset
        # Get the boundaries to scan and the peaks within.
        minShift, maxShift = (multipletCenter - 0.05, multipletCenter + 0.05)
        minIndex = round(spectrum.ppm2point(minShift, 'H'))
        maxIndex = round(spectrum.ppm2point(maxShift, 'H'))
        spectrumRegion = spectrum.intensities[maxIndex:minIndex]
        # Get a signal list from a copy of the simulated spectrum original signals + reference offset + the current width.
        signals = simulatedSpectrum.originalSignals.copy()
        actrr = self._getRowFromActiveRecord(spectrumPid, simulatedSpectrumId)
        signals['width'] = (actrr['line_width'] / simulatedSpectrum.frequency)
        signals['chemical_shift'] = signals['chemical_shift'] + actrr['reference_offset']
        signalList = list(signals[['chemical_shift', 'height', 'width']].itertuples(index=False))
        simPositions, simIntensities = createLineshape(signalList, points=len(spectrumRegion), limits=(minShift, maxShift))
        corr = signal.correlate(spectrumRegion, simIntensities, mode='same')
        return corr

    def _createNewProfileTable(self):
        """Creates a data table object for storing the profiling information."""
        # profileTableData = pd.DataFrame(data=None, columns=['simulated_spectrum', 'origin', 'spectrum', 'substance', 'intensity', 'reference_offset', 'line_width'])
        profileTableData = pd.DataFrame({'simulated_spectrum': pd.Series(dtype='str'),
                                         'origin': pd.Series(dtype='str'),
                                         'spectrum': pd.Series(dtype='str'),
                                         'spectrum_groups': pd.Series(dtype='str'),
                                         'substance': pd.Series(dtype='str'),
                                         'intensity': pd.Series(dtype='float'),
                                         'reference_offset': pd.Series(dtype='float'),
                                         'line_width': pd.Series(dtype='str'),
                                         'comment': pd.Series(dtype='str')})
        # Establish profile table data types to allow saving of the profile table.
        # profileTableData = profileTableData.astype({'intensity': np.float32, 'reference_offset': np.float32, 'line_width': np.float32})
        profileTable = self.project.newDataTable(name='Profile_Table', data=profileTableData)
        self.profileTable = profileTable

    def _createNewSimulationsInProfileTable(self):
        """Creates a data table object for storing the active simulation's information."""
        simsInProfileData = pd.DataFrame(data=None, columns=['spectrum_pid'] + list(simulationColumns))
        simsInProfileTable = self.project.newDataTable(name='Simulations_In_Profile_Table', data=simsInProfileData)
        self.simulationsInProfileTable = simsInProfileTable

    def _refreshSimplifiedProfileTable(self):
        simplifiedProfileTableData = pd.DataFrame(data={'spectrum': list(dict.fromkeys(self.profileTable.data['spectrum'].to_list()))})
        for index, row in self.profileTable.data.iterrows():
            spectrumPid = row['spectrum']
            metabolite = row['substance'].split('.', 1)[0].removeprefix('SU:')
            simplifiedProfileTableData.loc[simplifiedProfileTableData['spectrum'] == spectrumPid, 'spectrum_groups'] = str(row['spectrum_groups'])
            simplifiedProfileTableData.loc[simplifiedProfileTableData['spectrum'] == spectrumPid, metabolite] = row['intensity']
        self.simplifiedProfileTableWidget.updateDf(simplifiedProfileTableData)

    def _createSumandSubSpectrum(self, spectrum, sumSpec=None, subSpec=None):
        """
        Creates the sum and subtraction simulations for the given experimental spectrum.
        These spectra contain no signals yet.
        """
        spectrumPid = spectrum.pid
        # Get the triadic colours of the experimental spectrum. An easy but a bit crude solution for good contrast.
        spectrumColour = spectrum.sliceColour
        colourThirds = [spectrumColour[1:3], spectrumColour[3:5], spectrumColour[5:]]
        colour2 = f'#{colourThirds[2]}{colourThirds[0]}{colourThirds[1]}'
        colour3 = f'#{colourThirds[1]}{colourThirds[2]}{colourThirds[0]}'
        # Create the sum and sub spectra.
        sumSpecSim = flatSpectrumFromSpectrum(name=f'{spectrum.id}_profile_sum',
                                              spectrum=spectrum)
        sumSpecSim.spectrum.sliceColour = colour2
        self.sumSpectra[spectrumPid] = sumSpecSim
        subSpecSim = flatSpectrumFromSpectrum(name=f'{spectrum.id}_profile_subtraction',
                                              spectrum=spectrum)
        subSpecSim.spectrum.sliceColour = colour3
        self.subSpectra[spectrumPid] = subSpecSim
        # Add values to the sumSpectraSignals.
        self.sumSpectraSignals[spectrumPid] = {}
        self.sumSpectraLinks[spectrumPid] = str(self.sumSpectra[spectrumPid].spectrum.pid)
        self.subSpectraLinks[spectrumPid] = str(self.subSpectra[spectrumPid].spectrum.pid)
        # Add the new spectra to the active displays
        for display in self.displaysWidget.getDisplays():
            display.displaySpectrum(spectrum=sumSpecSim.spectrum)

    def restoreSubAndSumLinks(self, spectrum, sumSpec, subSpec):
        """Called when restoring the module. Creates simulated spectra and assigns the already saved Hdf5 spectra to them."""
        sumSpecSim = restoreSimulationLink(sumSpec)
        self.sumSpectra[spectrum.pid] = sumSpecSim
        subSpecSim = restoreSimulationLink(subSpec)
        self.subSpectra[spectrum.pid] = subSpecSim

    def _getActiveScaledSignals(self, spectrumPid, simulatedSpectrumId):
        signals = self.simulatedSpectra[simulatedSpectrumId].signals
        scale = 10 ** self._getValueFromActiveRecord('intensity', spectrumPid, simulatedSpectrumId)
        signals['height'] = signals['height'] * scale
        return signals

    def _getScaledSignals(self, signals, scale):
        return signals * [1, scale, 1, 1]

    def _getRowFromProfileTable(self, spectrumPid, simulatedSpectrumId):
        """Readability method. Returns a row of the profile table."""
        row = self.profileTable.data.loc[(self.profileTable.data['spectrum'] == spectrumPid) & (self.profileTable.data['simulated_spectrum'] == simulatedSpectrumId)]
        return row.iloc[0] if len(row) > 0 else None

    def _getValueFromProfileTable(self, columnTitle, spectrumPid, simulatedSpectrumId):
        """Readability method. Returns one cell from the profile table."""
        return self._getRowFromProfileTable(spectrumPid, simulatedSpectrumId)[columnTitle]

    def _getRowFromActiveRecord(self, spectrumPid, simulatedSpectrumId):
        """Readability method. Returns a row of the active record dataframe."""
        row = self.activeRecordDataFrame.loc[(self.activeRecordDataFrame['spectrum'] == spectrumPid) & (self.activeRecordDataFrame['simulated_spectrum'] == simulatedSpectrumId)]
        return row.iloc[0] if len(row) > 0 else None

    def _getValueFromActiveRecord(self, columnTitle, spectrumPid, simulatedSpectrumId):
        """Readability method. Returns one cell from the active record dataframe."""
        return self._getRowFromActiveRecord(spectrumPid, simulatedSpectrumId)[columnTitle]

    def _refreshAllSumAndSubSpectra(self):
        for spectrum in self.spectrumGroupWidget.getSpectra():
            if spectrum.pid in self.sumSpectra.keys():
                self._refreshSumAndSubSpectrum(spectrum)

    def _refreshFocusedSumAndSubSpectra(self):
        for spectrum in self.spectrumWidget.getSpectra():
            if spectrum.pid in self.sumSpectra.keys():
                self._refreshSumAndSubSpectrum(spectrum)

    def _refreshSumAndSubSpectrum(self, spectrum):
        """
        Sums up all the 1D arrays of simulated spectra to reproduce the sum-spectrum.
        Allows real-time updates of the sum and subtraction spectra.
        """
        spectrumPid = spectrum.pid
        if len(self.sumSpectraSignals[spectrumPid]) > 0:
            # Concatenate all the signals for the sum spectra after scaling them appropriately via the active record if the sim is active, or the profile record if the sim is closed.
            self.sumSpectra[spectrumPid].signals = pd.concat([self._getScaledSignals(signals, 10 ** self._getValueFromActiveRecord('intensity', spectrumPid, simulatedSpectrumId)) if self._activeRecordCellExists(spectrumPid, simulatedSpectrumId) else self._getScaledSignals(signals, 10 ** self._getValueFromProfileTable('intensity', spectrumPid, simulatedSpectrumId)) for simulatedSpectrumId, signals in self.sumSpectraSignals[spectrumPid].items()])
        self.sumSpectra[spectrumPid].setSpectrumLineshape()
        self.subSpectra[spectrumPid].spectrum.intensities = spectrum.intensities - self.sumSpectra[spectrumPid].spectrum.intensities

    def _removeSimulatedSpectrum(self, simspec):
        """
        Controls the correct deletion of a simulated spectrum object.
        """
        pass

    def _getSpectrumSectionFromIndices(self, spectrum, minIndex=-1, maxIndex=0):
        return spectrum.intensities[maxIndex:minIndex]

    def _cosineScoreArrays(self, array1, array2):
        """
        Return the cosine similarity score of two 1D arrays.
        Both arrays must be the same length.
        """
        return 1 - spatial.distance.cosine(array1, array2)

    def _addInfiniteLinesToDisplay(self, display):
        """Adds all the infinite lines to all strips in a display."""
        for spectrumView in [spectrumView for spectrumView in display.spectrumViews if spectrumView.spectrum in [simspec.spectrum for simspec in self.simulatedSpectra.values()]]:
            tabFrame = [self._specParamTabsWidget.widget(i) for i in range(self._specParamTabsWidget.count()) if self._specParamTabsWidget.widget(i).simulatedSpectrum.spectrum == spectrumView.spectrum][0]
            self._addInfiniteLinesToStrip(spectrumView.strip, tabFrame)

    def _addInfiniteLinesToStrip(self, strip, tabFrame):
        """Adds all the infinite lines to a strip."""
        for index, spinbox in enumerate([tabFrame.spinBoxes[key] for key in tabFrame.spinBoxes if key.endswith('center')]):
            self._addNewInfiniteLine(strip, index + 1, spinbox, tabFrame)

    def _addNewInfiniteLine(self, strip, index, spinbox, tabFrame):
        """Creates a single infinite line in a given strip. Must also be given a spinbox to manipulate. Index refers to
        which multiplet it manipulates and allows the spinbox to find it."""
        def lineValueChange():
            shift = newLineWidget.values
            if spinbox.value() != shift:
                spinbox.setValue(shift)

        brush = hexToRgbRatio(tabFrame.simulatedSpectrum.spectrum.sliceColour) + (0.3,)
        newLineWidget = strip._CcpnGLWidget.addInfiniteLine(
                values=spinbox.value(),
                colour=brush,
                movable=True,
                lineStyle='dashed',
                lineWidth=2.0,
                obj=tabFrame.simulatedSpectrum.spectrum,
                orientation='v')
        newLineWidget.valuesChanged.connect(lineValueChange)
        tabFrame.infiniteLines[f'Line-{strip.id}-{index}'] = newLineWidget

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

    def _clearInfiniteLines(self):
        """Properly deletes all infinite line widgets and removes them from the OD."""
        for i in range(self._specParamTabsWidget.count()):
            for key in list(self._specParamTabsWidget.widget(i).infiniteLines.keys()):
                line = self._specParamTabsWidget.widget(i).infiniteLines.pop(key)
                line.parent()._CcpnGLWidget.removeInfiniteLine(line)
                line.deleteLater()

    def restoreWidgetsState(self, **widgetsState):
        """
        Method for restoring the profile by reference state from a saved project.
        """
        import ast
        super(ProfileByReferenceModule, self).restoreWidgetsState(**widgetsState)
        self.project = self.mainWindow.project
        # Get the spectrum to simulated spectrum links for the sum and sub spectra.
        # ast.literal_eval gives and error with None. Sanitize the parameter here.
        sumSpectraLinksString = self.project._getInternalParameter('sumSpectraLinks')
        self.sumSpectraLinks = {} if sumSpectraLinksString is None else ast.literal_eval(sumSpectraLinksString)
        subSpectraLinksString = self.project._getInternalParameter('subSpectraLinks')
        self.subSpectraLinks = {} if subSpectraLinksString is None else ast.literal_eval(subSpectraLinksString)
        # Reassign the default line widths.
        if self._defaultLineWidthsRegionRecordWidget.text() != '':
            self.defaultLineWidthRegion = tuple(float(x) for x in self._defaultLineWidthsRegionRecordWidget.text().strip('()').split(','))
        else:
            self.defaultLineWidthRegion = (0.1, -0.1)
            self._defaultLineWidthsRegionRecordWidget.setText(str(self.defaultLineWidthRegion))
        if self._defaultLineWidthsRecordWidget.text() != '':
            try:
                self.defaultLineWidths = ast.literal_eval(self._defaultLineWidthsRecordWidget.text())
            except ValueError:
                self._openDefaultLineWidthDialog()
        # Update the profile tables.
        self.profileTableWidget.updateDf(self.profileTable.data)
        self._refreshSimplifiedProfileTable()
        self.simulationsInProfileWidget.updateDf(self.simulationsInProfileTable.data)
        self._restoreSumSpectraSignals()
        # Restore the links to the sum spectrum objects.
        for spectrumPid in self.sumSpectraLinks:
            spectrum = self.project.getByPid(spectrumPid)
            sumSpec = self.project.application.get(self.sumSpectraLinks[spectrumPid])
            subSpec = self.project.application.get(self.subSpectraLinks[spectrumPid])
            self.restoreSubAndSumLinks(spectrum, sumSpec, subSpec)
        # Re-establish the active simulations.
        simIds = json.loads(self._activeSimulationsRecordWidget.text())
        for index, row in self.simulationsInProfileTable.data.iterrows():
            simSpec = self.project.application.get(row['spectrum_pid'])
            simulatedSpectrumId = row['simulation_id']
            # Check if the simulation was recorded as active and open it if it was.
            if simulatedSpectrumId in simIds:
                fileName = row['file_name']
                simulatedSpectrum = self._restoreSimulatedSpectrumFromSimTable(simTableRow=row, simSpec=simSpec)
                tabFrame = self.tabFrameLinks[simulatedSpectrumId]
                simulatedSpectrum.simulationMetaData = row.drop('spectrum_pid')
                self._updateTabButtonsStatus(simulatedSpectrumId, tabFrame)
        self._refreshAllSumAndSubSpectra()
        for spectrumDisplay in self.displaysWidget.getDisplays():
            self._addInfiniteLinesToDisplay(spectrumDisplay)

    def _restoreSumSpectraSignals(self):
        with progressHandler(title='Loading',
                             maximum=len(self.profileTable.data),
                             text='Rebuilding Sum Spectra',
                             hideCancelButton=True) as progress:
            for index, row in self.profileTable.data.iterrows():
                # Check for the target simulation.
                # Get metabolite name by disassembling the simulated spectrum ID
                metaboliteName = row['substance'].split('.', 1)[0].removeprefix('SU:')
                # metaboliteName = '_'.join(row['simulated_spectrum'].lstrip('nef_nmr_spectrum_').split('_')[0:-1])
                simulatedSpectrumId = row['simulated_spectrum']
                fileData = self.caller.getFileData(metaboliteName)
                spectrum = self.project.getByPid(row['spectrum'])
                frequency = spectrum.spectrometerFrequencies[0]
                spectrumPid = spectrum.pid
                width = float(row['line_width']) / frequency
                try:
                    # Get the default file data
                    multiplets, signals, ssm = self.caller.getSimulationData(fileData, simulatedSpectrumId)
                    # Modify the signals based on the profile table content
                    for column in [column for column in self.profileTable.columns if column.startswith('multiplet') and column.endswith('center')]:
                        multipletId = int(column.lstrip('multiplet_').rstrip('_center'))
                        if multipletId not in multiplets.index:
                            continue
                        oldShift = multiplets.loc[multipletId]['center']
                        newShift = float(row[column])
                        diff = newShift - oldShift
                        multiplets.loc[multipletId, 'center'] = newShift
                        if ssm is not None:
                            for index in multiplets.loc[multipletId]['ssm_indices']:
                                ssm[index][index] = newShift
                        else:
                            signals.loc[signals['multiplet_id'] == multipletId, 'chemical_shift'] += diff
                    if ssm is not None:
                        signals = peakListFromSpinSystemMatrix(ssm, frequency, width=width)
                except Exception as es:
                    getLogger().warning(f'Could not load spectrum parameter data for simulation: {es}')
                    continue
                signals['width'] = width
                self._addToCurrentSignalsRecord(spectrumPid, simulatedSpectrumId, signals)
                self._addToBackupSignalsRecord(spectrumPid, simulatedSpectrumId, signals)
                progress.setValue(index)

    def _closeModule(self):
        """
        Re-implementation of closeModule function from CcpnModule to unregister notification.
        """
        # Check for any unsaved changes.
        dialog = None
        tabFrames = [self._specParamTabsWidget.widget(i) for i in range(self._specParamTabsWidget.count())]
        self._clearInfiniteLines()
        # Save the sum spectra links to the project internal parameters.
        self._saveLinksToInternal()
        if self.profileTable.data.empty:
            self.profileTable.delete()
        if self.simulationsInProfileTable.data.empty:
            self.simulationsInProfileTable.delete()
        self.spectrumGroupWidget.close()
        self.spectrumWidget.close()
        self.displaysWidget.close()
        super(ProfileByReferenceModule, self)._closeModule()

    def _saveLinksToInternal(self):
        sumLinks = json.dumps(self.sumSpectraLinks)
        subLinks = json.dumps(self.subSpectraLinks)
        self.project._setInternalParameter('sumSpectraLinks', sumLinks)
        self.project._setInternalParameter('subSpectraLinks', subLinks)

####################
# Context Managers #
####################

class SimulationSuppressor:
    """
    Context manager that prevents simulated spectra from updating line shapes.
    Good for speeding up processes that require multiple chemical shift changes at a time, such as reference offset.
    """
    def __init__(self, simulatedSpectrum):
        self.simulatedSpectrum = simulatedSpectrum

    def __enter__(self):
        self.simulatedSpectrum.update = False

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.simulatedSpectrum.update = True

def getNefDatabase():
    dialog = NefFileDialog(_useDirectoryOnly=True)
    dialog.exec_()
    while dialog.selectedFile() is not None and not any([file.endswith('.nef') for file in os.listdir(dialog.selectedFile())]):
        showWarning('Incompatible Directory',
                    'No NEF files were found in the chosen directory.')
        dialog.exec_()
    return dialog.selectedFile()

if __name__ == '__main__':
    from PyQt5 import QtGui, QtWidgets
    from ccpn.ui.gui.widgets.CcpnModuleArea import CcpnModuleArea


    moduleArea = CcpnModuleArea(mainWindow=None)
    module = ProfileByReferenceModule(mainWindow=None, name='My Module')
    moduleArea.addModule(module)
