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
__dateModified__ = "$dateModified: 2025-05-09 14:13:36 +0100 (Fri, May 09, 2025) $"
__version__ = "$Revision: 3.3.1 $"
__modifiedBy__ = "$modifiedBy: Ed Brooksbank $"
__dateModified__ = "$dateModified: 2025-09-08 18:38:36 +0100 (Mon, September 08, 2025) $"
__version__ = "$Revision: 3.3.3 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Morgan Hayward $"
__date__ = "$Date: 2023-05-26 13:40:33 +0000 (Fri, May 26, 2023) $"
#=========================================================================================
# Start of code
#=========================================================================================


import os, copy, json, pprint, math, shutil, pandas, operator
from abc import ABC
from collections import OrderedDict as OD
import statistics

import pandas as pd
import numpy as np
from math import log10
from ccpn.ui.gui.lib.Strip import Strip1d
from ccpn.util import Path
from ccpn.framework.Current import Strip
from PyQt5 import QtCore, QtGui, QtWidgets
from ccpn.ui.gui.modules.CcpnModule import CcpnModule
from ccpn.framework.lib.Plugin import Plugin
from ccpn.ui.gui.modules.PluginModule import PluginModule
from ccpn.ui.gui.guiSettings import getColours, DIVIDER
from ccpn.ui.gui.popups.Dialog import CcpnDialog
from ccpn.ui.gui.widgets.Widget import Widget
from ccpn.ui.gui.widgets.FileDialog import LineEditButtonDialog
from ccpn.ui.gui.widgets.Label import Label
from ccpn.ui.gui.widgets.DoubleSpinbox import DoubleSpinbox
from ccpn.ui.gui.widgets.LineEdit import LineEdit
from ccpn.ui.gui.widgets.TextEditor import TextEditor
from ccpn.ui.gui.widgets.DoubleSpinbox import DoubleSpinbox as DoubleSpinBox
from ccpn.ui.gui.widgets.Spinbox import Spinbox as SpinBox
from ccpn.ui.gui.widgets.RadioButtons import RadioButtons
from ccpn.ui.gui.widgets.Button import Button
from ccpn.ui.gui.widgets.ButtonList import ButtonList
from ccpn.ui.gui.widgets.FileDialog import TablesFileDialog
from ccpn.ui.gui.widgets.MessageDialog import showYesNoWarning, showWarning, showMessage, showYesNo, showOkCancel, showSaveDiscardCancel
from ccpn.ui.gui.widgets.ProjectTreeCheckBoxes import ProjectTreeCheckBoxes
from ccpn.ui.gui.widgets.CheckBox import CheckBox
from ccpn.ui.gui.widgets.PulldownList import PulldownList
from ccpn.ui.gui.widgets.Spacer import Spacer
from ccpn.ui.gui.widgets.ScrollArea import ScrollArea
from ccpn.ui.gui.widgets.Icon import Icon
from ccpn.ui.gui.widgets.Frame import Frame
from ccpn.ui.gui.widgets.MoreLessFrame import MoreLessFrame
from ccpn.ui.gui.widgets.FillBetweenRegions import FillBetweenRegions
from ccpn.ui.gui.widgets.HLine import LabeledHLine
from ccpn.ui.gui.widgets.Slider import Slider
from ccpn.ui.gui.widgets.table.Table import Table
from ccpn.ui.gui.widgets.table._TableModel import _TableModel
from ccpn.ui.gui.widgets.table._TableAdditions import TableMenuABC
from ccpn.ui.gui.widgets.FileDialog import NefFileDialog
from ccpn.ui.gui.widgets.MessageDialog import showInfo
from ccpn.ui.gui.widgets.Tabs import Tabs
from ccpn.ui.gui.widgets.Splitter import Splitter
from ccpn.ui.gui.widgets.SpeechBalloon import SpeechBalloon
from ccpn.ui.gui.widgets.Entry import Entry
from ccpn.ui.gui.widgets.Font import getFontHeight
from ccpn.ui.gui.widgets.ListWidget import ListWidget
from ccpn.ui.gui.widgets.FileDialog import LineButtonFileDialog
from ccpn.util.nef import GenericStarParser, StarIo
from ccpn.util.nef.GenericStarParser import SaveFrame, DataBlock, DataExtent, Loop, LoopRow
from ccpn.util.Logging import getLogger
from functools import partial
from ccpn.core.lib.ContextManagers import undoBlock, sidebarBlocking, rebuildSidebar, progressHandler
from ccpn.util.decorators import logCommand
from ccpn.core.lib.Notifiers import Notifier
from ccpn.core.lib.SpectrumLib import getNoiseEstimate
from ccpn.AnalysisMetabolomics.lib.testing.Functions.simulationTools import createSimulatedSpectrum, spectrumFromScratch, buildCcpnSubstance, buildCcpnSample, flatSpectrumFromSpectrum, restoreSimulationLink
from ccpn.AnalysisMetabolomics.lib.testing.Classes.NefDatabaseCaller import NefDatabaseCaller
from ccpn.AnalysisMetabolomics.lib.testing.Functions.LineshapeCreator import createLineshape
from ccpn._old_plugins.development.pluginAddons import _addRow, _addColumn, _addVerticalSpacer, _setWidth, _setWidgetProperties
from ccpn.util.Colour import hexToRgbRatio
from ccpn.ui.gui.widgets.SettingsWidgets import SpectrumDisplaySelectionWidget, SpectrumGroupSelectionWidget, ObjectSelectionWidget
from ccpn.ui.gui.widgets.CompoundBaseWidget import CompoundBaseWidget
from ccpn.ui.gui.widgets.CompoundWidgets import EntryPathCompoundWidget, CheckBoxCompoundWidget, SpinBoxCompoundWidget, DoubleSpinBoxCompoundWidget, ScientificSpinBoxCompoundWidget, ListCompoundWidget
from ccpn.core.SpectrumGroup import SpectrumGroup
from ccpn.core.Spectrum import Spectrum
from ccpn.core.DataTable import DataTable
from scipy import spatial, signal
from ccpn.util.Path import aPath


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
                showInfo('Info', 'ProfileByReference requires a Database Directory. Download location tbc.')
                self._closeModule()
            mainWindow.application.preferences.modules.profileByReference.databasePaths = databaseDirectoryPaths
        databaseDirectoryPaths = [databaseDirectoryPath for databaseDirectoryPath in databaseDirectoryPaths if aPath(databaseDirectoryPath).exists()]

        self.project = mainWindow.project
        self.current = mainWindow.current
        self.simulatedSpectra = OD()
        self.sumSpectraArrays = {} # Dict to store the component intensity arrays for the sum spectra.
        self.sumSpectra = OD()
        self.subSpectra = OD()
        self.expSpectrumGroups = []
        self.defaultLineWidths = {}
        self.defaultLineWidthRegion = (0.1, -0.1)
        self.profileTable = None
        self.simulationsInProfileTable = None
        self.activeRecordDataFrame = pd.DataFrame(data=None, columns=list(profileTableColumns)) # Data frame to store the data of active simulations. Has the same structure as profile table.
        self.unsavedChangesCoordinates = [] # List of tuples [(simulatedSpectrumId, spectrumId, columnTitle, substanceName)}
        self.firstCallStatus = True
        self.callBackSuppression = False
        self.spectrumWidgetCallbackSuppression = False # Context boolean to prevent new sum spectra from triggering the spectrumWidget callback.

        # Set up main tabs for the two halves of the module.
        self.mainTabsWidget = Tabs(self.mainWidget, setLayout=True, grid=(0, 0))
        self.scrollAreaLayout = Frame(None, setLayout=True)
        self.scrollArea = ScrollArea(self.mainTabsWidget, grid=(0, 0))
        self.scrollArea.setWidgetResizable(True)
        self.scrollArea.setWidget(self.scrollAreaLayout)
        self.scrollAreaLayout.setContentsMargins(20, 20, 20, 20)
        self.profileFrame = Frame(self.mainTabsWidget, setLayout=True)
        self.mainTabsWidget.addTab(self.scrollArea, 'Database References')
        self.mainTabsWidget.addTab(self.profileFrame, 'Profile Table')

        # setup database metabolite tables
        self.caller = NefDatabaseCaller(self.project, databaseDirectoryPaths)
        metabolites = self.caller.metaData
        # Settings widgets
        self._setSettingsWidgets(databaseDirectoryPaths)
        self._createNewProfileTable()
        self._createNewSimulationsInProfileTable()


        if 'DT:metabolites_table' not in [dataTable.pid for dataTable in self.project.dataTables]:
            self.metabolites = self.project.newDataTable(name='metabolites_table', data=metabolites)
        else:
            self.metabolites = self.project.application.get('DT:metabolites_table')

        grid = (0, 0)

        # Widget for selecting the spectra to overlay on
        mlf = MoreLessFrame(self.scrollAreaLayout,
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
        mlf = MoreLessFrame(self.scrollAreaLayout,
                            name='Simulation Selection',
                            grid=grid)
        self._selectionTableWidgets = mlf.contentsFrame
        tableSplitter = Splitter(horizontal=True, collapsible=False)
        self._selectionTableWidgets.getLayout().addWidget(tableSplitter)
        leftFrame = Widget(self.scrollAreaLayout,
                           setLayout=True,
                           grid=(0, 0))
        rightFrame = Widget(self.scrollAreaLayout,
                            setLayout=True,
                            grid=(0, 1))
        labelWidget = Label(leftFrame,
                            text='Substance',
                            grid=(0, 0))
        labelWidget = Label(rightFrame,
                            text='Simulations in Profile',
                            grid=(0, 0))
        # Metabolite table (click to select a metabolite/substance)
        df = self.metabolites.data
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
        mlf = MoreLessFrame(self.scrollAreaLayout,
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
        Spacer(self.scrollAreaLayout,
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
                         [Notifier.RENAME],
                         targetName='Spectrum',
                         onceOnly=True,
                         callback=self._specNameChange)
        self.setNotifier(self.project,
                         [Notifier.DELETE],
                         targetName='Spectrum',
                         onceOnly=True,
                         callback=self._spectrumDeleted)
        self.setNotifier(self.project,
                         [Notifier.RENAME],
                         targetName='SpectrumGroup',
                         onceOnly=True,
                         callback=self._specGroupNameChange)
        self.setNotifier(self.project,
                         [Notifier.CREATE],
                         targetName='SpectrumGroup',
                         onceOnly=True,
                         callback=self._specGroupCreated)
        self.setNotifier(self.project,
                         [Notifier.CHANGE],
                         targetName='SpectrumGroup',
                         onceOnly=True,
                         callback=self._specGroupChanged)
        self.setNotifier(self.project,
                         [Notifier.DELETE],
                         targetName='SpectrumGroup',
                         onceOnly=True,
                         callback=self._specGroupDeleted)
        self.setNotifier(self.project,
                         [Notifier.CREATE],
                         targetName='SpectrumDisplay',
                         onceOnly=True,
                         callback=self._displayCreated)
        self.setNotifier(self.project,
                         [Notifier.CREATE],
                         targetName='Strip',
                         onceOnly=True,
                         callback=self._stripCreated)
        self.setNotifier(self.project,
                         [Notifier.CREATE],
                         targetName='SpectrumView',
                         callback=self._spectrumViewCreated)
        self.setNotifier(self.project,
                         [Notifier.DELETE],
                         targetName='SpectrumDisplay',
                         onceOnly=True,
                         callback=self._displayDeleted)
        self.setNotifier(self.project,
                         [Notifier.DELETE],
                         targetName='Strip',
                         onceOnly=True,
                         callback=self._stripDeleted)
        self.setNotifier(self.project,
                         [Notifier.DELETE],
                         targetName='SpectrumView',
                         onceOnly=True,
                         callback=self._spectrumViewDeleted)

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
                                                               buttonCallback=self._databaseDirectoryWidgetChanged)
        for item in databaseDirectoryPaths:
            self.databaseDirectoryWidget.listWidget.addItem(item)
        # handle signals when the items in the databseDirectoryWidget have changed
        model = self.databaseDirectoryWidget.listWidget.model()
        model.rowsInserted.connect(self._databaseDirectoryWidgetChanged)
        model.rowsRemoved.connect(self._databaseDirectoryWidgetChanged)
        self.databaseDirectoryWidget.listWidget.cleared.connect(self._databaseDirectoryWidgetChanged)

        # Spectrum display selection.
        sGrid = _addRow(sGrid)
        displayText = [display.pid for display in self.mainWindow.spectrumDisplays]
        # texts = [defaultSpectrum.pid] if (defaultSpectrum and defaultSpectrum is not NO_STRIP) else ([ALL] + displayText)
        self.displaysWidget = SpectrumDisplaySelectionWidget(self.settingsWidget,
                                                             self.mainWindow,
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
        self._profileTablePidWidget = LineEdit(self.settingsWidget, None, hidden=True)
        self._profileTablePidWidget.hide()
        self._simulationsInProfileTablePidWidget = LineEdit(self.settingsWidget, None, hidden=True)
        self._simulationsInProfileTablePidWidget.hide()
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
        self.caller._setUpData(self.databaseDirectoryWidget.listWidget.getTexts())
        metabolites = self.caller.metaData
        self.metabolites = self.project.newDataTable(name='metabolites_table', data=metabolites)
        self._resetMetaboliteTable()
        self.mainWindow.application.preferences.modules.profileByReference.databasePaths = self.databaseDirectoryWidget.listWidget.getTexts()

    def _displayWidgetChanged(self, data=None):
        """Handle adding/removing items from display selection
        """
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
        # Return if no table is selected or the same as the current is selected.
        if self.profileTableSelectionWidget.text == '< Select >' or self.profileTable == profileTable:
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
        self._refreshSimplifiedResultsTable()
        # Reset the module variables.
        for key in self.simulatedSpectra.keys():
            self.simulatedSpectra[key].spectrum.delete()
            self.simulatedSpectra.pop(key)
        self._createNewSimulationsInProfileTable()
        # Execute the load process
        repRealSpec = None
        for index, row in self.profileTable.data.iterrows():
            realSpec = self.project.application.get(row['spectrum'])
            # Create a representative real spectrum
            # This will typically make a better recovery because PBR uses the first spectrum this way by default.
            if not repRealSpec:
                representativeRealSpec = realSpec
            # Stop the sidebar from building and generate sum spectra if they are not already present.
            # Create a sum spectrum if not already made.
            with rebuildSidebar():
                # if realSpec.pid not in self.defaultLineWidths.keys():
                #     defaultLineWidth = self.defaultLineWidths[expSpec.pid]
                #     self.defaultLineWidths[expSpec.pid] = defaultLineWidth
                #     self._updateTemporaryProfileValue(expSpec.pid, simId, 'line_width', defaultLineWidth)
                if realSpec.pid not in self.sumSpectra.keys():
                    self._createSumandSubSpectrum(realSpec)
            # Create the simulated spectrum if not already made.
            if row['simulated_spectrum'] not in self.simulatedSpectra.keys():
                metaboliteName = row['substance'].removesuffix('.metabolite').removeprefix('SU:')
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
                                              'simulation_id': 'pure_unknown_substance',
                                              'sample_name': 'pure_unknown_substance'
                                              })
                # Create a simulation.
                with rebuildSidebar():
                    simulatedSpectrum = self._setupSimulatedSpectrum(row['simulated_spectrum'], f'{metaboliteName}.nef', None, representativeRealSpec)
                    if simulatedSpectrum is None:
                        continue
                self.simulatedSpectra[row['simulated_spectrum']] = simulatedSpectrum
                tableData['spectrum_pid'] = simulatedSpectrum.spectrum.pid
                self.simulationsInProfileTable.data.loc[len(self.simulationsInProfileTable.data)] = tableData.iloc[0]
                self.simulationsInProfileWidget.updateDf(self.simulationsInProfileTable.data)
            else:
                simulatedSpectrum = self.simulatedSpectra[row['simulated_spectrum']]

            # Re-create the simulation line.
            simulatedSpectrum.spectrum.scale = 10 ** row['intensity']
            simulatedSpectrum.setReferenceOffset(row['reference_offset'])
            simulatedSpectrum.setGlobalWidthScale(row['line_width'])
            for index, multiplet in simulatedSpectrum.multiplets.iterrows():
                simulatedSpectrum.moveMultiplet(index, row[f'multiplet_{index}_center'])
            self.sumSpectraArrays[row['spectrum']][row['simulated_spectrum']] = simulatedSpectrum.spectrum.intensities
        # Final actions.
        self._refreshAllSumSpectra()
        self.simulatedSpectra = OD()
        # Save the arrays to internal.
        self._saveArraysToInternal()

    def _openDefaultLineWidthDialog(self):
        dialog = DefaultWidthPopup(self, parent=self.mainWindow)
        dialog.exec()

    def _browseForDatabase(self):
        databaseDirectoryPath = getNefDatabase()
        if databaseDirectoryPath is None:
            return
        self.databaseLocationLineEdit.setText(databaseDirectoryPath)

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
        Creates a dialog if there are unsaved changes in the tab.
        """
        tabFrame = self._specParamTabsWidget.widget(index)
        dialog = None
        # Check if there are any unsaved changes.
        if any(tabFrame.unsavedChanges.values()):
            dialog = showSaveDiscardCancel(title=f'Unsaved Changes for {tabFrame.simulatedSpectrum.spectrum.id}, for spectra: {list(tabFrame.unsavedChanges.keys())}',
                                           message='Do you want to commit changes to the profile table?')
            if dialog is None:
                return
        self._closeTabAction(dialog, tabFrame, index)
        if self._specParamTabsWidget.count() == 0:
            self._specParamButtonsWidget.hide()

    def _closeTabAction(self, saveChanges, tabFrame, tabIndex):
        """
        Action for closing a simulation tab.
        If the tab has a record of unsaved changes, a show save, discard, cancel dialog is produced:
        Save -      Calls save tab to profile. Adds the simulation line to the sum spectrum stored line.
        Cancel -    Method returns with no further action.
        Discard -   Sets temporary record to match the profile table for this substance.
                    Can be None (aka removed from temp record) in the case of a new and unsaved simulation.
        Removes any unused infinite lines.
        Updates the active sim record; for module restoration.
        """
        # If save is selected.
        if saveChanges:
            self._saveAll(tabFrame)
        # If discard is selected.
        if not saveChanges:
            # Update the baseline of the sum spectra if the closed tab was saved.
            if tabFrame.simulatedSpectrumId in self.profileTable.data['simulated_spectrum'].to_list():
                self._revert(tabFrame, 'all')
            else:
                self._removeFromAllSpectraArraysRecord(tabFrame.simulatedSpectrumId)
            self._refreshAllSumSpectra()
        # Remove the lines from the active record data frame
        self.activeRecordDataFrame = self.activeRecordDataFrame.drop(self.activeRecordDataFrame.loc[self.activeRecordDataFrame['simulated_spectrum'] == tabFrame.simulatedSpectrumId].index)
        # Clean up records of the simulation.
        self.simulatedSpectra.pop(tabFrame.simulatedSpectrumId)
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
        self._activeSimulationsRecordWidget.setText(json.dumps([self._specParamTabsWidget.widget(i).simulatedSpectrumId for i in range(self._specParamTabsWidget.count())]))
        tabFrame.deleteLater()

    def _spectrumGroupWidgetChanged(self):
        """
        Callback for the spectrum group widget in settings.
        """
        # Suppress spectrumWidget callback until this method is done.
        # This is apparently necessary to stop the spectrumWidget callback in Windows OS.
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
                        for tab in self._specParamTabsWidget.tabs:
                            simulatedSpectrum = tab.simulatedSpectrum
                            scaleValue = self._getSpectrumToSimulationScaleEstimate(spectrum, simulatedSpectrum)
                            # Add the arrays to the record if there was no previous sum spectrum.
                            if len(self.activeRecordDataFrame.loc[(self.activeRecordDataFrame['spectrum'] == spectrum.pid) & (self.activeRecordDataFrame['simulated_spectrum'] == tab.simulatedSpectrumId)]) == 0:
                                initialWidth = simulatedSpectrum.widthScale
                                initialScale = simulatedSpectrum.spectrum.scale
                                simulatedSpectrum.widthScale = self.defaultLineWidths[spectrum.pid]
                                simulatedSpectrum.setSpectrumLineshape()
                                simulatedSpectrum.spectrum.scale = 10**(scaleValue)
                                self._addToArraysRecord(spectrum.pid, tab.simulatedSpectrumId)
                                # Add a value to the unsavedChanges dict
                                tab.unsavedChanges[spectrum.pid] = True
                                # Add the intensities to the current record
                                tab.currentIntensities[spectrum.pid] = simulatedSpectrum.spectrum.intensities
                                # Establish the backup intensities.
                                tab.backupIntensities[spectrum.pid] = simulatedSpectrum.spectrum.intensities
                                simulatedSpectrum.widthScale = initialWidth
                                simulatedSpectrum.setSpectrumLineshape()
                                simulatedSpectrum.spectrum.scale = initialScale
                                # Add the appropriate values to the active record data frame
                                self._addToActiveRecordDataFrame(tab, spectrum.pid, scaleValue, float(tab.simulatedSpectrum.referenceOffset), self.defaultLineWidths[spectrum.pid])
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
        self._setTabGuiToSelectedSpectrum()
        # Set the tooltips for the tabFrames.
        tabFrames = [self._specParamTabsWidget.widget(i) for i in range(self._specParamTabsWidget.count())]
        for tabFrame in tabFrames:
            tabFrame.commitFocusedButton.setToolTip(f'Commit the profile changes for {str(self.spectrumWidget.getSpectra())} for this substance')
            tabFrame.revertFocusedButton.setToolTip(f'Revert the profile changes for {str(self.spectrumWidget.getSpectra())} for this substance')
            tabFrame.fitSubstanceButton.setToolTip(f'Fit all multiplets of this substance for {str(self.spectrumWidget.getSpectra())}')
            self._fitAllSimulationsButton.setToolTip(f'Fit all active simulations for {str(self.spectrumWidget.getSpectra())}')
            self._updateTabButtonsStatus(tabFrame)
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

    def _setTabGuiToSelectedSpectrum(self):
        """
        Sets the GUI of the current tabs to match the values in the profile table for the currently focussed spectra.
        Also sets the simulated spectra to the record state.
        """
        if len(self.spectrumWidget.getSpectra()) < 1:
            return
        # Todo: add a warning mechanism to warn users if any of the values for the simulations are different.
        self.callBackSuppression = True
        # Widgets have to be set to a singular value, so we pick the first if there are multiple.
        focusedSpectrum = self.spectrumWidget.getSpectra()[0]
        for tab in self._specParamTabsWidget.tabs:
            line = self.activeRecordDataFrame.loc[(self.activeRecordDataFrame['simulated_spectrum'] == tab.simulatedSpectrumId) & (self.activeRecordDataFrame['spectrum'] == focusedSpectrum.pid)].iloc[0]
            tab.scaleWidget.setValue(line['intensity'])
            tab.simulatedSpectrum.spectrum.scale = 10**line['intensity']
            tab.referenceOffsetWidget.setValue(line['reference_offset'])
            tab.simulatedSpectrum.referenceOffset = line['reference_offset']
            tab.widthWidget.setValue(line['line_width'])
            tab.simulatedSpectrum.widthScale = line['line_width']
            # Set the multiplet spinBoxes
            for spinBoxKey in tab.spinBoxes.keys():
                tab.spinBoxes[spinBoxKey].setValue(line[spinBoxKey])
                spinBoxNum = spinBoxKey.split('_')[1]
                tab.simulatedSpectrum.moveMultiplet(int(spinBoxNum), line[spinBoxKey], setLineshape=False)
                # Set the infiniteLines
                for lineKey in [lineKey for lineKey in list(tab.infiniteLines.keys()) if lineKey.endswith(spinBoxNum)]:
                    tab.infiniteLines[lineKey].setValue(line[spinBoxKey])
            tab.simulatedSpectrum.setSpectrumLineshape()
        self.callBackSuppression = False

    def _findMetaboliteFromChemicalShift(self):
        peaksData = self.caller.peaksDataDict
        center = self.peakFinderWidget._widgets[1].value()
        range = self.peakFinderWidget._widgets[3].value()
        metaboliteNames = list(set([key for key in peaksData.keys() if np.any(np.where((np.array(peaksData[key]) < center + range) & (np.array(peaksData[key]) > center - range)))]))
        metaboliteNames.sort()
        self.metabolitesTableWidget.updateDf(self.metabolites.data.loc[metaboliteNames])

    def _resetMetaboliteTable(self):
        self.metabolitesTableWidget.updateDf(self.metabolites.data)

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
                                      'simulation_id'              : 'pure_unknown_substance',
                                      'sample_name'                : 'pure_unknown_substance'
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
                                  'simulation_id'              : 'pure_unknown_substance',
                                  'sample_name'                : 'pure_unknown_substance'
                                  }, index=[0])
        self.simulationTableWidget.updateDf(tableData)
        data = {value: None for value in self.metabolites.data.columns}
        data['name'] = self.metaboliteName
        self.metaboliteData = pd.DataFrame(data, columns=self.metabolites.data.columns, index=[len(self.metabolites.data)])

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

        # Read from the table row.
        simId = selectedRow['simulation_id'].iloc[0]
        fileName = selectedRow['file_name'].iloc[0]
        origin = selectedRow['simulation_origin'].iloc[0]
        simulationType = selectedRow['simulation_type'].iloc[0]
        sampleId = selectedRow["sample_name"].iloc[0]

        # Check if the tab is already open and return if it is.
        if simId in [self._specParamTabsWidget.widget(i).simulatedSpectrumId for i in range(self._specParamTabsWidget.count())] or len(selectedRow) == 0:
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
            if simId not in self.simulationsInProfileTable.data['simulation_id'].tolist():
                tabFrame = self._createNewSimulatedSpectrum(simId, selectedRow)
            else:
                simSpec = self.project.application.get(self.simulationsInProfileTable.data.loc[self.simulationsInProfileTable.data['simulation_id'] == simId, 'spectrum_pid'].tolist()[0])
                tabFrame = self._restoreSimulatedSpectrumFromSimTable(simId, fileName, simSpec)
                self._displayWidgetChanged()
            # Return here if there is an error in loading the simulation.
            if tabFrame is None:
                return
            # Add the new spectra to the active displays
            for display in self.displaysWidget.getDisplays():
                display.displaySpectrum(spectrum=tabFrame.simulatedSpectrum.spectrum)
            # Store the metaData of the active simulation.
            tabFrame.simulationMetaData = selectedRow.iloc[0]
            # Apply the new changes to the sum and sub spectra.
            self._refreshAllSumSpectra()
            self._specParamButtonsWidget.show()

    def _createNewSimulatedSpectrum(self, spectrumId, simTableRow):
        """Generate a new simulated spectrum."""
        fileName = simTableRow['file_name'].iloc[0]
        simulatedSpectrum = self._setupSimulatedSpectrum(spectrumId, fileName)
        if simulatedSpectrum is None:
            return None
        tabFrame = self._setUpSimulationTab(spectrumId, simulatedSpectrum, 'database')
        # self._addToAllSpectraArrayRecords(tabFrame.simulatedSpectrumId)
        # Add the intensities to the current intensities record.
        # Add data to the temporary data frame.
        # Saves for all the possible spectra in the group
        spectra = list(dict.fromkeys([spectrum for sg in self.spectrumGroupWidget.getSpectrumGroups() for spectrum in sg.spectra]))
        for spectrum in spectra:
            # Set the width and scale to the appropriate value and then add to the spectra array records.
            spectrumPid = spectrum.pid
            simulatedSpectrum.widthScale = self.defaultLineWidths[spectrumPid]
            scaleValue = self._getSpectrumToSimulationScaleEstimate(spectrum, simulatedSpectrum)
            simulatedSpectrum.spectrum.scale = 10**(scaleValue)
            simulatedSpectrum.setSpectrumLineshape()
            self._addToArraysRecord(spectrumPid, tabFrame.simulatedSpectrumId)
            # Add the intensities to the current record
            tabFrame.currentIntensities[spectrumPid] = simulatedSpectrum.spectrum.intensities
            # Establish the backup intensities.
            tabFrame.backupIntensities[spectrumPid] = simulatedSpectrum.spectrum.intensities
            # Add the appropriate values to the active record data frame
            self._addToActiveRecordDataFrame(tabFrame, spectrumPid, scaleValue, float(tabFrame.simulatedSpectrum.referenceOffset), self.defaultLineWidths[spectrumPid])
        simulatedSpectrum.widthScale = self.defaultLineWidths[spectra[0].pid]
        simulatedSpectrum.setSpectrumLineshape()
        # if origin != 'unknown_substance':  # Decision to either generate multiplet widgets or unknown signal widgets.
        #     for index, multipletId in enumerate(simulatedSpectrum.multiplets.index):
        #         self._createMultipletWidgets(tabFrame, index + 1, multipletId, 'database')
        # else:
        #     pass
        return tabFrame

    def _addToActiveRecordDataFrame(self, tabFrame, spectrumPid, scaleValue, referenceOffset, lineWidth, comment=None):
        data = {'simulated_spectrum': tabFrame.databaseId,
                'origin'            : tabFrame.origin,
                'spectrum'          : spectrumPid,
                'spectrum_groups'   : [sg.pid for sg in self.project.application.get(spectrumPid).spectrumGroups],
                'substance'         : tabFrame.substance.pid,
                'intensity'         : scaleValue,
                'reference_offset'  : referenceOffset,
                'line_width'        : lineWidth,
                'comment'           : None}
        # Control the variable number of multiplet columns in the temp df.
        for i, multiplet in tabFrame.simulatedSpectrum.multiplets.iterrows():
            if f'multiplet_{i}_center' not in self.activeRecordDataFrame.columns:
                self.activeRecordDataFrame[f'multiplet_{i}_center'] = None
            if f'multiplet_{i}_width' not in self.activeRecordDataFrame.columns:
                self.activeRecordDataFrame[f'multiplet_{i}_width'] = None
            # Add the default values or values from the profile table
            if self.profileTable is None:
                data[f'multiplet_{i}_center'] = multiplet['center']
            elif len(self.profileTable.data.loc[(self.profileTable.data['simulated_spectrum'] == tabFrame.simulatedSpectrumId) & (self.profileTable.data['spectrum'] == spectrumPid)]) > 0:
                data[f'multiplet_{i}_center'] = self.profileTable.data.loc[(self.profileTable.data['simulated_spectrum'] == tabFrame.simulatedSpectrumId) & (self.profileTable.data['spectrum'] == spectrumPid)][f'multiplet_{i}_center'].iloc[0]
            else:
                data[f'multiplet_{i}_center'] = multiplet['center']
        self.activeRecordDataFrame = self.activeRecordDataFrame.reset_index(drop=True)
        self.activeRecordDataFrame.loc[len(self.activeRecordDataFrame)] = data

    def _setAllBackupIntensitiesToCurrent(self, tabFrame):
        """Method to update the backup intensities record when the tab is SAVED."""
        for spectrumPid in tabFrame.backupIntensities:
            self._setBackupIntensitiesToCurrent(tabFrame, spectrumPid)

    def _setBackupIntensitiesToCurrent(self, tabFrame, spectrumPid):
        """Update a single backup intensities record to the current state. Occurs in a save action."""
        tabFrame.backupIntensities[spectrumPid] = tabFrame.currentIntensities[spectrumPid]

    def _setAllCurrentIntensitiesToBackup(self, tabFrame):
        """Method to update the current intensities record when the tab is REVERTED."""
        for spectrumPid in tabFrame.currentIntensities:
            self._setCurrentIntensitiesToBackup(tabFrame, spectrumPid)

    def _setCurrentIntensitiesToBackup(self, tabFrame, spectrumPid):
        """Update a single current intensities record to the backup state. Occurs in a revert action."""
        tabFrame.currentIntensities[spectrumPid] = tabFrame.backupIntensities[spectrumPid]

    def _restoreSimulatedSpectrumFromSimTable(self, simId, fileName, simSpec=None, restore=True):
        """Recreate the simulated spectrum from its record in the simulationsInProfileTable."""
        # Create a simulation.
        simulatedSpectrum = self._setupSimulatedSpectrum(simId=simId, fileName=fileName, simSpec=simSpec, expSpec=None)
        if simulatedSpectrum is None:
            return None
        # Set up the tab.
        tabFrame = self._setUpSimulationTab(simId, simulatedSpectrum, 'database', restore=restore)
        for spectrum in self.spectrumGroupWidget.getSpectra():
            # Add the intensities to the current record appropriately for each focused spectrum.
            if simId in self.sumSpectraArrays[spectrum.pid].keys():
                tabFrame.currentIntensities[spectrum.pid] = self.sumSpectraArrays[spectrum.pid][simId]
            else:
                simulatedSpectrum = tabFrame.simulatedSpectrum
                initialWidth = simulatedSpectrum.widthScale
                initialScale = simulatedSpectrum.spectrum.scale
                scaleValue = self._getSpectrumToSimulationScaleEstimate(spectrum, simulatedSpectrum)
                simulatedSpectrum.widthScale = self.defaultLineWidths[spectrum.pid]
                simulatedSpectrum.setSpectrumLineshape()
                simulatedSpectrum.spectrum.scale = 10**(scaleValue)
                self._addToArraysRecord(spectrum.pid, tabFrame.simulatedSpectrumId)
                # Add the intensities to the current record
                tabFrame.currentIntensities[spectrum.pid] = simulatedSpectrum.spectrum.intensities
                # Establish the backup intensities.
                tabFrame.backupIntensities[spectrum.pid] = simulatedSpectrum.spectrum.intensities
                # Add the appropriate values to the active record data frame
                self._addToActiveRecordDataFrame(tabFrame, spectrum.pid, scaleValue, float(tabFrame.simulatedSpectrum.referenceOffset), self.defaultLineWidths[spectrum.pid])
                simulatedSpectrum.widthScale = initialWidth
                simulatedSpectrum.setSpectrumLineshape()
                simulatedSpectrum.spectrum.scale = initialScale
                self._refreshSumAndSubSpectrum(spectrum)

            # Establish the backup intensities.
            tabFrame.backupIntensities[spectrum.pid] = tabFrame.currentIntensities[spectrum.pid]
            # Add values to the activeRecordDataFrame
            if len(self.profileTable.data.loc[(self.profileTable.data['simulated_spectrum'] == tabFrame.simulatedSpectrumId) & (self.profileTable.data['spectrum'] == spectrum.pid)]) > 0:
                scaleValue = self.profileTable.data.loc[(self.profileTable.data['simulated_spectrum'] == tabFrame.simulatedSpectrumId) & (self.profileTable.data['spectrum'] == spectrum.pid)]['intensity'].iloc[0]
                referenceOffset = self.profileTable.data.loc[(self.profileTable.data['simulated_spectrum'] == tabFrame.simulatedSpectrumId) & (self.profileTable.data['spectrum'] == spectrum.pid)]['reference_offset'].iloc[0]
                lineWidth = self.profileTable.data.loc[(self.profileTable.data['simulated_spectrum'] == tabFrame.simulatedSpectrumId) & (self.profileTable.data['spectrum'] == spectrum.pid)]['line_width'].iloc[0]
                tabFrame.unsavedChanges[spectrum.pid] = False
            else:
                scaleValue = self._getSpectrumToSimulationScaleEstimate(spectrum, simulatedSpectrum)
                referenceOffset = float(tabFrame.simulatedSpectrum.referenceOffset)
                lineWidth = self.defaultLineWidths[spectrum.pid]
                tabFrame.unsavedChanges[spectrum.pid] = True
            self._addToActiveRecordDataFrame(tabFrame=tabFrame,
                                             spectrumPid=spectrum.pid,
                                             scaleValue=scaleValue,
                                             referenceOffset=referenceOffset,
                                             lineWidth=lineWidth)
        # Restore the simulated spectrum to an appropriate shape, aka the first spectrum in the focused spectra.
        if len(self.spectrumWidget.getSpectra()) > 0:
            realSpecPid = self.spectrumWidget.getSpectra()[0].pid
            if not self.profileTable.data.loc[(self.profileTable.data['simulated_spectrum'] == simId) & (self.profileTable.data['spectrum'] == realSpecPid)].empty:
                dfLine = self.profileTable.data.loc[(self.profileTable.data['simulated_spectrum'] == simId) & (self.profileTable.data['spectrum'] == realSpecPid)].iloc[0]
                simulatedSpectrum.spectrum.scale = 10 ** dfLine['intensity']
                simulatedSpectrum.setReferenceOffset(dfLine['reference_offset'])
                simulatedSpectrum.setGlobalWidthScale(dfLine['line_width'])
                for index, multiplet in simulatedSpectrum.multiplets.iterrows():
                    simulatedSpectrum.moveMultiplet(index, dfLine[f'multiplet_{index}_center'])
            else:
                scaleValue = self._getSpectrumToSimulationScaleEstimate(spectrum, simulatedSpectrum)
                simulatedSpectrum.setGlobalWidthScale(self.defaultLineWidths[spectrum.pid])
                simulatedSpectrum.setReferenceOffset(self.defaultReferenceOffsetWidget.getValue())
                simulatedSpectrum.setSpectrumLineshape()
                simulatedSpectrum.spectrum.scale = 10**(scaleValue)
                self._addToArraysRecord(spectrum.pid, tabFrame.simulatedSpectrumId)
        for spectrum in self.spectrumWidget.getSpectra():
            self._refreshSumAndSubSpectrum(spectrum)
        self._updateTabButtonsStatus(tabFrame)
        return tabFrame

    def _getSpectrumLineWidth(self, expSpec, region=(0.05, -0.05)):
        maxIndex = (np.abs(expSpec.positions - region[0])).argmin()
        minIndex = (np.abs(expSpec.positions - region[1])).argmin()
        refSlice = expSpec.intensities[maxIndex:minIndex]
        refIndex = refSlice.argmax()
        widthPoints = signal.peak_widths(refSlice, [refIndex], 0.5)[0][0]
        widthHz = round(widthPoints * expSpec.ppmPerPoints[0] * expSpec.spectrometerFrequencies[0], 2)
        return widthHz

    def _setupSimulatedSpectrum(self, simId, fileName, simSpec=None, expSpec=None):
        """Method to create the simulation and all the necessary Analysis objects, including substances and samples."""
        if expSpec is None and len(self.spectrumGroupWidget.getSpectra()) > 0:
            expSpec = self.spectrumGroupWidget.getSpectra()[0]
        elif len(self.spectrumGroupWidget.getSpectra()) < 0:
            getLogger().warning(f'Simulated spectrum could not be created: No spectra in selected groups.')
            return

        metaboliteName = fileName.removesuffix('.nef')
        if simId.startswith('pure_unknown'):
            origin = 'unknown_substance'
        else:
            origin = 'database'
            sampleId = f'pure_{metaboliteName}'
        frequency = round(self.spectrumGroupWidget.getSpectra()[0].spectrometerFrequencies[0] / 10) * 10
        if origin != 'unknown_substance':  # Generate a new simulation from the database if it is not an unknown substance.
            # Series of try-except blocks to properly handle errors in reading from the database.
            # Read the file.
            fileData = self.caller.getFileData(metaboliteName)
            if fileData is None:
                return None
            # Check for the target simulation.
            try:
                multiplets, signals, ssm = self.caller.getSimulationData(fileData, simId)
            except Exception as es:
                getLogger().warning(f'Could not load spectrum parameter data for simulation: {es}')
                return None
            # Make the substance object.
            try:
                self.substance = self.caller.nefReader.load_ccpn_substance(self.project, fileData[f'ccpn_substance_{metaboliteName}.metabolite'])
            except Exception as es:
                getLogger().warning(f'Could not load substance data for simulation: {es}')
                return None
            # Make the sample object.
            try:
                self.sample = self.caller.nefReader.load_ccpn_sample(self.project, fileData[f'ccpn_sample_{sampleId}'])
            except Exception as es:
                getLogger().warning(f'Could not load sample data for simulation: {es}')
                return None
            simulationType = fileData[simId]['ccpn_spectrum_type']
            if simulationType != 'spin_system' and origin != 'unknown_substance':
                frequency = round(float(fileData[simId]['nef_spectrum_dimension'].data[0]['spectrometer_frequency']) / 10) * 10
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
                                                        spectrum=simSpec)
            self.substance.referenceSpectra = (simulatedSpectrum.spectrum,)
            self.sample.spectra = (simulatedSpectrum.spectrum,)
            # Todo: improve assignment of sample-spectra-substance, but not by ceating a sample component as below. This makes a new substance object.
            # sampleComponent = self.sample.newSampleComponent(name=name,
            #                                                  labelling='metabolite',
            #                                                  role='Compound',
            #                                                  concentrationUnit=None,
            #                                                  concentration=None)
            if simulationType == 'spin_system':
                simulatedSpectrum.setFrequency(frequency)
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
        self.simulatedSpectra[simId] = simulatedSpectrum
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
        # self._refreshAllSumSpectra()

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
        # self._refreshAllSumSpectra()
        pass

    def _saveProfile(self):
        """Confirms the changes of the profile by saving all the tabs current statuses.
        Currently not in use."""
        # Check if the record already exists in the table.
        for tabFrame in [self._specParamTabsWidget.widget(i) for i in range(self._specParamTabsWidget.count())]:
            self._saveTabToProfile(tabFrame)

    def _saveFocused(self, tabFrame):
        """Save any changes related to the focused biosample spectra of the tab."""
        self._checkActiveRecordDataFrame()
        for spectrum in self.spectrumWidget.getSpectra():
            if tabFrame.unsavedChanges[spectrum.pid]:
                self._saveToProfile(tabFrame, spectrum.pid)
                self._setBackupIntensitiesToCurrent(tabFrame, spectrum.pid)
        self._consolidateSave(tabFrame)
        self._updateTabButtonsStatus(tabFrame)
        # Remove unsavedChanges coordinates and recolour the profile tables.
        focusedSpectraPids = [spectrum.pid for spectrum in self.spectrumWidget.getSpectra()]
        for coordinate in [coordinate for coordinate in self.unsavedChangesCoordinates if coordinate[0] == tabFrame.simulatedSpectrumId and coordinate[1] in focusedSpectraPids]:
            self.unsavedChangesCoordinates.pop(self.unsavedChangesCoordinates.index(coordinate))
        self._colourProfileTables()

    def _saveAll(self, tabFrame):
        """Save any changes related to all biosample spectra of the tab."""
        self._checkActiveRecordDataFrame()
        for spectrum in self.spectrumGroupWidget.getSpectra():
            if tabFrame.unsavedChanges[spectrum.pid]:
                self._saveToProfile(tabFrame, spectrum.pid)
                self._setBackupIntensitiesToCurrent(tabFrame, spectrum.pid)
        self._consolidateSave(tabFrame)
        self._updateTabButtonsStatus(tabFrame)
        # Remove unsavedChanges coordinates and recolour the profile tables.
        spectraPids = [spectrum.pid for spectrum in self.spectrumGroupWidget.getSpectra()]
        for coordinate in [coordinate for coordinate in self.unsavedChangesCoordinates if coordinate[0] == tabFrame.simulatedSpectrumId]:
            self.unsavedChangesCoordinates.pop(self.unsavedChangesCoordinates.index(coordinate))
        self._colourProfileTables()

    def _commitEverything(self):
        for tabFrame in self._specParamTabsWidget.tabs:
            self._saveAll(tabFrame)

    def _checkActiveRecordDataFrame(self):
        """Checks the active record data frame and adds any missing rows."""
        for spectrum in self.spectrumGroupWidget.getSpectra():
            for tabFrame in self._specParamTabsWidget.tabs:
                if self.activeRecordDataFrame.loc[(self.activeRecordDataFrame['simulated_spectrum'] == tabFrame.simulatedSpectrumId) & (self.activeRecordDataFrame['spectrum'] == spectrum.pid)].empty:
                    self._addToActiveRecordDataFrame(tabFrame,
                                                     spectrum.pid,
                                                     scaleValue=math.log10(tabFrame.simulatedSpectrum.spectrum.scale),
                                                     referenceOffset=float(tabFrame.simulatedSpectrum.referenceOffset),
                                                     lineWidth=tabFrame.simulatedSpectrum.widthScale)


    def _saveToProfile(self, tabFrame, spectrumPid):
        """Method for saving a row from the active profile table into the static profile table."""
        # Initial creation of the profile table is here. This could be made earlier but is not inappropriate here.
        if self.profileTable is None:
            self._createNewProfileTable()
        # Add any new columns to the profile table.
        for i, multiplet in tabFrame.simulatedSpectrum.multiplets.iterrows():
            if f'multiplet_{i}_center' not in self.profileTable.data.columns:
                self.profileTable.data[f'multiplet_{i}_center'] = None
                self.profileTable.data[f'multiplet_{i}_center'] = self.profileTable.data[f'multiplet_{i}_center'].astype(np.float32)
            if f'multiplet_{i}_width' not in self.profileTable.data.columns:
                self.profileTable.data[f'multiplet_{i}_width'] = None
                self.profileTable.data[f'multiplet_{i}_width'] = self.profileTable.data[f'multiplet_{i}_width'].astype(np.float32)
        # Check if the simulation already has a row in the profile table. Get the index for where to save the data.
        if len(self.profileTable.data.loc[(self.profileTable.data['spectrum'] == spectrumPid) & (self.profileTable.data['simulated_spectrum'] == tabFrame.databaseId)]) > 0:
            index = self.profileTable.data.loc[(self.profileTable.data['spectrum'] == spectrumPid) & (self.profileTable.data['simulated_spectrum'] == tabFrame.databaseId)].index.tolist()[0]
        else:
            index = len(self.profileTable.data)
        data = self.activeRecordDataFrame.loc[(self.activeRecordDataFrame['spectrum'] == spectrumPid) & (self.activeRecordDataFrame['simulated_spectrum'] == tabFrame.databaseId)].iloc[0]
        self.profileTable.data.loc[index] = data
        tabFrame.unsavedChanges[spectrumPid] = False

    def _consolidateSave(self, tabFrame):
        """Method that contains the follow-up processes upon saving a fit."""
        # Update the widget data.
        self.profileTableWidget.updateDf(self.profileTable.data)
        # Add a line to the Simulations in Profile table to allow easy simulation recovery, if not already present.
        simTableRow = tabFrame.simulationMetaData
        if simTableRow['simulation_id'] not in list(self.simulationsInProfileTable.data['simulation_id']):
            simTableRow['spectrum_pid'] = tabFrame.simulatedSpectrum.spectrum.pid
            self.simulationsInProfileTable.data.loc[len(self.simulationsInProfileTable.data)] = simTableRow
            self.simulationsInProfileWidget.updateDf(self.simulationsInProfileTable.data)
        # Derive the simplified profile table from the advanced profile table.
        self._refreshSimplifiedResultsTable()
        # Save the arrays to internal.
        self._saveArraysToInternal()

    def _removeRecordFromProfile(self, spectrumPid, simulationId, removeSpectrum=False):
        """Action to remove a record (aka a single cell from the simplified profile table) from the profile."""
        indices = self.profileTable.data.loc[(self.profileTable.data['simulated_spectrum'] == simulationId) & (self.profileTable.data['spectrum'] == spectrumPid)].index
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
        self._refreshSimplifiedResultsTable()
        # Set saved statuses if active. Otherwise, remove from the sum spectra.
        tabFrames = [self._specParamTabsWidget.widget(i) for i in range(self._specParamTabsWidget.count()) if self._specParamTabsWidget.widget(i).simulatedSpectrumId == simulationId]
        # Refresh the profile tables colourings.
        self._colourProfileTables()
        if len(tabFrames) > 0:
            tabFrames[0].unsavedChanges[spectrumPid] = True
            # Update the tab buttons.
            self._updateTabButtonsStatus(tabFrames[0])
        else:
            self.sumSpectraArrays[spectrumPid].pop(simulationId)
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
                self.sumSpectraArrays.pop(spectrumPid)
                # Remove the values from the temporary data frame.
                self.activeRecordDataFrame = self.activeRecordDataFrame.drop(self.activeRecordDataFrame.loc[self.activeRecordDataFrame['spectrum'] == spectrumPid].index)

    def _updateTabButtonsStatus(self, tabFrame):
        """
        Method for controlling which buttons in the tab frame should be active at a time.
        If there are any unsaved changes, all buttons are active.
        Unless there is no record in the profile table, wherein the record cannot be reverted.
        """
        # Enable/disable commit all button if any/no unsaved changes.
        if any(tabFrame.unsavedChanges.values()):
            tabFrame.commitAllButton.setEnabled(True)
        else:
            tabFrame.commitAllButton.setEnabled(False)
        # Enable/disable the revert all button if there are unsaved changes and there is a value
        if any([tabFrame.unsavedChanges[key] and len(self.profileTable.data.loc[(self.profileTable.data['simulated_spectrum'] == tabFrame.simulatedSpectrumId) & (self.profileTable.data['spectrum'] == key)]) > 0 for key in tabFrame.unsavedChanges.keys()]):
            tabFrame.revertAllButton.setEnabled(True)
        else:
            tabFrame.revertAllButton.setEnabled(False)
        # Enable/disable commit focused button if the unsaved changes are in the focused spectra.
        if any([tabFrame.unsavedChanges[key] for key in tabFrame.unsavedChanges.keys() if key in [spectrum.pid for spectrum in self.spectrumWidget.getSpectra()]]):
            tabFrame.commitFocusedButton.setEnabled(True)
        else:
            tabFrame.commitFocusedButton.setEnabled(False)
        # Enable/disable revert focused button if the unsaved changes are in the focused spectra.
        if any([tabFrame.unsavedChanges[key] and len(self.profileTable.data.loc[(self.profileTable.data['simulated_spectrum'] == tabFrame.simulatedSpectrumId) & (self.profileTable.data['spectrum'] == key)]) > 0 for key in tabFrame.unsavedChanges.keys() if key in [spectrum.pid for spectrum in self.spectrumWidget.getSpectra()]]):
            tabFrame.revertFocusedButton.setEnabled(True)
        else:
            tabFrame.revertFocusedButton.setEnabled(False)
        self._updateGlobalButtonsStatus()

    def _updateGlobalButtonsStatus(self):
        """
        Method for controlling which buttons of the global buttons should be active at a time.
        If there are any unsaved changes, all buttons are active.
        Unless there is no record in the profile table, wherein the record cannot be reverted.
        """
        # Enable/disable the commit everything button if any/no unsaved changes.
        if any([any(tabFrame.unsavedChanges.values()) for tabFrame in self._specParamTabsWidget.tabs]):
            self._commitEverythingButton.setEnabled(True)
        else:
            self._commitEverythingButton.setEnabled(False)
        # Enable/disable the revert everything button if there are any unsaved changes on simulation records that are in the profile table.
        if any([any([tabFrame.unsavedChanges[key] and len(self.profileTable.data.loc[(self.profileTable.data['simulated_spectrum'] == tabFrame.simulatedSpectrumId) & (self.profileTable.data['spectrum'] == key)]) > 0 for key in tabFrame.unsavedChanges.keys()]) for tabFrame in self._specParamTabsWidget.tabs]):
            self._revertEverythingButton.setEnabled(True)
        else:
            self._revertEverythingButton.setEnabled(False)

    def getProfileUnsavedChangesStatus(self):
        """
        Checks all the tabframes for any unsaved changes.
        Returns True/False
        """
        tabFrames = [self._specParamTabsWidget.widget(i) for i in range(self._specParamTabsWidget.count())]
        return any([any(list(tabFrame.unsavedChanges.values())) for tabFrame in tabFrames])

    def _revert(self, tabFrame, specificity):
        """Reverts any changes made to all given spectra for the given tab."""
        self._checkActiveRecordDataFrame()
        if specificity == 'all':
            spectra = self.spectrumGroupWidget.getSpectra()
        elif specificity == 'focused':
            spectra = self.spectrumWidget.getSpectra()
        for spectrum in spectra:
            if len(self.profileTable.data.loc[(self.profileTable.data['simulated_spectrum'] == tabFrame.simulatedSpectrumId) & (self.profileTable.data['spectrum'] == spectrum.pid)]) < 1:
                continue
            if tabFrame.unsavedChanges[spectrum.pid]:
                self._setCurrentIntensitiesToBackup(tabFrame, spectrum.pid)
                self.sumSpectraArrays[spectrum.pid][tabFrame.simulatedSpectrumId] = self.interpSimulatedSpectrumToRealSpectrum(tabFrame.simulatedSpectrum.spectrum.positions,
                                                                                                                               tabFrame.backupIntensities[spectrum.pid],
                                                                                                                               self.project.application.get(spectrum.pid).positions)
                self._resetProfileTableRowColour(tabFrame.simulatedSpectrumId, spectrum.pid, tabFrame.substance.name)
                self._revertActiveRecord(spectrum.pid, tabFrame)
            tabFrame.unsavedChanges[spectrum.pid] = False
        # Revert to the value of the first spectrum in the spectrum widget that is also in the profile table.
        for spectrum in spectra:
            if spectrum.pid in self.profileTable.data.loc[self.profileTable.data['simulated_spectrum'] == tabFrame.simulatedSpectrumId]['spectrum'].to_list():
                self._revertSimSpecToRecord(tabFrame, spectrum.pid)
                break
        # Remove unsavedChanges coordinates.
        for coordinate in [coordinate for coordinate in self.unsavedChangesCoordinates if coordinate[0] == tabFrame.simulatedSpectrumId]:
            self.unsavedChangesCoordinates.pop(self.unsavedChangesCoordinates.index(coordinate))
        self._refreshAllSumSpectra()
        self._updateTabButtonsStatus(tabFrame)

    def _revertEverything(self):
        for tabFrame in self._specParamTabsWidget.tabs:
            if tabFrame.simulatedSpectrumId in self.profileTable.data['simulated_spectrum'].to_list():
                self._revert(tabFrame, 'all')

    def _revertSimSpecToRecord(self, tabFrame, spectrumPid):
        """
        Reverts the active simulation shape to the profile record of a given sample spectrum.
        Also sets the GUI to match the simulated spectrum.
        """
        simSpec = tabFrame.simulatedSpectrum
        ptl = self.profileTable.data.loc[(self.profileTable.data['simulated_spectrum'] == tabFrame.simulatedSpectrumId) & (self.profileTable.data['spectrum'] == spectrumPid)].iloc[0]
        simSpec.spectrum.scale = 10**ptl['intensity']
        simSpec.spectrum.intensities = tabFrame.backupIntensities[spectrumPid]
        simSpec.referenceOffset = ptl['reference_offset']
        simSpec.widthScale = ptl['line_width']
        for index in simSpec.multiplets.index:
            simSpec.moveMultiplet(index, ptl[f'multiplet_{index}_center'], update=True, setLineshape=True)
        # Revert the GUI to the profile table values
        self.callBackSuppression = True
        tabFrame.scaleWidget.setValue(ptl['intensity'])
        tabFrame.referenceOffsetWidget.setValue(ptl['reference_offset'])
        tabFrame.widthWidget.setValue(ptl['line_width'])
        for index in simSpec.multiplets.index:
            tabFrame.spinBoxes[f'multiplet_{index}_center'].setValue(ptl[f'multiplet_{index}_center'])
        self.callBackSuppression = False
        self._displayWidgetChanged()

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
            self.sumSpectraArrays[specPid] = self.sumSpectraArrays.pop(oldPid)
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
                self._refreshSimplifiedResultsTable()
        # Fix keys in the tabframe dictionaries.
        for tab in self._specParamTabsWidget.tabs:
            if oldPid in list(tab.unsavedChanges.keys()):
                tab.unsavedChanges[specPid] = tab.unsavedChanges.pop(oldPid)
            if oldPid in list(tab.currentIntensities.keys()):
                tab.currentIntensities[specPid] = tab.currentIntensities.pop(oldPid)
            if oldPid in list(tab.backupIntensities.keys()):
                tab.backupIntensities[specPid] = tab.backupIntensities.pop(oldPid)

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
            self._refreshSimplifiedResultsTable()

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
            # self.resultsTable.data.at[simulatedSpectrum.spectrum.pid, 'intensity'] = integration
            simulatedSpectrum.setGlobalWidthScale(width)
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
        #         self._refreshAllSumSpectra()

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
            self._refreshAllSumSpectra()

        def fitSubstance():
            """
            Method to fit all multiplets of the active substance simulation.
            Collects candidate scores for each multiplet.
            Fits in the order of the max candidate scores, from highest to lowest.
            Performs a single scale fit after all multiplets have been fit.
            """
            # Need to define expSpectra here because the widget changes during the iteration.
            expSpectra = self.spectrumWidget.getSpectra()
            with progressHandler(title='Loading',
                                 maximum=1000,
                                 text=f'Fitting All Multiplets',
                                 hideCancelButton=True) as progress:
                progressFragVal1 = math.floor(1 / len(expSpectra) * 1000)
                for specNum, expSpec in enumerate(expSpectra):
                    specProgressVal = int(specNum / len(expSpectra) * 1000)
                    progress.setValue(specProgressVal)
                    candidatesMaxScores = {multipletIndex: max(self._getMultipletPositionCandidates(frame, multipletIndex, expSpec)[1]) for multipletIndex in frame.simulatedSpectrum.multiplets.index}
                    sortedScores = sorted(candidatesMaxScores.items(), key = lambda x:x[1], reverse=True)
                    progressFragVal2 = math.floor(1 / len(sortedScores) * progressFragVal1)
                    for multipletIndexNum, multipletIndex in enumerate([scorePair[0] for scorePair in sortedScores]):
                        multProgressVal = specProgressVal + (int(multipletIndexNum / len(sortedScores) * progressFragVal1))
                        progress.setValue(multProgressVal)
                        candidates = self._getMultipletPositionCandidates(frame, multipletIndex, expSpec)
                        self._autoFitMultipletChemicalShift(frame, multipletIndex, expSpec, candidates, progress, multProgressVal, progressFragVal2)
                    self._autoFitSimulatedSpectrumScale(frame, expSpec)
            self.setSpectrumViewsToSpectra(expSpectra)

        def saveFocused():
            self._saveFocused(frame)

        def saveAll():
            self._saveAll(frame)

        def revertFocused():
            self._revert(frame, 'focused')

        def revertAll():
            self._revert(frame, 'all')

        frame = Frame(self.scrollAreaLayout,
                      setLayout=True)
        # Todo: find a better way to store the simulated spectra and spinboxes than in the frame as below.
        frame.simulatedSpectrum = simulatedSpectrum
        frame.simulatedSpectrumId = simulatedSpectrumId
        frame.origin = origin
        frame.checkBoxes = OD()
        frame.spinBoxes = OD()
        frame.infiniteLines = OD()
        frame.substance = self.substance
        frame.databaseId = simulatedSpectrumId
        frame.unsavedChanges = OD({expSpec.pid: True for expSpec in self.spectrumGroupWidget.getSpectra()})
        frame.currentIntensities = OD()
        frame.backupIntensities = OD()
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
        # frame.frequencyWidget = DoubleSpinbox(spectrumWideParametersWidget,
        #                                       value=simulatedSpectrum.frequency,
        #                                       decimals=1,
        #                                       step=10,
        #                                       grid=(2, 1),
        #                                       min=10,
        #                                       max=1200,
        #                                       callback=frequencyChange)
        # if simulatedSpectrum.ssm is None:
        #     frame.frequencyWidget.setEnabled(False)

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
                # try:
                #     zeroIndex = np.where(spec.positions == min(abs(spec.positions)))[0][0]
                # except:
                #     zeroIndex = np.where(spec.positions == -min(abs(spec.positions)))[0][0]
                # pointChange = round(0.1 / spec.ppmPerPoints[0])
                # value = math.log10(max(spec.intensities[0:zeroIndex - pointChange]) / 2)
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
                                         callback=saveFocused,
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
                                     callback=saveAll,
                                     grid=(2, 2),
                                     fixedWidth=130)
        self._specParamTabsWidget.addTab(frame, simulatedSpectrum.spectrum.name)
        self._specParamTabsWidget.setCurrentIndex(self._specParamTabsWidget.count() - 1)
        self._activeSimulationsRecordWidget.setText(json.dumps([self._specParamTabsWidget.widget(i).simulatedSpectrumId for i in range(self._specParamTabsWidget.count())]))
        # Call scaleChange here to allow other widgets to be made first.
        if not restore:
            scaleChange()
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
        self._addToAllFocusedSpectraArrayRecords(simulatedSpectrumId)
        self._refreshAllFocusedSumSpectra()
        # Return here if the Active Record Suppressor context manager is being used.
        # Such as when simulations are being restored.
        if not tabFrame.updateActiveRecord:
            return
        # Update temporary profile table regardless.
        for spectrum in self.spectrumWidget.getSpectra():
            self._updateTemporaryProfileValue(spectrum.pid, simulatedSpectrumId, columnTitle, value)
            tabFrame.currentIntensities[spectrum.pid] = tabFrame.simulatedSpectrum.spectrum.intensities
            tabFrame.unsavedChanges[spectrum.pid] = True
            # Colour the appropriate cells in the profile tables.
            coordinate = (tabFrame.simulatedSpectrumId, spectrum.pid, columnTitle, tabFrame.substance.name)
            if coordinate not in self.unsavedChangesCoordinates:
                self.unsavedChangesCoordinates.append(coordinate)
        self._colourProfileTables()
        self._updateTabButtonsStatus(tabFrame)

    def _revertActiveRecord(self, spectrumPid, tabFrame):
        """Method for reverting the active record data frame to the profile table state for a given spectrum and simulated spectrum."""
        simulatedSpectrumId = tabFrame.simulatedSpectrumId
        profileTableRow = self.profileTable.data.loc[(self.profileTable.data['simulated_spectrum'] == simulatedSpectrumId) & (self.profileTable.data['spectrum'] == spectrumPid)]
        self.thisProfileTableRow = profileTableRow
        if len(profileTableRow) < 1:
            return
        self._updateTemporaryProfileValue(spectrumPid, simulatedSpectrumId, 'intensity', profileTableRow['intensity'].iloc[0])
        self._updateTemporaryProfileValue(spectrumPid, simulatedSpectrumId, 'reference_offset', profileTableRow['reference_offset'].iloc[0])
        self._updateTemporaryProfileValue(spectrumPid, simulatedSpectrumId, 'line_width', profileTableRow['line_width'].iloc[0])
        for index in tabFrame.simulatedSpectrum.multiplets.index:
            self._updateTemporaryProfileValue(spectrumPid, simulatedSpectrumId, f'multiplet_{index}_center', profileTableRow[f'multiplet_{index}_center'].iloc[0])

    def _updateTemporaryProfileValue(self, spectrumPid, simulatedSpectrumId, columnTitle, value):
        """Method for handling the real-time updating of the temporary profile table."""
        # Update the temporary profile table value.
        self.activeRecordDataFrame.loc[(self.activeRecordDataFrame['spectrum'] == spectrumPid) & (self.activeRecordDataFrame['simulated_spectrum'] == simulatedSpectrumId), columnTitle] = value

    def _colourAdvancedProfileTableWidget(self, simulatedSpectrumId, spectrumPid, columnTitle):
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
        for coordinate in self.unsavedChangesCoordinates:
            if len(self.profileTable.data.loc[(self.profileTable.data['simulated_spectrum'] == coordinate[0]) & (self.profileTable.data['spectrum'] == coordinate[1])]) > 0:
                self._colourAdvancedProfileTableWidget(coordinate[0], coordinate[1], coordinate[2])
                self._colourSimplifiedProfileTableWidget(coordinate[1], coordinate[3])

    def _resetProfileTableRowColour(self, simulatedSpectrumId, spectrumPid, substanceName):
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
        def valueChange():
            if self.callBackSuppression:
                return
            shift = chemicalShiftDoubleSpinboxWidget.value()
            checks = [checkBox.isChecked() for checkBox in tabFrame.checkBoxes.values()]
            indices = [i for i, x in enumerate(checks) if x]
            # check firstCallStatus to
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
            # Need to define expSpectra here because the widget changes during the iteration.
            expSpectra = self.spectrumWidget.getSpectra()
            with progressHandler(title='Loading',
                                 maximum=100,
                                 text=f'Fitting Multiplet {index}',
                                 hideCancelButton=True) as progress:
                progressFragVal = math.floor(1/len(expSpectra) * 100)
                for specNum, expSpec in enumerate(expSpectra):
                    progressVal = int(specNum / len(expSpectra) * 100)
                    progress.setValue(progressVal)
                    candidates = self._getMultipletPositionCandidates(tabFrame, index, expSpec)
                    self._autoFitMultipletChemicalShift(tabFrame, index, expSpec, candidates, progress, progressVal, progressFragVal)
                    self._autoFitMultipletScale(tabFrame, expSpec, index)
            self.setSpectrumViewsToSpectra(expSpectra)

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
        Mathod for automated fitting of all active simulated references.
        Iterates through each sample spectrum and fits them independently of each other.
        Sorts the simulated references by best candidate multiplet.
        Fits all multiplets of a simulated references before moving on.
        """
        expSpectra = self.spectrumWidget.getSpectra()
        tabFrames = [self._specParamTabsWidget.widget(i) for i in range(self._specParamTabsWidget.count())]
        tabFrameRange = range(self._specParamTabsWidget.count())
        with (progressHandler(title='Loading',
                             maximum=100,
                             text='Fitting References',
                             hideCancelButton=False) as progress):
            progressFragVal1 = (1 / len(expSpectra)) * 100
            for expSpecNum, expSpec in enumerate(expSpectra):
                specProgressVal = (expSpecNum / len(expSpectra)) * 100
                progress.setValue(int(specProgressVal))
                # Gather candidate scores for all the multiplets of all the reference simulations.
                referenceSimScores = {tabFrameNum: {multipletIndex: max(self._getMultipletPositionCandidates(self._specParamTabsWidget.tabs[tabFrameNum], multipletIndex, expSpec)[1]) for multipletIndex in self._specParamTabsWidget.tabs[tabFrameNum].simulatedSpectrum.multiplets.index} for tabFrameNum in tabFrameRange}
                # Truncate to maximum multiplet scores and sort the reference simulations.
                refSimMaxScores = [(referenceSimId, max([score for score in referenceSimScores[referenceSimId].values()])) for referenceSimId in referenceSimScores.keys()]
                referenceSimOrder = sorted(refSimMaxScores, key = lambda x:x[1], reverse=True)
                progressFragVal2 = math.floor(1 / len(referenceSimOrder) * progressFragVal1)
                for tabFrameNum, tabFramePair in enumerate(referenceSimOrder):
                    tabFrame = tabFrames[tabFramePair[0]]
                    tabProgressVal = specProgressVal + ((tabFrameNum / len(tabFrames)) * progressFragVal1)
                    progress.setValue(int(tabProgressVal))
                    candidateMaxScores = referenceSimScores[tabFramePair[0]]
                    sortedScores = sorted(candidateMaxScores.items(), key = lambda x:x[1], reverse=True)
                    progressFragVal3 = math.floor(1 / len(sortedScores) * progressFragVal2)
                    for multipletIndexNum, multipletIndex in enumerate([scorePair[0] for scorePair in sortedScores]):
                        progress.checkCancel()
                        multProgressVal = tabProgressVal + ((multipletIndexNum / len(sortedScores)) * progressFragVal2)
                        progress.setValue(int(multProgressVal))
                        candidates = self._getMultipletPositionCandidates(tabFrame, multipletIndex, expSpec)
                        self._autoFitMultipletChemicalShift(tabFrame, multipletIndex, expSpec, candidates, progress, multProgressVal, progressFragVal3)
                    self._autoFitSimulatedSpectrumScale(tabFrame, expSpec)
        if progress.cancelled:
            ...
        self.setSpectrumViewsToSpectra(expSpectra)

    def _autoFitMultipletChemicalShift(self, tabFrame, multipletIndex, expSpec, candidates, progress=None, progressVal=0, progressFragVal=None):
        """
        Shifts a multiplet to maximise the cosine similarity score between the sum spectrum slice and the sample spectrum slice.
        Uses requires a set of starting candidates for the fitting algorithm.
        Uses an initial coarse step value but reduces to fine steps once a local max value is found.
        Prioritises stepping up.
        Includes a linear distance penalty to reduce score based on how far the multiplet travels from its original center + reference offset.
        """
        multipletKey = f'multiplet_{multipletIndex}_center'
        chemicalShiftDoubleSpinboxWidget = tabFrame.spinBoxes[multipletKey]
        distancePenaltyMultiplier = [min(max(0, (1 / (1001 - 400)) * (1001 - (2 * abs(xVal - (1000 / 2))))), 1) for xVal in range(1001)]
        # Set up the progress bar popup.
        # Iterate through each spectrum that is currently focussed.
        # Set the focused spectrum.
        self.setSpectrumViewsToSpectra([expSpec])
        # Get the value for the original multiplet center from the simulation and temporary profile dataframe.
        multipletCenter = tabFrame.simulatedSpectrum.originalMultiplets.loc[multipletIndex]['center'] + self.activeRecordDataFrame.loc[(self.activeRecordDataFrame['spectrum'] == expSpec.pid) & (self.activeRecordDataFrame['simulated_spectrum'] == tabFrame.simulatedSpectrumId), 'reference_offset'].iloc[0]
        spectrumScale = self.activeRecordDataFrame.loc[(self.activeRecordDataFrame['spectrum'] == expSpec.pid) & (self.activeRecordDataFrame['simulated_spectrum'] == tabFrame.simulatedSpectrumId), 'intensity'].iloc[0]
        # Get the boundaries to scan and the peaks within.
        minShift, maxShift = (multipletCenter - 0.05, multipletCenter + 0.05)
        minIndex = (np.abs(expSpec.positions - minShift)).argmin()
        maxIndex = (np.abs(expSpec.positions - maxShift)).argmin()
        if len(candidates) < 1:
            return
        # Set up the score matrix.
        scoreMatrix = np.zeros(1001)
        # Set up score variables
        bestIndex = 500
        chemicalShiftDoubleSpinboxWidget.setValue(multipletCenter)
        scoreMatrix[bestIndex] = self._scoreSumSpectrumToReal(expSpec, self.sumSpectra[expSpec.pid], minIndex, maxIndex)
        for candidateNum, candidate in enumerate(candidates):
            if progress is not None and progressFragVal is not None:
                candidateVal = (candidateNum / len(candidates) * progressFragVal)
                progress.setValue(int(progressVal + candidateVal))
            step = 10
            # Set chemical shift index to the closest index of the peak of interest.
            index = round(((candidate[0] - multipletCenter) / 0.0001) + 501)
            end = False
            while not end:
                upIndex = index - step
                downIndex = index + step
                for newIndex in [upIndex, downIndex]:
                    # Check if any index is out of bounds. If so, there is no local minima here.
                    if not 0 < newIndex < 1001:
                        end = True
                        break
                    if scoreMatrix[newIndex] == 0:
                        newChemicalShift = round(((newIndex - 500) * 0.0001) + multipletCenter, 4)
                        chemicalShiftDoubleSpinboxWidget.setValue(newChemicalShift)
                        scoreMatrix[newIndex] = self._scoreSumSpectrumToReal(expSpec,
                                                                             self.sumSpectra[expSpec.pid],
                                                                             minIndex,
                                                                             maxIndex) * distancePenaltyMultiplier[newIndex]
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
        bestShift = round(((bestIndex - 500) * 0.0001) + multipletCenter, 4)
        chemicalShiftDoubleSpinboxWidget.setValue(bestShift)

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

    # def _autoFitSimulatedSpectrumScale(self, tabFrame, expSpec):
    #     """
    #     Method for finding the optimal scale value for all multiplets in a simulated reference spectrum.
    #     Calculates the best scale by minimising the total absolute area under the subtraction spectrum curve.
    #     Progressivly changes and checks subraction spectrum absolute area.
    #     It needs to be calculated this way because there may be other multiplets involved in the same region.
    #     """
    #     # tabFrame = self._specParamTabsWidget.widget(tabIndex)
    #     spectrumScale = self.activeRecordDataFrame.loc[(self.activeRecordDataFrame['spectrum'] == expSpec.pid) & (self.activeRecordDataFrame['simulated_spectrum'] == tabFrame.simulatedSpectrumId), 'intensity'].iloc[0]
    #     # Set up areas to scan.
    #     indexPairs = []
    #     for multipletIndex in tabFrame.simulatedSpectrum.multiplets.index:
    #         multipletCenter = self.activeRecordDataFrame.loc[(self.activeRecordDataFrame['spectrum'] == expSpec.pid) & (self.activeRecordDataFrame['simulated_spectrum'] == tabFrame.simulatedSpectrumId), f'multiplet_{multipletIndex}_center'].iloc[0]
    #         # Get the boundaries to scan and the peaks within.
    #         minShift, maxShift = (multipletCenter - 0.02, multipletCenter + 0.02)
    #         minIndex = (np.abs(expSpec.positions - minShift)).argmin()
    #         maxIndex = (np.abs(expSpec.positions - maxShift)).argmin()
    #         indexPairs.append((minIndex, maxIndex))
    #     end = False
    #     areaMatrix = np.zeros(20001)
    #     step = 1000
    #     bestIndex = 10000
    #     index = 10000
    #     tabFrame.scaleWidget.setValue(spectrumScale)
    #     areaMatrix[index] = self._calculateMultiIndexArea(indexPairs, expSpec)
    #     while not end:
    #         upIndex = index + step
    #         downIndex = index - step
    #         for newIndex in [upIndex, downIndex]:
    #             if not 0 < newIndex < 20001:
    #                 end = True
    #                 break
    #             if areaMatrix[newIndex] == 0:
    #                 newScale = round(((newIndex - 10000) * 0.001) + spectrumScale, 3)
    #                 tabFrame.scaleWidget.setValue(newScale)
    #                 areaMatrix[newIndex] = self._calculateMultiIndexArea(indexPairs, expSpec)
    #         if end:
    #             break
    #         areas = [areaMatrix[index], areaMatrix[upIndex], areaMatrix[downIndex]]
    #         bottomAreaIndex = areas.index(min(areas))
    #         if bottomAreaIndex == 0:
    #             if areaMatrix[index] < areaMatrix[bestIndex]:
    #                 bestIndex = index
    #             if step == 1:
    #                 end = True
    #                 break
    #             else:
    #                 step = int(step / 10)
    #         index = [index, upIndex, downIndex][bottomAreaIndex]
    #         bestScale = round(((bestIndex - 10000) * 0.001) + spectrumScale, 3)
    #         tabFrame.scaleWidget.setValue(bestScale)
    #
    # def _calculateMultiIndexArea(self, indexPairs, expSpec):
    #     """Method to calculate the combined absolute area under the subtraction spectrum curve for a set of given index pairs."""
    #     total = 0
    #     for indexPair in indexPairs:
    #         total += float(abs(self.subSpectra[expSpec.pid].spectrum.intensities[indexPair[1]: indexPair[0]]).sum())
    #     return total

    def _autoFitSimulatedSpectrumScale(self, tabFrame, expSpec):
        """
        Simple scale fitter for a given simulated spectrum to a given experimental spectrum.
        First, the multiplet area (+- 0.02ppm of the multiplet center) with the smallest subtraction area is chosen.
        Then the difference in scale required to increase the multiplet area for the simulated spectrum by this amount is calculated and applied.
        This gets the simulated spectrum to be as large as possible without the sum spectra being too large in any part.
        """
        simSpecSpectrum = tabFrame.simulatedSpectrum.spectrum
        minSubArea = None
        minAreaIndexPair = None
        for multipletIndex in tabFrame.simulatedSpectrum.multiplets.index:
            multipletCenter = self.activeRecordDataFrame.loc[(self.activeRecordDataFrame['spectrum'] == expSpec.pid) & (self.activeRecordDataFrame['simulated_spectrum'] == tabFrame.simulatedSpectrumId), f'multiplet_{multipletIndex}_center'].iloc[0]
            # Get the boundaries to scan and the peaks within.
            minShift, maxShift = (multipletCenter - 0.02, multipletCenter + 0.02)
            minIndex = (np.abs(expSpec.positions - minShift)).argmin()
            maxIndex = (np.abs(expSpec.positions - maxShift)).argmin()
            if minSubArea is None:
                minSubArea = float(np.trapz(self.subSpectra[expSpec.pid].spectrum.intensities[maxIndex:minIndex]))
                minAreaIndexPair = (maxIndex, minIndex)
            elif float(np.trapz(self.subSpectra[expSpec.pid].spectrum.intensities[maxIndex:minIndex])) < minSubArea:
                minSubArea = float(np.trapz(self.subSpectra[expSpec.pid].spectrum.intensities[maxIndex:minIndex]))
                minAreaIndexPair = (maxIndex, minIndex)
        simSpecMultArea = float(np.trapz(simSpecSpectrum.intensities[minAreaIndexPair[0]:minAreaIndexPair[1]]))
        areaTarget = simSpecMultArea + minSubArea
        try:
            scaleTarget = math.log10(simSpecSpectrum.scale * (areaTarget/simSpecMultArea))
        except Exception as es:
            scaleTarget = -8
            getLogger().warning(f'Scale set to minimum. {tabFrame.simulatedSpectrumId} could not be fit: {es}')
        tabFrame.scaleWidget.setValue(scaleTarget)

    def _getMultipletPositionCandidates(self, tabFrame, multipletIndex, spectrum, candidateNum=5):
        """
        Method for quickly determining candidate starting positions for a multiplet chemical shift, for a given spectrum.
        The sample spectrum and reference spectrum are cross correlated and the cross correlation array is used for candidates.
        Uses the best 5 candidate chemical shifts by default.
        Returns a list of (chemical shift, score) paired tuples, including the starting position with a score of 0.
        """
        multipletCenter = tabFrame.simulatedSpectrum.originalMultiplets.loc[multipletIndex]['center'] + self.activeRecordDataFrame.loc[(self.activeRecordDataFrame['spectrum'] == spectrum.pid) & (self.activeRecordDataFrame['simulated_spectrum'] == tabFrame.simulatedSpectrumId), 'reference_offset'].iloc[0]
        # Get the boundaries to scan and the peaks within.
        minShift, maxShift = (multipletCenter - 0.05, multipletCenter + 0.05)
        minIndex = (np.abs(spectrum.positions - minShift)).argmin()
        maxIndex = (np.abs(spectrum.positions - maxShift)).argmin()
        sampleSlice = spectrum.intensities[maxIndex:minIndex]
        referenceSlice = self.sumSpectraArrays[spectrum.pid][tabFrame.simulatedSpectrumId][maxIndex:minIndex]
        corr = signal.correlate(referenceSlice, sampleSlice, mode='same')
        peaks, properties = signal.find_peaks(corr, height=0)
        if candidateNum > len(peaks):
            candidateNum = len(peaks)
        if candidateNum < 0:
            candidateNum = 0
        peakHeightPairs = [(peaks[i], properties['peak_heights'][i]) for i in range(len(peaks))]
        top5Peaks = sorted(peakHeightPairs, reverse=True, key=lambda pair: pair[1])[:candidateNum]
        candidates = [(((peakPair[0] - len(corr)/2) * spectrum.ppmPerPoints[0]) + multipletCenter, peakPair[1]) for peakPair in top5Peaks] + [(multipletCenter, 0)]
        return candidates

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
        self._profileTablePidWidget.setText(profileTable.pid.asString)

    def _createNewSimulationsInProfileTable(self):
        """Creates a data table object for storing the active simulation's information."""
        simsInProfileData = pd.DataFrame(data=None, columns=['spectrum_pid'] + list(simulationColumns))
        simsInProfileTable = self.project.newDataTable(name='Simulations_In_Profile_Table', data=simsInProfileData)
        self.simulationsInProfileTable = simsInProfileTable
        self._simulationsInProfileTablePidWidget.setText(simsInProfileTable.pid.asString)

    def _refreshSimplifiedResultsTable(self):
        resultsTableData = pd.DataFrame(data={'spectrum': list(dict.fromkeys(self.profileTable.data['spectrum'].to_list()))})
        for index, row in self.profileTable.data.iterrows():
            expSpec = row['spectrum']
            metabolite = row['substance'].removeprefix('SU:').removesuffix('.metabolite')
            resultsTableData.loc[resultsTableData['spectrum'] == expSpec, 'spectrum_groups'] = str(row['spectrum_groups'])
            resultsTableData.loc[resultsTableData['spectrum'] == expSpec, metabolite] = row['intensity']
        self.simplifiedProfileTableWidget.updateDf(resultsTableData)

    def _addToAllFocusedSpectraArrayRecords(self, simulatedSpectrumId):
        for spectrum in self.spectrumWidget.getSpectra():
            self._addToArraysRecord(spectrum.pid, simulatedSpectrumId)

    def _addToAllSpectraArrayRecords(self, simulatedSpectrumId):
        for spectrumPid in self.sumSpectraArrays:
            self._addToArraysRecord(spectrumPid, simulatedSpectrumId)

    def _addToArraysRecord(self, spectrumPid, simulatedSpectrumId):
        """Adds the interpolated intensities array of the simulated spectrum to the module record."""
        interpolatedArray = self.interpSimulatedSpectrumToRealSpectrum(self.simulatedSpectra[simulatedSpectrumId].spectrum.positions,
                                                                       self.simulatedSpectra[simulatedSpectrumId].spectrum.intensities,
                                                                       self.project.application.get(spectrumPid).positions)
        self.sumSpectraArrays[spectrumPid][simulatedSpectrumId] = interpolatedArray

    def _removeFromAllSpectraArraysRecord(self, simulatedSpectrumId):
        for spectrumPid in self.sumSpectraArrays:
            self._removeFromArraysRecords(spectrumPid, simulatedSpectrumId)

    def _removeFromArraysRecords(self, spectrumPid, simulatedSpectrumId):
        self.sumSpectraArrays[spectrumPid].pop(simulatedSpectrumId)

    def _createSumandSubSpectrum(self, expSpec, sumSpec=None, subSpec=None):
        """
        Creates the sum and subtraction simulations for the given experimental spectrum.
        These spectra contain no signals yet.
        """
        # Get the triadic colours of the experimental spectrum. An easy but a bit crude solution for good contrast.
        expSpecColour = expSpec.sliceColour
        colourThirds = [expSpecColour[1:3], expSpecColour[3:5], expSpecColour[5:]]
        colour2 = f'#{colourThirds[2]}{colourThirds[0]}{colourThirds[1]}'
        colour3 = f'#{colourThirds[1]}{colourThirds[2]}{colourThirds[0]}'
        # Create the sum and sub spectra.
        sumSpecSim = flatSpectrumFromSpectrum(name=f'{expSpec.id}_profile_sum',
                                              spectrum=expSpec)
        sumSpecSim.spectrum.sliceColour = colour2
        sumSpecSim.expSpec = expSpec
        sumSpecSim.storedLineshape = sumSpecSim.spectrum.intensities
        self.sumSpectra[expSpec.pid] = sumSpecSim
        subSpecSim = flatSpectrumFromSpectrum(name=f'{expSpec.id}_profile_subtraction',
                                              spectrum=expSpec)
        subSpecSim.spectrum.sliceColour = colour3
        subSpecSim.expSpec = expSpec
        self.subSpectra[expSpec.pid] = subSpecSim
        # Add values to the sumSpectraArrays.
        self.sumSpectraArrays[expSpec.pid] = {}
        self.sumSpectraArrays[expSpec.pid]['sumSpecPid'] = str(self.sumSpectra[expSpec.pid].spectrum.pid)
        self.sumSpectraArrays[expSpec.pid]['subSpecPid'] = str(self.subSpectra[expSpec.pid].spectrum.pid)
        self.sumSpectraArrays[expSpec.pid]['zeros'] = np.zeros(len(expSpec.intensities))
        # Save the arrays to internal so it can be restored.
        self._saveArraysToInternal()
        # Add the new spectra to the active displays
        for display in self.displaysWidget.getDisplays():
            display.displaySpectrum(spectrum=sumSpecSim.spectrum)

    def restoreSubAndSumLinks(self, expSpec, sumSpec, subSpec):
        """Called when restoring the module. Creates simulated spectra and assigns the already saved Hdf5 spectra to them."""
        sumSpecSim = restoreSimulationLink(sumSpec)
        sumSpecSim.expSpec = expSpec
        sumSpecSim.storedLineshape = sumSpecSim.spectrum.intensities
        self.sumSpectra[expSpec.pid] = sumSpecSim
        subSpecSim = restoreSimulationLink(subSpec)
        subSpecSim.expSpec = expSpec
        self.subSpectra[expSpec.pid] = subSpecSim

    def _refreshAllSumSpectra(self):
        for expSpec in self.spectrumGroupWidget.getSpectra():
            if expSpec.pid in self.sumSpectra.keys():
                self._refreshSumAndSubSpectrum(expSpec)

    def _refreshAllFocusedSumSpectra(self):
        for spectrum in self.spectrumWidget.getSpectra():
            if spectrum.pid in self.sumSpectra.keys():
                self._refreshSumAndSubSpectrum(spectrum)

    def _refreshSumAndSubSpectrum(self, expSpec):
        """
        Sums up all the 1D arrays of simulated spectra to reproduce the sum-spectrum.
        Allows real-time updates of the sum and subtraction spectra.
        """
        arrays = [array for array in self.sumSpectraArrays[expSpec.pid].values() if type(array) != str]
        intensities = np.sum(np.vstack(arrays).T, axis=-1)
        self.sumSpectra[expSpec.pid].spectrum.intensities = intensities
        self.subSpectra[expSpec.pid].spectrum.intensities = expSpec.intensities - self.sumSpectra[expSpec.pid].spectrum.intensities

    def interpSimulatedSpectrumToRealSpectrum(self, simSpecPositions, simspecIntensities, expSpecPositions):
        """Takes two spectra and interpolates the first spectrum positions to fit the second spectrum shape."""
        interpArray = np.interp(np.flip(expSpecPositions), np.flip(simSpecPositions), np.flip(simspecIntensities))
        return np.flip(interpArray)

    def _removeSimulatedSpectrum(self, simspec):
        """
        Controls the correct deletion of a simulated spectrum object.
        """
        pass

    def _scoreSumSpectrumToReal(self, realSpec, sumSpec, minIndex=-1, maxIndex=0):
        # spectrumId = self.spectrumGroupWidget.getSpectra()[0].pid
        realSpectrumArray = realSpec.intensities[maxIndex:minIndex]
        sumSpectrumArray = sumSpec.spectrum.intensities[maxIndex:minIndex]
        score = 1 - spatial.distance.cosine(realSpectrumArray, sumSpectrumArray)
        return score

    # def _scoreAllMultiplets(self):
    #     centers = [multiplet for multiplet in self.simulatedSpectrum.multiplets['center']]
    #     scores = []
    #     for center in centers:
    #         minShift, maxShift = (center - 0.05, center + 0.05)
    #         minIndex = (np.abs(self.spectrumGroupWidget.getSpectra()[0].positions - minShift)).argmin()
    #         maxIndex = (np.abs(self.spectrumGroupWidget.getSpectra()[0].positions - maxShift)).argmin()
    #         scores.append(self._scoreSumSpectrumToReal(minIndex, maxIndex))
    #     return sum(scores) / len(scores)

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

    def _resetControlPanel(self):
        # self._clearSignalWidgets()
        self.simulationTableWidget.updateDf(pd.DataFrame(data=None, columns=simulationColumns))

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
        super(ProfileByReferenceModule, self).restoreWidgetsState(**widgetsState)
        # Retrieve the intensity arrays for the sum spectra.
        listArrays = self.project._getInternalParameter(f'sumSpectraArrays')
        self.listArrays = listArrays
        self.sumSpectraArrays = {}
        # Reassign the intensity arrays to the module.
        for key in listArrays.keys():
            self.sumSpectraArrays[key] = {}
            for subKey in listArrays[key].keys():
                if subKey != 'sumSpecPid' and subKey != 'subSpecPid':
                    self.sumSpectraArrays[key][subKey] = np.array(listArrays[key][subKey])
                else:
                    self.sumSpectraArrays[key][subKey] = listArrays[key][subKey]
        self.project = self.mainWindow.project
        # Reassign the default line widths.
        if self._defaultLineWidthsRegionRecordWidget.text() != '':
            self.defaultLineWidthRegion = tuple(float(x) for x in self._defaultLineWidthsRegionRecordWidget.text().strip('()').split(','))
        else:
            self.defaultLineWidthRegion = (0.1, -0.1)
            self._defaultLineWidthsRegionRecordWidget.setText(str(self.defaultLineWidthRegion))
        if self._defaultLineWidthsRecordWidget.text() != '':
            try:
                import ast
                self.defaultLineWidths = ast.literal_eval(self._defaultLineWidthsRecordWidget.text())
            except ValueError:
                self._openDefaultLineWidthDialog()
        # Reassign the profile table and recreate the simplified profile table.
        if self._profileTablePidWidget.text() != '':
            self.profileTable = self.project.application.get(self._profileTablePidWidget.text())
            self.profileTableWidget.updateDf(self.profileTable.data)
            self._refreshSimplifiedResultsTable()
        # Reassign the simulations in profile table and update the module widget.
        if self._simulationsInProfileTablePidWidget.text() != '':
            self.simulationsInProfileTable = self.project.application.get(self._simulationsInProfileTablePidWidget.text())
            self.simulationsInProfileWidget.updateDf(self.simulationsInProfileTable.data)
        # Restore the links to the sum spectrum objects.
        for expSpec in self.spectrumGroupWidget.getSpectra():
            sumSpec = self.project.application.get(self.sumSpectraArrays[expSpec.pid]['sumSpecPid'])
            subSpec = self.project.application.get(self.sumSpectraArrays[expSpec.pid]['subSpecPid'])
            self.restoreSubAndSumLinks(expSpec, sumSpec, subSpec)
        # Re-establish the active simulations.
        simIds = json.loads(self._activeSimulationsRecordWidget.text())
        for index, row in self.simulationsInProfileTable.data.iterrows():
            simSpec = self.project.application.get(row['spectrum_pid'])
            simId = row['simulation_id']
            # Check if the simulation was recorded as active and open it if it was.
            if simId in simIds:
                fileName = row['file_name']
                tabFrame = self._restoreSimulatedSpectrumFromSimTable(simId=simId, fileName=fileName, simSpec=simSpec)
                if tabFrame != None:
                    tabFrame.simulationMetaData = row.drop('spectrum_pid')
                    self._updateTabButtonsStatus(tabFrame)
        self._refreshAllSumSpectra()
        for spectrumDisplay in self.displaysWidget.getDisplays():
            self._addInfiniteLinesToDisplay(spectrumDisplay)

    def _closeModule(self):
        """
        Re-implementation of closeModule function from CcpnModule to unregister notification.
        """
        # Check for any unsaved changes.
        dialog = None
        tabFrames = [self._specParamTabsWidget.widget(i) for i in range(self._specParamTabsWidget.count())]
        self._clearInfiniteLines()
        # if any([any(tabFrame.unsavedChanges.values()) for tabFrame in tabFrames]):
        #     dialog = showSaveDiscardCancel(title=f'Unsaved Changes in the module.',
        #                                    message='Do you want to save changes to the profile?')
        #     if dialog is None:
        #         return
        # Save the sum spectra arrays to the project internal parameters.
        self._saveArraysToInternal()
        # # Close the tabs
        # for tabIndex in range(self._specParamTabsWidget.count()):
        #     tabFrame = self._specParamTabsWidget.widget(tabIndex)
        #     self._closeTabAction(dialog, tabFrame, tabIndex)
        if self.profileTable.data.empty:
            self.profileTable.delete()
        if self.simulationsInProfileTable.data.empty:
            self.simulationsInProfileTable.delete()
        self.spectrumGroupWidget.close()
        self.spectrumWidget.close()
        self.displaysWidget.close()
        super(ProfileByReferenceModule, self)._closeModule()

    def _saveArraysToInternal(self):
        arrays = {}
        for key in self.sumSpectraArrays.keys():
            arrays[key] = {}
            for subKey in self.sumSpectraArrays[key].keys():
                if subKey != 'sumSpecPid' and subKey != 'subSpecPid':
                    arrays[key][subKey] = self.sumSpectraArrays[key][subKey].tolist()
                else:
                    arrays[key][subKey] = self.sumSpectraArrays[key][subKey]
        self.project._setInternalParameter(f'sumSpectraArrays', arrays)

    ###############
    # Subclasses #
    ###############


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

    def getSpectra(self):
        """Returns a list of all the spectra from all the spectrum groups."""
        return list(dict.fromkeys([sp for sg in self.getSpectrumGroups() for sp in sg.spectra]))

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

    def _addToListWidget(self, item):
        """Callback for Pulldown, adding the selcted item to the listWidget"""

        if item is not None and self.pulldownList.getSelectedIndex() != 0:
            # Replace all values if ALL is being added.
            if item == ALL:
                self.listWidget.clear()
            # Replace the ALL if another value is being added.
            elif ALL in self.listWidget.getTexts():
                self.listWidget.clear()
            self.addText(item)

        # reset to first > select-to-add < entry
        with self.blockWidgetSignals(recursive=False, additionalWidgets=[self.pulldownList, ]):
            self.pulldownList.setIndex(0)
        if self.pulldownListAdditionalCallback:
            self.pulldownListAdditionalCallback()


class SpectrumFromGroupSelectionWidget(ObjectSelectionWidget):
    KLASS = Spectrum

    def __init__(self, parent=None, mainWindow=None, *, pbr, vAlign='top', stretch=(0, 0), hAlign=None,
                 vPolicy=None, fixedWidths=(None, None, None), orientation='top',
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
            return list(dict.fromkeys([sp for sg in self.pbr.spectrumGroupWidget.getSpectrumGroups() for sp in sg.spectra]))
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
            objects = list(dict.fromkeys([sp for sg in self.pbr.spectrumGroupWidget.getSpectrumGroups() for sp in sg.spectra]))
            ll += [obj.pid for obj in objects]
            pulldownObjs += objects
        self.pulldownList.setData(texts=ll, )  # objects=pulldownObjs)

    def _addToListWidget(self, item):
        """Callback for Pulldown, adding the selcted item to the listWidget"""

        if item is not None and self.pulldownList.getSelectedIndex() != 0:
            # Replace all values if ALL is being added.
            if item == ALL:
                self.listWidget.clear()
            # Replace the ALL if another value is being added.
            elif ALL in self.listWidget.getTexts():
                self.listWidget.clear()
            self.addText(item)

        # reset to first > select-to-add < entry
        with self.blockWidgetSignals(recursive=False, additionalWidgets=[self.pulldownList, ]):
            self.pulldownList.setIndex(0)
        if self.pulldownListAdditionalCallback:
            self.pulldownListAdditionalCallback()

class MultiPathCompoundWidget(CompoundBaseWidget):
    """
        Compound class comprising a Label and a Entry widget, combined in a CompoundBaseWidget (i.e. a Frame)

          orientation       widget layout
          ------------      ------------------------
          left:             Label       Entry

          right:            Entry       Label

          top:              Label
                            Entry

          bottom:           Entry
                            Label

        """
    layoutDict = dict(
            # grid positions for label, entry and listWidget for the different orientations
            left=[(0, 0), (0, 1), (1, 1)],
            centreLeft=[(1, 0), (0, 1), (1, 1)],
            right=[(0, 1), (0, 0), (1, 0)],
            centreRight=[(1, 1), (0, 0), (1, 0)],
            top=[(0, 0), (1, 0), (2, 0)],
            bottom=[(2, 0), (0, 0), (1, 0)],
            horizontal=[(0, 0), (0, 1), (0, 2)],
            )

    def __init__(self, parent=None, mainWindow=None,
                 showBorder=False, orientation='left',
                 minimumWidths=None, maximumWidths=None, fixedWidths=None,
                 labelText='', entryText='', callback=None, buttonCallback=None, default=None, editable=True,
                 sizeAdjustPolicy=None, compoundKwds=None, tipText=None,
                 defaults=None, uniqueList=True, objectName='',
                 **kwds):
        """
                :param parent: parent widget
                :param showBorder: flag to display the border of Frame (True, False)
                :param orientation: flag to determine the orientation of the labelText relative to the Entry widget.
                                    Allowed values: 'left', 'right', 'top', 'bottom'
                :param minimumWidths: tuple of two values specifying the minimum width of the Label and Entry widget, respectively
                :param maximumWidths: tuple of two values specifying the maximum width of the Label and Entry widget, respectively
                :param labelText: Text for the Label
                :param callback: (optional) callback for the Entry
                :param default: (optional) initial text of the Entry
                :param editable: (optional) set Entry to editable
                :param kwds: (optional) keyword, value pairs for the gridding of Frame
                """

        CompoundBaseWidget.__init__(self, parent=parent, layoutDict=self.layoutDict, orientation=orientation,
                                    showBorder=showBorder, **kwds)

        compoundKwds = compoundKwds or {}
        self.label = Label(parent=self, text=labelText, vAlign='center')
        self._addWidget(self.label)
        if tipText:
            self.label.setToolTip(tipText)

        self.entry = LineEditButtonDialog(parent=self, textLineEdit=entryText, **compoundKwds)
        self.entry.lineEdit.returnPressed.connect(self.addLineText)
        self._addWidget(self.entry)
        self.listButtonFrame = Widget(parent=self,
                                      setLayout=True)
        self.listWidget = ListWidget(parent=self.listButtonFrame, callback=callback,
                                     objectName=objectName,
                                     grid=(0, 0),
                                     **(compoundKwds or {}))
        self.refereshButton = Button(parent=self.listButtonFrame,
                                     callback=buttonCallback,
                                     grid=(0,1),
                                     icon=Icon('icons/update'),
                                     tipText=help['DbDirectoriesRefresh'])
        # self.listWidget.setSizePolicy(QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Expanding)
        self._uniqueList = uniqueList
        self._addWidget(self.listButtonFrame)

        if default is not None:
            self.setText(default)

        if minimumWidths is not None:
            self.setMinimumWidths(minimumWidths)

        if maximumWidths is not None:
            self.setMinimumWidths(maximumWidths)

        if fixedWidths is not None:
            self.setFixedWidths(fixedWidths)

        if sizeAdjustPolicy is not None:
            self.Entry.setSizeAdjustPolicy(sizeAdjustPolicy)

        # if spacer:
        #     Spacer(self, getFontHeight() + 8, 5,
        #            QtWidgets.QSizePolicy.Fixed, QtWidgets.QSizePolicy.Fixed, grid=(0, 2))

    def getText(self):
        """Convenience: Return text of Entry"""
        return self.entry.getText()

    def setText(self, text):
        """Convenience: set text of Entry"""
        self.entry.setText(text)

    def _getSaveState(self):
        """
        Internal. Called for saving/restoring the widget state.
        """
        return self.getText()

    def _setSavedState(self, value):
        """
        Internal. Called for saving/restoring the widget state.
        """
        return self.setText(value)

    def addLineText(self):
        if os.path.isdir(self.entry.lineEdit.text()):
            self.addText(self.entry.lineEdit.text())

    def clearList(self):
        self.listWidget._deleteAll()

    def select(self, item, blockSignals=False):
        """Convenience: Set item in Pulldown; works with text or item"""
        if blockSignals:
            with self.blockWidgetSignals(recursive=False, additionalWidgets=[self.pulldownList, ]):
                self.pulldownList.select(item)
        else:
            self.pulldownList.select(item)

    def setIndex(self, index, blockSignals=False):
        """Convenience: set item in Pulldown by index"""

        if blockSignals:
            with self.blockWidgetSignals():
                self.pulldownList.setIndex(index)
        else:
            self.pulldownList.setIndex(index)

    def setLabelText(self, label):
        """Set the text for the list widget label
        """
        self.label.setText(label)

    def setTexts(self, ll: list = []):
        self.listWidget.clear()
        for i in ll:
            if isinstance(i, str):
                self.listWidget.addItem(i)

    def modifyListWidgetTexts(self, texts):
        """Modify the listWidget texts, with signal-blocking
        """
        with self.blockWidgetSignals():
            self.setTexts(texts)

    def getTexts(self):
        """Convenience: Return list of texts in listWidget"""
        return [self.listWidget.item(i).text() for i in range(self.listWidget.count())]

    def addText(self, text):
        """Convenience: Add text to listWidget"""
        if text is None:
            return
        if self._uniqueList and text in self.getTexts():
            return
        self.listWidget.addItem(text)

    def removeTexts(self, texts, blockSignals=False):
        """Convenience: Remove texts to listWidget"""
        if blockSignals:
            with self.blockWidgetSignals(recursive=False, additionalWidgets=[self.pulldownList, self.listWidget]):
                self.listWidget.removeTexts(texts)
        else:
            self.listWidget.removeTexts(texts)

    def renameText(self, oldText, newText):
        self.listWidget.renameItem(oldText, newText)

    def _addToListWidget(self, item):
        """Callback for Pulldown, adding the selcted item to the listWidget"""

        if item is not None and self.pulldownList.getSelectedIndex() != 0:
            self.addText(item)

        # reset to first > select-to-add < entry
        with self.blockWidgetSignals(recursive=False, additionalWidgets=[self.pulldownList, ]):
            self.pulldownList.setIndex(0)
        if self.pulldownListAdditionalCallback:
            self.pulldownListAdditionalCallback()


_REMOVERECORD_OPTION = 'Remove Selected Record From Profile'
_REMOVESPECTRUM_OPTION = 'Remove Spectrum From Profile'
_REMOVESUBSTANCE_OPTION = 'Remove Substance From Profile'


class TableCellRemoveValue(TableMenuABC):
    """Class to handle value removal option on a menu
    """
    name = "RemoveValue"

    def addMenuOptions(self, menu: QtWidgets.QMenu):
        """Add remove-value option to the right-mouse menu
        """
        self._removeSelectedCellValue = menu.addAction(_REMOVERECORD_OPTION, self._removeSelectedCellValue)

    def setMenuOptions(self, menu: QtWidgets.QMenu):
        """Update copy-cell option in the right-mouse menu
        """
        # disable the remove cell options if not available
        if (actions := [act for act in menu.actions() if act.text() == _REMOVERECORD_OPTION]):
            actions[0].setEnabled(self._enabled)

    #=========================================================================================
    # Properties
    #=========================================================================================

    @property
    def isEnabled(self) -> bool:
        """Return True if the options are enabled in the table menu
        """
        return self._enabled

    @property
    def enabled(self) -> bool:
        """Return True if the options are enabled in the table menu
        """
        return self._enabled

    @enabled.setter
    def enabled(self, value: bool):
        """Enable/disable the option.

        :param bool value: enabled True/False
        """
        if not isinstance(value, bool):
            raise TypeError(f'{self.__class__.__name__}.enabled: value must be True/False')

        self._enabled = value

    #=========================================================================================
    # Class methods
    #=========================================================================================

    pass

    #=========================================================================================
    # Implementation
    #=========================================================================================

    def _removeSelectedCellValue(self):
        """
        Remove the current cell-value from the profile table.
        """
        idx = self._parent.currentIndex()
        if idx is not None and (data := idx.data()) is not None:
            if idx.column() == 0:
                return
            row = self._parent._df.iloc[idx.row()]
            substanceName = self._parent._df.columns[idx.column()]
            simSpecId = self._parent.pbr.profileTable.data.loc[self._parent.pbr.profileTable.data['substance'] == f'SU:{substanceName}.metabolite']['simulated_spectrum'].iloc[0]
            # Warn the user.
            dialog = showYesNoWarning(title='Remove a record from the profile?',
                                      message=f'Are you sure you want to remove the measurement of {substanceName} for {row["spectrum"]} from the profile?')
            if not dialog:
                return
            self._parent.pbr._removeRecordFromProfile(row['spectrum'], simSpecId)


class TableRemoveRow(TableMenuABC):
    """Class to handle value removal option on a menu
    """
    name = "RemoveRow"

    def addMenuOptions(self, menu: QtWidgets.QMenu):
        """
        Add remove-row option to the right-mouse menu
        """
        menu.addSeparator()
        # Choose the appropriate text for the right click menu depending on the type of table.
        if self._parent.profileTableType == 'Simplified':
            self._removeSelectedRow = menu.addAction(_REMOVESPECTRUM_OPTION, self._removeSelectedRow)
        elif self._parent.profileTableType == 'Advanced':
            self._removeSelectedRow = menu.addAction(_REMOVERECORD_OPTION, self._removeSelectedRow)
        else:
            self._removeSelectedRow = menu.addAction(_REMOVESUBSTANCE_OPTION, self._removeSelectedRow)

    def setMenuOptions(self, menu: QtWidgets.QMenu):
        """
        Update remove-row option in the right-mouse menu
        """
        # disable the removeRow options if not available
        if (actions := [act for act in menu.actions() if act.text() == _REMOVESPECTRUM_OPTION]):
            actions[0].setEnabled(self._enabled)

    #=========================================================================================
    # Properties
    #=========================================================================================

    @property
    def isEnabled(self) -> bool:
        """Return True if the options are enabled in the table menu
        """
        return self._enabled

    @property
    def enabled(self) -> bool:
        """Return True if the options are enabled in the table menu
        """
        return self._enabled

    @enabled.setter
    def enabled(self, value: bool):
        """Enable/disable the option.

        :param bool value: enabled True/False
        """
        if not isinstance(value, bool):
            raise TypeError(f'{self.__class__.__name__}.enabled: value must be True/False')

        self._enabled = value

    #=========================================================================================
    # Class methods
    #=========================================================================================

    pass

    #=========================================================================================
    # Implementation
    #=========================================================================================

    def _removeSelectedRow(self):
        """Remove the current row from the profile table."""
        idx = self._parent.currentIndex()
        if idx is not None and (data := idx.data()) is not None:
            row = self._parent._df.iloc[idx.row()]
            # Action for the simplified table.
            if self._parent.profileTableType == 'Simplified':
                # Warn the user.
                dialog = showYesNoWarning(title='Remove a spectrum from the profile?',
                                          message=f'Are you sure you want to remove {row["spectrum"]} from the profile?')
                if not dialog:
                    return
                for substanceName in self._parent._df.columns[1:]:
                    simSpecId = self._parent.pbr.profileTable.data.loc[self._parent.pbr.profileTable.data['substance'] == f'SU:{substanceName}.metabolite']['simulated_spectrum'].iloc[0]
                    self._parent.pbr._removeRecordFromProfile(row['spectrum'], simSpecId, removeSpectrum=True)
            # Action for the advanced table.
            elif self._parent.profileTableType == 'Advanced':
                # Warn the user.
                dialog = showYesNoWarning(title='Remove a record from the profile?',
                                          message=f'Are you sure you want to remove the measurement of {row["substance"]} for {row["spectrum"]} from the profile?')
                if not dialog:
                    return
                self._parent.pbr._removeRecordFromProfile(row['spectrum'], row['simulated_spectrum'])
            # Action for the simulation in profile table
            elif self._parent.profileTableType == 'Simulations_In_Profile':
                simulationId = row["simulation_id"]
                substanceName = self._parent.pbr.profileTable.data.loc[self._parent.pbr.profileTable.data['simulated_spectrum'] == simulationId].iloc[0]['substance'].removeprefix('SU:').removesuffix('.metabolite')
                # Warn the user.
                dialog = showYesNoWarning(title='Remove a substance from the profile?',
                                          message=f'Are you sure you want to remove {substanceName} from the profile?')
                if not dialog:
                    return
                spectraPids = self._parent.pbr.profileTable.data.loc[self._parent.pbr.profileTable.data['simulated_spectrum'] == simulationId]['spectrum'].to_list()
                for spectrumPid in spectraPids:
                    self._parent.pbr._removeRecordFromProfile(spectrumPid, simulationId)


class TableRemoveColumn(TableMenuABC):
    """Class to handle value removal option on a menu
    """
    name = "RemoveColumn"

    def addMenuOptions(self, menu: QtWidgets.QMenu):
        """Add remove-value option to the right-mouse menu
        """
        self._removeSelectedColumn = menu.addAction(_REMOVESUBSTANCE_OPTION, self._removeSelectedColumn)

    def setMenuOptions(self, menu: QtWidgets.QMenu):
        """Update copy-cell option in the right-mouse menu
        """
        # disable the removeColumn options if not available
        if (actions := [act for act in menu.actions() if act.text() == _REMOVESUBSTANCE_OPTION]):
            actions[0].setEnabled(self._enabled)

    #=========================================================================================
    # Properties
    #=========================================================================================

    @property
    def isEnabled(self) -> bool:
        """Return True if the options are enabled in the table menu
        """
        return self._enabled

    @property
    def enabled(self) -> bool:
        """Return True if the options are enabled in the table menu
        """
        return self._enabled

    @enabled.setter
    def enabled(self, value: bool):
        """Enable/disable the option.

        :param bool value: enabled True/False
        """
        if not isinstance(value, bool):
            raise TypeError(f'{self.__class__.__name__}.enabled: value must be True/False')

        self._enabled = value

    #=========================================================================================
    # Class methods
    #=========================================================================================

    pass

    #=========================================================================================
    # Implementation
    #=========================================================================================

    def _removeSelectedColumn(self):
        """Remove the selected column from the profile table.
        """
        idx = self._parent.currentIndex()
        if idx is not None and (data := idx.data()) is not None:
            if idx.column() == 0:
                return
            substanceName = self._parent._df.columns[idx.column()]
            simSpecId = self._parent.pbr.profileTable.data.loc[self._parent.pbr.profileTable.data['substance'] == f'SU:{substanceName}.metabolite']['simulated_spectrum'].iloc[0]
            # Warn the user.
            dialog = showYesNoWarning(title='Remove a substance from the profile?',
                                      message=f'Are you sure you want to remove {substanceName} from the profile?')
            if not dialog:
                return
            for spectrumPid in self._parent._df['spectrum']:
                self._parent.pbr._removeRecordFromProfile(spectrumPid, simSpecId)


class SimplifiedProfileTable(Table):
    def addTableMenuOptions(self, menu):
        self.profileTableType = 'Simplified'
        self.rowRemovalMenu = TableRemoveRow(self, True)
        self.columnRemovalMenu = TableRemoveColumn(self, True)
        self.cellValueRemovalMenu = TableCellRemoveValue(self, True)
        self._tableMenuOptions.append(self.rowRemovalMenu)
        self._tableMenuOptions.append(self.columnRemovalMenu)
        self._tableMenuOptions.append(self.cellValueRemovalMenu)
        super().addTableMenuOptions(menu)


class AdvancedProfileModel(_TableModel):
    def _isColumnEditable(self, col):
        cols = list(self.df.columns)
        if 'comment' in cols:
            return col == cols.index('comment')
        return False

class AdvancedProfileTable(Table):
    TableModelClass = AdvancedProfileModel
    def addTableMenuOptions(self, menu):
        self.profileTableType = 'Advanced'
        self.rowRemovalMenu = TableRemoveRow(self, True)
        self._tableMenuOptions.append(self.rowRemovalMenu)
        super().addTableMenuOptions(menu)


class SimulationsInProfileTable(Table):
    def addTableMenuOptions(self, menu):
        self.profileTableType = 'Simulations_In_Profile'
        self.rowRemovalMenu = TableRemoveRow(self, True)
        self._tableMenuOptions.append(self.rowRemovalMenu)
        super().addTableMenuOptions(menu)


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

class DefaultWidthPopup(CcpnDialog):
    def __init__(self, pbr, parent=None, title='Default Line Widths', **kwds):
        CcpnDialog.__init__(self, parent, setLayout=True, windowTitle=title, **kwds)
        self.pbr = pbr
        self.regions = {'tsp (0.0ppm)': (0.1, -0.1),
                        'glucose (5.24ppm)': (5.3, 5.2),
                        'chloroform (7.26ppm)': (7.3, 7.2),
                        'formic_acid (8.0ppm)': (8.1, 7.9)}
        self.regionToExport = self.pbr.defaultLineWidthRegion
        referenceRegionFrame = Widget(self,
                                      setLayout=True,
                                      grid=(0, 0))
        labelWidget = Label(referenceRegionFrame,
                            grid=(0, 0),
                            text='Region:')
        self.referenceRegionPullDown = PulldownList(referenceRegionFrame,
                                                    grid=(0, 1),
                                                    texts=list(self.regions.keys()))
        self.widthReestimateButtonViaPreset = Button(referenceRegionFrame,
                                                     grid=(0, 2),
                                                     text='re-estimate widths',
                                                     callback=self.reestimateWidthViaPreset)
        labelWidget = Label(referenceRegionFrame,
                            grid=(1, 0),
                            text='Custom Region:')
        customRegionSpinboxesFrame = Widget(referenceRegionFrame,
                                            setLayout=True,
                                            grid=(1, 1))
        self.regionSpinbox1 = DoubleSpinBox(customRegionSpinboxesFrame,
                                            grid=(0, 2),
                                            value=self.regionToExport[0],
                                            decimals=4,
                                            step=0.0001,
                                            min=-10,
                                            max=15,
                                            suffix='ppm')
        self.regionSpinbox2 = DoubleSpinBox(customRegionSpinboxesFrame,
                                            grid=(0, 1),
                                            value=self.regionToExport[1],
                                            decimals=4,
                                            step=0.0001,
                                            min=-10,
                                            max=15,
                                            suffix='ppm')
        self.widthReestimateButtonViaCustom = Button(referenceRegionFrame,
                                                     grid=(1, 2),
                                                     text='re-estimate widths',
                                                     callback=self.reestimateWidthViaCustom)
        widthSpinboxesFrame = Frame(None, setLayout=True)
        scrollArea = ScrollArea(self, grid=(1, 0))
        scrollArea.setWidgetResizable(True)
        scrollArea.setWidget(widthSpinboxesFrame)
        self.widthSpinboxes = {}
        labelWidget = Label(widthSpinboxesFrame,
                            text='Peak Width at half height (Hz)',
                            grid=(0, 0),
                            hAlign='right')
        for index, spectrum in enumerate(pbr.spectrumGroupWidget.getSpectra()):
            if spectrum.pid in self.pbr.defaultLineWidths.keys():
                value = self.pbr.defaultLineWidths[spectrum.pid]
            else:
                value = 1.0
            self.widthSpinboxes[spectrum.pid] = DoubleSpinBoxCompoundWidget(widthSpinboxesFrame,
                                                                            grid=(index + 1, 0),
                                                                            labelText=f'{spectrum.pid}:',
                                                                            value=value,
                                                                            decimals=2,
                                                                            step=0.01,
                                                                            min=0.01,
                                                                            max=5,
                                                                            callback=self.widthWidgetCallback)
            self.widthSpinboxes[spectrum.pid].label.setAlignment(QtCore.Qt.AlignRight | QtCore.Qt.AlignVCenter)
            self.widthSpinboxes[spectrum.pid].doubleSpinBox.setAutoFillBackground(True)
        self.widthWidgetCallback()
        self.widthReestimateButtonViaCustom.setMinimumHeight(list(self.widthSpinboxes.values())[0].height())
        Spacer(self,
               width=1,
               height=10,
               grid=(2, 0),
               hPolicy='ignored')
        self.buttons = ButtonList(self, texts=['Close', 'Ok'],
                                  callbacks=[self.accept, self.applyDefaultWidths],
                                  tipTexts=['Close window', 'Confirm default line widths'],
                                  grid=(3, 0), hAlign='r')
        if len(self.pbr.defaultLineWidths) == 0:
            self.reestimateWidthViaPreset()
        self.setFixedWidth(500)
        self.setBaseSize(500, 350)

    def widthWidgetCallback(self):
        widths = [spinbox.doubleSpinBox.value() for spinbox in self.widthSpinboxes.values()]
        widthMean = statistics.mean(widths)
        widthStdev = statistics.pstdev(widths)
        for spinBox in self.widthSpinboxes.values():
            if not widthMean - widthStdev < spinBox.doubleSpinBox.value() < widthMean + widthStdev:
                p = spinBox.doubleSpinBox.palette()
                p.setColor(spinBox.doubleSpinBox.backgroundRole(), QtCore.Qt.red)
                spinBox.doubleSpinBox.setPalette(p)
                spinBox.doubleSpinBox.setToolTip('Width value is outside one standard deviation of the peak width estimates.')
            else:
                p = spinBox.doubleSpinBox.palette()
                p.setColor(spinBox.doubleSpinBox.backgroundRole(), QtCore.Qt.transparent)
                spinBox.doubleSpinBox.setPalette(p)
                spinBox.doubleSpinBox.setToolTip(None)

    def reestimateWidthViaPreset(self):
        region = self.regions[self.referenceRegionPullDown.getText()]
        for index, spectrum in enumerate(self.pbr.spectrumGroupWidget.getSpectra()):
            width = self.pbr._getSpectrumLineWidth(spectrum, region)
            self.widthSpinboxes[spectrum.pid].doubleSpinBox.setValue(width)
        self.regionToExport = region

    def reestimateWidthViaCustom(self):
        region = (max([self.regionSpinbox1.value(), self.regionSpinbox2.value()]), min([self.regionSpinbox1.value(), self.regionSpinbox2.value()]))
        for index, spectrum in enumerate(self.pbr.spectrumGroupWidget.getSpectra()):
            width = self.pbr._getSpectrumLineWidth(spectrum, region)
            self.widthSpinboxes[spectrum.pid].doubleSpinBox.setValue(width)
        self.regionToExport = region

    def applyDefaultWidths(self):
        for key, spinBox in self.widthSpinboxes.items():
            self.pbr.defaultLineWidths[key] = spinBox.doubleSpinBox.value()
        self.pbr._defaultLineWidthsRecordWidget.setText(str(self.pbr.defaultLineWidths))
        self.pbr.defaultLineWidthRegion = self.regionToExport
        self.pbr._defaultLineWidthsRegionRecordWidget.setText(str(self.regionToExport))
        self.accept()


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
