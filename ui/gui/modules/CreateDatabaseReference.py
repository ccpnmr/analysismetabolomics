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
__dateModified__ = "$dateModified: 2023-11-24 12:36:06 +0000 (Fri, November 24, 2023) $"
__version__ = "$Revision: 3.2.0 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Morgan Hayward $"
__date__ = "$Date: 2023-05-26 16:22:00 +0000 (Fri, May 26, 2023) $"
#=========================================================================================
# Start of code
#=========================================================================================


import os, copy, json, pprint, math, shutil, pandas, operator, numpy
from collections import OrderedDict as OD

import pandas as pd
from math import log10
from PyQt5 import QtCore, QtGui, QtWidgets
from ccpn.ui.gui.modules.CcpnModule import CcpnModule
from ccpn.framework.lib.Plugin import Plugin
from ccpn.ui.gui.modules.PluginModule import PluginModule
from ccpn.ui.gui.widgets.Icon import Icon
from ccpn.ui.gui.widgets.Widget import Widget
from ccpn.ui.gui.widgets.Tabs import Tabs
from ccpn.ui.gui.widgets.FileDialog import LineEditButtonDialog
from ccpn.ui.gui.widgets.Label import Label
from ccpn.ui.gui.widgets.LineEdit import LineEdit
from ccpn.ui.gui.widgets.TextEditor import TextEditor
from ccpn.ui.gui.widgets.DoubleSpinbox import DoubleSpinbox
from ccpn.ui.gui.widgets.Spinbox import Spinbox
from ccpn.ui.gui.widgets.RadioButtons import RadioButtons
from ccpn.ui.gui.widgets.Button import Button
from ccpn.ui.gui.widgets.ButtonList import ButtonList
from ccpn.ui.gui.widgets.Splitter import Splitter
from ccpn.ui.gui.widgets.SettingsWidgets import SpectrumDisplaySelectionWidget, SpectrumGroupSelectionWidget, ObjectSelectionWidget
from ccpn.ui.gui.widgets.MessageDialog import showYesNoWarning, showWarning, showMessage, showYesNo
from ccpn.ui.gui.widgets.ProjectTreeCheckBoxes import ProjectTreeCheckBoxes
from ccpn.ui.gui.widgets.CheckBox import CheckBox
from ccpn.ui.gui.widgets.CheckBoxes import CheckBoxes
from ccpn.ui.gui.widgets.PulldownList import PulldownList
from ccpn.ui.gui.widgets.Spacer import Spacer
from ccpn.ui.gui.widgets.ScrollArea import ScrollArea
from ccpn.ui.gui.widgets.Frame import Frame
from ccpn.ui.gui.widgets.MoreLessFrame import MoreLessFrame
from ccpn.ui.gui.widgets.Slider import Slider
from ccpn.ui.gui.widgets.GuiTable import GuiTable
from ccpn.ui.gui.widgets.table.Table import Table
from ccpn.ui.gui.widgets.MessageDialog import showInfo
from ccpn.ui.gui.widgets.FileDialog import NefFileDialog
from ccpn.ui.gui.widgets.InputDialog import askString
from ccpn.util.nef import GenericStarParser, StarIo
from ccpn.util.nef.GenericStarParser import SaveFrame, DataBlock, DataExtent, Loop, LoopRow
from functools import partial
from ccpn.core.lib.ContextManagers import undoBlock
from ccpn.util.decorators import logCommand
from ccpn.core.lib.Notifiers import Notifier
from ccpn.AnalysisMetabolomics.lib.testing.Classes.Simulator import Simulator
from ccpn.AnalysisMetabolomics.lib.testing.Classes.SimulatedSpectrum import SimulatedSpectrum, signalColumns
from ccpn.AnalysisMetabolomics.lib.testing.Classes.NefDatabaseCaller import NefDatabaseCaller
import numpy as np
from ccpn.plugins.development.pluginAddons import _addRow, _addColumn, _addVerticalSpacer, _setWidth, _setWidgetProperties
from ccpn.util.Colour import hexToRgbRatio
from ccpn.framework.lib.ccpnNef.CcpnNefIo import CcpnNefReader, exportNef
from ccpn.util.Path import aPath, joinPath
from ccpn.framework.PathsAndUrls import analysisMetabolomicsPath as metPath

ALL = '<Use all>'

############
# Settings #
############

# Widths in pixels for nice widget alignments, length depends on the number of fixed columns in the plugin.
# Variable number of columns will take the last value in the list
columnWidths = [75]

# Set some tooltip texts
help = {'SimulationType': 'The type of simulation to create. Spin System: Accurate and flexible but only for very small molecules. Peak List: Less flexible but can be made for any molecule.'}


class CreateDatabaseReferenceModule(CcpnModule):
    includeSettingsWidget = True
    maxSettingsState = 2  # states are defined as: 0: invisible, 1: both visible, 2: only settings visible
    settingsPosition = 'left'
    className = 'CreateDatabaseReferenceGuiPlugin'

    def __init__(self, mainWindow=None, plugin=None, application=None, **kwds):
        CcpnModule.__init__(self, mainWindow=mainWindow, name='CreateDatabaseReference', )

        # Import some functionality for placing widgets on the grid and setting their properties
        # from .pluginAddons import _addRow, _addColumn, _addVerticalSpacer, _setWidth, _setWidgetProperties

        self.project = mainWindow.project
        self.current = mainWindow.current
        self.scrollArea = ScrollArea(self.mainWidget, grid=(0, 0))
        self.scrollArea.setWidgetResizable(True)
        self.scrollAreaLayout = Frame(None, setLayout=True)
        self.scrollArea.setWidget(self.scrollAreaLayout)
        # self.scrollAreaLayout.setContentsMargins(20, 20, 20, 20)

        # Set up notifiers for key changes that the module needs to follow.
        self._createDisplayNotifier = Notifier(self.project, [Notifier.CREATE], targetName='SpectrumDisplay', onceOnly=True, callback=self._displayCreated)
        self._createStripNotifier = Notifier(self.project, [Notifier.CREATE], targetName='Strip', onceOnly=True, callback=self._stripCreated)
        self._createSpectrumViewNotifier = Notifier(self.project, [Notifier.CREATE], targetName='SpectrumView', onceOnly=False, callback=self._spectrumViewCreated)
        self._createPeakNotifier = Notifier(self.project, [Notifier.CREATE], targetName='Peak', onceOnly=False, callback=self._peakCreated)
        self._deleteDisplayNotifier = Notifier(self.project, [Notifier.DELETE], targetName='SpectrumDisplay', onceOnly=True, callback=self._displayDeleted)
        self._deleteStripNotifier = Notifier(self.project, [Notifier.DELETE], targetName='Strip', onceOnly=True, callback=self._stripDeleted)
        self._deleteSpectrumViewNotifier = Notifier(self.project, [Notifier.DELETE], targetName='SpectrumView', onceOnly=True, callback=self._spectrumViewDeleted)
        self._deletePeakNotifier = Notifier(self.project, [Notifier.DELETE], targetName='Peak', onceOnly=True, callback=self._peakDeleted)
        self._changePeakNotifier = Notifier(self.project, [Notifier.CHANGE], targetName='Peak', onceOnly=True, callback=self._peakChanged)

        showInfo('Disclaimer',
                 'The Create Database Reference module is in alpha state, therefore some process may be slow and have bugs that can effect the quality of data interpretation. As such we do not yet recommend this module for large projects. \n\nSAVING ENTRIES TO THE LOCAL DATABASE HAVE NOT YET BEEN PROPERLY IMPLEMENTED. THIS MODULE THEREFORE CURRENTLY ONLY SERVES AS A REAL-TIME LINE SHAPE SIMULATOR.')

        # New layout for storing widgets. Temporary widgets are stored in a dictionary as they are collectively removed
        # when refreshing the simulation type. The core widgets do not need a dictionary to store them.
        self.temporaryLabels = OD()
        self.temporarySpinboxes = OD()
        self.temporaryInfiniteLines = OD()
        self.temporaryButtons = OD()

        #### Settings widgets
        self._setSettingsWidgets()
        showInfo('Info', 'Select database directory location')
        self._browseForDatabase()

        # setup database metabolite tables
        self.simulator = Simulator(self.project)
        self.caller = NefDatabaseCaller(self.project, self.databaseLocationLineEdit.text())
        self.nefReader = CcpnNefReader(self.project.application)
        self.nefReader.project = self.project
        self.display = None
        self.isSimulation = False

        # Create the GUI
        grid = (0, 0)
        self.setupWidgets = Widget(self.scrollAreaLayout,
                                   setLayout=True,
                                   grid=grid)

        # Pull down for choosing the reference spectrum
        Label(self.setupWidgets,
              text='Reference Spectrum',
              grid=(0, 0),
              hAlign='right')
        self.spectrumIdPullDown = PulldownList(self.setupWidgets,
                                               grid=(0, 1))
        self.spectra = [spectrum.id for spectrum in self.project.spectra if spectrum.dimensionCount == 1]
        self.spectrumIdPullDown.setData(self.spectra)
        if len(self.spectra) > 0:
            self._selectSpectrum(self.spectra[0])

        # Pull down to select simulation type
        # self.simTypeRadioButtons = RadioButtonsCompoundWidget()
        Label(self.setupWidgets,
              text='Simulation Type',
              grid=(1, 0),
              hAlign='right')
        self.simTypeRadioButtons = RadioButtons(self.setupWidgets,
                                                grid=(1, 1),
                                                texts=['Spin System', 'Peak List'],
                                                selectedInd=0,
                                                callback=self._chooseSimulationType)
        self._chooseSimulationType()
        # self.simulationTypePullDown = PulldownList(self.scrollAreaLayout,
        #                                            grid=grid,
        #                                            gridSpan=(1, 2),
        #                                            tipText=help['SimulationType'],
        #                                            callback=self._chooseSimulationType)

        # Button to create a new simulation
        self.createSimulationButton = Button(parent=self.setupWidgets,
                                             text='Create New Simulation',
                                             grid=(2, 0),
                                             callback=self._createNewSimulation)

        # Button to load a simulation from the database
        self.loadDatabaseEntryButton = Button(parent=self.setupWidgets,
                                              text='Load Database Entry',
                                              grid=(2, 1),
                                              callback=self._loadDatabaseEntry)

        # Simulation parameter tabs.
        # self.tabsFrame = Frame(self.scrollAreaLayout,
        #                        setLayout=True,
        #                        grid=(3, 0))
        self._specParamTabsWidget = Tabs(self.scrollAreaLayout,
                                         grid=(3, 0))
        self._specParamTabsWidget.setTabsClosable(True)
        self._specParamTabsWidget.setTabClickCallback(self._changeSimulationTab)
        self._specParamTabsWidget.tabCloseRequested.connect(self._closeTab)

    def _setSettingsWidgets(self):
        """
        Creates all the settings widgets
        """
        si = 1

        # Pull down list for choosing the display for the infinite lines to be created on. If a spectrum display is
        # already open when the module is created, it will automatically pick the most recently created spectrum display
        # labelWidget = Label(self.settingsWidget,
        #                     'Spectrum Display',
        #                     grid=(0, 0))
        # displays = ['None'] + [display.id for display in self.mainWindow.spectrumDisplays]
        # self.displayPulldown = PulldownList(self.settingsWidget,
        #                                     grid=(0, 1),
        #                                     texts=displays,
        #                                     index=len(displays) - 1,
        #                                     callback=self._setDisplay,
        #                                     clickToShowCallback=self._populatedDisplayPulldown)

        displayText = [display.pid for display in self.mainWindow.spectrumDisplays]
        self.displaysWidget = SpectrumDisplaySelectionWidget(self.settingsWidget,
                                                             self.mainWindow,
                                                             grid=(0, 0),
                                                             texts=([ALL] + displayText),
                                                             displayText=[],
                                                             labelText='Display(s)',
                                                             hAlign=None,
                                                             vPolicy=None)
        self.displaysWidget.listWidget.addItem(ALL)
        self.displaysWidget._objectWidgetChangedCallback = self._displayWidgetChanged

        labelWidget = Label(self.settingsWidget,
                            'Database Filepath',
                            grid=(2, 0))
        self.databaseLocationLineEdit = LineEdit(self.settingsWidget,
                                                 text='',
                                                 grid=(1, 1),
                                                 gridSpan=(1, 2))
        self.databaseLocationBrowseButton = Button(parent=self.settingsWidget,
                                                   text='Browse',
                                                   grid=(1, 3),
                                                   gridSpan=(1, 1),
                                                   callback=self._browseForDatabase)

    def _switchSsmStyle(self):
        if self.isSimulation:
            self.setupSsmGrid()

    def _setDisplay(self, displayId):
        for frame in [self._specParamTabsWidget.widget(i) for i in range(self._specParamTabsWidget.count())]:
            self.clearInfiniteLines(frame)
        if displayId != 'None':
            self.display = self.project.getByPid(f'GD:{displayId}')
            if self.isSimulation:
                if self.simulatedSpectrum.spectrum in self.display.strips[0].spectra:
                    self._addInfiniteLinesToDisplay(self.display)
        else:
            self.display = None

    def _populatedDisplayPulldown(self):
        displays = ['None'] + [spectrumDisplay.id for spectrumDisplay in self.mainWindow.spectrumDisplays]
        if self.display is not None:
            index = displays.index(self.display.id)
        else:
            index = 0
        self.displayPulldown.setData(displays, index=index)

    def _displayWidgetChanged(self):
        """Handle adding/removing items from display selection
        """
        self._clearInfiniteLines()
        tabFrames = [self._specParamTabsWidget.widget(i) for i in range(self._specParamTabsWidget.count())]
        simulatedSpectra = [tabFrame.simulatedSpectrum for tabFrame in tabFrames]
        for display in self.displaysWidget.getDisplays():
            if any([simulatedSpectrum.spectrum in display.strips[0].spectra for simulatedSpectrum in simulatedSpectra]):
                self._addInfiniteLinesToDisplay(display)

    def _clearInfiniteLines(self):
        """Properly deletes all infinite line widgets and removes them from the OD."""
        for i in range(self._specParamTabsWidget.count()):
            for key in list(self._specParamTabsWidget.widget(i).infiniteLines.keys()):
                line = self._specParamTabsWidget.widget(i).infiniteLines.pop(key)
                line.parent()._CcpnGLWidget.removeInfiniteLine(line)
                line.deleteLater()

    def _browseForDatabase(self):
        dialog = NefFileDialog(_useDirectoryOnly=True)
        dialog.exec_()
        self.databaseLocationLineEdit.setText(dialog.selectedFile())

    def _selectSpectrum(self, spectrumID):
        self.referenceSpectrum = self.project.getByPid('SP:' + spectrumID)
        if not self.referenceSpectrum:
            return
        if self.isSimulation:
            self.clearAllTemporaryWidgets()

    def _chooseSimulationType(self):
        simType = self.simTypeRadioButtons.getSelectedText()
        self.simulationType = simType

    def _createNewSimulation(self, fileData=None):
        # Enables the core widgets for use, creates the simulated spectrum objects for manipulation and calls the
        # correct methods for the chosen style of simulation to make.
        if type(fileData) == bool:
            fileData = None
        # if self.isSimulation:
            # self.clearAllTemporaryWidgets()
        referenceSpectrum = self.project.getByPid(f'SP:{self.spectrumIdPullDown.getText()}')
        self.multipletSpinboxLabel = None
        self.multipletSpinbox = None
        frequency = self.referenceSpectrum.spectrometerFrequencies[0]
        points = len(referenceSpectrum.positions)
        limits = (max(referenceSpectrum.positions), min(self.referenceSpectrum.positions))
        temperature = referenceSpectrum.temperature
        if fileData is not None:
            substanceName = fileData[[key for key in fileData.keys() if key.startswith('ccpn_substance')][0]]['name']
            simulatedSpectrum = self.simulator.spectrumFromScratch(substanceName, frequency, points, limits)
            # If loading from a nef file
            substance = self.nefReader.load_ccpn_substance(self.project, self.caller.getMetaboliteData(fileData))
            sample = self.nefReader.load_ccpn_sample(self.project, self.caller.getSamplesSaveFrames(fileData))
            # spectrum = self.simulator.buildCcpnSpectrum(self.simulatedSpectrum, temperature, frequency, name)
            simulatedSpectrum.spectrum = simulatedSpectrum.spectrum
            substance.referenceSpectra = [simulatedSpectrum.spectrum]
            sample.spectra = [simulatedSpectrum.spectrum]
        else:
            # If creating from scratch
            # Ask the user for a substance name. Checking for duplicates.
            substanceName = askString(title='Substance Name',
                                      prompt='Please enter a name of the substance.')
            while substanceName is not None and substanceName in [substance.name for substance in self.project.substances]:
                showWarning('Substance already exists',
                            'Please create a new substance.')
                substanceName = askString(title='Substance Name',
                                          prompt='Please enter a name of the substance.')
            if substanceName is None:
                return
            simulatedSpectrum = self.simulator.spectrumFromScratch(substanceName, frequency, points, limits)
            substance = self.project.newSubstance(name=substanceName,
                                                  labelling='metabolite',
                                                  substanceType='Molecule')
            sample = self.project.newSample(name=f'{substanceName}_sample',
                                                 pH=7.0,
                                                 ionicStrength=None,
                                                 amount=None,
                                                 amountUnit=None,
                                                 isVirtual=False,
                                                 isHazardous=None,
                                                 creationDate=None,
                                                 batchIdentifier=None,
                                                 plateIdentifier=None,
                                                 rowNumber=None,
                                                 columnNumber=None,
                                                 comment=None,
                                                 amountUnits='µL',
                                                 ionicStrengthUnits='mM')
            sample_component = sample.newSampleComponent(name=substanceName,
                                                         labelling='metabolite',
                                                         role='Compound',
                                                         concentrationUnit='mol/mol',
                                                         concentration=100.0)
        simulatedSpectrum.scaleSpectrum(max(referenceSpectrum.intensities))
        frame = self.setupSimulationTab(substance, sample, simulatedSpectrum)
        if self.simulationType == 'Spin System':
            self.setupSsmWidgets(frame, fileData)
        elif self.simulationType == 'Peak List':
            self.setupPeakListWidgets(frame, fileData)

    def setupSimulationTab(self, substance, sample, simulatedSpectrum):
        # Set up the tab frame where everything is stored
        frame = Frame(self.scrollAreaLayout,
                      setLayout=True)
        frame.substance = substance
        frame.sample = sample
        frame.simulatedSpectrum = simulatedSpectrum
        frame.multipletWidgetsFrames = OD()
        frame.labels = OD()
        frame.spinBoxes = OD()
        frame.buttons = OD()
        frame.infiniteLines = OD()
        frame.multipletSpinboxLabel = None
        frame.multipletSpinbox = None

        # Callbacks for tab-based widgets
        def nameChange(name):
            substanceName = name.replace(' ', '_')
            frame.substance.rename(name=f'{name}_substance', labelling='metabolite')
            frame.sample.name = f'{name}_sample'
            frame.simulatedSpectrum.spectrum.name = f'{name}_spectrum'

        def widthChange(width):
            simulatedSpectrum.setGlobalWidthScale(width)

        def scaleChange(scale):
            scale = 10**scale
            simulatedSpectrum.spectrum.scale = scale

        def frequencyChange(frequency):
            simulatedSpectrum.setFrequency(frequency)

        # Add a widget for setting the metabolite name
        substanceName = substance.name
        widget = Label(frame,
                       text=f'Substance Name',
                       grid=(0, 0),
                       hAlign='right')
        nameLineEdit = LineEdit(frame,
                                text=substanceName,
                                grid=(0, 1))
        nameLineEdit.textChanged.connect(nameChange)

        # Add a widget for the simulated spectrum peak width
        widget = Label(frame,
                       text=f'Peak Width Scale (Hz)',
                       grid=(1, 0),
                       hAlign='right')
        frame.widthSpinbox = DoubleSpinbox(frame,
                                     value=1,
                                     decimals=1,
                                     step=0.1,
                                     grid=(1, 1),
                                     min=0.1,
                                     max=5,
                                     callback=widthChange)

        # Add a widget for the simulated spectrum scale
        widget = Label(frame,
                       text='Scale (10^n)',
                       grid=(2, 0),
                       hAlign='right')
        scaleSpinbox = DoubleSpinbox(frame,
                                     value=log10(max(self.referenceSpectrum.intensities)),
                                     decimals=3,
                                     step=0.001,
                                     grid=(2, 1),
                                     min=-10,
                                     max=10,
                                     callback=scaleChange)
        scaleChange(log10(max(self.referenceSpectrum.intensities)))

        # Add a widget for the simulated spectrum frequency
        widget = Label(frame,
                       text=f'Frequency (MHz)',
                       grid=(3, 0),
                       hAlign='right')
        frequency = round(self.referenceSpectrum.spectrometerFrequencies[0] / 10) * 10
        frequencySpinbox = DoubleSpinbox(frame,
                                         value=frequency,
                                         step=10,
                                         grid=(3, 1),
                                         min=10,
                                         max=1200,
                                         callback=frequencyChange)

        # Frames to store the widgets for manipulating the simulation
        frame.simTypeUniqueWidgets = Widget(frame,
                                            setLayout=True,
                                            grid=(4, 0),
                                            gridSpan=(1, 2))

        exportSimulationButton = Button(parent=frame,
                                        text='Export Simulation',
                                        grid=(5, 1),
                                        fixedWidth=130,
                                        callback=self._saveToDatabase)
        Spacer(frame,
               width=1,
               height=1,
               grid=(6, 0))
        self._specParamTabsWidget.addTab(frame, substanceName)
        self._specParamTabsWidget.setCurrentIndex(self._specParamTabsWidget.count() - 1)
        return frame

    def _changeSimulationTab(self, index):
        pass

    def _closeTab(self):
        pass

    def setupSsmWidgets(self, frame, fileData):
        frame.ssmSize = 1
        frame.protonCounts = [1] * 12
        frame.ssmShifts = [0] * 12
        frame.ssmValues = np.zeros((12, 12))

        def changeSsmGuiStyle():
            if self._getValue(frame.ssmStyleButtons) == 'Grid':
                frame.ssmListStyleFrame.hide()
                frame.ssmGridStyleFrame.show()
            elif self._getValue(frame.ssmStyleButtons) == 'List':
                frame.ssmGridStyleFrame.hide()
                frame.ssmListStyleFrame.show()

        def multipletChange(multiplets):
            frame.ssmSize = multiplets
            for key in frame.spinBoxes.keys():
                keyNum = int(key.split('_')[-1])
                if keyNum <= multiplets:
                    frame.spinBoxes[key].show()
                    if key.startswith('ListCoupling'):
                        frame.labels[key].show()
                else:
                    frame.spinBoxes[key].hide()
                    if key.startswith('ListCoupling'):
                        frame.labels[key].hide()
            for key in frame.multipletWidgetsFrames.keys():
                keyNum = int(key.split('_')[-1])
                if keyNum <= multiplets:
                    frame.multipletWidgetsFrames[key].show()
                else:
                    frame.multipletWidgetsFrames[key].hide()

        # Radio buttons for chosing what view the user whants to see the ssm grid in.
        labelWidget = Label(frame.simTypeUniqueWidgets,
                            'Spin System Style',
                            grid=(0, 0),
                            hAlign='right')
        frame.ssmStyleButtons = RadioButtons(frame.simTypeUniqueWidgets,
                                             grid=(0, 1),
                                             texts=['List', 'Grid'],
                                             selectedInd=0,
                                             callback=changeSsmGuiStyle)

        # Spinbox for the number of multiplets
        frame.multipletSpinboxLabel = Label(frame.simTypeUniqueWidgets,
                                            text='Total Multiplets',
                                            grid=(1, 0),
                                            hAlign='right')
        frame.multipletSpinbox = Spinbox(frame.simTypeUniqueWidgets,
                                         value=frame.ssmSize,
                                         grid=(1, 1),
                                         min=1,
                                         max=10,
                                         callback=multipletChange)

        # Create the frames to store the simulation spinboxes
        frame.ssmListStyleFrame = Widget(frame.simTypeUniqueWidgets,
                                   setLayout=True,
                                   grid=(2, 0),
                                   gridSpan=(1, 2))
        frame.ssmGridStyleFrame = Widget(frame.simTypeUniqueWidgets,
                                   setLayout=True,
                                   grid=(2, 0),
                                   gridSpan=(1, 2),
                                   hidden=True)

        # Populate the ssmListStyleFrame
        Label(frame.ssmListStyleFrame,
              text='Proton Counts',
              grid=(0, 1),
              hAlign='right')
        Label(frame.ssmListStyleFrame,
              text='Chemical Shift (ppm)',
              grid=(0, 2),
              hAlign='right')
        for rowNum in range(1, 13):
            multipletFrame = Widget(frame.ssmListStyleFrame,
                                    setLayout=True,
                                    grid=(rowNum, 0),
                                    gridSpan=(1, 3))
            frame.multipletWidgetsFrames[f'Multiplet_{rowNum}'] = multipletFrame
            Label(multipletFrame,
                  text=f'Multiplet {rowNum}',
                  grid=(0, 0),
                  hAlign='right')
            widget = self.createProtonCountSpinbox(frame, multipletFrame, rowNum, (0, 1))
            frame.spinBoxes[f'ListProtonCount_{rowNum}'] = widget
            widget = self._createSsmGridSpinbox(frame, multipletFrame, rowNum, rowNum, (0, 2))
            frame.spinBoxes[f'ListChemicalShift_{rowNum}'] = widget
            mlf = MoreLessFrame(multipletFrame,
                                name='Couplings',
                                grid=(1, 1),
                                gridSpan=(1, 2),
                                showMore=False)
            couplingsFrame = mlf.contentsFrame
            for index in range(1, 13):
                if index == rowNum:
                    continue
                label = Label(couplingsFrame,
                              text=f'Multiplet {index}',
                              grid=(index, 0),
                              hAlign='right')
                frame.labels[f'ListCoupling_{rowNum}_{index}'] = label
                widget = self._createSsmGridSpinbox(frame, couplingsFrame, rowNum, index, (index, 1))
                frame.spinBoxes[f'ListCoupling_{rowNum}_{index}'] = widget

        # Populate the ssmGridStyleFrame
        Label(frame.ssmGridStyleFrame,
              text=f'Proton Counts',
              grid=(0, 0),
              hAlign='right')
        for rowNum in range(1, 13):
            widget = self.createProtonCountSpinbox(frame, frame.ssmGridStyleFrame, rowNum, (0, rowNum + 2))
            frame.spinBoxes[f'GridProtonCount_{rowNum}'] = widget
            frame.simulatedSpectrum.multiplets[str(rowNum)] = {'center': float(0), 'indices': [rowNum]}
            for colNum in range(1, 13):
                if rowNum <= colNum:
                    widget = self._createSsmGridSpinbox(frame, frame.ssmGridStyleFrame, rowNum, colNum, (rowNum + 1, colNum + 2))
                    if rowNum == colNum:
                        frame.spinBoxes[f'GridChemicalShift_{rowNum}'] = widget
                    else:
                        frame.spinBoxes[f'GridCoupling_{rowNum}_{colNum}'] = widget

        if fileData is not None:
            ssmTable = self.nefReader.load_ccpn_datatable(self.project, fileData['ccpn_datatable_ssmTable'])
            self.simplifySsmDataFromNef(ssmTable)
            frame.ssmTable = ssmTable
        else:
            frame.ssmSize = 1
            frame.ssmValues = np.zeros((12, 12))
            columns = [f'multiplet_{i + 1}' for i in range(12)]
            frame.ssmTable = pd.DataFrame(frame.ssmValues, columns=columns)
        multipletChange(frame.ssmSize)

        # setupSsmGrid()

    def setupPeakListWidgets(self, frame, fileData):
        frame.multipletCount = 0
        frame.peakCount = 0
        frame.unassignedPeakCount = 0

        def addMultiplet():
            def addPeak():
                def changePeakCenter():
                    peakCenter = peakCenterSpinbox.value()
                    frame.simulatedSpectrum.movePeak(peakId, peakCenter)

                def deletePeak():
                    frame.simulatedSpectrum.signals = frame.simulatedSpectrum.signals.drop(peakId)
                    frame.simulatedSpectrum.setSpectrumLineshape()
                    peakLabel.deleteLater()
                    multipletFrame.peakSpinBoxes.pop(f'Peak_{peakId}')
                    peakCenterSpinbox.deleteLater()
                    deletePeakButton.deleteLater()

                frame.peakCount += 1
                peakId = frame.peakCount
                frame.simulatedSpectrum.signals.loc[frame.peakCount] = {'chemical_shift': multipletCenterSpinbox.value(),
                                                                                 'height': 1.0,
                                                                                 'width': frame.widthSpinbox.value(),
                                                                                 'multiplet_id': multipletId}
                peakLabel = Label(peaksFrame,
                                  text=f'Peak {peakId}',
                                  grid=(peakId + 1, 0),
                                  hAlign='right')
                peakCenterSpinbox = DoubleSpinbox(peaksFrame,
                                                  value=multipletCenterSpinbox.value(),
                                                  step=0.0001,
                                                  grid=(peakId + 1, 1),
                                                  min=-2,
                                                  max=12,
                                                  callback=changePeakCenter)
                multipletFrame.peakSpinBoxes[f'Peak_{peakId}'] = peakCenterSpinbox
                deletePeakButton = Button(parent=peaksFrame,
                                          icon=Icon('icons/window-close'),
                                          grid=(peakId + 1, 2),
                                          callback=deletePeak,
                                          hAlign='right')
                frame.simulatedSpectrum.setSpectrumLineshape()

            def changeMultipletCenter():
                oldMultipletCenter = frame.simulatedSpectrum.multiplets.loc[multipletId, 'center']
                multipletCenter = multipletCenterSpinbox.value()
                frame.simulatedSpectrum.moveMultiplet(multipletId, multipletCenter)
                diff = multipletCenter - oldMultipletCenter
                frame.simulatedSpectrum.update = False
                for key in multipletFrame.peakSpinBoxes:
                    multipletFrame.peakSpinBoxes[key].setValue(multipletFrame.peakSpinBoxes[key].value() + diff)
                frame.simulatedSpectrum.update = True
                for lineWidget in [frame.infiniteLines[key] for key in frame.infiniteLines if key.split('-')[-1] == str(multipletId)]:
                    lineWidget.setValue(multipletCenter)

            def removeMultiplet():
                frame.simulatedSpectrum.multiplets = frame.simulatedSpectrum.multiplets.drop(multipletId)
                frame.simulatedSpectrum.signals = frame.simulatedSpectrum.signals.drop(frame.simulatedSpectrum.signals.loc[frame.simulatedSpectrum.signals['multiplet_id'] == multipletId].index)
                frame.simulatedSpectrum.setSpectrumLineshape()
                multipletFrame.deleteLater()

            multipletFrame = Widget(frame.multipletsFrame,
                                    setLayout=True,
                                    grid=(frame.multipletCount, 0))
            multipletFrame.peakSpinBoxes = OD()
            frame.multipletCount += 1
            multipletId = frame.multipletCount
            frame.simulatedSpectrum.multiplets.loc[multipletId] = {'center': 0.0, 'scale': 1.0}
            frame.multipletWidgetsFrames[f'Multiplet_{multipletId}'] = multipletFrame
            Label(multipletFrame,
                  text=f'Multiplet {multipletId}',
                  grid=(0, 0),
                  hAlign='right')
            Button(parent=multipletFrame,
                   icon=Icon('icons/window-close'),
                   grid=(0, 1),
                   callback=removeMultiplet,
                   hAlign='right')
            Label(multipletFrame,
                  text=f'Chemical shift (ppm)',
                  grid=(1, 0),
                  hAlign='right')
            multipletCenterSpinbox = DoubleSpinbox(multipletFrame,
                                                   value=0,
                                                   step=0.0001,
                                                   grid=(1, 1),
                                                   min=-2,
                                                   max=12,
                                                   callback=changeMultipletCenter)
            frame.spinBoxes[f'Multiplet_{multipletId}'] = multipletCenterSpinbox
            Button(parent=multipletFrame,
                   text='Add peak',
                   grid=(2, 1),
                   callback=addPeak)
            mlf = MoreLessFrame(multipletFrame,
                                name='Peaks',
                                grid=(3, 1),
                                showMore=False)
            peaksFrame = mlf.contentsFrame
            Label(peaksFrame,
                  text='Chemical shift (ppm)',
                  grid=(0, 1))

            # if frame.simulatedSpectrum.spectrum in self.display.strips[0].spectra:
            #     for strip in self.display.strips:
            #         self._addNewInfiniteLine(strip, multipletIndex, frame.spinBoxes[f'Multiplet_{multipletIndex}_ChemicalShift'])

        def addUnassignedPeak():
            pass

        frame.addMultipletButton = Button(parent=frame.simTypeUniqueWidgets,
                                          text='Add multiplet',
                                          grid=(0, 2),
                                          callback=addMultiplet)
        frame.addUnassignedPeakButton = Button(parent=frame.simTypeUniqueWidgets,
                                               text='Add unassigned peak',
                                               grid=(0, 3),
                                               callback=addUnassignedPeak,
                                               enabled=False)

        frame.multipletsFrame = Widget(frame.simTypeUniqueWidgets,
                                       setLayout=True,
                                       grid=(1, 0),
                                       gridSpan=(1, 4))
        frame.unassignedPeakFrame = Widget(frame.simTypeUniqueWidgets,
                                           setLayout=True,
                                           grid=(2, 0),
                                           gridSpan=(1, 4))








    def clearAllTemporaryWidgets(self, frame):
        # Properly deletes all temporary widgets
        self.clearSignalWidgets(frame)
        if frame.multipletSpinboxLabel is not None and frame.multipletSpinbox is not None:
            frame.multipletSpinboxLabel.deleteLater()
            frame.multipletSpinbox.deleteLater()
            frame.multipletSpinboxLabel = None
            frame.multipletSpinbox = None

    def clearSignalWidgets(self, frame):
        # Properly deletes all temporary widgets that control multiplet location and removes them from their respective
        # ODs
        for dict in [frame.labels, frame.spinBoxes, frame.buttons]:
            for key in list(dict.keys()):
                widget = dict.pop(key)
                widget.deleteLater()
        self.clearInfiniteLines(frame)

    def clearInfiniteLines(self, frame):
        # Properly deletes all infinite line widgets and removes them from the OD
        for key in list(frame.infiniteLines.keys()):
            line = frame.infiniteLines.pop(key)
            line.parent()._CcpnGLWidget.removeInfiniteLine(line)
            line.deleteLater()

    def simplifySsmDataFromNef(self, ssmTable):
        groups = {}
        shiftsCollected = []
        count = 1
        relevantArray = ssmTable.data.to_numpy()
        for i, shift in enumerate(np.diagonal(relevantArray)):
            if shift not in shiftsCollected:
                groups[f'multiplet{count}'] = [i]
                shiftsCollected.append(shift)
                count += 1
            else:
                for mIndex in [j for j in range(len(shiftsCollected)) if shiftsCollected[j] == shift]:
                    otherCouplings = [
                        np.delete(relevantArray[index], groups[f'multiplet{shiftsCollected.index(shift) + 1}'] + [i]) for
                        index in groups[f'multiplet{mIndex + 1}'] + [i]]
                    if (np.array(otherCouplings) == np.array(otherCouplings)[0]).all():
                        groups[f'multiplet{shiftsCollected.index(shift) + 1}'].append(i)
                        break
                    elif mIndex == [j for j in range(len(shiftsCollected)) if shiftsCollected[j] == shift][-1]:
                        groups[f'multiplet{count}'] = [i]
                        shiftsCollected.append(shift)
                        count += 1
        ssmSize = len(groups)
        penalty = 0
        for index, group in enumerate(groups):
            self.protonCounts[index] = len(groups[group])
            self.ssmShifts[index] = shiftsCollected[index]
            if len(groups[group]) > 1:
                indexTargets = list(np.array(groups[group][1:]) - penalty)
                relevantArray = np.delete(np.delete(relevantArray, indexTargets, 0), indexTargets, 1)
                penalty += len(groups[group][1:])
        self.ssmValues = np.pad(relevantArray, [(0, 12 - self.ssmSize), (0, 12 - self.ssmSize)], mode='constant')

    def setupSsmGrid(self):
        # Sets up the core widgets for manipulating a Spin System Matrix, which is just the number of multiplets, aka:
        # the size of the ssm grid.
        self.grid = (6, 0)
        if self.isSimulation:
            self.clearAllTemporaryWidgets()
        self.multipletSpinboxLabel = Label(self.scrollAreaLayout, text='Total Multiplets', grid=self.grid,
                                           gridSpan=(1, 2))
        _setWidgetProperties(self.multipletSpinboxLabel, 200)
        self.grid = _addColumn(_addColumn(self.grid))
        self.multipletSpinbox = Spinbox(self.scrollAreaLayout, value=self.ssmSize, grid=self.grid, gridSpan=(1, 1), min=1, max=10,
                                        callback=self._multipletChange)
        _setWidgetProperties(self.multipletSpinbox, 200)
        self._multipletChange(self.ssmSize)

    def _multipletChange(self, multiplets):
        # Callback when changing the number of multiplets. Simply calls the methods to refresh the grid or list with new
        # specifications.
        self.ssmSize = multiplets
        if self._getValue(self.ssmStyleButtons) == 'Grid':
            self.refreshSsmGrid()
        if self._getValue(self.ssmStyleButtons) == 'List':
            self.refreshSsmList()

    def refreshSsmGrid(self, frame):
        # Refreshes the temporary widgets when the module is in the grid style of viewing the ssm. Simpler than trying
        # to add or delete the last row and column.
        self.clearSignalWidgets(frame)
        self._guiGridToRealSsm(frame)
        frame.labels['ProtonCountLabel'] = Label(frame.multipletWidgets,
                                                          text='Proton Counts',
                                                          grid=(0, 1))
        for i in range(frame.ssmSize):
            self.createProtonCountSpinbox(frame, i, (0, i + 2))
            frame.simulatedSpectrum.multiplets[str(i)] = {'center': float(0), 'indices': [i]}
            for j in range(frame.ssmSize):
                if i <= j:
                    self._createSsmGridSpinbox(frame, i, j, (i + 1, j + 2))

    def refreshSsmList(self, frame):
        # Refreshes the temporary widgets when the module is in the list style of viewing the ssm.
        self.clearSignalWidgets(frame)
        self._guiGridToRealSsm(frame)
        frame.labels['ProtonCountLabel'] = Label(frame.multipletWidgets,
                                                          text='Proton Counts',
                                                          grid=(0, 2))
        frame.labels['ChemicalShiftLabel'] = Label(frame.multipletWidgets,
                                                            text='Chemical Shift (ppm)',
                                                            grid=(0, 3))
        for i in range(frame.ssmSize):
            frame.labels[f'MultipletLabel_{i + 1}'] = Label(frame.multipletWidgets,
                                                                     text=f'Multiplet {i + 1}',
                                                                     grid=(i + 1, 0))
            self.createProtonCountSpinbox(frame, i, (i + 1, 2))
            frame.simulatedSpectrum.multiplets[str(i)] = {'center': float(0), 'indices': [i]}
            self._createSsmGridSpinbox(frame, i, i, (i + 1, 3))

    def createProtonCountSpinbox(self, frame, multipletFrame, index, grid):
        # Creates a spinbox to change the proton count for a given multiplet.
        def changeProtonCount():
            count = widget.value()
            protonCounts = frame.protonCounts
            protonCounts[index-1] = count
            frame.protonCounts = protonCounts
            self._guiGridToRealSsm(frame)
            frame.simulatedSpectrum.updateLineshapeFromSpinSystem()

        widget = Spinbox(multipletFrame,
                         value=frame.protonCounts[index-1],
                         step=1,
                         grid=grid)
        widget.setRange(1, 6)
        widget.valueChanged.connect(changeProtonCount)
        return widget
        frame.spinBoxes[f'ProtonSpinbox-{index}'] = widget

    def _createSsmGridSpinbox(self, frame, widgetFrame, row, column, grid):
        # Creates a spinbox widget for either multiplet center or coupling constant depending on its location in the
        # real ssm grid. If the widget is for multiplet center and there is an active display, it will call the method
        # to create the appropriate infinite lines.
        ssmRow = row-1
        ssmColumn = column-1

        def changeMultipletCenter():
            shift = widget.value()
            shifts = frame.ssmShifts
            shifts[ssmRow] = shift
            frame.ssmShifts = shifts
            frame.ssmValues[ssmRow][ssmRow] = shift
            self._guiGridToRealSsm(frame)
            frame.simulatedSpectrum.updateLineshapeFromSpinSystem()
            frame.simulatedSpectrum.multiplets[multipletId]['center'] = shift
            for lineWidget in [frame.infiniteLines[key] for key in frame.infiniteLines if key.split('-')[-1] == (str(ssmColumn))]:
                lineWidget.setValue(shift)

        def changeCouplingConstant():
            coupling = widget.value()
            frame.ssmValues[ssmColumn][ssmRow] = coupling
            frame.ssmValues[ssmRow][ssmColumn] = coupling
            self._guiGridToRealSsm(frame)
            frame.simulatedSpectrum.updateLineshapeFromSpinSystem()

        widget = DoubleSpinbox(widgetFrame,
                               value=frame.ssmValues[ssmRow][ssmColumn],
                               decimals=4,
                               step=0.0001,
                               grid=grid,
                               gridSpan=(1, 1))
        if row == column:
            # frame.spinBoxes[f'Signal_{column}_ChemicalShift'] = widget
            multipletId = str(column)
            widget.valueChanged.connect(changeMultipletCenter)
            widget.setRange(-2, 12)
            if self.display is not None:
                for strip in self.display.strips:
                    self._addNewInfiniteLine(strip, column, widget)
        else:
            # frame.spinBoxes[f'Signals_{column}_{ssmRow}_CouplingConstant'] = widget
            widget.valueChanged.connect(changeCouplingConstant)
            widget.setRange(-20, 20)
            widget.setSingleStep(0.1)
        widget.coordinates = (ssmRow, ssmColumn)
        return widget

    def _guiGridToRealSsm(self, frame):
        # Converts the values in the spinbox widgets from a simplified view into the true ssm for signal calculation.
        multiplets = frame.ssmSize
        guiGrid = frame.ssmValues[:multiplets, :multiplets]
        protonCounts = frame.protonCounts[:multiplets]
        shifts = frame.ssmShifts[:multiplets]
        RealSsm = []
        count = 0
        for i, row in enumerate(guiGrid):
            for j in range(protonCounts[i]):
                newrow = []
                for k, value in enumerate(row):
                    count += 1
                    if k == i:
                        newrow += [0] * protonCounts[k]
                    else:
                        newrow += [value] * protonCounts[k]
                RealSsm.append(newrow)
        ss_matrix = np.array(RealSsm, dtype='float')
        realShifts = []
        for i, shift in enumerate(shifts):
            realShifts += [shift] * protonCounts[i]
        for i, shift in enumerate(realShifts):
            ss_matrix[i][i] = shift
        frame.simulatedSpectrum.ssm = ss_matrix
        frame.ssmTable.data = pd.DataFrame(ss_matrix, columns=[f'multiplet{i + 1}' for i in range(len(ss_matrix))])

    ##########################################
    # Peak-list based simulation subroutines #
    ##########################################

    def _refreshPeakListWidgets(self, frame):
        self.clearAllTemporaryWidgets(frame)
        self.grid = (0, 0)
        frame.signalCount = 0
        for index, multiplet in enumerate(frame.simulatedSpectrum.multiplets):
            # self._buildPeakListMultipletHeaders(index + 1)
            frame.labels[f'ChemicalShift_label_{index}'] = Label(frame.signalWidgets,
                                                                          text=f'Multiplet {index}',
                                                                          grid=(index + 1, 0))
            self.grid = _addRow(self.grid)
            self._addPeakListMultipletGuiRow(frame, index, frame.simulatedSpectrum.multiplets[multiplet]['center'])
            self.grid = _addRow(self.grid)
            self._buildPeakSimulationHeaders(frame, index)
            self.grid = _addRow(self.grid)
            for peak in [peak for peak in frame.simulatedSpectrum.signals.iterrows() if peak['multiplet_id'] == multiplet]:
                self._addPeakListPeakGuiRow(frame, index, peak['chemical_shift'], peak['height'])
                self.grid = _addRow(self.grid)

    def _buildPeakListMultipletHeaders(self, frame, index):
        frame.labels[f'ChemicalShift_label_{index}'] = Label(frame.signalWidgets,
                                                                      text=f'Multiplet {index}',
                                                                      grid=(index + 1, 0))

    def _buildPeakSimulationHeaders(self, frame, index):
        def createNewPeak():
            self._addPeakListPeak(index, frame, frame.simulatedSpectrum.multiplets[str(index)]['center'], 1)
            self._refreshPeakListWidgets(frame)

        grid = self.grid
        grid = _addColumn(grid)
        labelWidget = Label(frame.peakListWidgets,
                            text='Chemical Shift (ppm)',
                            grid=grid,
                            gridSpan=(1, 2))
        frame.labels['ChemicalShift_label'] = labelWidget
        grid = _addColumn(grid)
        labelWidget = Label(frame.peakListWidgets,
                            text='Relative Intensity',
                            grid=grid,
                            gridSpan=(1, 2))
        frame.labels['RelativeIntensity_label'] = labelWidget
        grid = _addColumn(_addColumn(grid))
        buttonWidget = Button(frame.peakListWidgets,
                              text='New Signal',
                              grid=grid,
                              gridSpan=(1, 2),
                              callback=createNewPeak)
        _setWidgetProperties(buttonWidget, 200)
        frame.labels['NewSignalButton'] = buttonWidget

    def _createNewMultiplet(self, frame):
        self._addPeakListMultiplet(frame, 0)
        self._addPeakListPeak(frame, 0, 0, 1)
        self._refreshPeakListWidgets(frame)

    def _addPeakListMultiplet(self, frame, center):
        count = len(frame.simulatedSpectrum.multiplets) + 1
        frame.simulatedSpectrum.multiplets[f'{count}'] = {'center': center, 'indices': [count - 1]}

    def _addPeakListPeak(self, frame, multipletIndex, shift, intensity):
        # frame.simulatedSpectrum.peakList.append((shift, intensity, frame.simulatedSpectrum.width / frame.simulatedSpectrum.frequency, str(multipletIndex)))
        frame.simulatedSpectrum.signals.append(pd.DataFrame(data=[[shift, intensity, frame.simulatedSpectrum.widthScale, multipletIndex]], columns=signalColumns))
        # frame.simulatedSpectrum.signals.iloc[len(frame.simulatedSpectrum.signals)] = (shift, intensity, frame.simulatedSpectrum.widthScale, multipletIndex)

    def _addPeakListMultipletGuiRow(self, frame, multipletIndex, center):
        def centerChange():
            multipletCenter = frame.spinBoxes[f'Multiplet_{multipletIndex}_ChemicalShift'].value()
            frame.simulatedSpectrum.moveMultiplet(str(multipletIndex + 1), multipletCenter)
            for spinboxKey in [key for key in frame.spinBoxes if key.endswith('Position') and key.split('_')[2] == str(multipletIndex)]:
                frame.spinBoxes[spinboxKey].setValue(multipletCenter)
            for lineWidget in [frame.temporaryInfiniteLines[key] for key in frame.temporaryInfiniteLines if key.split('-')[-1] == (str(multipletIndex - 1))]:
                lineWidget.setValue(multipletCenter)

        grid = self.grid
        grid = _addColumn(grid)
        frame.spinBoxes[f'Multiplet_{multipletIndex}_ChemicalShift'] = DoubleSpinbox(frame.multipletWidgets,
                                                                                              value=center,
                                                                                              decimals=4,
                                                                                              step=0.0001,
                                                                                              grid=grid,
                                                                                              gridSpan=(1, 1),
                                                                                              min=0,
                                                                                              max=100,
                                                                                              callback=centerChange)
        if self.display is not None:
            if frame.simulatedSpectrum.spectrum in self.display.strips[0].spectra:
                for strip in self.display.strips:
                    self._addNewInfiniteLine(strip, multipletIndex, frame.spinBoxes[f'Multiplet_{multipletIndex}_ChemicalShift'])

    def _addPeakListPeakGuiRow(self, frame, multipletIndex, shift=0, intensity=1, spinboxes=True):
        # Creates a row of spin-box widgets and a vertical infinite line for manipulating a single unknown signal.
        # Also builds the unit labels if it's the first call.
        def shiftChange():
            shift = frame.spinBoxes[f'Signal_{count}_{multipletIndex}_Position'].value()
            frame.simulatedSpectrum.movePeak(str(count), shift)

        def heightChange():
            height = frame.spinBoxes[f'Signal_{count}_Height'].value()
            frame.simulatedSpectrum.scaleMultiplet(str(count), height)

        grid = self.grid
        count = frame.signalCount + 1
        frame.signalCount = count

        labelWidget = Label(frame.signalWidgets,
                            text=f'Signal {count}',
                            grid=grid)
        frame.labels[f'Signal_{count}_label'] = labelWidget
        grid = _addColumn(grid)
        frame.spinBoxes[f'Signal_{count}_{multipletIndex}_Position'] = DoubleSpinbox(frame.signalWidgets,
                                                                                              value=shift,
                                                                                              decimals=4,
                                                                                              step=0.0001,
                                                                                              grid=grid,
                                                                                              gridSpan=(1, 1),
                                                                                              min=0,
                                                                                              max=100,
                                                                                              callback=shiftChange)
        grid = _addColumn(grid)
        frame.spinBoxes[f'Signal_{count}_Height'] = DoubleSpinbox(frame.signalWidgets,
                                                                           value=intensity,
                                                                           decimals=2,
                                                                           step=0.01,
                                                                           grid=grid,
                                                                           gridSpan=(1, 1),
                                                                           min=-7,
                                                                           max=7,
                                                                           callback=heightChange)

    def addSignalFromPeaks(self, frame):
        # Sets the simulated spectrum peak-list to match the peaks picked in the current real spectrum.
        peakMax = max([peak.height for peak in self.referenceSpectrum.peaks])
        if len(self.referenceSpectrum.multiplets) > 0:
            for i, multiplet in enumerate(self.referenceSpectrum.multiplets):
                self._addPeakListMultiplet(frame, multiplet.position[0])
                for j, peak in enumerate(multiplet.peaks):
                    self._addPeakListPeak(frame, i + 1, peak.position[0], peak.height / peakMax)
        else:
            self._addPeakListMultiplet(0)
            for peak in self.referenceSpectrum.peaks:
                self._addPeakListPeak(frame, 0, 0, 1)
        self._refreshPeakListWidgets(frame)

    def _saveToDatabase(self):
        databasePath = self.databaseLocationLineEdit.text()
        filepath = f'{databasePath}/{self.metaboliteName}.nef'
        spectrum = self.simulatedSpectrum.spectrum
        pdlist = [self.substance.pid, self.sample.pid, spectrum.pid, spectrum.peakLists[0].pid,
                  self.ssmTable.pid]
        exportNef(self.project, path=filepath, pidList=pdlist, overwriteExisting=True)
        showInfo('Simulation Saved', f'Filepath: {filepath}')

    def _loadDatabaseEntry(self):
        self.dialog = NefFileDialog(directory=self._getValue(self.databaseLocationLineEdit))
        self.dialog.exec_()
        fileData = self.nefReader.getNefData(path=self.dialog.selectedFile())
        self._createNewSimulation(fileData=fileData)

    def _getValue(self, widget):
        # Get the current value of the widget:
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

    def _displayCreated(self, data):
        # empty callback method reserved for an instance where creating a display needs to notify
        pass

    def _stripCreated(self, data):
        # empty callback method reserved for an instance where creating a strip needs to notify
        pass

    def _spectrumViewCreated(self, data):
        spectrumView = data[Notifier.OBJECT]
        if spectrumView.spectrum in [self._specParamTabsWidget.widget(i).simulatedSpectrum.spectrum for i in range(self._specParamTabsWidget.count())] and spectrumView.strip.spectrumDisplay in self.displaysWidget.getDisplays():
            tabFrame = [self._specParamTabsWidget.widget(i) for i in range(self._specParamTabsWidget.count()) if self._specParamTabsWidget.widget(i).simulatedSpectrum.spectrum == spectrumView.spectrum][0]
            # Currently the notifier will only fire once if a new spectrum is added to a display with more than one strip.
            # The following if clause checks if the spectrumView's strip is the first in the display.
            # This only happens when we add a new spectrum to the spectrum display and not when creating a new strip.
            if spectrumView.strip == spectrumView.strip.spectrumDisplay.strips[0]:
                for strip in spectrumView.strip.spectrumDisplay.strips:
                    self._addInfiniteLinesToStrip(strip, tabFrame)
            else:
                self._addInfiniteLinesToStrip(spectrumView.strip, tabFrame)

    def _peakCreated(self, data):
        print('peak created')

    def _displayDeleted(self, data):
        display = data[Notifier.OBJECT]
        if display == self.display:
            self.displayPulldown.setIndex(0)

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

    def _peakDeleted(self, data):
        print('peak deleted')

    def _peakChanged(self, data):
        # Callback method for if a peak is moved. Idea was to be able to edit the simulations using peak objects but
        # this added a lot of complications.
        print('peak changed')
        # peak = data[Notifier.OBJECT]
        # for index, spinbox in enumerate([self.temporarySpinboxes[key] for key in self.temporarySpinboxes if key.endswith('ChemicalShift') and key.split('_')[1] == peak.id.split('.')[-1]]):
        #     if spinbox.value != peak.position[-1]:
        #         spinbox.setValue(peak.position[-1])
        # for index, spinbox in enumerate([self.temporarySpinboxes[key] for key in self.temporarySpinboxes if key.endswith('Height') and key.split('_')[1] == peak.id.split('.')[-1]]):
        #     if spinbox.value != peak.height:
        #         spinbox.setValue(peak.height)

    def _getTabFrames(self):
        return [self._specParamTabsWidget.widget(i) for i in range(self._specParamTabsWidget.count())]

    def _addInfiniteLinesToDisplay(self, display):
        """Adds all the infinite lines to all strips in a display."""
        tabFrames = self._getTabFrames()
        simulatedSpectra = [tabFrame.simulatedSpectrum for tabFrame in tabFrames]
        for spectrumView in [spectrumView for spectrumView in display.spectrumViews if spectrumView.spectrum in [simspec.spectrum for simspec in simulatedSpectra]]:
            tabFrame = [self._specParamTabsWidget.widget(i) for i in range(self._specParamTabsWidget.count()) if self._specParamTabsWidget.widget(i).simulatedSpectrum.spectrum == spectrumView.spectrum][0]
            self._addInfiniteLinesToStrip(spectrumView.strip, tabFrame)

    def _addInfiniteLinesToStrip(self, strip, tabFrame):
        # Adds all the infinite lines to a strip.
        for index, spinbox in enumerate([tabFrame.spinBoxes[key] for key in tabFrame.spinBoxes if key.endswith('ChemicalShift')]):
            self._addNewInfiniteLine(strip, index, spinbox, tabFrame)

    def _addNewInfiniteLine(self, strip, index, spinbox, tabFrame):
        # Creates a single infinite line in a given strip. Must also be given a spinbox to manipulate. Index refers to
        # which multiplet it manipulates and allows the spinbox to find it.
        def lineValueChange():
            shift = newLineWidget.values
            if spinbox.value() != shift:
                spinbox.setValue(shift)

        brush = hexToRgbRatio(tabFrame.simulatedSpectrum.spectrum.sliceColour) + (0.3,)
        newLineWidget = strip._CcpnGLWidget.addInfiniteLine(values=spinbox.value(),
                                                            colour=brush,
                                                            movable=True,
                                                            lineStyle='dashed',
                                                            lineWidth=2.0,
                                                            obj=tabFrame.simulatedSpectrum.spectrum,
                                                            orientation='v')
        newLineWidget.valuesChanged.connect(lineValueChange)
        tabFrame.infiniteLines[f'Line-{strip.id}-{index}'] = newLineWidget


if __name__ == '__main__':
    from PyQt5 import QtGui, QtWidgets
    from ccpn.ui.gui.widgets.Application import TestApplication
    from ccpn.ui.gui.widgets.CcpnModuleArea import CcpnModuleArea


    n = 300
    pos = numpy.random.normal(size=(2, n), scale=1e-5)
    spots = [{'pos': pos[:, i], 'data': 1} for i in range(n)] + [{'pos': [0, 0], 'data': 1}]

    app = TestApplication()
    win = QtWidgets.QMainWindow()

    moduleArea = CcpnModuleArea(mainWindow=None)
    module = CreateDatabaseReferenceModule(mainWindow=None, name='My Module')
    moduleArea.addModule(module)

    module.scatterPlot.addPoints(spots)

    win.setCentralWidget(moduleArea)
    win.resize(1000, 500)
    win.setWindowTitle('Testing %s' % module.moduleName)
    win.show()

    app.start()
    win.close()
