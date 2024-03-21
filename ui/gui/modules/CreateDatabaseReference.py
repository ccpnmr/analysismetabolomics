#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (https://www.ccpn.ac.uk) 2014 - 2024"
__credits__ = ("Ed Brooksbank, Joanna Fox, Morgan Hayward, Victoria A Higman, Luca Mureddu",
               "Eliza Płoskoń, Timothy J Ragan, Brian O Smith, Gary S Thompson & Geerten W Vuister")
__licence__ = ("CCPN licence. See https://ccpn.ac.uk/software/licensing/")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, https://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Geerten Vuister $"
__dateModified__ = "$dateModified: 2024-03-21 11:51:36 +0000 (Thu, March 21, 2024) $"
__version__ = "$Revision: 3.2.2 $"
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
from ccpn.ui.gui.widgets.MessageDialog import showYesNoWarning, showWarning, showMessage, showYesNo
from ccpn.ui.gui.widgets.ProjectTreeCheckBoxes import ProjectTreeCheckBoxes
from ccpn.ui.gui.widgets.CheckBox import CheckBox
from ccpn.ui.gui.widgets.CheckBoxes import CheckBoxes
from ccpn.ui.gui.widgets.PulldownList import PulldownList
from ccpn.ui.gui.widgets.Spacer import Spacer
from ccpn.ui.gui.widgets.ScrollArea import ScrollArea
from ccpn.ui.gui.widgets.Frame import Frame
from ccpn.ui.gui.widgets.Slider import Slider
from ccpn.ui.gui.widgets.GuiTable import GuiTable
from ccpn.ui.gui.widgets.table.Table import Table
from ccpn.ui.gui.widgets.MessageDialog import showInfo
from ccpn.ui.gui.widgets.FileDialog import NefFileDialog
from ccpn.util.nef import GenericStarParser, StarIo
from ccpn.util.nef.GenericStarParser import SaveFrame, DataBlock, DataExtent, Loop, LoopRow
from functools import partial
from ccpn.core.lib.ContextManagers import undoBlock
from ccpn.util.decorators import logCommand
from ccpn.core.lib.Notifiers import Notifier
from ccpn.AnalysisMetabolomics.lib.testing.Classes.Simulator import Simulator, SimulatedSpectrum
from ccpn.AnalysisMetabolomics.lib.testing.Classes.NefDatabaseCaller import NefDatabaseCaller
import numpy as np
from ccpn.plugins.development.pluginAddons import _addRow, _addColumn, _addVerticalSpacer, _setWidth, _setWidgetProperties
from ccpn.util.Colour import hexToRgbRatio
from ccpn.framework.lib.ccpnNef.CcpnNefIo import CcpnNefReader, exportNef
from ccpn.util.Path import aPath, joinPath
from ccpn.framework.PathsAndUrls import analysisMetabolomicsPath as metPath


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
        self._createDisplayNotifier = Notifier(self.project, Notifier.CREATE, targetName='SpectrumDisplay',
                                               onceOnly=True, callback=self._displayCreated, setterObject=self)
        self._createStripNotifier = Notifier(self.project, Notifier.CREATE, targetName='Strip',
                                             onceOnly=True, callback=self._stripCreated, setterObject=self)
        self._createSpectrumViewNotifier = Notifier(self.project, Notifier.CREATE, targetName='SpectrumView',
                                                    onceOnly=False, callback=self._spectrumViewCreated, setterObject=self)
        self._createPeakNotifier = Notifier(self.project, Notifier.CREATE, targetName='Peak',
                                            onceOnly=False, callback=self._peakCreated, setterObject=self)
        self._deleteDisplayNotifier = Notifier(self.project, Notifier.DELETE, targetName='SpectrumDisplay',
                                               onceOnly=True, callback=self._displayDeleted, setterObject=self)
        self._deleteStripNotifier = Notifier(self.project, Notifier.DELETE, targetName='Strip',
                                             onceOnly=True, callback=self._stripDeleted, setterObject=self)
        self._deleteSpectrumViewNotifier = Notifier(self.project, Notifier.DELETE, targetName='SpectrumView',
                                                    onceOnly=True, callback=self._spectrumViewDeleted, setterObject=self)
        self._deletePeakNotifier = Notifier(self.project, Notifier.DELETE, targetName='Peak',
                                            onceOnly=True, callback=self._peakDeleted, setterObject=self)
        self._changePeakNotifier = Notifier(self.project, Notifier.CHANGE, targetName='Peak',
                                            onceOnly=True, callback=self._peakChanged, setterObject=self)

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

        grid = (0, 0)

        # Pull down for choosing the reference spectrum
        widget = Label(self.scrollAreaLayout, text='Reference Spectrum', grid=grid, gridSpan=(1, 2))
        _setWidgetProperties(widget, 200)
        grid = _addColumn(_addColumn(grid))
        self.spectrumIdPullDown = PulldownList(self.scrollAreaLayout, grid=grid, gridSpan=(1, 2), callback=self._selectSpectrum)
        _setWidgetProperties(self.spectrumIdPullDown, 200)
        self.spectra = [spectrum.id for spectrum in self.project.spectra if spectrum.dimensionCount == 1]
        self.spectrumIdPullDown.setData(self.spectra)
        if len(self.spectra) > 0:
            self._selectSpectrum(self.spectra[0])

        # Pull down to select simulation type
        grid = _addRow(grid)
        self.simulationTypePullDown = PulldownList(self.scrollAreaLayout, grid=grid, gridSpan=(1, 2), tipText=help['SimulationType'], callback=self._chooseSimulationType)
        _setWidgetProperties(self.simulationTypePullDown, 200)
        simulationTypes = ['Spin System', 'Peak List']
        self.simulationTypePullDown.setData(simulationTypes)
        self._chooseSimulationType(simulationTypes[0])

        # Button to create a new simulation
        grid = _addColumn(_addColumn(grid))
        self.simulationTypeButton = Button(parent=self.scrollAreaLayout, text='Create New Simulation', grid=grid, gridSpan=(1, 2), callback=self._createNewSimulation)
        _setWidgetProperties(self.simulationTypeButton, 200)

        # Button to load a simulation from the database
        grid = _addColumn(_addColumn(grid))
        self.loadDatabaseEntryButton = Button(parent=self.scrollAreaLayout, text='Load Database Entry', grid=grid, gridSpan=(1, 2), callback=self._loadDatabaseEntry)
        _setWidgetProperties(self.loadDatabaseEntryButton, 200)

        # Add a widget for setting the metabolite name
        grid = _addRow(grid)
        widget = Label(self.scrollAreaLayout, text=f'Metabolite Name', grid=grid, gridSpan=(1, 2))
        _setWidgetProperties(widget, 200)
        grid = _addColumn(_addColumn(grid))
        self.nameLineEdit = LineEdit(self.scrollAreaLayout, text='User_Defined_Metabolite', grid=grid, gridSpan=(1, 2))
        self.metaboliteName = 'User_Defined_Metabolite'
        self.nameLineEdit.setEnabled(False)
        self.nameLineEdit.textChanged.connect(self._nameChange)
        _setWidgetProperties(self.nameLineEdit, 200)

        # Button to save the current simulation to the database
        grid = _addColumn(_addColumn(grid))
        self.saveToDatabaseButton = Button(parent=self.scrollAreaLayout, text='Save to Database', grid=grid, gridSpan=(1, 2), callback=self._saveToDatabase)
        _setWidgetProperties(self.saveToDatabaseButton, 200)

        # Add a widget for the simulated spectrum peak width
        grid = _addRow(grid)
        widget = Label(self.scrollAreaLayout, text=f'Peak Width Scale', grid=grid, gridSpan=(1, 2))
        _setWidgetProperties(widget, 200)
        grid = _addColumn(_addColumn(grid))
        self.widthSpinbox = DoubleSpinbox(self.scrollAreaLayout, value=1, decimals=1, step=0.1, grid=grid, gridSpan=(1, 2), min=0.1, max=5, callback=self._widthChange)
        _setWidgetProperties(self.widthSpinbox, 150)
        self.widthSpinbox.setEnabled(False)
        grid = _addColumn(grid)
        widget = Label(self.scrollAreaLayout, text=f'Hz', grid=grid, gridSpan=(1, 2))
        _setWidgetProperties(widget, 200)

        # Add a widget for the simulated spectrum scale
        grid = _addRow(grid)
        widget = Label(self.scrollAreaLayout, text='Scale (10^n)', grid=grid, gridSpan=(1, 2))
        _setWidgetProperties(widget, 200)
        grid = _addColumn(_addColumn(grid))
        self.scaleSpinbox = DoubleSpinbox(self.scrollAreaLayout, value=log10(max(self.referenceSpectrum.intensities)), decimals=3, step=0.001, grid=grid, gridSpan=(1, 2), min=-10, max=10, callback=self._scaleChange)
        _setWidgetProperties(self.scaleSpinbox, 150)
        self.scaleSpinbox.setEnabled(False)

        # Add a widget for the simulated spectrum frequency
        grid = _addRow(grid)
        widget = Label(self.scrollAreaLayout, text=f'Frequency', grid=grid, gridSpan=(1, 2))
        _setWidgetProperties(widget, 200)
        grid = _addColumn(_addColumn(grid))
        frequency = round(self.referenceSpectrum.spectrometerFrequencies[0] / 10) * 10
        self.frequencySpinbox = DoubleSpinbox(self.scrollAreaLayout, value=frequency, step=10, grid=grid, gridSpan=(1, 2), min=10, max=1200, callback=self._frequencyChange)
        _setWidgetProperties(self.frequencySpinbox, 150)
        self.frequencySpinbox.setEnabled(False)
        grid = _addColumn(grid)
        widget = Label(self.scrollAreaLayout, text=f'MHz', grid=grid, gridSpan=(1, 2))
        _setWidgetProperties(widget, 200)

    def _setSettingsWidgets(self):
        """
        Creates all the settings widgets
        """
        si = 1
        # Radio buttons for chosing what view the user whants to see the ssm grid in.
        labelWidget = Label(self.settingsWidget, 'Spin System Style', grid=(0, 0))
        self.ssmStyleButtons = RadioButtons(self.settingsWidget, grid=(0, 1), texts=['List', 'Grid'],
                                            selectedInd=0, callback=self._switchSsmStyle)

        # Pull down list for choosing the display for the infinite lines to be created on. If a spectrum display is
        # already open when the module is created, it will automatically pick the most recently created spectrum display
        labelWidget = Label(self.settingsWidget, 'Spectrum Display', grid=(1, 0))
        displays = ['None'] + [display.id for display in self.mainWindow.spectrumDisplays]
        self.displayPulldown = PulldownList(self.settingsWidget, grid=(1, 1), texts=displays, index=len(displays) - 1, callback=self._setDisplay, clickToShowCallback=self._populatedDisplayPulldown)

        labelWidget = Label(self.settingsWidget, 'Database Filepath', grid=(2, 0))
        self.databaseLocationLineEdit = LineEdit(self.settingsWidget, text='', grid=(2, 1), gridSpan=(1, 2))
        self.databaseLocationBrowseButton = Button(parent=self.settingsWidget, text='Browse', grid=(2, 3), gridSpan=(1, 1), callback=self._browseForDatabase)

    def _switchSsmStyle(self):
        if self.isSimulation:
            self.setupSsmGrid()

    def _setDisplay(self, displayId):
        self.clearInfiniteLines()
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

    def _chooseSimulationType(self, type):
        self.simulationType = type

    def _createNewSimulation(self, fileData=None):
        # Enables the core widgets for use, creates the simulated spectrum objects for manipulation and calls the
        # correct methods for the chosen style of simulation to make.
        if type(fileData) == bool:
            fileData = None
        if self.isSimulation:
            self.clearAllTemporaryWidgets()
        self.multipletSpinboxLabel = None
        self.multipletSpinbox = None
        self.nameLineEdit.setEnabled(True)
        self.widthSpinbox.setEnabled(True)
        self.scaleSpinbox.setEnabled(True)
        self.frequencySpinbox.setEnabled(True)
        frequency = self._getValue(self.frequencySpinbox)
        points = len(self.referenceSpectrum.positions)
        limits = (max(self.referenceSpectrum.positions), min(self.referenceSpectrum.positions))
        temperature = self.referenceSpectrum.temperature
        name = 'User_Defined_Metabolite'
        if fileData is not None:
            name = fileData[[key for key in fileData.keys() if key.startswith('ccpn_substance')][0]]['name']
        self.simulatedSpectrum = self.simulator.spectrumFromScratch(name, frequency, points, limits)
        if fileData is not None:
            # If loading from a nef file
            self.substance = self.nefReader.load_ccpn_substance(self.project, self.caller.getMetaboliteData(fileData))
            self.sample = self.nefReader.load_ccpn_sample(self.project, self.caller.getSamplesSaveFrames(fileData))
            # spectrum = self.simulator.buildCcpnSpectrum(self.simulatedSpectrum, temperature, frequency, name)
            self.simulatedSpectrum.spectrum = self.simulatedSpectrum.spectrum
            self.substance.referenceSpectra = [self.simulatedSpectrum.spectrum]
            self.sample.spectra = [self.simulatedSpectrum.spectrum]
        else:
            # If creating from scratch
            self.substance = self.project.newSubstance(name=name,
                                                       labelling='metabolite',
                                                       substanceType='Molecule')
            self.sample = self.project.newSample(name=f'database_reference_{name}',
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
            sample_component = self.sample.newSampleComponent(name=name,
                                                              labelling='metabolite',
                                                              role='Compound',
                                                              concentrationUnit='mol/mol',
                                                              concentration=100.0)
        self.simulatedSpectrum.scaleSpectrum(max(self.referenceSpectrum.intensities))
        if self.simulationType == 'Spin System':
            self.protonCounts = [1] * 12
            self.ssmShifts = [0] * 12
            if fileData is not None:
                self.ssmTable = self.nefReader.load_ccpn_datatable(self.project, fileData['ccpn_datatable_ssmTable'])
                self.simplifySsmDataFromNef()
            else:
                self.ssmSize = 1
                self.ssmValues = np.zeros((12, 12))
                columns = [f'multiplet_{i + 1}' for i in range(12)]
                self.ssmTable = self.project.newDataTable(name='ssmTable', data=pd.DataFrame(self.ssmValues, columns=columns))
            self.setupSsmGrid()
        elif self.simulationType == 'Peak List':
            self.grid = (7, 0)
            self.addMultipletButton = Button(parent=self.scrollAreaLayout, text='Add Multiplet', grid=(6, 0), gridSpan=(1, 2), callback=self._createNewMultiplet)
            _setWidgetProperties(self.addMultipletButton, 200)
            # self._buildPeakSimulationHeaders()
            if len(self.referenceSpectrum.peaks) > 0:
                self.addSignalFromPeaks()
            elif len(self.referenceSpectrum.peaks) < 1:
                raise Exception(f"Please pick at least one peak in spectrum {self.referenceSpectrum.pid}")
        self.isSimulation = True

    def simplifySsmDataFromNef(self):
        groups = {}
        shiftsCollected = []
        count = 1
        relevantArray = self.ssmTable.data.to_numpy()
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
        self.ssmSize = len(groups)
        penalty = 0
        for index, group in enumerate(groups):
            self.protonCounts[index] = len(groups[group])
            self.ssmShifts[index] = shiftsCollected[index]
            if len(groups[group]) > 1:
                indexTargets = list(np.array(groups[group][1:]) - penalty)
                relevantArray = np.delete(np.delete(relevantArray, indexTargets, 0), indexTargets, 1)
                penalty += len(groups[group][1:])
        self.ssmValues = np.pad(relevantArray, [(0, 12 - self.ssmSize), (0, 12 - self.ssmSize)], mode='constant')

    def _nameChange(self, name):
        self.metaboliteName = name.replace(' ', '_')
        self.sample.name = f'{name}_sample'
        self.substance.rename(name=f'{name}_substance', labelling='metabolite')
        self.simulatedSpectrum.spectrum.name = f'{name}_spectrum'

    def _widthChange(self, width):
        self.simulatedSpectrum.setGlobalWidthScale(width)

    def _scaleChange(self, scale):
        scale = 10**scale
        self.simulatedSpectrum.scaleSpectrum(scale)

    def _frequencyChange(self, frequency):
        self.simulatedSpectrum.setFrequency(frequency)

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
        self.multipletSpinbox = Spinbox(self.scrollAreaLayout, value=self.ssmSize, grid=self.grid, gridspan=(1, 1), min=1, max=10,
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

    def refreshSsmGrid(self):
        # Refreshes the temporary widgets when the module is in the grid style of viewing the ssm. Simpler than trying
        # to add or delete the last row and column.
        self.clearSignalWidgets()
        self._guiGridToRealSsm()
        grid = (7, 0)
        self.temporaryLabels['ProtonCountLabel'] = Label(self.scrollAreaLayout, text='Proton Counts', grid=grid)
        _setWidgetProperties(self.temporaryLabels['ProtonCountLabel'], 200)
        for i in range(self.ssmSize):
            self.createProtonCountSpinbox(i, (7, i + 2))
            self.simulatedSpectrum.multiplets[str(i)] = {'center': float(0), 'indices': [i]}
            for j in range(self.ssmSize):
                if i <= j:
                    self._createSsmGridSpinbox(i, j, (i + 8, j + 2))

    def refreshSsmList(self):
        # Refreshes the temporary widgets when the module is in the list style of viewing the ssm.
        self.clearSignalWidgets()
        self._guiGridToRealSsm()
        grid = (7, 0)
        self.temporaryLabels['ProtonCountLabel'] = Label(self.scrollAreaLayout, text='Proton Counts', grid=(7, 2))
        _setWidgetProperties(self.temporaryLabels['ProtonCountLabel'], 100)
        self.temporaryLabels['ChemicalShiftLabel'] = Label(self.scrollAreaLayout, text='Chemical Shift (ppm)', grid=(7, 3))
        _setWidgetProperties(self.temporaryLabels['ChemicalShiftLabel'], 100)
        for i in range(self.ssmSize):
            self.temporaryLabels[f'MultipletLabel_{i + 1}'] = Label(self.scrollAreaLayout, text=f'Multiplet {i + 1}', grid=(i + 9, 0))
            _setWidgetProperties(self.temporaryLabels[f'MultipletLabel_{i + 1}'], 200)
            self.createProtonCountSpinbox(i, (i + 9, 2))
            self.simulatedSpectrum.multiplets[str(i)] = {'center': float(0), 'indices': [i]}
            self._createSsmGridSpinbox(i, i, (i + 9, 3))
            grid = _addColumn(grid)

    def createProtonCountSpinbox(self, index, grid):
        # Creates a spinbox to change the proton count for a given multiplet.
        def changeProtonCount():
            count = widget.value()
            protonCounts = self.protonCounts
            protonCounts[index] = count
            self.protonCounts = protonCounts
            self._guiGridToRealSsm()
            self.simulatedSpectrum.updateLineshapeFromSpinSystem()

        widget = Spinbox(self.scrollAreaLayout, value=self.protonCounts[index], step=1, grid=grid, gridSpan=(1, 1))
        widget.setRange(1, 6)
        widget.valueChanged.connect(changeProtonCount)
        self.temporarySpinboxes[f'ProtonSpinbox-{index}'] = widget

    def _createSsmGridSpinbox(self, row, column, grid):
        # Creates a spinbox widget for either multiplet center or coupling constant depending on its location in the
        # real ssm grid. If the widget is for multiplet center and there is an active display, it will call the method
        # to create the appropriate infinite lines.
        def changeMultipletCenter():
            shift = widget.value()
            shifts = self.ssmShifts
            shifts[row] = shift
            self.ssmShifts = shifts
            self._guiGridToRealSsm()
            self.simulatedSpectrum.updateLineshapeFromSpinSystem()
            self.simulatedSpectrum.multiplets[multipletId]['center'] = shift
            for lineWidget in [self.temporaryInfiniteLines[key] for key in self.temporaryInfiniteLines if key.split('-')[-1] == (str(column))]:
                lineWidget.setValue(shift)

        def changeCouplingConstant():
            coupling = widget.value()
            self.ssmValues[column][row] = coupling
            self.ssmValues[row][column] = coupling
            self._guiGridToRealSsm()
            self.simulatedSpectrum.updateLineshapeFromSpinSystem()

        widget = DoubleSpinbox(self.scrollAreaLayout, value=self.ssmValues[row][column], decimals=4, step=0.0001, grid=grid, gridspan=(1, 1))
        _setWidgetProperties(widget, _setWidth(columnWidths, grid))
        if row == column:
            self.temporarySpinboxes[f'Signal_{column}_ChemicalShift'] = widget
            multipletId = str(column)
            widget.valueChanged.connect(changeMultipletCenter)
            widget.setRange(-2, 12)
            if self.display is not None:
                for strip in self.display.strips:
                    self._addNewInfiniteLine(strip, column, widget)
        else:
            self.temporarySpinboxes[f'Signals_{column}_{row}_CouplingConstant'] = widget
            widget.valueChanged.connect(changeCouplingConstant)
            widget.setRange(-20, 20)
            widget.setSingleStep(0.1)
        widget.coordinates = (row, column)

    def _guiGridToRealSsm(self):
        # Converts the values in the spinbox widgets from a simplified view into the true ssm for signal calculation.
        multiplets = self.ssmSize
        guiGrid = self.ssmValues[:multiplets, :multiplets]
        protonCounts = self.protonCounts[:multiplets]
        shifts = self.ssmShifts[:multiplets]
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
        RealShifts = []
        for i, shift in enumerate(shifts):
            RealShifts += [shift] * protonCounts[i]
        for i, shift in enumerate(RealShifts):
            ss_matrix[i][i] = shift
        self.simulatedSpectrum.ssm = ss_matrix
        self.ssmTable.data = pd.DataFrame(ss_matrix, columns=[f'multiplet{i + 1}' for i in range(len(ss_matrix))])

    ##########################################
    # Peak-list based simulation subroutines #
    ##########################################

    def _refreshPeakListWidgets(self):
        self.clearAllTemporaryWidgets()
        self.grid = (7, 0)
        self.signalCount = 0
        for index, multiplet in enumerate(self.simulatedSpectrum.multiplets):
            self._buildPeakListMultipletHeaders(index + 1)
            self.grid = _addRow(self.grid)
            self._addPeakListMultipletGuiRow(index, self.simulatedSpectrum.multiplets[multiplet]['center'])
            self.grid = _addRow(self.grid)
            self._buildPeakSimulationHeaders(index)
            self.grid = _addRow(self.grid)
            for peak in [peak for peak in self.simulatedSpectrum.peakList if peak[-1] == multiplet]:
                self._addPeakListPeakGuiRow(index, peak[0], peak[1])
                self.grid = _addRow(self.grid)

    def _buildPeakListMultipletHeaders(self, index):
        grid = self.grid
        self.temporaryLabels[f'ChemicalShift_label_{index}'] = Label(self.scrollAreaLayout, text=f'Multiplet {index}', grid=grid)
        _setWidgetProperties(self.temporaryLabels[f'ChemicalShift_label_{index}'], _setWidth(columnWidths, grid))
        self.grid = _addRow(grid)

    def _buildPeakSimulationHeaders(self, index):
        def createNewPeak():
            self._addPeakListPeak(index, self.simulatedSpectrum.multiplets[str(index)]['center'], 1)
            self._refreshPeakListWidgets()

        grid = self.grid
        grid = _addColumn(grid)
        labelWidget = Label(self.scrollAreaLayout, text='Chemical Shift (ppm)', grid=grid, gridSpan=(1, 2))
        _setWidgetProperties(labelWidget, _setWidth(columnWidths, grid))
        self.temporaryLabels['ChemicalShift_label'] = labelWidget
        grid = _addColumn(grid)
        labelWidget = Label(self.scrollAreaLayout, text='Relative Intensity', grid=grid, gridSpan=(1, 2))
        _setWidgetProperties(labelWidget, _setWidth(columnWidths, grid))
        self.temporaryLabels['RelativeIntensity_label'] = labelWidget
        grid = _addColumn(_addColumn(grid))
        buttonWidget = Button(parent=self.scrollAreaLayout, text='New Signal', grid=grid, gridSpan=(1, 2),
                              callback=createNewPeak)
        _setWidgetProperties(buttonWidget, 200)
        self.temporaryLabels['NewSignalButton'] = buttonWidget

    def _createNewMultiplet(self):
        self._addPeakListMultiplet(0)
        self._addPeakListPeak(0, 0, 1)
        self._refreshPeakListWidgets()

    def _addPeakListMultiplet(self, center):
        count = len(self.simulatedSpectrum.multiplets) + 1
        self.simulatedSpectrum.multiplets[f'{count}'] = {'center': center, 'indices': [count - 1]}

    def _addPeakListPeak(self, multipletIndex, shift, intensity):
        self.simulatedSpectrum.peakList.append((shift, intensity, self.simulatedSpectrum.width / self.simulatedSpectrum.frequency, str(multipletIndex)))

    def _addPeakListMultipletGuiRow(self, multipletIndex, center):
        def centerChange():
            multipletCenter = self.temporarySpinboxes[f'Multiplet_{multipletIndex}_ChemicalShift'].value()
            self.simulatedSpectrum.moveMultiplet(str(multipletIndex + 1), multipletCenter)
            for spinboxKey in [key for key in self.temporarySpinboxes if key.endswith('Position') and key.split('_')[2] == str(multipletIndex)]:
                self.temporarySpinboxes[spinboxKey].setValue(multipletCenter)
            for lineWidget in [self.temporaryInfiniteLines[key] for key in self.temporaryInfiniteLines if key.split('-')[-1] == (str(multipletIndex - 1))]:
                lineWidget.setValue(multipletCenter)

        grid = self.grid
        grid = _addColumn(grid)
        self.temporarySpinboxes[f'Multiplet_{multipletIndex}_ChemicalShift'] = DoubleSpinbox(self.scrollAreaLayout, value=center,
                                                                                             decimals=4, step=0.0001, grid=grid,
                                                                                             gridSpan=(1, 1), min=0, max=100,
                                                                                             callback=centerChange)
        _setWidgetProperties(self.temporarySpinboxes[f'Multiplet_{multipletIndex}_ChemicalShift'], _setWidth(columnWidths, grid),
                             hAlign='r')
        if self.display is not None:
            if self.simulatedSpectrum.spectrum in self.display.strips[0].spectra:
                for strip in self.display.strips:
                    self._addNewInfiniteLine(strip, multipletIndex, self.temporarySpinboxes[f'Multiplet_{multipletIndex}_ChemicalShift'])

    def _addPeakListPeakGuiRow(self, multipletIndex, shift=0, intensity=1, spinboxes=True):
        # Creates a row of spin-box widgets and a vertical infinite line for manipulating a single unknown signal.
        # Also builds the unit labels if it's the first call.
        def shiftChange():
            shift = self.temporarySpinboxes[f'Signal_{count}_{multipletIndex}_Position'].value()
            self.simulatedSpectrum.movePeak(str(count), shift)

        def heightChange():
            height = self.temporarySpinboxes[f'Signal_{count}_Height'].value()
            self.simulatedSpectrum.scaleMultiplet(str(count), height)

        grid = self.grid
        count = self.signalCount + 1
        self.signalCount = count

        labelWidget = Label(self.scrollAreaLayout, text=f'Signal {count}', grid=grid)
        _setWidgetProperties(labelWidget, _setWidth(columnWidths, grid))
        self.temporaryLabels[f'Signal_{count}_label'] = labelWidget
        grid = _addColumn(grid)
        self.temporarySpinboxes[f'Signal_{count}_{multipletIndex}_Position'] = DoubleSpinbox(self.scrollAreaLayout, value=shift,
                                                                                             decimals=4, step=0.0001, grid=grid,
                                                                                             gridSpan=(1, 1), min=0, max=100,
                                                                                             callback=shiftChange)
        _setWidgetProperties(self.temporarySpinboxes[f'Signal_{count}_{multipletIndex}_Position'], _setWidth(columnWidths, grid),
                             hAlign='r')
        grid = _addColumn(grid)
        self.temporarySpinboxes[f'Signal_{count}_Height'] = DoubleSpinbox(self.scrollAreaLayout, value=intensity,
                                                                          decimals=2, step=0.01, grid=grid,
                                                                          gridSpan=(1, 1), min=-7, max=7,
                                                                          callback=heightChange)
        _setWidgetProperties(self.temporarySpinboxes[f'Signal_{count}_Height'], _setWidth(columnWidths, grid), hAlign='r')

    def addSignalFromPeaks(self):
        # Sets the simulated spectrum peak-list to match the peaks picked in the current real spectrum.
        peakMax = max([peak.height for peak in self.referenceSpectrum.peaks])
        if len(self.referenceSpectrum.multiplets) > 0:
            for i, multiplet in enumerate(self.referenceSpectrum.multiplets):
                self._addPeakListMultiplet(multiplet.position[0])
                for j, peak in enumerate(multiplet.peaks):
                    self._addPeakListPeak(i + 1, peak.position[0], peak.height / peakMax)
        else:
            self._addPeakListMultiplet(0)
            for peak in self.referenceSpectrum.peaks:
                self._addPeakListPeak(0, 0, 1)
        self._refreshPeakListWidgets()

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

    def clearAllTemporaryWidgets(self):
        # Properly deletes all temporary widgets
        self.clearSignalWidgets()
        if self.multipletSpinboxLabel is not None and self.multipletSpinbox is not None:
            self.multipletSpinboxLabel.deleteLater()
            self.multipletSpinbox.deleteLater()
            self.multipletSpinboxLabel = None
            self.multipletSpinbox = None

    def clearSignalWidgets(self):
        # Properly deletes all temporary widgets that control multiplet location and removes them from their respective
        # ODs
        for dict in [self.temporaryLabels, self.temporarySpinboxes, self.temporaryButtons]:
            for key in list(dict.keys()):
                widget = dict.pop(key)
                widget.deleteLater()
        self.clearInfiniteLines()

    def clearInfiniteLines(self):
        # Properly deletes all infinite line widgets and removes them from the OD
        for key in list(self.temporaryInfiniteLines.keys()):
            line = self.temporaryInfiniteLines.pop(key)
            line.parent()._CcpnGLWidget.removeInfiniteLine(line)
            line.deleteLater()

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
        if self.isSimulation:
            if spectrumView.spectrum == self.simulatedSpectrum.spectrum and spectrumView.strip.spectrumDisplay == self.display:
                # Todo: remove the if clause and for loop below when the notifier fires for every spectrum view in a
                #  display when a spectrum is added to a display with multiple strips.
                if spectrumView.strip.id.endswith('1'):
                    for strip in spectrumView.strip.spectrumDisplay.strips:
                        self._addInfiniteLinesToStrip(strip)
                else:
                    self._addInfiniteLinesToStrip(spectrumView.strip)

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

    def _addInfiniteLinesToDisplay(self, display):
        # Adds all the infinite lines to all strips in a display.
        for strip in display.strips:
            self._addInfiniteLinesToStrip(strip)

    def _addInfiniteLinesToStrip(self, strip):
        # Adds all the infinite lines to a strip.
        for index, spinbox in enumerate([self.temporarySpinboxes[key] for key in self.temporarySpinboxes if key.endswith('ChemicalShift')]):
            self._addNewInfiniteLine(strip, index, spinbox)

    def _addNewInfiniteLine(self, strip, index, spinbox):
        # Creates a single infinite line in a given strip. Must also be given a spinbox to manipulate. Index refers to
        # which multiplet it manipulates and allows the spinbox to find it.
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
