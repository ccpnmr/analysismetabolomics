#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (https://www.ccpn.ac.uk) 2014 - 2023"
__credits__ = ("Ed Brooksbank, Joanna Fox, Victoria A Higman, Luca Mureddu, Eliza Płoskoń",
               "Timothy J Ragan, Brian O Smith, Gary S Thompson & Geerten W Vuister")
__licence__ = ("CCPN licence. See https://ccpn.ac.uk/software/licensing/")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, http://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Morgan Hayward $"
__dateModified__ = "$dateModified: 2023-05-26 13:40:33 +0100 (Friday, May 26, 2023) $"
__version__ = "$Revision: 3.1.1 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Chris Spronk $"
__date__ = "$Date: 2017-11-28 10:28:42 +0000 (Tue, Nov 28, 2017) $"
#=========================================================================================
# Start of code
#=========================================================================================


import os, copy, json, pprint, math, shutil, pandas, operator, numpy
from collections import OrderedDict as OD

import pandas as pd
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
from ccpn.ui.gui.widgets.MessageDialog import showYesNoWarning, showWarning, showMessage, showYesNo
from ccpn.ui.gui.widgets.ProjectTreeCheckBoxes import ProjectTreeCheckBoxes
from ccpn.ui.gui.widgets.CheckBox import CheckBox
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
from ccpn.AnalysisMetabolomics.lib.testing.Classes.Simulator import Simulator
from ccpn.AnalysisMetabolomics.lib.testing.Classes.DatabaseCaller import DatabaseCaller
from ccpn.plugins.development.pluginAddons import _addRow, _addColumn, _addVerticalSpacer, _setWidth, _setWidgetProperties
from ccpn.util.Colour import hexToRgbRatio
from ccpn.ui.gui.widgets.SettingsWidgets import SpectrumDisplaySelectionWidget
from scipy import spatial


############
# Settings #
############

# Widths in pixels for nice widget alignments, length depends on the number of fixed columns in the plugin.
# Variable number of columns will take the last value in the list
columnWidths = [200, 150]

# Set some tooltip texts
help = {'SpectrumGroup' : 'Select spectrum group',
        'Spectrum'      : 'Select spectrum',
        'MetaboliteList': 'Select the database to reference from',
        'Metabolite'    : 'Select the metabolite to add to the overlay',
        }


class ProfileByReferenceModule(CcpnModule):
    includeSettingsWidget = True
    maxSettingsState = 2  # states are defined as: 0: invisible, 1: both visible, 2: only settings visible
    settingsPosition = 'left'
    className = 'ProfileByReferenceModule'

    def __init__(self, mainWindow, plugin=None, application=None, **kwds):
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

        showInfo('Disclaimer', 'The Profile By Reference module is in alpha state, therefore some processes may be slow and have bugs that can effect the quality of data interpretation. As such we do not yet recommend this module for large projects. \n\nSAVING THE PROJECT DOES NOT YET SAVE METABOLITE PROFILING. IF YOU WANT TO USE PROFILING RESULTS FROM Profile By Reference MAKE SURE YOU EXPORT THE deconv_ DATA TABLE BEFORE CLOSING THE PROJECT.')

        # Create ORDERED dictionary to store all parameters for the run
        # deepcopy doesn't work on dictionaries with the qt widgets, so to get a separation of gui widgets and values for storage
        # it is needed to create the two dictionaries alongside each other
        self.guiDict = OD([('CoreWidgets', OD()), ('TemporaryWidgets', OD([('Generic', OD()), ('MultipletSpinboxes', OD()), ('MultipletLines', OD())]))])
        self.settings = OD([('CoreWidgets', OD()), ('TemporaryWidgets', OD())])
        self.moduleCurrent = OD()
        self.spectra = OD([('SimulatedSpectra', OD())])
        self.resultsTables = OD()
        self.metaboliteSimulations = OD()
        self.simulatedSpectra = OD()
        self.sumSpectra = OD()
        self.subSpectra = OD()

        # New layout for storing widgets. Temporary widgets are stored in a dictionary as they are collectively removed
        # when refreshing the simulation type. The core widgets do not need a dictionary to store them.
        self.temporaryLabels = OD()
        self.temporarySpinboxes = OD()
        self.temporaryInfiniteLines = OD()
        self.temporaryButtons = OD()

        self.display = None
        self.isSimulation = False

        #### Settings widgets
        self._setSettingsWidgets()

        # setup database metabolite tables
        self.simulator = Simulator(self.project)
        self.caller = DatabaseCaller()
        metabolites = self.caller.execute_query('select * from metabolites')

        if 'DT:metabolites_table' not in [dataTable.pid for dataTable in self.project.dataTables]:
            self.metabolites = self.project.newDataTable(name='metabolites_table', data=metabolites)
        else:
            self.metabolites = self.project.application.get('DT:metabolites_table')

        grid = (0, 4)

        # Pull down list for selecting the spectrum group to overlay on.
        # Simple pull down list of all the spectrum groups in the project.
        # Callback sets up the spectrum pull down widget and all the sum and subtraction simulations. Also opens the
        # spectrum display.
        # This callback is automatically made upon plugin opening.
        grid = _addRow(grid)
        labelWidget = Label(self.scrollAreaLayout, text='Spectrum Group', grid=grid)
        _setWidgetProperties(labelWidget, _setWidth(columnWidths, grid))

        grid = _addColumn(grid)
        self.selectSpectrumGroupPulldown = PulldownList(self.scrollAreaLayout, grid=grid, gridSpan=(1, 2), callback=self._selectSpectrumGroup, tipText=help['SpectrumGroup'])
        _setWidgetProperties(self.selectSpectrumGroupPulldown, _setWidth(columnWidths, grid))
        self.spectrumGroups = [spectrumGroup.id for spectrumGroup in sorted(self.project.spectrumGroups)]
        self.selectSpectrumGroupPulldown.setData(self.spectrumGroups)
        if self.spectrumGroups:
            self._selectSpectrumGroup(self.spectrumGroups[0])

        # Pull down list for selecting the spectrum to overlay on
        # Simple pull down list of all the spectra in the spectrum group selected earlier.
        # Callback sets up the variables for which spectrum the user is basing on.
        # This callback is automatically made upon plugin opening.
        grid = _addRow(grid)
        labelWidget = Label(self.scrollAreaLayout, text='Spectrum', grid=grid)
        _setWidgetProperties(labelWidget, _setWidth(columnWidths, grid))

        grid = _addColumn(grid)
        self.selectSpectrumPulldown = PulldownList(self.scrollAreaLayout, grid=grid, gridSpan=(1, 2),
                                                   callback=self._selectSpectrum, tipText=help['Spectrum'])
        _setWidgetProperties(self.selectSpectrumPulldown, _setWidth(columnWidths, grid))
        try:
            spectra = [spectrum.id for spectrum in self.project.getByPid(f"SG:{self.experimentalSpectrumGroupId}").spectra]
        except:
            raise Exception("Please create a spectrum group first.")
        self.selectSpectrumPulldown.setData(spectra)
        if spectra:
            self._selectSpectrum(spectra[0])

        # Table widget for selecting the current metabolite by name.
        # The table is made up of the relevant metabolite data from the metabolites table in the database.
        # Callback sets up the data in the simulation table for the user to choose what spectrum to simulate.
        grid = _addRow(grid)
        labelWidget = Label(self.scrollAreaLayout, text='Substance', grid=grid)
        _setWidgetProperties(labelWidget, _setWidth(columnWidths, grid))

        grid = _addColumn(grid)
        df = self.metabolites.data.sort_values('name')[['name', 'hmdb_accession', 'bmrb_id', 'chemical_formula', 'average_molecular_weight', 'smiles', 'inchi', 'metabolite_id', 'description']]
        self.metabolitesTableWidget = Table(self.scrollAreaLayout, df=df, grid=grid, gridSpan=(1, 4), selectionCallback=self._selectMetabolite, borderWidth=4)
        _setWidgetProperties(self.metabolitesTableWidget, _setWidth([600], grid), 300)

        grid = (grid[0], grid[-1]+4)
        self.addUnknownSignalButton = Button(parent=self.scrollAreaLayout, text='Add Unknown Signal', grid=grid, callback=self._addUnknownSignal)
        _setWidgetProperties(self.addUnknownSignalButton, _setWidth([300], grid), heightType='Minimum')
        self.unknownSignalCount = 0

        # Table widget for selecting the simulation of the metabolite.
        # The table is made up of the sample and spectrum data for all gathered spectra for the metabolite of interest.
        # Callback creates the simulated spectrum objects and creates the temporary widgets for manipulating said
        # simulations.
        grid = _addRow(grid)
        labelWidget = Label(self.scrollAreaLayout, text='Simulation', grid=grid)
        _setWidgetProperties(labelWidget, _setWidth(columnWidths, grid))

        grid = _addColumn(grid)
        df = pd.DataFrame(columns=['pH', 'amount', 'reference', 'sample_id', 'metabolite_id', 'frequency',
                                   'temperature', 'data_source', 'validation_scores', 'methods', 'spectrum_id',
                                   'origin'])
        self.simulationTableWidget = Table(self.scrollAreaLayout, df=df, grid=grid, gridSpan=(1, 4), selectionCallback=self._setupSimulatedSpectrum, borderWidth=4)
        _setWidgetProperties(self.simulationTableWidget, _setWidth([600], grid), 300)
        self.multipletUpdateStatus = True

        grid = _addRow(grid)
        # Adds widgets for the simulated spectrum peak width.
        grid = _addRow(grid)
        labelWidget = Label(self.scrollAreaLayout, text='Width', grid=grid)
        _setWidgetProperties(labelWidget, _setWidth(columnWidths, grid))
        grid = _addColumn(grid)
        self.widthSpinbox = DoubleSpinbox(self.scrollAreaLayout, value=self.globalWidthWidget.value(), decimals=1, step=0.1, grid=grid,
                                          gridSpan=(1, 1), min=0.1, max=5, callback=self.widthChange)
        _setWidgetProperties(self.widthSpinbox, _setWidth(columnWidths, grid), hAlign='r')
        self.widthSpinbox.setEnabled(False)
        grid = _addColumn(grid)
        labelWidget = Label(self.scrollAreaLayout, text='Hz', grid=grid)
        _setWidgetProperties(labelWidget, _setWidth(columnWidths, grid))

        # Adds widgets for the simulated spectrum scale.
        grid = _addRow(grid)
        labelWidget = Label(self.scrollAreaLayout, text='Scale (10^n)', grid=grid)
        _setWidgetProperties(labelWidget, _setWidth(columnWidths, grid))
        grid = _addColumn(grid)
        self.scaleSpinbox = DoubleSpinbox(self.scrollAreaLayout, value=self.experimentalSpectrumScale, decimals=3, step=0.001, grid=grid,
                                          gridSpan=(1, 1), min=-7, max=7, callback=self.scaleChange)
        _setWidgetProperties(self.scaleSpinbox, _setWidth(columnWidths, grid), hAlign='r')
        # self.scaleChange()
        self.scaleSpinbox.setEnabled(False)

        grid = _addColumn(_addColumn(grid))
        self.autoScaleButton = Button(parent=self.scrollAreaLayout, text='Auto-Scale', grid=grid,
                                      callback=self._autoScale)
        _setWidgetProperties(self.autoScaleButton, heightType='Minimum')
        self.autoScaleButton.setEnabled(False)

        # Adds widgets for the simulated spectrum frequency.
        # This widget is disabled unless the simulation is spin-system-based.
        grid = _addRow(grid)
        labelWidget = Label(self.scrollAreaLayout, text='Frequency', grid=grid)
        _setWidgetProperties(labelWidget, _setWidth(columnWidths, grid))
        grid = _addColumn(grid)
        self.frequencySpinbox = DoubleSpinbox(self.scrollAreaLayout, value=round(self.experimentalSpectrumFrequency / 10) * 10, decimals=1, step=10, grid=grid,
                                              gridSpan=(1, 1), min=10, max=1200, callback=self.frequencyChange,
                                              width=200)
        self.frequencySpinbox.setEnabled(False)
        grid = _addColumn(grid)
        labelWidget = Label(self.scrollAreaLayout, text='MHz', grid=grid)
        _setWidgetProperties(labelWidget, _setWidth(columnWidths, grid))

        # Adds widgets for the simulated spectrum global shift.
        grid = _addRow(grid)
        labelWidget = Label(self.scrollAreaLayout, text='Global Shift', grid=grid)
        _setWidgetProperties(labelWidget, _setWidth(columnWidths, grid))
        grid = _addColumn(grid)
        self.globalShiftSpinbox = DoubleSpinbox(self.scrollAreaLayout, value=0, decimals=4, step=0.0001,
                                                grid=grid,
                                                gridSpan=(1, 1), min=-10, max=10, callback=self.globalShiftChange)
        _setWidgetProperties(self.globalShiftSpinbox, _setWidth(columnWidths, grid), hAlign='r')
        self.globalShiftSpinbox.setEnabled(False)
        grid = _addColumn(grid)
        labelWidget = Label(self.scrollAreaLayout, text='ppm', grid=grid)
        _setWidgetProperties(labelWidget, _setWidth(columnWidths, grid))
        self.grid = grid

        #### Setup notifiers
        # self._addInfiniteLineToStripsNotifier = Notifier(self.project, [Notifier.CREATE], targetName='Strip',
        #                                                  onceOnly=True, callback=self._addInfiniteLineToStrips)
        # self._peakPresenceNotifier = Notifier(self.project, [Notifier.CREATE], targetName='Peak',
        #                                       onceOnly=True, callback=self._checkPeakPresenceInActiveSpectrum)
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

        Spacer(self.scrollAreaLayout, 5, 5, QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Expanding,
               grid=(grid[0] + 1, 10),
               gridSpan=(1, 1))

    def _setSettingsWidgets(self):
        """
        Creates all the settings widgets
        """
        si = 0
        l = Label(self.settingsWidget, 'Global Width:', grid=(si, 0))
        self.globalWidthWidget = DoubleSpinbox(self.settingsWidget, value=1, decimals=1, step=0.1, grid=(si, 1), min=0.1, max=5)
        # _setWidgetProperties(globalWidthWidget, _setWidth(columnWidths, (si, 0)), hAlign='r')

        # Pull down list for choosing the display for the infinite lines to be created on. If a spectrum display is
        # already open when the module is created, it will automatically pick the most recently created spectrum display
        labelWidget = Label(self.settingsWidget, 'Spectrum Display', grid=(1, 0))
        displays = ['None'] + [display.id for display in self.mainWindow.spectrumDisplays]
        self.displayPulldown = PulldownList(self.settingsWidget, grid=(1, 1), texts=displays, index=len(displays) - 1,
                                            callback=self._setDisplay,
                                            clickToShowCallback=self._populatedDisplayPulldown)

        labelWidget = Label(self.settingsWidget, 'Database Filepath', grid=(2, 0))
        self.databaseLocationLineEdit = LineEdit(self.settingsWidget, text='/Users/mh653/NEF_Experiments', grid=(2, 1),
                                                 gridSpan=(1, 2))
        self.databaseLocationBrowseButton = Button(parent=self.settingsWidget, text='Browse', grid=(2, 3),
                                                   gridSpan=(1, 1), callback=self._browseForDatabase)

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

    def createMultipletWidgets(self, index, multipletId):
        # Method for creating the widgets required to manipulate a simulated multiplet.
        # Creates a spinbox, a vertical infinite line, a reset button and a navigate-to button.
        def valueChange():
            shift = doubleSpinboxWidget.value()
            update = self.multipletUpdateStatus
            self.simulatedSpectrum.moveMultiplet(multipletId, shift, update)
            for lineWidget in [self.temporaryInfiniteLines[key] for key in self.temporaryInfiniteLines if key.endswith(str(index))]:
                lineWidget.setValue(shift)
            self.refreshSumAndSubSpectrum()
        def resetMultiplet():
            doubleSpinboxWidget.setValue(self.simulatedSpectrum.originalMultiplets[multipletId]['center'] + self.simulatedSpectrum.globalShift)
        def navigateToMultiplet():
            target = doubleSpinboxWidget.value()
            self.project.application.current.strip.navigateToPosition([target])
        def autoFitMultiplet():
            multipletCenter = doubleSpinboxWidget.value()
            minShift, maxShift = (multipletCenter-0.05, multipletCenter+0.05)
            minIndex = (numpy.abs(self.experimentalSpectrum.positions - minShift)).argmin()
            maxIndex = (numpy.abs(self.experimentalSpectrum.positions - maxShift)).argmin()
            bestShift = multipletCenter
            bestScore = self.scoreSumSpectrumToReal(minIndex, maxIndex)
            for value in numpy.arange(minShift, maxShift, 0.001):
                doubleSpinboxWidget.setValue(value)
                score = self.scoreSumSpectrumToReal(minIndex, maxIndex)
                if score > bestScore:
                    bestScore = score
                    bestShift = value
            doubleSpinboxWidget.setValue(bestShift)

        grid = (index+9, index+9)
        grid = _addRow(grid)
        self.temporaryLabels[f'Multiplet{index+1}ChemicalShiftLabel'] = Label(self.scrollAreaLayout, text=f'Multiplet {index+1} Chemical Shift', grid=grid)
        _setWidgetProperties(self.temporaryLabels[f'Multiplet{index+1}ChemicalShiftLabel'], _setWidth(columnWidths, grid))
        grid = _addColumn(grid)
        doubleSpinboxWidget = DoubleSpinbox(self.scrollAreaLayout, value=self.simulatedSpectrum.multiplets[multipletId]['center'], decimals=4, step=0.0001, grid=grid,
                                            gridSpan=(1, 1), min=0, max=10, callback=valueChange)
        _setWidgetProperties(doubleSpinboxWidget, _setWidth(columnWidths, grid), hAlign='r')
        self.temporarySpinboxes[f'Multiplet{index+1}ChemicalShift'] = doubleSpinboxWidget

        grid = _addColumn(grid)
        self.temporaryLabels[f'ppm_{index+1}Label'] = Label(self.scrollAreaLayout, text='ppm', grid=grid)
        _setWidgetProperties(self.temporaryLabels[f'ppm_{index+1}Label'], _setWidth(columnWidths, grid))

        grid = _addColumn(grid)
        self.temporaryButtons[f'Multiplet{index+1}Reset'] = Button(parent=self.scrollAreaLayout, text='Reset', grid=grid, callback=resetMultiplet)
        _setWidgetProperties(self.temporaryButtons[f'Multiplet{index+1}Reset'], heightType='Minimum')

        grid = _addColumn(grid)
        self.temporaryButtons[f'Multiplet{index + 1}NavigateTo'] = Button(parent=self.scrollAreaLayout, text='Navigate-to', grid=grid, callback=navigateToMultiplet)
        _setWidgetProperties(self.temporaryButtons[f'Multiplet{index + 1}NavigateTo'], heightType='Minimum')

        grid = _addColumn(grid)
        self.temporaryButtons[f'Multiplet{index + 1}AutoFit'] = Button(parent=self.scrollAreaLayout, text='Auto-Fit', grid=grid, callback=autoFitMultiplet)
        _setWidgetProperties(self.temporaryButtons[f'Multiplet{index + 1}AutoFit'], heightType='Minimum')

        # if self.display is not None:
        #     for strip in self.display.strips:
        #         self._addNewInfiniteLine(strip, index, doubleSpinboxWidget)

    def widthChange(self):
        # Sets the width of the peaks of the current simulation and updates the results table.
        width = self.widthSpinbox.value()
        integration = self.simulatedSpectrum.scale * width
        resultsTableName = f"deconv_{self.experimentalSpectrumGroupId}"
        self.resultsTables[resultsTableName].data.at[self._getValue(self.selectSpectrumPulldown), self.metaboliteName] = integration
        self.simulatedSpectrum.setWidth(width)
        self.refreshSumAndSubSpectrum()

    def scaleChange(self):
        # Sets the scale of the current simulation and updates the results table.
        scale = 10**self.scaleSpinbox.value()
        integration = scale * self.simulatedSpectrum.width
        resultsTableName = f"deconv_{self.experimentalSpectrumGroupId}"
        self.resultsTables[resultsTableName].data.at[self._getValue(self.selectSpectrumPulldown), self.metaboliteName] = integration
        self.simulatedSpectrum.scaleSpectrum(scale)
        self.refreshSumAndSubSpectrum()

    def _autoScale(self):
        maxScore = 0
        bestScale = 0
        scores = []
        for i in range(701):
            scale = i/100
            self.scaleSpinbox.setValue(scale)
            score = self.scoreAllMultiplets()
            scores.append(score)
            if score > maxScore:
                maxScore = score
                bestScale = scale
        self.scores = scores
        self.scaleSpinbox.setValue(bestScale)

    def frequencyChange(self):
        # Sets the frequency of the current simulation.
        # Is not used unless the simulation is spin-system-based.
        frequency = self.frequencySpinbox.value()
        self.simulatedSpectrum.setFrequency(frequency)
        self.refreshSumAndSubSpectrum()

    def globalShiftChange(self):
        # Moves all multiplet signals simultaneously.
        # Works by changing the values of each multiplet spinbox.
        # Has the multipletUpdateStatus variable to prevent multiple recreations of the same simulation, thus speeding
        # up the process.
        shift = self.globalShiftSpinbox.value()
        difference = shift - self.simulatedSpectrum.globalShift
        multipletWidgetList = [widget for widget in self.temporarySpinboxes if widget.endswith('ChemicalShift')]
        if len(multipletWidgetList) > 0:
            self.multipletUpdateStatus = False
            for widgetNum, widget in enumerate(multipletWidgetList):
                if widgetNum+1 == len(multipletWidgetList):
                    self.multipletUpdateStatus = True
                self.temporarySpinboxes[widget].setValue(self.temporarySpinboxes[widget].value() + difference)
        else:
            self.simulatedSpectrum.peakList = [(peak[0]+difference, peak[1], peak[2], peak[3]) for peak in self.simulatedSpectrum.peakList]
            self.simulatedSpectrum.setSpectrumLineshape()
        self.simulatedSpectrum.globalShift = shift
        self.refreshSumAndSubSpectrum()

    def _selectSpectrumGroup(self, spectrumGroupID):
        # Call back for selecting the spectrum group to work with.
        # Is called upon plugin launch.
        self.experimentalSpectrumGroupId = spectrumGroupID
        spectrumGroup = self.project.getByPid('SG:' + spectrumGroupID)
        # if not self.current.strip:
        #     self.display = self.project.application.mainWindow.newSpectrumDisplay([spectrum for spectrum in spectrumGroup.spectra], axisCodes=('H',), stripDirection='Y', position='top', relativeTo='MO:Profile by Reference')
        #     self.display.rename("Profile_By_Reference_Display")
        #     self.current.strip = self.display.strips[0]
        tableName = f'deconv_{spectrumGroupID}'
        spectra = [spectrum.name for spectrum in spectrumGroup.spectra]
        if tableName not in self.resultsTables:
            tableData = pd.DataFrame(spectra, columns=['spectrum'], index=spectra)
            resultsTable = self.project.newDataTable(name=tableName, data=tableData)
            self.resultsTables[tableName] = resultsTable
        # create the simulated spectrum group
        if 'Reference_Spectra' not in self.project.spectrumGroups:
            self.spectra['experimentalSpectrumGroup'] = self.project.newSpectrumGroup(
                name='Reference_Spectra')
        for spectrumId in spectra:
            self.simulatedSpectra[spectrumId] = []
            spectrum = self.project.getByPid('SP:' + spectrumId)
            limits = (max(spectrum.positions), min(spectrum.positions))
            points = len(spectrum.positions)
            frequency = spectrum.spectrometerFrequencies[0]
            x = numpy.linspace(limits[0], limits[1], points)
            y = numpy.zeros(points)
            if spectrumId not in self.sumSpectra:
                self.sumSpectra[spectrumId] = self.project.newHdf5Spectrum(['1H'], name=f"Sum_Reference_{spectrumId}",
                                                                            intensities=y, positions=x,
                                                                            spectrometerFrequencies=[frequency])
                self.sumSpectra[spectrumId].positions = x
                self.sumSpectra[spectrumId].intensities = y
            if spectrumId not in self.subSpectra:
                self.subSpectra[spectrumId] = self.project.newHdf5Spectrum(['1H'], name=f"Subtraction_Reference_{spectrumId}",
                                                                            intensities=y, positions=x,
                                                                            spectrometerFrequencies=[frequency])
                self.subSpectra[spectrumId].positions = x
                self.subSpectra[spectrumId].intensities = y

    def _selectSpectrum(self, spectrumId):
        # Callback for choosing which spectrum to overlay onto.
        # Stores some useful variables for simulation creation.
        # Is called upon plugin launch.
        self.experimentalSpectrumId = spectrumId
        spectrum = self.project.getByPid('SP:' + spectrumId)
        limits = (max(spectrum.positions), min(spectrum.positions))
        points = len(spectrum.positions)
        frequency = spectrum.spectrometerFrequencies[0]
        self.experimentalSpectrum = spectrum
        self.experimentalSpectrumScale = log10(numpy.mean(spectrum.intensities[spectrum.intensities > 1]))
        self.experimentalSpectrumLimits = limits
        self.experimentalSpectrumPoints = points
        self.experimentalSpectrumFrequency = frequency

    def _selectMetabolite(self, newRow, previousRow, selectedRow, lastRow):
        # Call back for choosing which metabolite to make simulations of.
        metaboliteName = selectedRow.name.iloc[0]
        self.metaboliteName = metaboliteName
        self.metaboliteData = selectedRow
        metabolite_id = selectedRow.metabolite_id.iloc[0]
        if not metaboliteName.startswith('Unknown'):
            data = self.caller.getSpectra(metabolite_id)
        else:
            data = pd.DataFrame({'name': metaboliteName,
                             'metabolite_id': f"SU:Unknown{metaboliteName.split('_')[-1]}",
                             'spectrum_id': f"SP:Unknown{metaboliteName.split('_')[-1]}",
                             'origin': 'unknown_substance',
                             'spectrum_type': 'peak_list'}, index=[1])
        cols = data.columns.tolist()
        cols = cols[-1:] + cols[:-1]
        data = data[cols]
        self.simulationTableWidget.updateDf(data)

    def _addUnknownSignal(self):
        # Call back for creating a simulation object to represent an unknown signal.
        # Works as an alternative to _selectMetabolite as the user can't select unknown from the database table.
        # Adds a row to the database table so the user can reselect the unknown signal later.
        self.unknownSignalCount += 1
        self.metaboliteName = f"Unknown_Substance_{self.unknownSignalCount}"
        data = pd.DataFrame({'name': self.metaboliteName,
                             'metabolite_id': f"SU:Unknown{self.unknownSignalCount}",
                             'spectrum_id': f"SP:Unknown{self.unknownSignalCount}",
                             'origin': 'unknown_substance',
                             'spectrum_type': 'peak_list'}, index=[len(self.metabolites.data)])
        self.simulationTableWidget.updateDf(data)
        data = {value: None for value in
                ['name', 'hmdb_accession', 'bmrb_id', 'chemical_formula', 'average_molecular_weight', 'smiles', 'inchi',
                 'metabolite_id', 'description']}
        data['name'] = self.metaboliteName
        row = pd.DataFrame(data, columns=self.metabolites.data.columns, index=[len(self.metabolites.data)])
        self.metabolites.data = pd.concat([self.metabolites.data, row])
        df = self.metabolites.data.sort_values('name')[
            ['name', 'hmdb_accession', 'bmrb_id', 'chemical_formula', 'average_molecular_weight', 'smiles', 'inchi',
             'metabolite_id', 'description']]
        self.metabolitesTableWidget.updateDf(df)
        self.metaboliteData = row

    def _setupSimulatedSpectrum(self, newRow, previousRow, selectedRow, lastRow):
        # Call back to create the simulation and all the necessary Analysis objects, including substances and samples.
        # Also builds the widgets for overall spectrum modifications, i.e. scale.
        metaboliteData = self.metaboliteData
        metaboliteID = selectedRow.metabolite_id.iloc[0]
        spectrumId = selectedRow.spectrum_id.iloc[0]
        origin = selectedRow.origin.iloc[0]
        metaboliteName = metaboliteData.name.iloc[0]
        spectrumType = selectedRow.spectrum_type.iloc[0]
        self.widthSpinbox.setEnabled(True)
        self.scaleSpinbox.setEnabled(True)
        self.autoScaleButton.setEnabled(True)
        self.frequencySpinbox.setEnabled(spectrumType == 'spin_system')
        self.globalShiftSpinbox.setEnabled(True)
        self.simulatedSpectrumId = spectrumId
        self.metaboliteName = metaboliteName
        if spectrumId not in self.metaboliteSimulations:
            width = self.globalWidthWidget.value()
            scale = self.experimentalSpectrumScale
            globalShift = 0
            if spectrumType == 'spin_system' or origin == 'unknown_substance':
                frequency = round(self.experimentalSpectrumFrequency / 10) * 10
            else:
                frequency = round(float(selectedRow.frequency.iloc[0])/10)*10
            if origin != 'unknown_substance':
                simulationData = self.caller.getSimulationData(spectrumId)
                sampleData = self.caller.getSampleData(simulationData['SpectrumData'].sample_id.iloc[0])
                spectrumData = simulationData['SpectrumData']
                synonyms = ([synonym for synonym in self.caller.getSynonymData(metaboliteID).synonym])
                self.simulatedSpectrum = self.simulator.spectrumFromDatabase(simulationData, points=self.experimentalSpectrumPoints, limits=self.experimentalSpectrumLimits, hzwidth=width)
                self.simulator.buildCcpnObjects(self.simulatedSpectrum, metaboliteName=f"{metaboliteName}_{origin}_{simulationData['SpectrumData'].spectrum_type.iloc[0]}",
                                                frequency=spectrumData.frequency.iloc[0],
                                                temperature=spectrumData.temperature.iloc[0], pH=sampleData.pH.iloc[0],
                                                smiles=metaboliteData.smiles.iloc[0],
                                                inChi=metaboliteData.inchi.iloc[0],
                                                empiricalFormula=metaboliteData.chemical_formula.iloc[0],
                                                molecularMass=metaboliteData.average_molecular_weight.iloc[0],
                                                synonyms=synonyms, description=metaboliteData.description.iloc[0])
                if simulationData['SpectrumData'].spectrum_type.iloc[0] == 'spin_system':
                    self.simulatedSpectrum.setFrequency(frequency)
            else:
                self.simulatedSpectrum = self.simulator.spectrumFromScratch(frequency=frequency, points=self.experimentalSpectrumPoints, limits=self.experimentalSpectrumLimits)
                self.simulator.buildCcpnObjects(self.simulatedSpectrum, metaboliteName, frequency)
            self.metaboliteSimulations[spectrumId] = self.simulatedSpectrum
            self.addSimSpectrumToList(self.simulatedSpectrum)
            self.spectra['experimentalSpectrumGroup'].addSpectrum(self.simulatedSpectrum.spectrum)
            self.refreshSumAndSubSpectrum()
        else:
            self.simulatedSpectrum = self.metaboliteSimulations[spectrumId]
            scale = log10(self.simulatedSpectrum.scale)
            width = self.simulatedSpectrum.width
            frequency = self.simulatedSpectrum.frequency
            globalShift = self.simulatedSpectrum.globalShift
        resultsTableName = f"deconv_{self.experimentalSpectrumGroupId}"
        if metaboliteName not in self.resultsTables[resultsTableName].data.columns.to_list():
            column = [None] * len(self.resultsTables[resultsTableName].data)
            self.resultsTables[resultsTableName].data[metaboliteName] = column
            self.resultsTables[resultsTableName].data.at[self.experimentalSpectrumId, metaboliteName] = 1
        else:
            integration = scale * width
            self.resultsTables[resultsTableName].data.at[self.experimentalSpectrumId, metaboliteName] = integration

        self.clearSignalWidgets()

        # Decision to either generate multiplet widgets or unknown signal widgets.
        if self.simulatedSpectrum.multiplets and origin != 'unknown_substance':
            for index, multipletId in enumerate(self.simulatedSpectrum.multiplets):
                self.createMultipletWidgets(index, multipletId)
        else:
            grid = _addColumn(self.grid)
            self.grid = grid
            self.signalCount = 0
            self.addSignalFromPeaksButton = Button(parent=self.scrollAreaLayout, text='Add Signal From Peaks', grid=grid, callback=self._addSignalFromPeaks)
            _setWidgetProperties(self.addSignalFromPeaksButton, heightType='Minimum')
            if len(self.experimentalSpectrum.peaks) == 0:
                self.addSignalFromPeaksButton.setEnabled(False)
            grid = _addColumn(grid)
            self.addSignalFromScratchButton = Button(parent=self.scrollAreaLayout, text='Add Signal From Scratch', grid=grid, callback=self._addSignalFromScratch)
            _setWidgetProperties(self.addSignalFromScratchButton, heightType='Minimum')

        self.isSimulation = True

    def _addSignalFromScratch(self, index, shift=0, intensity=1):
        # Creates a row of spin-box widgets and a vertical infinite line for manipulating a single unknown signal.
        # Also builds the unit labels if it's the first call.
        def shiftChange():
            shift = shiftWidget.value()
            self.simulatedSpectrum.moveMultiplet(str(count), shift)
            for lineWidget in [self.temporaryInfiniteLines[key] for key in self.temporaryInfiniteLines if key.endswith(str(index))]:
                lineWidget.setValue(shift)
            self.refreshSumAndSubSpectrum()
        def heightChange():
            height = heightWidget.value()
            self.simulatedSpectrum.scaleMultiplet(str(count), height)
            self.refreshSumAndSubSpectrum()

        grid = self.grid
        grid = _addRow(grid)

        if 'ChemicalShiftColumnLabel' not in self.temporaryLabels:
            grid = _addRow(grid)
            grid = _addColumn(grid)
            self.temporaryLabels['ChemicalShiftColumnLabel'] = Label(self.scrollAreaLayout, text='Chemical Shift (ppm)', grid=grid, width=200)
            grid = _addColumn(grid)
            self.temporaryLabels['IntensityColumnLabel'] = Label(self.scrollAreaLayout, text='Relative Intensity', grid=grid, width=200)
            grid = _addRow(grid)

        self.grid = grid
        count = self.signalCount + 1
        self.signalCount = count
        self.simulatedSpectrum.multiplets[f'{count}'] = {'center': shift, 'indices': [count-1]}
        self.simulatedSpectrum.peakList.append((shift, intensity, self.simulatedSpectrum.width/self.simulatedSpectrum.frequency, str(count)))

        self.temporaryLabels[f'Signal{count}Label'] = Label(self.scrollAreaLayout, text=f'Signal {count}', grid=grid, width=200)
        grid = _addColumn(grid)
        shiftWidget = DoubleSpinbox(self.scrollAreaLayout, value=shift, decimals=4, step=0.0001, grid=grid, gridSpan=(1, 1), min=0, max=100, callback=shiftChange, width=200)
        self.temporarySpinboxes[f'Signal{count}ChemicalShift'] = shiftWidget
        grid = _addColumn(grid)
        heightWidget = DoubleSpinbox(self.scrollAreaLayout, value=intensity, decimals=2, step=0.01, grid=grid, gridSpan=(1, 1), min=-7, max=7, callback=heightChange, width=200)
        self.temporarySpinboxes[f'Signal{count}Height'] = heightWidget
        for i, strip in enumerate(self.display.strips):
            self._addInfiniteLinesToStrip(strip)

    def _addSignalFromPeaks(self):
        # Sets the simulated spectrum peak-list to match the peaks picked in the current real spectrum.
        peakMax = max([peak.height for peak in self.experimentalSpectrum.peaks])
        if len(self.experimentalSpectrum.multiplets) > 0:
            for i, multiplet in enumerate(self.experimentalSpectrum.multiplets):
                for peak in multiplet.peaks:
                    self._addSignalFromScratch(i, shift=peak.position[0], intensity=peak.height/peakMax)
        else:
            for i, peak in enumerate(self.experimentalSpectrum.peaks):
                self._addSignalFromScratch(i, shift=peak.position[0], intensity=peak.height/peakMax)
        if len(self.experimentalSpectrum.peaks) < 1:
            raise Exception(f"Please pick at least one peak in spectrum {self.experimentalSpectrum.pid}")
        self.simulatedSpectrum.setSpectrumLineshape()
        self.refreshSumAndSubSpectrum()

    # def addLabelWidget(self, text, grid, location):
    #     labelWidget = Label(self.scrollAreaLayout, text=text.split('_')[0], grid=grid)
    #     _setWidgetProperties(labelWidget, _setWidth(columnWidths, grid))
    #     self.guiDict[location][f'{text}_label'] = labelWidget
    #
    # def addDoubleSpinboxWidget(self, value, decimals, step, grid, gridSpan, min, max, callback, label, location, sublocation=None):
    #     doubleSpinboxWidget = DoubleSpinbox(self.scrollAreaLayout, value=value, decimals=decimals, step=step, grid=grid,
    #                                         gridSpan=gridSpan, min=min, max=max)
    #     _setWidgetProperties(doubleSpinboxWidget, _setWidth(columnWidths, grid), hAlign='r')
    #     doubleSpinboxWidget.valueChanged.connect(callback)
    #     if not sublocation:
    #         self.settings[location][label] = self._getValue(doubleSpinboxWidget)
    #         self.guiDict[location][label] = doubleSpinboxWidget
    #     else:
    #         self.settings[location][sublocation][label] = self._getValue(doubleSpinboxWidget)
    #         self.guiDict[location][sublocation][label] = doubleSpinboxWidget
    #     return doubleSpinboxWidget
    #
    # def addButtonWidget(self, text, grid, callback, label, location):
    #     buttonWidget = Button(parent=self.scrollAreaLayout, text=text, grid=grid)
    #     _setWidgetProperties(buttonWidget, heightType='Minimum')
    #     buttonWidget.clicked.connect(callback)
    #     self.guiDict[location][label] = buttonWidget
    #     return buttonWidget

    # def addInfiniteLineWidget(self, strip, values, callback, label):
    #     brush = hexToRgbRatio(self.simulatedSpectrum.spectrum.sliceColour) + (0.3,)
    #     lineWidget = strip._CcpnGLWidget.addInfiniteLine(values=values, colour=brush, movable=True, lineStyle='dashed',
    #                                                      lineWidth=2.0, obj=self.simulatedSpectrum.spectrum, orientation='v')
    #     lineWidget.valuesChanged.connect(callback)
    #     self.temporaryInfiniteLines[label] = (lineWidget, strip)
    #     return lineWidget

    def addSimSpectrumToList(self, spectrum):
        # Stores the simulated spectrum in a list for future reference.
        for spectrumId in self.simulatedSpectra:
            self.simulatedSpectra[spectrumId].append(spectrum)

    def refreshSumAndSubSpectrum(self):
        # Collects the intensity arrays of all the simulated spectra and regenerates the sum and subtraction spectra.
        # Allows real-time updates of the sum and subtraction spectra.
        spectrumId = self.experimentalSpectrumId
        realSpectrum = self.project.getByPid('SP:' + spectrumId)
        sumIntensities = numpy.zeros(self.experimentalSpectrumPoints)
        for simulatedSpectrum in self.simulatedSpectra[spectrumId]:
            sumIntensities += simulatedSpectrum.spectrum.intensities
        self.sumSpectra[spectrumId].intensities = sumIntensities
        self.subSpectra[spectrumId].intensities = realSpectrum.intensities - sumIntensities

    def scoreSumSpectrumToReal(self, minIndex=-1, maxIndex=0):
        spectrumId = self.experimentalSpectrumId
        realSpectrumArray = self.project.getByPid('SP:' + spectrumId).intensities[maxIndex:minIndex]
        sumSpectrumArray = self.sumSpectra[spectrumId].intensities[maxIndex:minIndex]
        score = 1 - spatial.distance.cosine(realSpectrumArray, sumSpectrumArray)
        return score

    def scoreAllMultiplets(self):
        centers = [multiplet['center'] for multiplet in self.simulatedSpectrum.multiplets.values()]
        scores = []
        for center in centers:
            minShift, maxShift = (center - 0.05, center + 0.05)
            minIndex = (numpy.abs(self.experimentalSpectrum.positions - minShift)).argmin()
            maxIndex = (numpy.abs(self.experimentalSpectrum.positions - maxShift)).argmin()
            scores.append(self.scoreSumSpectrumToReal(minIndex, maxIndex))
        return sum(scores)/len(scores)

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

    # def _addInfiniteLineToStrips(self, data):
    #     strip = data[Notifier.OBJECT]
    #     if strip in self.current.strip.spectrumDisplay.strips:
    #         for index, multipletId in enumerate(self.simulatedSpectrum.multiplets):
    #             self.createMultipletWidgets(index, multipletId, strip, spinboxes=False)

    # def _checkPeakPresenceInActiveSpectrum(self, data):
    #     if 'AddSignalFromPeaks' in self.guiDict['TemporaryWidgets']:
    #         if len(self.experimentalSpectrum.peaks) > 0:
    #             self.guiDict['TemporaryWidgets']['AddSignalFromPeaks'].setEnabled(True)
    #         else:
    #             self.guiDict['TemporaryWidgets']['AddSignalFromPeaks'].setEnabled(False)
    #
    # def removeInfinitleLinesFromStrips(self):
    #     for key in self.guiDict['TemporaryWidgets']['MultipletLines']:
    #         if self.guiDict['TemporaryWidgets']['MultipletLines'][key][-1]:
    #             self.guiDict['TemporaryWidgets']['MultipletLines'][key][-1]._CcpnGLWidget.removeInfiniteLine(self.guiDict['TemporaryWidgets']['MultipletLines'][key][0])
    #     self.guiDict['TemporaryWidgets']['MultipletLines'] = OD()

    # def clearTemporaryWidgets(self):
    #     for key in self.guiDict['TemporaryWidgets']['Generic']:
    #         self.guiDict['TemporaryWidgets']['Generic'][key].deleteLater()
    #     self.guiDict['TemporaryWidgets']['Generic'] = OD()
    #     for key in self.guiDict['TemporaryWidgets']['MultipletSpinboxes']:
    #         self.guiDict['TemporaryWidgets']['MultipletSpinboxes'][key].deleteLater()
    #     self.guiDict['TemporaryWidgets']['MultipletSpinboxes'] = OD()
    #     self.removeInfinitleLinesFromStrips()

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


if __name__ == '__main__':
    from PyQt5 import QtGui, QtWidgets
    from ccpn.ui.gui.widgets.Application import TestApplication
    from ccpn.ui.gui.widgets.CcpnModuleArea import CcpnModuleArea

    moduleArea = CcpnModuleArea(mainWindow=None)
    module = ProfileByReferenceModule(mainWindow=None, name='My Module')
    moduleArea.addModule(module)
