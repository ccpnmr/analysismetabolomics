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

        showInfo('Disclaimer', 'The Profile By Reference module is in alpha state, therefore some process may be slow and have bugs that can effect the quality of data interpretation. As such we do not yet recommend this module for large projects. \n\nSAVING THE PROJECT DOES NOT YET SAVE METABOLITE PROFILING. IF YOU WANT TO USE PROFILING RESULTS FROM Profile By Reference MAKE SURE YOU EXPORT THE deconv_ DATA TABLE BEFORE COLSING THE PROJECT.')

        # self.userPluginPath = self.application.preferences.general.userPluginPath
        # self.outputPath = self.application.preferences.general.dataPath

        # self.pluginPath = os.path.join(self.project.path, ProfileByReferenceGuiPlugin.className)

        # Create ORDERED dictionary to store all parameters for the run
        # deepcopy doesn't work on dictionaries with the qt widgets, so to get a separation of gui widgets and values for storage
        # it is needed to create the two dictionaries alongside each other
        self.guiDict = OD([('CoreWidgets', OD()), ('TemporaryWidgets', OD([('Generic', OD()), ('MultipletSpinboxes', OD()), ('MultipletLines', OD())]))])
        self.settings = OD([('CoreWidgets', OD()), ('TemporaryWidgets', OD())])
        self.moduleCurrent = OD()
        self.spectra = OD([('SimulatedSpectra', OD())])
        self.resultsTables = OD()
        self.metaboliteSimulations = OD()
        self.sumSpectra = OD()
        self.subSpectra = OD()

        # # Input check
        # validInput = self._inputDataCheck()
        # if not validInput:
        #     return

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
        self.addLabelWidget('Spectrum Group', grid, 'CoreWidgets')

        grid = _addColumn(grid)
        widget = PulldownList(self.scrollAreaLayout, grid=grid, gridSpan=(1, 2),
                              callback=self._selectSpectrumGroup, tipText=help['SpectrumGroup'])
        _setWidgetProperties(widget, _setWidth(columnWidths, grid))

        self.spectrumGroups = [spectrumGroup.id for spectrumGroup in sorted(self.project.spectrumGroups)]
        widget.setData(self.spectrumGroups)
        self.guiDict['CoreWidgets']['SpectrumGroupId'] = widget
        self.settings['CoreWidgets']['SpectrumGroupId'] = self._getValue(widget)

        if self.spectrumGroups:
            self._selectSpectrumGroup(self.spectrumGroups[0])

        # Pull down list for selecting the spectrum to overlay on
        # Simple pull down list of all the spectra in the spectrum group selected earlier.
        # Callback sets up the variables for which spectrum the user is basing on.
        # This callback is automatically made upon plugin opening.
        grid = _addRow(grid)
        widget = Label(self.scrollAreaLayout, text='Spectrum', grid=grid)
        _setWidgetProperties(widget, _setWidth(columnWidths, grid))

        grid = _addColumn(grid)
        widget = PulldownList(self.scrollAreaLayout, grid=grid, gridSpan=(1, 2),
                              callback=self._selectSpectrum, tipText=help['Spectrum'])
        _setWidgetProperties(widget, _setWidth(columnWidths, grid))

        try:
            spectra = [spectrum.id for spectrum in self.project.getByPid(f"SG:{self.settings['CoreWidgets']['SpectrumGroupId']}").spectra]
        except:
            raise Exception("Please create a spectrum group first.")
        widget.setData(spectra)
        self.guiDict['CoreWidgets']['SpectrumId'] = widget
        self.settings['CoreWidgets']['SpectrumId'] = self._getValue(widget)

        if spectra:
            self._selectSpectrum(spectra[0])

        # Table widget for selecting the current metabolite by name.
        # The table is made up of the relevant metabolite data from the metabolites table in the database.
        # Callback sets up the data in the simulation table for the user to choose what spectrum to simulate.
        grid = _addRow(grid)
        widget = Label(self.scrollAreaLayout, text='Substance', grid=grid)
        _setWidgetProperties(widget, _setWidth(columnWidths, grid))

        grid = _addColumn(grid)
        df = self.metabolites.data.sort_values('name')[['name', 'hmdb_accession', 'bmrb_id', 'chemical_formula', 'average_molecular_weight', 'smiles', 'inchi', 'metabolite_id', 'description']]
        widget = Table(self.scrollAreaLayout, df=df, grid=grid, gridSpan=(1, 4), selectionCallback=self._selectMetabolite, borderWidth=4)
        _setWidgetProperties(widget, _setWidth([600], grid), 300)
        self.guiDict['CoreWidgets']['Metabolite'] = widget

        grid = (grid[0], grid[-1]+4)
        widget = self.addButtonWidget('Add Unknown Signal', grid, self._addUnknownSignal, 'AddUnknownSignalButton',
                             'CoreWidgets')
        _setWidgetProperties(widget, _setWidth([300], grid))
        self.moduleCurrent['UnknownSignalCount'] = 0

        # Table widget for selecting the simulation of the metabolite.
        # The table is made up of the sample and spectrum data for all gathered spectra for the metabolite of interest.
        # Callback creates the simulated spectrum objects and creates the temporary widgets for manipulating said
        # simulations.
        grid = _addRow(grid)
        widget = Label(self.scrollAreaLayout, text='Simulation', grid=grid)
        _setWidgetProperties(widget, _setWidth(columnWidths, grid))

        grid = _addColumn(grid)
        df = pd.DataFrame(columns=['pH', 'amount', 'reference', 'sample_id', 'metabolite_id', 'frequency',
                                   'temperature', 'data_source', 'validation_scores', 'methods', 'spectrum_id',
                                   'origin'])
        widget = Table(self.scrollAreaLayout, df=df, grid=grid, gridSpan=(1, 4), selectionCallback=self._setupSimulatedSpectrum, borderWidth=4)
        _setWidgetProperties(widget, _setWidth([600], grid), 300)
        self.guiDict['CoreWidgets']['Simulation'] = widget

        self.multipletUpdateStatus = True

        #### Setup notifiers
        self._addInfiniteLineToStripsNotifier = Notifier(self.project, [Notifier.CREATE], targetName='Strip',
                                                         onceOnly=True, callback=self._addInfiniteLineToStrips)
        self._peakPresenceNotifier = Notifier(self.project, [Notifier.CREATE], targetName='Peak',
                                              onceOnly=True, callback=self._checkPeakPresenceInActiveSpectrum)


        #### Settings widgets
        self._setSettingsWidgets()

        '''Spacer(self.scrollAreaLayout, 5, 5, QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Expanding,
               grid=(grid[0] + 1, 10),
               gridSpan=(1, 1))'''

    def _setSettingsWidgets(self):
        """
        Creates all the settings widgets
        """
        si = 1
        l = Label(self.settingsWidget, 'Global Width:', grid=(si, 0))
        self.globalWidthWidget = DoubleSpinbox(self.settingsWidget, value=1, decimals=1, step=0.1, grid=(si, 1), min=0.1, max=5)
        # _setWidgetProperties(globalWidthWidget, _setWidth(columnWidths, (si, 0)), hAlign='r')

    def createMultipletWidgets(self, index, multipletId, strip, spinboxes=True):
        # Method for creating the widgets required to manipulate a simulated multiplet.
        # Creates a spinbox, a vertical infinite line, a reset button and a navigate-to button.
        def valueChange():
            shift = widget.value()
            update = self.multipletUpdateStatus
            self.simspec.moveMultiplet(multipletId, shift, update)
            lineWidget.setValue(shift)
            self.refreshSumAndSubSpectrum()
        def lineValueChange():
            shift = lineWidget.values
            if self._getValue(widget) != shift:
                widget.setValue(shift)
        def resetMultiplet():
            widget.setValue(self.simspec.originalMultiplets[multipletId]['center'] + self.simspec.globalShift)
        def navigateToMultiplet():
            target = widget.value()
            self.project.application.current.strip.navigateToPosition([target])
        def autoFitMultiplet():
            multipletCenter = widget.value()
            minShift, maxShift = (multipletCenter-0.05, multipletCenter+0.05)
            minIndex = (numpy.abs(self.moduleCurrent['ActiveSpectrum'].positions - minShift)).argmin()
            maxIndex = (numpy.abs(self.moduleCurrent['ActiveSpectrum'].positions - maxShift)).argmin()
            bestShift = multipletCenter
            bestScore = self.scoreSumSpectrumToReal(minIndex, maxIndex)
            for value in numpy.arange(minShift, maxShift, 0.001):
                widget.setValue(value)
                score = self.scoreSumSpectrumToReal(minIndex, maxIndex)
                if score > bestScore:
                    bestScore = score
                    bestShift = value
            widget.setValue(bestShift)
        grid = (index+8, index+8)
        grid = _addRow(grid)
        self.addLabelWidget(f'Multiplet {index+1} Chemical Shift', grid, 'TemporaryWidgets')
        grid = _addColumn(grid)
        widget = self.addDoubleSpinboxWidget(value=self.simspec.multiplets[multipletId]['center'], decimals=4,
                                             step=0.0001, grid=grid, gridSpan=(1, 1), min=0, max=10,
                                             callback=valueChange, label=f'Multiplet{index+1}ChemicalShift',
                                             location='TemporaryWidgets')

        grid = _addColumn(grid)
        self.addLabelWidget(f'ppm_{index+1}', grid, 'TemporaryWidgets')
        grid = _addColumn(grid)
        self.addButtonWidget('Reset', grid, resetMultiplet, f'Multiplet{index+1}Reset', 'TemporaryWidgets')
        grid = _addColumn(grid)
        self.addButtonWidget('Navigate-to', grid, navigateToMultiplet, f'Multiplet{index + 1}AutoFit',
                             'TemporaryWidgets')
        grid = _addColumn(grid)
        self.addButtonWidget('Auto-Fit', grid, autoFitMultiplet, f'Multiplet{index + 1}NavigateTo', 'TemporaryWidgets')
        lineWidget = self.addInfiniteLineWidget(strip, self.simspec.multiplets[multipletId]['center'], lineValueChange,
                                                f'Multiplet{index + 1}Line')

    def widthChange(self):
        # Sets the width of the peaks of the current simulation and updates the results table.
        width = self.guiDict['TemporaryWidgets']['Width'].value()
        integration = self.simspec.scale * width
        resultsTableName = f"deconv_{self.settings['CoreWidgets']['SpectrumGroupId']}"
        self.resultsTables[resultsTableName].data.at[self._getValue(self.guiDict['CoreWidgets']['SpectrumId']), self.moduleCurrent['CurrentMetaboliteName']] = integration
        self.simspec.setWidth(width)
        self.refreshSumAndSubSpectrum()

    def scaleChange(self):
        # Sets the scale of the current simulation and updates the results table.
        scale = 10**self.guiDict['TemporaryWidgets']['Scale'].value()
        integration = scale * self.simspec.width
        resultsTableName = f"deconv_{self.settings['CoreWidgets']['SpectrumGroupId']}"
        self.resultsTables[resultsTableName].data.at[self._getValue(self.guiDict['CoreWidgets']['SpectrumId']), self.moduleCurrent['CurrentMetaboliteName']] = integration
        self.simspec.scaleSpectrum(scale)
        self.refreshSumAndSubSpectrum()

    def _autoScale(self):
        '''scaleWidget = self.guiDict['TemporaryWidgets']['Scale']
        scale = scaleWidget.value()
        currentScore = self.scoreAllMultiplets()
        scaleWidget.setValue(scale+0.1)
        upScore = self.scoreAllMultiplets()
        scaleWidget.setValue(scale-0.1)
        downScore = self.scoreAllMultiplets()
        scaleWidget.setValue(scale)
        if upScore > downScore:
            while upScore > currentScore:
                currentScore = upScore
                scaleWidget.setValue(scale + 0.1)
                upScore = self.scoreAllMultiplets()
        else:
            while downScore > currentScore:
                currentScore = downScore
                scaleWidget.setValue(scale - 0.1)
                downScore = self.scoreAllMultiplets()'''
        maxScore = 0
        bestScale = 0
        scores = []
        for i in range(701):
            scale = i/100
            self.guiDict['TemporaryWidgets']['Scale'].setValue(scale)
            score = self.scoreAllMultiplets()
            scores.append(score)
            if score > maxScore:
                maxScore = score
                bestScale = scale
        self.scores = scores
        self.guiDict['TemporaryWidgets']['Scale'].setValue(bestScale)

    def frequencyChange(self):
        # Sets the frequency of the current simulation.
        # Is not used unless the simulation is spin-system-based.
        frequency = self.guiDict['TemporaryWidgets']['Frequency'].value()
        self.simspec.setFrequency(frequency)
        self.refreshSumAndSubSpectrum()

    def globalShiftChange(self):
        # Moves all multiplet signals simultaneously.
        # Works by changing the values of each multiplet spinbox.
        # Has the multipletUpdateStatus variable to prevent multiple recreations of the same simulation, thus speeding
        # up the process.
        shift = self.guiDict['TemporaryWidgets']['GlobalShift'].value()
        self.settings['TemporaryWidgets']['GlobalShift'] = shift
        difference = shift - self.simspec.globalShift
        multipletWidgetList = [widget for widget in self.guiDict['TemporaryWidgets'] if widget.endswith('ChemicalShift')]
        if len(multipletWidgetList) > 0:
            self.multipletUpdateStatus = False
            for widgetNum, widget in enumerate(multipletWidgetList):
                if widgetNum+1 == len(multipletWidgetList):
                    self.multipletUpdateStatus = True
                self.guiDict['TemporaryWidgets'][widget].setValue(self.guiDict['TemporaryWidgets'][widget].value() + difference)
        else:
            self.simspec.peakList = [(peak[0]+difference, peak[1], peak[2], peak[3]) for peak in self.simspec.peakList]
            self.simspec.setSpectrumLineshape()
        self.simspec.globalShift = shift
        self.refreshSumAndSubSpectrum()

    def _selectSpectrumGroup(self, spectrumGroupID):
        # Call back for selecting the spectrum group to work with.
        # Is called upon plugin launch.
        self.settings['CoreWidgets']['SpectrumGroupId'] = spectrumGroupID
        spectrumGroup = self.project.getByPid('SG:' + spectrumGroupID)
        if not self.current.strip:
            self.display = self.project.application.mainWindow.newSpectrumDisplay([spectrum for spectrum in spectrumGroup.spectra], axisCodes=('H',), stripDirection='Y', position='top', relativeTo='MO:Profile by Reference')
            self.display.rename("Profile_By_Reference_Display")
            self.current.strip = self.display.strips[0]
        tableName = f'deconv_{spectrumGroupID}'
        spectra = [spectrum.name for spectrum in spectrumGroup.spectra]
        if tableName not in self.resultsTables:
            tableData = pd.DataFrame(spectra, columns=['spectrum'], index=spectra)
            resultsTable = self.project.newDataTable(name=tableName, data=tableData)
            self.resultsTables[tableName] = resultsTable
        # create the simulated spectrum group
        if 'Reference_Spectra' not in self.project.spectrumGroups:
            self.spectra['ReferenceSpectrumGroup'] = self.project.newSpectrumGroup(
                name='Reference_Spectra')
        for spectrumId in spectra:
            self.spectra['SimulatedSpectra'][spectrumId] = []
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
        self.settings['CoreWidgets']['SpectrumId'] = spectrumId
        spectrum = self.project.getByPid('SP:' + spectrumId)
        limits = (max(spectrum.positions), min(spectrum.positions))
        points = len(spectrum.positions)
        frequency = spectrum.spectrometerFrequencies[0]
        self.moduleCurrent['ActiveSpectrum'] = spectrum
        self.moduleCurrent['ActiveSpectrumScale'] = log10(numpy.mean(spectrum.intensities[spectrum.intensities > 1]))
        self.moduleCurrent['ReferenceSumSpectrumLimits'] = limits
        self.moduleCurrent['ReferenceSumSpectrumPoints'] = points
        self.moduleCurrent['ReferenceSumSpectrumFrequency'] = frequency

    def _selectMetabolite(self, newRow, previousRow, selectedRow, lastRow):
        # Call back for choosing which metabolite to make simulations of.
        metaboliteName = selectedRow.name.iloc[0]
        self.moduleCurrent['metabolite'] = metaboliteName
        self.moduleCurrent['metaboliteData'] = selectedRow
        metabolite_id = selectedRow.metabolite_id.iloc[0]
        widget = self.guiDict['CoreWidgets']['Simulation']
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
        widget.updateDf(data)

    def _addUnknownSignal(self):
        # Call back for creating a simulation object to represent an unknown signal.
        # Works as an alternative to _selectMetabolite as the user can't select unknown from the database table.
        # Adds a row to the database table so the user can reselect the unknown signal later.
        self.moduleCurrent['UnknownSignalCount'] += 1
        self.moduleCurrent['metabolite'] = f"Unknown_Substance_{self.moduleCurrent['UnknownSignalCount']}"
        widget = self.guiDict['CoreWidgets']['Simulation']
        data = pd.DataFrame({'name': self.moduleCurrent['metabolite'],
                             'metabolite_id': f"SU:Unknown{self.moduleCurrent['UnknownSignalCount']}",
                             'spectrum_id': f"SP:Unknown{self.moduleCurrent['UnknownSignalCount']}",
                             'origin': 'unknown_substance',
                             'spectrum_type': 'peak_list'}, index=[len(self.metabolites.data)])
        widget.updateDf(data)
        data = {value: None for value in
                ['name', 'hmdb_accession', 'bmrb_id', 'chemical_formula', 'average_molecular_weight', 'smiles', 'inchi',
                 'metabolite_id', 'description']}
        data['name'] = self.moduleCurrent['metabolite']
        row = pd.DataFrame(data, columns=self.metabolites.data.columns, index=[len(self.metabolites.data)])
        self.metabolites.data = pd.concat([self.metabolites.data, row])
        df = self.metabolites.data.sort_values('name')[
            ['name', 'hmdb_accession', 'bmrb_id', 'chemical_formula', 'average_molecular_weight', 'smiles', 'inchi',
             'metabolite_id', 'description']]
        self.guiDict['CoreWidgets']['Metabolite'].updateDf(df)
        self.moduleCurrent['metaboliteData'] = row

    def _setupSimulatedSpectrum(self, newRow, previousRow, selectedRow, lastRow):
        # Call back to create the simulation and all the necessary Analysis objects, including substances and samples.
        # Also builds the widgets for overall spectrum modifications, i.e. scale.
        metaboliteData = self.moduleCurrent['metaboliteData']
        metaboliteID = selectedRow.metabolite_id.iloc[0]
        spectrumId = selectedRow.spectrum_id.iloc[0]
        origin = selectedRow.origin.iloc[0]
        metaboliteName = metaboliteData.name.iloc[0]
        spectrumType = selectedRow.spectrum_type.iloc[0]
        self.moduleCurrent['CurrentSimulatedSpectrumId'] = spectrumId
        self.moduleCurrent['CurrentMetaboliteName'] = metaboliteName
        if spectrumId not in self.metaboliteSimulations:
            width = self.globalWidthWidget.value()
            scale = self.moduleCurrent['ActiveSpectrumScale']
            globalShift = 0
            if spectrumType == 'spin_system' or origin == 'unknown_substance':
                frequency = round(self.moduleCurrent['ReferenceSumSpectrumFrequency'] / 10) * 10
            else:
                frequency = round(float(selectedRow.frequency.iloc[0])/10)*10
            if origin != 'unknown_substance':
                simulationData = self.caller.getSimulationData(spectrumId)
                sampleData = self.caller.getSampleData(simulationData['SpectrumData'].sample_id.iloc[0])
                spectrumData = simulationData['SpectrumData']
                synonyms = ([synonym for synonym in self.caller.getSynonymData(metaboliteID).synonym])
                self.simspec = self.simulator.spectrumFromDatabase(simulationData, points=self.moduleCurrent['ReferenceSumSpectrumPoints'], limits=self.moduleCurrent['ReferenceSumSpectrumLimits'], hzwidth=width)
                self.simulator.buildCcpnObjects(self.simspec, metaboliteName=f"{metaboliteName}_{origin}_{simulationData['SpectrumData'].spectrum_type.iloc[0]}",
                                                frequency=spectrumData.frequency.iloc[0],
                                                temperature=spectrumData.temperature.iloc[0], pH=sampleData.pH.iloc[0],
                                                smiles=metaboliteData.smiles.iloc[0],
                                                inChi=metaboliteData.inchi.iloc[0],
                                                empiricalFormula=metaboliteData.chemical_formula.iloc[0],
                                                molecularMass=metaboliteData.average_molecular_weight.iloc[0],
                                                synonyms=synonyms, description=metaboliteData.description.iloc[0])
                if simulationData['SpectrumData'].spectrum_type.iloc[0] == 'spin_system':
                    self.simspec.setFrequency(frequency)
            else:
                self.simspec = self.simulator.spectrumFromScratch(frequency=frequency, points=self.moduleCurrent['ReferenceSumSpectrumPoints'], limits=self.moduleCurrent['ReferenceSumSpectrumLimits'])
                self.simulator.buildCcpnObjects(self.simspec, metaboliteName, frequency)
            self.metaboliteSimulations[spectrumId] = self.simspec
            self.addSimSpectrumToList(self.simspec)
            self.spectra['ReferenceSpectrumGroup'].addSpectrum(self.simspec.spectrum)
            self.refreshSumAndSubSpectrum()
        else:
            self.simspec = self.metaboliteSimulations[spectrumId]
            scale = log10(self.simspec.scale)
            width = self.simspec.width
            frequency = self.simspec.frequency
            globalShift = self.simspec.globalShift
        resultsTableName = f"deconv_{self.settings['CoreWidgets']['SpectrumGroupId']}"
        if metaboliteName not in self.resultsTables[resultsTableName].data.columns.to_list():
            column = [None] * len(self.resultsTables[resultsTableName].data)
            self.resultsTables[resultsTableName].data[metaboliteName] = column
            self.resultsTables[resultsTableName].data.at[self.settings['CoreWidgets']['SpectrumId'], metaboliteName] = 1
        else:
            integration = scale * width
            self.resultsTables[resultsTableName].data.at[self.settings['CoreWidgets']['SpectrumId'], metaboliteName] = integration
        self.current.strip.spectrumDisplay.displaySpectrum(spectrum=self.simspec.spectrum.pid)

        self.clearTemporaryWidgets()

        '''for key in self.guiDict['TemporaryWidgets']:
            if 'Line' in key:
                for strip in self.current.strip.spectrumDisplay.strips:
                    strip._CcpnGLWidget.removeInfiniteLine(self.guiDict['TemporaryWidgets'][key])
            else:
                self.guiDict['TemporaryWidgets'][key].deleteLater()
        self.guiDict['TemporaryWidgets'] = OD()'''

        grid = (4, 1)
        # Adds widgets for the simulated spectrum peak width.
        grid = _addRow(grid)
        self.addLabelWidget('Width', grid, 'TemporaryWidgets')
        grid = _addColumn(grid)
        self.addDoubleSpinboxWidget(value=width, decimals=1, step=0.1, grid=grid, gridSpan=(1, 1), min=0.1, max=5,
                                    callback=self.widthChange, label='Width', location='TemporaryWidgets')
        grid = _addColumn(grid)
        self.addLabelWidget('Hz', grid, 'TemporaryWidgets')

        # Adds widgets for the simulated spectrum scale.
        grid = _addRow(grid)
        self.addLabelWidget('Scale (10^n)', grid, 'TemporaryWidgets')
        grid = _addColumn(grid)
        self.addDoubleSpinboxWidget(value=scale, decimals=3, step=0.001, grid=grid, gridSpan=(1, 1), min=-7, max=7,
                                    callback=self.scaleChange, label='Scale', location='TemporaryWidgets')
        self.scaleChange()

        grid = _addColumn(_addColumn(grid))
        self.addButtonWidget('Auto-Scale', grid, self._autoScale, 'Auto-Fit', 'TemporaryWidgets')

        # Adds widgets for the simulated spectrum frequency.
        # This widget is disabled unless the simulation is spin-system-based.
        grid = _addRow(grid)
        self.addLabelWidget('Frequency', grid, 'TemporaryWidgets')
        grid = _addColumn(grid)
        scaleWidget = self.addDoubleSpinboxWidget(value=frequency, decimals=1, step=10, grid=grid, gridSpan=(1, 1),
                                                  min=10, max=1200, callback=self.frequencyChange, label='Frequency',
                                                  location='TemporaryWidgets')
        if spectrumType != 'spin_system':
            scaleWidget.setEnabled(False)
        grid = _addColumn(grid)
        self.addLabelWidget('MHz', grid, 'TemporaryWidgets')

        # Adds widgets for the simulated spectrum global shift.
        grid = _addRow(grid)
        self.addLabelWidget('Global Shift', grid, 'TemporaryWidgets')
        grid = _addColumn(grid)
        self.addDoubleSpinboxWidget(value=globalShift, decimals=4, step=0.0001, grid=grid, gridSpan=(1, 1), min=-10,
                                    max=10, callback=self.globalShiftChange, label='GlobalShift',
                                    location='TemporaryWidgets')

        grid = _addColumn(grid)
        self.addLabelWidget('ppm', grid, 'TemporaryWidgets')

        # Decision to either generate multiplet widgets or unknown signal widgets.
        if self.simspec.multiplets and origin != 'unknown_substance':
            for index, multipletId in enumerate(self.simspec.multiplets):
                self.createMultipletWidgets(index, multipletId, self.current.strip.spectrumDisplay.strips[0])
            '''if origin == 'bmrb':
                for widget in [widget for widget in self.guiDict['TemporaryWidgets'] if 'Multiplet' in widget]:
                    self.guiDict['TemporaryWidgets'][widget].setUpdatesEnabled(False)
                    self.guiDict['TemporaryWidgets'][widget].setEnabled(False)'''
        else:
            grid = _addColumn(grid)
            self.moduleCurrent['Grid'] = grid
            self.moduleCurrent['SignalCount'] = 0
            buttonWidget = self.addButtonWidget('Add Signal From Peaks', grid, self._addSignalFromPeaks, 'AddSignalFromPeaks',
                                 'TemporaryWidgets')
            if len(self.moduleCurrent['ActiveSpectrum'].peaks) == 0:
                buttonWidget.setEnabled(False)
            grid = _addColumn(grid)
            self.addButtonWidget('Add Signal From Scratch', grid, self._addSignalFromScratch, 'AddSignalFromScratch',
                                 'TemporaryWidgets')
        self.project.widgetDict = self.guiDict['TemporaryWidgets']

    def _addSignalFromScratch(self,shift=0, intensity=1, spinboxes=True):
        # Creates a row of spin-box widgets and a vertical infinite line for manipulating a single unknown signal.
        # Also builds the unit labels if it's the first call.
        def shiftChange():
            shift = shiftWidget.value()
            self.simspec.moveMultiplet(str(count), shift)
            lineWidget.setValue(shift)
            self.refreshSumAndSubSpectrum()
        def heightChange():
            height = heightWidget.value()
            self.simspec.scaleMultiplet(str(count), height)
            self.refreshSumAndSubSpectrum()
        def lineValueChange():
            shift = lineWidget.values
            if self._getValue(shiftWidget) != shift:
                shiftWidget.setValue(shift)

        grid = self.moduleCurrent['Grid']
        grid = _addRow(grid)

        if 'Chemical Shift (ppm)_label' not in self.guiDict['TemporaryWidgets']:
            grid = _addRow(grid)
            grid = _addColumn(grid)
            self.addLabelWidget('Chemical Shift (ppm)', grid, 'TemporaryWidgets')
            grid = _addColumn(grid)
            self.addLabelWidget('Relative Intensity', grid, 'TemporaryWidgets')
            grid = _addRow(grid)

        self.moduleCurrent['Grid'] = grid
        count = self.moduleCurrent['SignalCount'] + 1
        self.moduleCurrent['SignalCount'] = count
        self.simspec.multiplets[f'{count}'] = {'center': shift, 'indices': [count-1]}
        self.simspec.peakList.append((shift, intensity, self.simspec.width/self.simspec.frequency, str(count)))

        self.addLabelWidget(f'Signal {count}', grid, 'TemporaryWidgets')
        grid = _addColumn(grid)
        shiftWidget = self.addDoubleSpinboxWidget(value=shift, decimals=4, step=0.0001, grid=grid, gridSpan=(1, 1),
                                                  min=0, max=100, callback=shiftChange,
                                                  label=f'Signal_{count}_ChemicalShift', location='TemporaryWidgets')
        grid = _addColumn(grid)
        heightWidget = self.addDoubleSpinboxWidget(value=intensity, decimals=2, step=0.01, grid=grid, gridSpan=(1, 1),
                                                   min=-7, max=7, callback=heightChange,
                                                   label=f'Signal_{count}_Height', location='TemporaryWidgets')
        for i, strip in enumerate(self.current.strip.spectrumDisplay.strips):
            lineWidget = self.addInfiniteLineWidget(strip, self.simspec.multiplets[str(count)]['center'],
                                                    lineValueChange, f'Strip{i}Multiplet{count}Line')

    def _addSignalFromPeaks(self):
        # Sets the simulated spectrum peak-list to match the peaks picked in the current real spectrum.
        peakMax = max([peak.height for peak in self.moduleCurrent['ActiveSpectrum'].peaks])
        if len(self.moduleCurrent['ActiveSpectrum'].multiplets) > 0:
            for i, multiplet in enumerate(self.moduleCurrent['ActiveSpectrum'].multiplets):
                for peak in multiplet.peaks:
                    self._addSignalFromScratch(shift=peak.position[0], intensity=peak.height/peakMax)
        else:

            for peak in self.moduleCurrent['ActiveSpectrum'].peaks:
                self._addSignalFromScratch(shift=peak.position[0], intensity=peak.height/peakMax)
        if len(self.moduleCurrent['ActiveSpectrum'].peaks) < 1:
            raise Exception(f"Please pick at least one peak in spectrum {self.moduleCurrent['ActiveSpectrum'].pid}")
        self.simspec.setSpectrumLineshape()
        self.refreshSumAndSubSpectrum()

    def addLabelWidget(self, text, grid, location):
        labelWidget = Label(self.scrollAreaLayout, text=text.split('_')[0], grid=grid)
        _setWidgetProperties(labelWidget, _setWidth(columnWidths, grid))
        self.guiDict[location][f'{text}_label'] = labelWidget

    def addDoubleSpinboxWidget(self, value, decimals, step, grid, gridSpan, min, max, callback, label, location, sublocation=None):
        doubleSpinboxWidget = DoubleSpinbox(self.scrollAreaLayout, value=value, decimals=decimals, step=step, grid=grid,
                                            gridSpan=gridSpan, min=min, max=max)
        _setWidgetProperties(doubleSpinboxWidget, _setWidth(columnWidths, grid), hAlign='r')
        doubleSpinboxWidget.valueChanged.connect(callback)
        if not sublocation:
            self.settings[location][label] = self._getValue(doubleSpinboxWidget)
            self.guiDict[location][label] = doubleSpinboxWidget
        else:
            self.settings[location][sublocation][label] = self._getValue(doubleSpinboxWidget)
            self.guiDict[location][sublocation][label] = doubleSpinboxWidget
        return doubleSpinboxWidget

    def addButtonWidget(self, text, grid, callback, label, location):
        buttonWidget = Button(parent=self.scrollAreaLayout, text=text, grid=grid)
        _setWidgetProperties(buttonWidget, heightType='Minimum')
        buttonWidget.clicked.connect(callback)
        self.guiDict[location][label] = buttonWidget
        return buttonWidget

    def addInfiniteLineWidget(self, strip, values, callback, label):
        brush = hexToRgbRatio(self.simspec.spectrum.sliceColour) + (0.3,)
        lineWidget = strip._CcpnGLWidget.addInfiniteLine(values=values, colour=brush, movable=True, lineStyle='dashed',
                                                         lineWidth=2.0, obj=self.simspec.spectrum, orientation='v')
        lineWidget.valuesChanged.connect(callback)
        self.guiDict['TemporaryWidgets']['MultipletLines'][label] = (lineWidget, strip)
        return lineWidget

    def addSimSpectrumToList(self, spectrum):
        # Stores the simulated spectrum in a list for future reference.
        for spectrumId in self.spectra['SimulatedSpectra']:
            self.spectra['SimulatedSpectra'][spectrumId].append(spectrum)

    def refreshSumAndSubSpectrum(self):
        # Collects the intensity arrays of all the simulated spectra and regenerates the sum and subtraction spectra.
        # Allows real-time updates of the sum and subtraction spectra.
        spectrumId = self.settings['CoreWidgets']['SpectrumId']
        realSpectrum = self.project.getByPid('SP:' + spectrumId)
        sumIntensities = numpy.zeros(self.moduleCurrent['ReferenceSumSpectrumPoints'])
        for simulatedSpectrum in self.spectra['SimulatedSpectra'][spectrumId]:
            sumIntensities += simulatedSpectrum.spectrum.intensities
        self.sumSpectra[spectrumId].intensities = sumIntensities
        self.subSpectra[spectrumId].intensities = realSpectrum.intensities - sumIntensities

    def scoreSumSpectrumToReal(self, minIndex=-1, maxIndex=0):
        spectrumId = self.settings['CoreWidgets']['SpectrumId']
        realSpectrumArray = self.project.getByPid('SP:' + spectrumId).intensities[maxIndex:minIndex]
        sumSpectrumArray = self.sumSpectra[spectrumId].intensities[maxIndex:minIndex]
        score = 1 - spatial.distance.cosine(realSpectrumArray, sumSpectrumArray)
        return score

    def scoreAllMultiplets(self):
        centers = [multiplet['center'] for multiplet in self.simspec.multiplets.values()]
        scores = []
        for center in centers:
            minShift, maxShift = (center - 0.05, center + 0.05)
            minIndex = (numpy.abs(self.moduleCurrent['ActiveSpectrum'].positions - minShift)).argmin()
            maxIndex = (numpy.abs(self.moduleCurrent['ActiveSpectrum'].positions - maxShift)).argmin()
            scores.append(self.scoreSumSpectrumToReal(minIndex, maxIndex))
        return sum(scores)/len(scores)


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

    def _addInfiniteLineToStrips(self, data):
        strip = data[Notifier.OBJECT]
        if strip in self.current.strip.spectrumDisplay.strips:
            for index, multipletId in enumerate(self.simspec.multiplets):
                self.createMultipletWidgets(index, multipletId, strip, spinboxes=False)

    def _checkPeakPresenceInActiveSpectrum(self, data):
        if 'AddSignalFromPeaks' in self.guiDict['TemporaryWidgets']:
            if len(self.moduleCurrent['ActiveSpectrum'].peaks) > 0:
                self.guiDict['TemporaryWidgets']['AddSignalFromPeaks'].setEnabled(True)
            else:
                self.guiDict['TemporaryWidgets']['AddSignalFromPeaks'].setEnabled(False)

    def removeInfinitleLinesFromStrips(self):
        for key in self.guiDict['TemporaryWidgets']['MultipletLines']:
            if self.guiDict['TemporaryWidgets']['MultipletLines'][key][-1]:
                self.guiDict['TemporaryWidgets']['MultipletLines'][key][-1]._CcpnGLWidget.removeInfiniteLine(self.guiDict['TemporaryWidgets']['MultipletLines'][key][0])
        self.guiDict['TemporaryWidgets']['MultipletLines'] = OD()

    def clearTemporaryWidgets(self):
        for key in self.guiDict['TemporaryWidgets']['Generic']:
            self.guiDict['TemporaryWidgets']['Generic'][key].deleteLater()
        self.guiDict['TemporaryWidgets']['Generic'] = OD()
        for key in self.guiDict['TemporaryWidgets']['MultipletSpinboxes']:
            self.guiDict['TemporaryWidgets']['MultipletSpinboxes'][key].deleteLater()
        self.guiDict['TemporaryWidgets']['MultipletSpinboxes'] = OD()
        self.removeInfinitleLinesFromStrips()


if __name__ == '__main__':
    from PyQt5 import QtGui, QtWidgets
    from ccpn.ui.gui.widgets.Application import TestApplication
    from ccpn.ui.gui.widgets.CcpnModuleArea import CcpnModuleArea

    moduleArea = CcpnModuleArea(mainWindow=None)
    module = ProfileByReferenceModule(mainWindow=None, name='My Module')
    moduleArea.addModule(module)
