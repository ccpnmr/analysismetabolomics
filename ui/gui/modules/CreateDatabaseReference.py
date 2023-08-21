#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (https://www.ccpn.ac.uk) 2014 - 2023"
__credits__ = ("Ed Brooksbank, Joanna Fox, Victoria A Higman, Luca Mureddu, Eliza Płoskoń",
               "Timothy J Ragan, Brian O Smith, Gary S Thompson & Geerten W Vuister")
__licence__ = ("CCPN licence. See https://ccpn.ac.uk/software/licensing/")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, https://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Luca Mureddu $"
__dateModified__ = "$dateModified: 2023-06-30 18:44:33 +0100 (Fri, June 30, 2023) $"
__version__ = "$Revision: 3.2.0 $"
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
from ccpn.AnalysisMetabolomics.lib.testing.Classes.Simulator import Simulator, SimulatedSpectrum
from ccpn.AnalysisMetabolomics.lib.testing.Classes.DatabaseCaller import DatabaseCaller
import numpy as np
from ccpn.plugins.development.pluginAddons import _addRow, _addColumn, _addVerticalSpacer, _setWidth, _setWidgetProperties
from ccpn.util.Colour import hexToRgbRatio
from math import log10


############
# Settings #
############

# Widths in pixels for nice widget alignments, length depends on the number of fixed columns in the plugin.
# Variable number of columns will take the last value in the list
columnWidths = [75]

# Set some tooltip texts
help = {'SimulationType': 'The type of simulation to create. Spin System: Accurate and flexible but only for very small molecules. Peak List: Less flexible but can be made for any molecule.'}


class CreateDatabaseReferenceModule(CcpnModule):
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
        self._addInfiniteLineToStripsNotifier = Notifier(self.project, [Notifier.CREATE], targetName='Strip', onceOnly=True, callback=self._addInfiniteLineToStrips)

        showInfo('Disclaimer', 'The Create Database Reference module is in alpha state, therefore some process may be slow and have bugs that can effect the quality of data interpretation. As such we do not yet recommend this module for large projects. \n\nSAVING ENTRIES TO THE LOCAL DATABASE HAVE NOT YET BEEN PROPERLY IMPLEMENTED. THIS MODULE THEREFORE CURRENTLY ONLY SERVES AS A REAL-TIME LINE SHAP SIMULATOR.')


        # self.userPluginPath = self.application.preferences.general.userPluginPath
        # self.outputPath = self.application.preferences.general.dataPath

        # self.pluginPath = os.path.join(self.project.path, CreateDatabaseReferenceModule.className)

        # Create ORDERED dictionary to store all parameters for the run
        # deepcopy doesn't work on dictionaries with the qt widgets, so to get a separation of gui widgets and values for storage
        # it is needed to create the two dictionaries alongside each other
        self.guiDict = OD([('CoreWidgets', OD()), ('TemporaryWidgets', OD())])
        self.guiDict['TemporaryWidgets']['Spinboxes'] = OD()
        self.settings = OD([('Spectra', OD()), ('Current', OD()), ('Simulations', OD())])

        # # Input check
        # validInput = self._inputDataCheck()
        # if not validInput:
        #     return

        # setup database metabolite tables
        self.simulator = Simulator(self.project)
        self.caller = DatabaseCaller()
        self.display = None

        grid = (0, 0)

        widget = Label(self.scrollAreaLayout, text='Reference Spectrum', grid=grid)
        _setWidgetProperties(widget, _setWidth(columnWidths, grid))

        grid = _addColumn(grid)
        widget = PulldownList(self.scrollAreaLayout, grid=grid, gridSpan=(1, 2), callback=self._selectSpectrum)
        _setWidgetProperties(widget, _setWidth(columnWidths, grid))

        self.spectra = [spectrum.id for spectrum in self.project.spectra  if spectrum.dimensionCount == 1]
        widget.setData(self.spectra)
        self.guiDict['CoreWidgets']['SpectrumId'] = widget
        self.settings['Current']['SpectrumId'] = self._getValue(widget)
        if len(self.spectra)>0 :
            self._selectSpectrum( self.spectra[0])

        # Pull down and button to create a new reference spectrum
        grid = _addRow(grid)
        widget = PulldownList(self.scrollAreaLayout, grid=grid, gridSpan=(1, 2), tipText=help['SimulationType'], callback=self._chooseSimulationType)
        _setWidgetProperties(widget, 200)

        simulationTypes = ['Spin System', 'Peak List']
        widget.setData(simulationTypes)
        self.guiDict['CoreWidgets']['SimulationTypePullDown'] = widget
        self._chooseSimulationType(simulationTypes[0])

        grid = _addColumn(_addColumn(grid))
        widget = Button(parent=self.scrollAreaLayout, text='Create New Simulation', grid=grid, gridSpan=(1, 2), callback=self._createNewSimulation)
        _setWidgetProperties(widget, 200)
        self.guiDict['CoreWidgets']['SimulationTypeButton'] = widget

        grid = _addColumn(_addColumn(grid))
        widget = Button(parent=self.scrollAreaLayout, text='Save to Database', grid=grid, gridSpan=(1, 2), callback=self._saveToDatabase)
        _setWidgetProperties(widget, 200)
        self.guiDict['CoreWidgets']['SaveToDatabaseButton'] = widget

    def _selectSpectrum(self, spectrumID):
        spectrum = self.project.getByPid('SP:' + spectrumID)
        if not spectrum:
            return
        self.settings['Current']['ReferenceSpectrum'] = spectrum
        if not self.display:
            self.display = self.project.application.mainWindow.newSpectrumDisplay(
                [spectrum], axisCodes=('H',), stripDirection='Y', position='top',
                relativeTo='MO:Create Database Reference')
            self.display.rename("Create_Database_Reference_Display")
            self.current.strip = self.display.strips[0]
        else:
            for spectrumView in self.display.spectrumViews:
                self.display.removeSpectrum(spectrumView.spectrum)
            self.display.displaySpectrum(spectrum)
        self.clearTemporaryWidgets()


    def _chooseSimulationType(self, type):
        self.settings['Current']['SimulationType'] = type

    def _createNewSimulation(self):
        self.clearTemporaryWidgets()
        type = self.settings['Current']['SimulationType']
        referenceSpectrum = self.settings['Current']['ReferenceSpectrum']
        name = 'User_Defined_Metabolite'
        frequency = round(referenceSpectrum.spectrometerFrequencies[0]/10)*10
        points = len(referenceSpectrum.positions)
        limits = (max(referenceSpectrum.positions), min(referenceSpectrum.positions))
        temperature = referenceSpectrum.temperature
        scale = log10(max(referenceSpectrum.intensities))
        simulatedSpectrum = self.simulator.spectrumFromScratch(frequency, points, limits)
        spectrum, sample, substance = self.simulator.buildCcpnObjects(simulatedSpectrum,
                                                                      metaboliteName=name,
                                                                      frequency=frequency, temperature=temperature)
        self.settings['Current']['Spectrum'] = spectrum
        simulatedSpectrum.spectrum = spectrum
        self.display.displaySpectrum(spectrum)
        self.settings['Current']['SimulatedSpectrum'] = simulatedSpectrum
        simulatedSpectrum.scaleSpectrum(max(referenceSpectrum.intensities))

        self.settings['Current']['MetaboliteName'] = name
        self.settings['Current']['Sample'] = sample
        self.settings['Current']['Substance'] = substance

        grid = (2, 0)

        # Add a widget for setting the metabolite name
        widget = Label(self.scrollAreaLayout, text=f'Metabolite Name', grid=grid, gridSpan=(1, 2))
        _setWidgetProperties(widget, 200)
        self.guiDict['TemporaryWidgets']['SpectrumWidgets']['NameLabel'] = widget
        grid = _addColumn(_addColumn(grid))
        widget = LineEdit(self.scrollAreaLayout, text=name, grid=grid, gridSpan=(1, 2))
        widget.textChanged.connect(self._nameChange)
        _setWidgetProperties(widget, 200)
        self.guiDict['TemporaryWidgets']['SpectrumWidgets']['Name'] = widget

        # Add a widget for the simulated spectrum peak width
        grid = _addRow(grid)
        widget = Label(self.scrollAreaLayout, text=f'Peak Width', grid=grid, gridSpan=(1, 2))
        _setWidgetProperties(widget, 200)
        self.guiDict['TemporaryWidgets']['SpectrumWidgets']['WidthLabel'] = widget
        grid = _addColumn(_addColumn(grid))
        widget = DoubleSpinbox(self.scrollAreaLayout, value=1, decimals=1, step=0.1, grid=grid, gridSpan=(1, 2), callback=self._widthChange, suffix='Hz')
        widget.setRange(0.1, 5)
        _setWidgetProperties(widget, 200)
        self.guiDict['TemporaryWidgets']['SpectrumWidgets']['Width'] = widget
        self.settings['Current']['Width'] = self._getValue(widget)

        # Add a widget for the simulated spectrum scale
        grid = _addRow(grid)
        widget = Label(self.scrollAreaLayout, text=f'Scale (10^n)', grid=grid, gridSpan=(1, 2))
        _setWidgetProperties(widget, 200)
        self.guiDict['TemporaryWidgets']['SpectrumWidgets']['ScaleLabel'] = widget
        grid = _addColumn(_addColumn(grid))
        widget = DoubleSpinbox(self.scrollAreaLayout, value=scale, decimals=3, step=0.001, grid=grid, gridSpan=(1, 2), callback=self._scaleChange)
        widget.setRange(-10, 10)
        _setWidgetProperties(widget, 200)
        self.guiDict['TemporaryWidgets']['SpectrumWidgets']['Scale'] = widget
        self.settings['Current']['Scale'] = self._getValue(widget)

        # Add a widget for the simulated spectrum frequency
        grid = _addRow(grid)
        widget = Label(self.scrollAreaLayout, text=f'Frequency', grid=grid, gridSpan=(1, 2))
        _setWidgetProperties(widget, 200)
        self.guiDict['TemporaryWidgets']['SpectrumWidgets']['FrequencyLabel'] = widget
        grid = _addColumn(_addColumn(grid))
        widget = DoubleSpinbox(self.scrollAreaLayout, value=frequency, step=10, grid=grid, gridSpan=(1, 2), suffix='MHz', callback=self._frequencyChange)
        widget.setRange(10, 1200)
        _setWidgetProperties(widget, 200)
        self.guiDict['TemporaryWidgets']['SpectrumWidgets']['Frequency'] = widget
        self.settings['Current']['Frequency'] = self._getValue(widget)

        if type == 'Spin System':
            grid = _addRow(grid)
            self.settings['Current']['SsmSize'] = 1
            self.settings['Current']['Values'] = np.zeros((12, 12))
            self.settings['Current']['ProtonCounts'] = [1]*12
            self.settings['Current']['Shifts'] = [0]*12
            widget = Label(self.scrollAreaLayout, text='Total Multiplets', grid=grid, gridSpan=(1, 2))
            _setWidgetProperties(widget, 200)
            self.guiDict['TemporaryWidgets']['SpectrumWidgets']['MultipletSpinboxLabel'] = widget
            grid = _addColumn(_addColumn(grid))
            widget = Spinbox(self.scrollAreaLayout, value=1, grid=grid, gridspan=(1, 1), callback=self._multipletChange)
            _setWidgetProperties(widget, 200)
            self.guiDict['TemporaryWidgets']['SpectrumWidgets']['MultipletSpinbox'] = widget
            widget.setRange(1, 10)
            self.setupSsmGrid()
        elif type == 'Peak List':
            self.signalCount = 0
            self.grid = grid
            if len(self.settings['Current']['ReferenceSpectrum'].peaks) > 0:
                self.addSignalFromPeaks()
            else:
                self.addSignalFromScratch()

    def _nameChange(self, name):
        self.settings['Current']['MetaboliteName'] = name.replace(' ', '_')
        self.settings['Current']['Sample'].name = f'{name}_sample'
        self.settings['Current']['Substance'].rename(name=f'{name}_substance', labelling='metabolite')
        self.settings['Current']['Spectrum'].name = f'{name}_spectrum'

    def _widthChange(self, width):
        self.settings['Current']['SimulatedSpectrum'].setWidth(width)

    def _scaleChange(self, scale):
        scale = 10 ** scale
        self.settings['Current']['SimulatedSpectrum'].scaleSpectrum(scale)

    def _frequencyChange(self, frequency):
        self.settings['Current']['SimulatedSpectrum'].setFrequency(frequency)

    def _multipletChange(self, multiplets):
        self.settings['Current']['SsmSize'] = multiplets
        self.setupSsmGrid()

    def setupSsmGrid(self):
        if 'Spinboxes' in self.guiDict['TemporaryWidgets']:
            for key in self.guiDict['TemporaryWidgets']['Spinboxes']:
                self.guiDict['TemporaryWidgets']['Spinboxes'][key].deleteLater()
        self.guiDict['TemporaryWidgets']['Spinboxes'] = OD()
        for key in self.guiDict['TemporaryWidgets']['Lines']:
            self.display.strips[0]._CcpnGLWidget.removeInfiniteLine(self.guiDict['TemporaryWidgets']['Lines'][key])
        self.guiDict['TemporaryWidgets']['Lines'] = OD()
        multiplets = self.settings['Current']['SsmSize']
        self._guiGridToRealSsm()
        grid = (7, 0)
        for i in range(multiplets):
            self.createProtonCountSpinbox(i)
            grid = _addRow(grid)
            self.settings['Current']['SimulatedSpectrum'].multiplets[str(i)] = {'center': float(0), 'indices': [i]}
            for j in range(multiplets):
                if i <= j:
                    self._createSsmGridSpinbox(i, j, self.display.strips[0])

    def createProtonCountSpinbox(self, column):
        def changeProtonCount():
            count = widget.value()
            protonCounts = self.settings['Current']['ProtonCounts']
            protonCounts[column] = count
            self.settings['Current']['ProtonCounts'] = protonCounts
            self._guiGridToRealSsm()
            self.settings['Current']['SimulatedSpectrum'].updateLineshapeFromSpinSystem()
        widget = Spinbox(self.scrollAreaLayout, value=self.settings['Current']['ProtonCounts'][column], step=1, grid=(7, column+1), gridSpan=(1, 1))
        widget.setRange(1, 6)
        widget.valueChanged.connect(changeProtonCount)
        self.guiDict['TemporaryWidgets']['Spinboxes'][f'ProtonSpinbox-{column}'] = widget

    def _createSsmGridSpinbox(self, row, column, strip):
        def changeMultipletCenter():
            shift = widget.value()
            shifts = self.settings['Current']['Shifts']
            shifts[row] = shift
            self.settings['Current']['Shifts'] = shifts
            self._guiGridToRealSsm()
            self.settings['Current']['SimulatedSpectrum'].updateLineshapeFromSpinSystem()
            self.settings['Current']['SimulatedSpectrum'].multiplets[multipletId]['center'] = shift
            for lineWidget in [self.guiDict['TemporaryWidgets']['Lines'][key] for key in self.guiDict['TemporaryWidgets']['Lines'] if key.endswith(str(column))]:
                lineWidget.setValue(shift)
        def changeCouplingConstant():
            coupling = widget.value()
            self.settings['Current']['Values'][column][row] = coupling
            self.settings['Current']['Values'][row][column] = coupling
            self._guiGridToRealSsm()
            self.settings['Current']['SimulatedSpectrum'].updateLineshapeFromSpinSystem()
        def lineValueChange():
            shift = lineWidget.values
            if self._getValue(widget) != shift:
                widget.setValue(shift)
        grid = (row + 8, column + 1)
        widget = DoubleSpinbox(self.scrollAreaLayout, value=self.settings['Current']['Shifts'][column], decimals=4, step=0.0001, grid=grid, gridspan=(1, 1))
        _setWidgetProperties(widget, _setWidth(columnWidths, grid))
        self.guiDict['TemporaryWidgets']['Spinboxes'][f'Spinbox-{column}-{row}'] = widget
        if row == column:
            multipletId = str(column)
            widget.valueChanged.connect(changeMultipletCenter)
            widget.setRange(-2, 12)
            brush = hexToRgbRatio(self.settings['Current']['SimulatedSpectrum'].spectrum.sliceColour) + (0.3,)
            lineWidget = strip._CcpnGLWidget.addInfiniteLine(
                values=widget.value(), colour=brush, movable=True, lineStyle='dashed',
                lineWidth=2.0, obj=self.settings['Current']['SimulatedSpectrum'].spectrum, orientation='v', )
            lineWidget.valuesChanged.connect(lineValueChange)
            self.guiDict['TemporaryWidgets']['Lines'][f'OriginalLine-{strip.id}-{column}'] = lineWidget
        else:
            widget.valueChanged.connect(changeCouplingConstant)
            widget.setRange(-20, 20)
            widget.setSingleStep(0.1)
        widget.coordinates = (row, column)

    def _guiGridToRealSsm(self):
        multiplets = self.settings['Current']['SsmSize']
        guiGrid = self.settings['Current']['Values'][:multiplets, :multiplets]
        protonCounts = self.settings['Current']['ProtonCounts'][:multiplets]
        shifts = self.settings['Current']['Shifts'][:multiplets]
        RealSsm = []
        count = 0
        for i, row in enumerate(guiGrid):
            for j in range(protonCounts[i]):
                newrow = []
                for k, value in enumerate(row):
                    count += 1
                    newrow += [value] * protonCounts[k]
                RealSsm.append(newrow)
        ss_matrix = np.array(RealSsm, dtype='float')
        RealShifts = []
        for i, shift in enumerate(shifts):
            RealShifts += [shift] * protonCounts[i]
        for i, shift in enumerate(RealShifts):
            ss_matrix[i][i] = shift
        self.settings['Current']['SimulatedSpectrum'].spinSystemMatrix = ss_matrix

    def addSignalFromScratch(self, shift=0, intensity=1, spinboxes=True):
        # Creates a row of spin-box widgets and a vertical infinite line for manipulating a single unknown signal.
        # Also builds the unit labels if it's the first call.
        def shiftChange():
            shift = shiftWidget.value()
            self.settings['Current']['SimulatedSpectrum'].moveMultiplet(str(count), shift)
            lineWidget.setValue(shift)
        def heightChange():
            height = heightWidget.value()
            self.settings['Current']['SimulatedSpectrum'].scaleMultiplet(str(count), height)
        def lineValueChange():
            shift = lineWidget.values
            if self._getValue(shiftWidget) != shift:
                shiftWidget.setValue(shift)

        grid = self.grid
        grid = _addRow(grid)

        if not 'Labels' in self.guiDict['TemporaryWidgets']:
            self.guiDict['TemporaryWidgets']['Labels'] = OD()
        if 'ChemicalShift_label' not in self.guiDict['TemporaryWidgets']['Labels']:
            grid = _addRow(grid)
            grid = _addColumn(grid)
            labelWidget = Label(self.scrollAreaLayout, text='Chemical Shift (ppm)', grid=grid)
            _setWidgetProperties(labelWidget, _setWidth(columnWidths, grid))
            self.guiDict['TemporaryWidgets']['Labels']['ChemicalShift_label'] = labelWidget
            grid = _addColumn(grid)
            labelWidget = Label(self.scrollAreaLayout, text='Relative Intensity', grid=grid)
            _setWidgetProperties(labelWidget, _setWidth(columnWidths, grid))
            self.guiDict['TemporaryWidgets']['Labels']['RelativeIntensity_label'] = labelWidget
            grid = _addColumn(grid)
            buttonWidget = Button(parent=self.scrollAreaLayout, text='New Signal', grid=grid, gridSpan=(1, 2), callback=self.addSignalFromScratch)
            _setWidgetProperties(buttonWidget, 200)
            self.guiDict['TemporaryWidgets']['Labels']['NewSignalButton'] = buttonWidget
            grid = _addRow(grid)


        self.grid = grid
        count = self.signalCount + 1
        self.signalCount = count
        self.settings['Current']['SimulatedSpectrum'].multiplets[f'{count}'] = {'center': shift, 'indices': [count-1]}
        self.settings['Current']['SimulatedSpectrum'].peakList.append((shift, intensity, self.settings['Current']['SimulatedSpectrum'].width/self.settings['Current']['SimulatedSpectrum'].frequency, str(count)))

        labelWidget = Label(self.scrollAreaLayout, text=f'Signal {count}', grid=grid)
        _setWidgetProperties(labelWidget, _setWidth(columnWidths, grid))
        self.guiDict['TemporaryWidgets']['Labels'][f'Signal_{count}_label'] = labelWidget
        grid = _addColumn(grid)

        shiftWidget = self.addDoubleSpinboxWidget(value=shift, decimals=4, step=0.0001, grid=grid, gridSpan=(1, 1),
                                                  min=0, max=100, callback=shiftChange,
                                                  label=f'Signal_{count}_ChemicalShift', location='TemporaryWidgets',
                                                  sublocation='Spinboxes')
        grid = _addColumn(grid)
        heightWidget = self.addDoubleSpinboxWidget(value=intensity, decimals=2, step=0.01, grid=grid, gridSpan=(1, 1),
                                                   min=-7, max=7, callback=heightChange,
                                                   label=f'Signal_{count}_Height', location='TemporaryWidgets',
                                                   sublocation='Spinboxes')
        for i, strip in enumerate(self.current.strip.spectrumDisplay.strips):
            brush = hexToRgbRatio(self.settings['Current']['SimulatedSpectrum'].spectrum.sliceColour) + (0.3,)
            lineWidget = strip._CcpnGLWidget.addInfiniteLine(values=self.settings['Current']['SimulatedSpectrum'].multiplets[str(count)]['center'], colour=brush, movable=True,
                                                             lineStyle='dashed',
                                                             lineWidth=2.0, obj=self.settings['Current']['SimulatedSpectrum'].spectrum, orientation='v')
            lineWidget.valuesChanged.connect(lineValueChange)
            if not 'MultipletLines' in self.guiDict['TemporaryWidgets']:
                self.guiDict['TemporaryWidgets']['MultipletLines'] = OD()
            self.guiDict['TemporaryWidgets']['MultipletLines'][f'Strip{i}Multiplet{count}Line'] = lineWidget

    def addSignalFromPeaks(self):
        # Sets the simulated spectrum peak-list to match the peaks picked in the current real spectrum.
        peakMax = max([peak.height for peak in self.settings['Current']['ReferenceSpectrum'].peaks])
        if len(self.settings['Current']['Spectrum'].multiplets) > 0:
            for i, multiplet in enumerate(self.settings['Current']['ReferenceSpectrum'].multiplets):
                for peak in multiplet.peaks:
                    self._addSignalFromScratch(shift=peak.position[0], intensity=peak.height/peakMax)
        else:
            for peak in self.settings['Current']['ReferenceSpectrum'].peaks:
                self.addSignalFromScratch(shift=peak.position[0], intensity=peak.height/peakMax)
        if len(self.settings['Current']['ReferenceSpectrum'].peaks) < 1:
            raise Exception(f"Please pick at least one peak in spectrum {self.settings['Current']['ReferenceSpectrum'].pid}")

    def _saveToDatabase(self):
        caller = self.simulator.caller

    def clearTemporaryWidgets(self):
        for dictkey in self.guiDict['TemporaryWidgets']:
            for widgetkey in self.guiDict['TemporaryWidgets'][dictkey]:
                if dictkey == 'Lines':
                    self.display.strips[0]._CcpnGLWidget.removeInfiniteLine(self.guiDict['TemporaryWidgets'][dictkey][widgetkey])
                else:
                    self.guiDict['TemporaryWidgets'][dictkey][widgetkey].deleteLater()
        self.guiDict['TemporaryWidgets'] = OD()
        self.guiDict['TemporaryWidgets']['SpectrumWidgets'] = OD()
        self.guiDict['TemporaryWidgets']['Lines'] = OD()
        self.guiDict['TemporaryWidgets']['Spinboxes'] = OD()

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

    def addDoubleSpinboxWidget(self, value, decimals, step, grid, gridSpan, min, max, callback, label, location, sublocation=None):
        doubleSpinboxWidget = DoubleSpinbox(self.scrollAreaLayout, value=value, decimals=decimals, step=step, grid=grid,
                                            gridSpan=gridSpan, min=min, max=max)
        _setWidgetProperties(doubleSpinboxWidget, _setWidth(columnWidths, grid), hAlign='r')
        doubleSpinboxWidget.valueChanged.connect(callback)
        if not sublocation:
            self.settings['Current'][label] = self._getValue(doubleSpinboxWidget)
            self.guiDict[location][label] = doubleSpinboxWidget
        else:
            self.settings['Current'][label] = self._getValue(doubleSpinboxWidget)
            self.guiDict[location][sublocation][label] = doubleSpinboxWidget
        return doubleSpinboxWidget

    def _addInfiniteLineToStrips(self, data):
        strip = data[Notifier.OBJECT]
        if self.display is None:
            return
        if strip in self.display.strips:
            for index, spinbox in enumerate([self.guiDict['TemporaryWidgets']['Spinboxes'][key] for key in self.guiDict['TemporaryWidgets']['Spinboxes'] if key[-1] == key[-3]]):
                self._addNewInfiniteLine(strip, index, spinbox)

    def _addNewInfiniteLine(self, strip, index, spinbox):
        def lineValueChange():
            shift = newLineWidget.values
            if spinbox.value() != shift:
                spinbox.setValue(shift)
        brush = hexToRgbRatio(self.settings['Current']['SimulatedSpectrum'].spectrum.sliceColour) + (0.3,)
        newLineWidget = strip._CcpnGLWidget.addInfiniteLine(
            values=spinbox.value(), colour=brush, movable=True, lineStyle='dashed',
            lineWidth=2.0, obj=self.settings['Current']['SimulatedSpectrum'].spectrum, orientation='v', )
        newLineWidget.valuesChanged.connect(lineValueChange)
        self.guiDict['TemporaryWidgets']['Lines'][f'Line-{strip.id}-{index}'] = newLineWidget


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
