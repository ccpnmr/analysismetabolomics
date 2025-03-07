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
__dateModified__ = "$dateModified: 2025-03-07 12:39:08 +0000 (Fri, March 07, 2025) $"
__version__ = "$Revision: 3.3.1 $"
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
from ccpn.ui.gui.lib.OpenGL.CcpnOpenGLArrays import GLRENDERMODE_REBUILD, GLVertexArray
from ccpn.ui.gui.lib.OpenGL import GL

import pandas as pd
from math import log10
from PyQt5 import QtCore, QtGui, QtWidgets
from ccpn.ui.gui.modules.CcpnModule import CcpnModule
from ccpn.framework.lib.Plugin import Plugin
from ccpn.ui.gui.modules.PluginModule import PluginModule
from ccpn.ui.gui.guiSettings import getColours, DIVIDER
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
from ccpn.ui.gui.widgets.HLine import HLine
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
from ccpn.ui.gui.widgets.FileDialog import NefFileDialog, FileDialogABC
from ccpn.ui.gui.widgets.InputDialog import askString
from ccpn.util.nef import GenericStarParser, StarIo
from ccpn.util.nef.GenericStarParser import SaveFrame, DataBlock, DataExtent, Loop, LoopRow
from functools import partial
from ccpn.core.lib.ContextManagers import undoBlock
from ccpn.util.decorators import logCommand
from ccpn.core.lib.Notifiers import Notifier
from ccpn.AnalysisMetabolomics.lib.testing.Functions.simulationTools import spectrumFromScratch
from ccpn.AnalysisMetabolomics.lib.testing.Classes.SimulatedSpectrum import SimulatedSpectrum, signalColumns
from ccpn.AnalysisMetabolomics.lib.testing.Classes.NefDatabaseCaller import NefDatabaseCaller
import numpy as np
from ccpn.plugins.development.pluginAddons import _addRow, _addColumn, _addVerticalSpacer, _setWidth, _setWidgetProperties
from ccpn.util.Colour import hexToRgbRatio
from ccpn.framework.lib.ccpnNef.CcpnNefIo import CcpnNefReader, exportNef, CcpnNefWriter
from ccpn.util.nef.StarIo import NmrLoop
from ccpn.util.Path import aPath, joinPath
from ccpn.framework.PathsAndUrls import analysisMetabolomicsPath as metPath
from PyQt5 import QtCore


ALL = '<Use all>'
SelectToAdd = '> select-to-add <'

############
# Settings #
############

# Set some tooltip texts
help = {'SimulationType': 'The type of simulation to create. Spin System: Accurate and flexible but only for very small molecules. Peak List: Less flexible but can be made for any molecule.'}
spectrumTypes = {'Spin System': 'spin_system',
                 'Peak List'  : 'peak_list'}


class CreateDatabaseReferenceModule(CcpnModule):
    includeSettingsWidget = True
    maxSettingsState = 2  # states are defined as: 0: invisible, 1: both visible, 2: only settings visible
    settingsPosition = 'left'
    className = 'CreateDatabaseReferenceModule'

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
        self.scrollAreaLayout.setContentsMargins(20, 20, 20, 20)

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

        #### Settings widgets
        self._setSettingsWidgets()

        # setup database reader/writer
        self.nefReader = CcpnNefReader(self.project.application)
        self.nefReader.project = self.project
        self.nefWriter = CcpnNefWriter(self.project)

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
                                               grid=(0, 1),
                                               callback=self._selectSpectrum,
                                               clickToShowCallback=self._fillSpectrumIdPullDownListWidget)
        self._fillSpectrumIdPullDownListWidget()
        self.referenceSpectrum = None

        # Radio buttons to select simulation type
        Label(self.setupWidgets,
              text='Simulation Type',
              grid=(1, 0),
              hAlign='right')
        self.simTypeRadioButtons = RadioButtons(self.setupWidgets,
                                                grid=(1, 1),
                                                texts=['Peak List', 'Spin System'],
                                                selectedInd=0,
                                                callback=self._chooseSimulationType)
        self._chooseSimulationType()

        # Button to create a new simulation
        self.createSimulationButton = Button(parent=self.setupWidgets,
                                             text='Create New Simulation',
                                             grid=(2, 0),
                                             callback=self._createNewSimulation)

        # Button to load a simulation from the database
        self.loadDatabaseEntryButton = Button(parent=self.setupWidgets,
                                              text='Load Database Entry',
                                              grid=(2, 1),
                                              callback=self._loadDatabaseEntry,
                                              enabled=False)

        # Simulation parameter tabs.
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

        displayText = [display.pid for display in self.mainWindow.spectrumDisplays]
        self.displaysWidget = SpectrumDisplaySelectionWidget(self.settingsWidget,
                                                             self.mainWindow,
                                                             grid=(0, 0),
                                                             gridSpan=(1, 3),
                                                             texts=([ALL] + displayText),
                                                             displayText=[],
                                                             labelText='Display(s)',
                                                             hAlign=None,
                                                             vPolicy=None)
        self.displaysWidget._objectWidgetChangedCallback = self._displayWidgetChanged

        labelWidget = Label(self.settingsWidget,
                            'Database Filepath',
                            grid=(1, 0))
        self.databaseLocationLineEdit = LineEdit(self.settingsWidget,
                                                 text='',
                                                 grid=(1, 1),
                                                 gridSpan=(1, 2))
        self.databaseLocationBrowseButton = Button(parent=self.settingsWidget,
                                                   text='Browse',
                                                   grid=(1, 3),
                                                   gridSpan=(1, 1),
                                                   callback=self._browseForDatabase,
                                                   enabled=False)

    def _displayWidgetChanged(self, data=None):
        """Handle adding/removing items from display selection
        """
        self._clearAllInfiniteLines()
        tabFrames = [self._specParamTabsWidget.widget(i) for i in range(self._specParamTabsWidget.count())]
        simulatedSpectra = [tabFrame.simulatedSpectrum for tabFrame in tabFrames]
        for display in self.displaysWidget.getDisplays():
            if any([simulatedSpectrum.spectrum in display.strips[0].spectra for simulatedSpectrum in simulatedSpectra]):
                self._addInfiniteLinesToDisplay(display)

    def _browseForDatabase(self):
        """
        Opens a dialog for the selection of the database directory.
        Fills in the database line edit in the settings frame.
        """
        dialog = NefFileDialog(_useDirectoryOnly=True)
        dialog.exec_()
        self.databaseLocationLineEdit.setText(dialog.selectedFile())

    def _selectSpectrum(self, spectrumPid):
        """
        Callback for the referenceSpectrum selection pull down widget.
        Selects which experimental spectrum is the reference to make simulations from.
        """
        if spectrumPid == SelectToAdd:
            self.referenceSpectrum = None
        else:
            self.referenceSpectrum = self.project.getByPid(spectrumPid)

    def _fillSpectrumIdPullDownListWidget(self):
        """Fill the pulldownList with the currently available objects
              """
        currentSelectionPid = self.spectrumIdPullDown.getText()
        ll = [SelectToAdd]
        pulldownObjs = [None] * len(ll)
        if self.project:
            self.spectra = self._get1DSpectra()
            objects = self.spectra
            ll += [obj.pid for obj in objects]
            pulldownObjs += objects
        self.spectrumIdPullDown.setData(texts=ll, )  # objects=pulldownObjs)
        currentItemIndex = self.spectrumIdPullDown.getItemIndex(currentSelectionPid)
        if currentItemIndex is not None:
            self.spectrumIdPullDown.setIndex(currentItemIndex)
        else:
            self.spectrumIdPullDown.setIndex(0)

    def _get1DSpectra(self):
        return [spectrum for spectrum in self.project.spectra if spectrum.dimensionCount == 1]

    def _chooseSimulationType(self):
        """
        Callback for the simulation type radio buttons
        Sets the self.simulationType variable.
        """
        self.simulationType = self.simTypeRadioButtons.getSelectedText()

    def _createNewSimulation(self, fileData=None):
        """
        The callback for the createNewSimulation button.
        Creates the simulated spectrum objects, as well as spectrum, sample and substance objects.
        Calls the methods to build the appropriate GUI at the end of this method.
        """
        if self.referenceSpectrum is None:
            showInfo(title='No Reference Spectrum Selected',
                     message='Please select an experimental reference spectrum to base the simulated reference from.')
            return
        if type(fileData) == bool:
            fileData = None
        self.multipletSpinboxLabel = None
        self.multipletSpinbox = None
        frequency = self.referenceSpectrum.spectrometerFrequencies[0]
        points = len(self.referenceSpectrum.positions)
        limits = (max(self.referenceSpectrum.positions), min(self.referenceSpectrum.positions))
        temperature = self.referenceSpectrum.temperature
        if fileData is not None:
            substanceName = fileData[[key for key in fileData.keys() if key.startswith('ccpn_substance')][0]]['name']
            simulatedSpectrum = spectrumFromScratch(self.project,
                                                    substanceName,
                                                    frequency,
                                                    temperature,
                                                    points,
                                                    limits)
            # If loading from a nef file
            substance = self.nefReader.load_ccpn_substance(self.project, self.caller.getMetaboliteData(fileData))
            sample = self.nefReader.load_ccpn_sample(self.project, self.caller.getSamplesSaveFrames(fileData))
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
            simulatedSpectrum = spectrumFromScratch(self.project,
                                                    substanceName,
                                                    frequency,
                                                    temperature,
                                                    points,
                                                    limits)
            substance = self.project.newSubstance(name=substanceName,
                                                  labelling='metabolite',
                                                  substanceType='Molecule')
            sample = self.project.newSample(name=f'{substanceName}',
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
            sampleComponent = sample.newSampleComponent(name=substanceName,
                                                        labelling='metabolite',
                                                        role='Compound',
                                                        concentrationUnit='mol/mol',
                                                        concentration=100.0)
        simulatedSpectrum.scaleSpectrum(max(self.referenceSpectrum.intensities))
        frame = self.setupSimulationTab(substance, sample, simulatedSpectrum)
        frame.simType = self.simulationType
        frame.substance = substance
        frame.sample = sample
        frame.sampleComponent = sampleComponent
        frame.referenceSpectrum = self.referenceSpectrum
        if self.simulationType == 'Spin System':
            self.setupSsmWidgets(frame, fileData)
        elif self.simulationType == 'Peak List':
            self.setupPeakListWidgets(frame, fileData)

        # If there are no displays already chosen. Choose a suitable display or make one.
        if len(self.displaysWidget.getDisplays()) < 1:
            suitableSpecDisplays = [specDisplay for specDisplay in self.mainWindow.spectrumDisplays if any([self.referenceSpectrum in [specView.spectrum for specView in specDisplay.spectrumViews]])]
            if len(suitableSpecDisplays) < 1:
                display = self.mainWindow.newSpectrumDisplay(self.referenceSpectrum,
                                                             axisCodes=('H',),
                                                             stripDirection='Y',
                                                             position='top',
                                                             relativeTo=None)
                self.displaysWidget.listWidget.addItem(display.pid)
            else:
                self.displaysWidget.listWidget.addItem(suitableSpecDisplays[0].pid)

        # Add the new spectra to the active displays
        for display in self.displaysWidget.getDisplays():
            display.displaySpectrum(spectrum=frame.simulatedSpectrum.spectrum)

    def setupSimulationTab(self, substance, sample, simulatedSpectrum):
        """
        Creates a tab frame for the tab widget which will store all the simulation widgets.
        Contains nested functions for the callbacks of each widget that is built for this specific tab.
        """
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
            """Substance name line edit callback."""
            substanceName = name.replace(' ', '_')
            frame.substance.rename(name=f'{name}_substance', labelling='metabolite')
            frame.sample.name = f'pure_{name}'
            frame.simulatedSpectrum.spectrum.name = f'{name}_spectrum'

        def widthChange(width):
            """Global peak width scale spinbox callback."""
            simulatedSpectrum.setGlobalWidthScale(width)

        def scaleChange(scale):
            """Simulated spectrum scale spinbox callback."""
            scale = 10**scale
            simulatedSpectrum.spectrum.scale = scale

        def frequencyChange(frequency):
            """Frequency spinbox callback"""
            simulatedSpectrum.setFrequency(frequency)

        def exportToNef():
            """
            Export simulation button callback.
            Sets up the necessary requirements for the NEF exporter to create a NEF file that can be read by PBR.
            This requires the simulated spectrum to have peak and multiplet objects, so this method creates them (bit of a hack).
            """
            # Open a while loop for checking directory.
            # Needs to be done this way as the file name needs to match the substance name.
            # This can be replaced with just a NefFileDialog when the PBR reader can differentiate supports differences between file name and substance name.
            fileExists = True
            while fileExists:
                dialog = NefFileDialog(acceptMode='save',
                                       _useDirectoryOnly=True)
                dialog.exec_()
                directoryPath = dialog.selectedFile()
                if directoryPath is None:
                    return
                filePath = directoryPath + f'/{frame.substance.name}.nef'
                fileExists = os.path.isfile(filePath)
                if fileExists:
                    fileExists = not (showYesNo(title='',
                                                message=f'{frame.substance.name}.nef already exists. Do you want to replace it?'))

            names = []
            duplicates = []
            pids = []

            # Set up some dictionaries to store info for modifying the data block ###
            samplesMod = {}
            spectraMod = {}

            # Get the synonym data ###
            synonyms = pd.DataFrame(columns=[], data=None)
            frame.substance.hmdbAccession = None
            pids.append(frame.substance.pid)
            substanceMod = {'hmdb_accession': None,
                            'bmrb_accession': None,
                            'iupac_name'    : None
                            }

            # Get the samples data
            # Create the ccpn sample object
            pids.append(frame.sample.pid)
            samplesMod[frame.sample.id] = {'frameCode': f'ccpn_sample_{frame.sample.pid}'}

            # Get the spectra data
            spectrumObject = frame.simulatedSpectrum.spectrum
            multiplets = frame.simulatedSpectrum.multiplets
            signals = frame.simulatedSpectrum.signals
            pl = spectrumObject.peakLists[0]
            ml = spectrumObject.newMultipletList()
            for multipletNum in multiplets.sort_values('center').index.to_list():
                ml.newMultiplet([pl.newPeak([line['chemical_shift']], line['height']) for index, line in signals.loc[signals['multiplet_id'] == multipletNum].iterrows()])
            spectrumObject.sample = frame.sample
            # Get the peak data for this spectrum
            pids.append(pl.pid)
            pids.append(ml.pid)

            # Prepare special data for post modification of the NefIo data block
            spectrumType = frame.simType
            fileType = None
            ssMatrixdf = None
            if frame.simulatedSpectrum.ssm is not None:
                columns = [f'multiplet_{i}' for i in range(len(frame.simulatedSpectrum.ssm))]
                ssMatrixdf = pd.DataFrame(frame.simulatedSpectrum.ssm, columns=columns)
            spectraMod[f'{spectrumObject.pid}'] = {
                f'frameCode'           : f"nef_nmr_spectrum_{spectrumObject.name}`1`",
                'ccpn_spectrum_type'   : spectrumTypes[spectrumType],
                'ccpn_origin'          : 'user_defined',
                'multiplets'           : None,
                'couplings'            : None,
                'ssMatrix'             : ssMatrixdf,
                'ccpn_file_path'       : spectrumObject.path,
                'ccpn_file_type'       : fileType,
                'ccpn_similarity_score': None}
            # Assign all spectra to the current substance
            frame.substance.referenceSpectra = tuple([spectrumObject])
            # Create the data block for saving to Nef
            if not frame.sample.name.startswith('pure_'):
                frame.sample.name = f'pure_{frame.sample.name}'
            block = self.nefWriter.exportObjects(substances=[frame.substance],
                                                 samples=[frame.sample],
                                                 peakLists=[pl],
                                                 multipletLists=[ml],
                                                 dataTables=[])
            # Modify the data block
            saveFrame = block[f'ccpn_substance_{frame.substance.name}.metabolite']
            saveFrame.update(substanceMod)
            for key in [key for key in saveFrame.keys() if isinstance(saveFrame[key], NmrLoop)]:
                saveFrame.move_to_end(key)
            for spectrumMod in spectraMod.items():
                saveFrame = block[spectrumMod[1]['frameCode']]
                saveFrame.update(dict((k, spectrumMod[1][k]) for k in ('ccpn_spectrum_type', 'ccpn_origin', 'ccpn_file_path', 'ccpn_file_type', 'ccpn_similarity_score')))
                for key in [key for key in saveFrame.keys() if isinstance(saveFrame[key], NmrLoop)]:
                    saveFrame.move_to_end(key)
                if spectrumMod[1]['ccpn_spectrum_type'] == 'spin_system':
                    saveFrame.newLoop('ccpn_spin_system_matrix', tuple(spectrumMod[1]['ssMatrix'].columns))
                    for cIndex, row in spectrumMod[1]['ssMatrix'].iterrows():
                        saveFrame['ccpn_spin_system_matrix'].newRow(dict(row))
            # Convert data block to string and save to file
            with open(filePath, 'w') as f:
                f.write(block.toString())
            [peak.delete() for peak in frame.simulatedSpectrum.spectrum.peaks]
            ml.delete()
            showInfo('Simulation Saved', f'Filepath: {filePath}')

        # Add a widget for showing the reference spectrum PID
        widget = Label(frame,
                       text=f'Reference Spectrum:',
                       grid=(0, 0),
                       hAlign='right')
        widget = Label(frame,
                       text=self.referenceSpectrum.pid,
                       grid=(0, 1),
                       hAlign='left')

        # Add a widget for setting the metabolite name
        substanceName = substance.name
        widget = Label(frame,
                       text=f'Substance Name',
                       grid=(1, 0),
                       hAlign='right')
        nameLineEdit = LineEdit(frame,
                                text=substanceName,
                                grid=(1, 1),
                                hAlign='left')
        nameLineEdit.textChanged.connect(nameChange)

        # Add a widget for the simulated spectrum frequency
        widget = Label(frame,
                       text=f'Frequency (MHz)',
                       grid=(2, 0),
                       hAlign='right')
        frequency = round(self.referenceSpectrum.spectrometerFrequencies[0] / 10) * 10
        widget = Label(frame,
                       text=str(frequency),
                       grid=(2, 1),
                       hAlign='left')
        # frequencySpinbox = DoubleSpinbox(frame,
        #                                  value=frequency,
        #                                  step=10,
        #                                  grid=(3, 1),
        #                                  min=10,
        #                                  max=1200,
        #                                  callback=frequencyChange)

        # Add a widget for the simulated spectrum peak width
        widget = Label(frame,
                       text=f'Peak Width Scale (Hz)',
                       grid=(1, 2),
                       hAlign='right')
        frame.widthSpinbox = DoubleSpinbox(frame,
                                           value=1,
                                           decimals=1,
                                           step=0.1,
                                           grid=(1, 3),
                                           min=0.1,
                                           max=5,
                                           callback=widthChange)

        # Add a widget for the simulated spectrum scale
        widget = Label(frame,
                       text='Scale (10^n)',
                       grid=(2, 2),
                       hAlign='right')
        frame.scaleWidget = DoubleSpinbox(frame,
                                          value=log10(max(self.referenceSpectrum.intensities)),
                                          decimals=3,
                                          step=0.001,
                                          grid=(2, 3),
                                          min=-10,
                                          max=10,
                                          callback=scaleChange)
        scaleChange(log10(max(self.referenceSpectrum.intensities)))

        # Frames to store the widgets for manipulating the simulation
        frame.simTypeUniqueWidgets = Widget(frame,
                                            setLayout=True,
                                            grid=(3, 0),
                                            gridSpan=(1, 4))

        exportSimulationButton = Button(parent=frame,
                                        text='Export Simulation',
                                        grid=(4, 3),
                                        callback=exportToNef)
        Spacer(frame,
               width=1,
               height=1,
               grid=(5, 0),
               gridSpan=(1, 4))
        self._specParamTabsWidget.addTab(frame, substanceName)
        self._specParamTabsWidget.setCurrentIndex(self._specParamTabsWidget.count() - 1)
        return frame

    def _changeSimulationTab(self, index):
        """
        Placeholder callback function for when the user changes the focused tab.
        """
        pass

    def _closeTab(self, index):
        """
        Callback for the tab close button.
        """
        tabFrame = self._specParamTabsWidget.widget(index)
        # Clean up infinite line associated with the tab.
        for key in list(tabFrame.infiniteLines.keys()):
            line = tabFrame.infiniteLines.pop(key)
            line.parent()._CcpnGLWidget.removeInfiniteLine(line)
            line.deleteLater()
            self._specParamTabsWidget.removeTab(index)
        self._specParamTabsWidget.removeTab(index)

    def setupSsmWidgets(self, frame, fileData):
        """
        Called from the _createNewSimulation method.
        Creates the simulation widgets for a spin-system based simulation.
        """
        frame.ssmSize = 1
        frame.protonCounts = [1] * 12
        frame.ssmShifts = [0] * 12
        frame.ssmValues = np.zeros((12, 12))

        def changeSsmGuiStyle():
            """Callback for the select ssm style radio buttons."""
            if self._getValue(frame.ssmStyleButtons) == 'Grid':
                frame.ssmListStyleFrame.hide()
                frame.ssmGridStyleFrame.show()
            elif self._getValue(frame.ssmStyleButtons) == 'List':
                frame.ssmGridStyleFrame.hide()
                frame.ssmListStyleFrame.show()

        def multipletChange(multiplets):
            """
            Callback for the multiplet count spinbox.
            This callback controls which spinboxes and frames are shown or hidden.
            """
            frame.ssmSize = multiplets
            for key in frame.spinBoxes.keys():
                keyNum = int(key.split('_')[-1])
                if keyNum <= multiplets:
                    frame.spinBoxes[key].show()
                    if key.startswith('ssmList_coupling'):
                        frame.labels[key].show()
                else:
                    frame.spinBoxes[key].hide()
                    if key.startswith('ssmList_coupling'):
                        frame.labels[key].hide()
            for key in frame.multipletWidgetsFrames.keys():
                keyNum = int(key.split('_')[-1])
                if keyNum <= multiplets:
                    frame.multipletWidgetsFrames[key].show()
                else:
                    frame.multipletWidgetsFrames[key].hide()
            for key in frame.infiniteLines.keys():
                keyNum = int(key.split('-')[-1])
                if keyNum <= multiplets:
                    frame.infiniteLines[key].visible = True
                else:
                    frame.infiniteLines[key].visible = False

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
                                            grid=(0, 2),
                                            hAlign='right')
        frame.multipletSpinbox = Spinbox(frame.simTypeUniqueWidgets,
                                         value=frame.ssmSize,
                                         grid=(0, 3),
                                         min=1,
                                         max=10,
                                         callback=multipletChange)

        # Create the frames to store the simulation spinboxes
        frame.ssmListStyleFrame = Widget(frame.simTypeUniqueWidgets,
                                         setLayout=True,
                                         grid=(1, 0),
                                         gridSpan=(1, 4))
        frame.ssmGridStyleFrame = Widget(frame.simTypeUniqueWidgets,
                                         setLayout=True,
                                         grid=(2, 0),
                                         gridSpan=(1, 4),
                                         hidden=True)

        # Labels and spinboxes for the list style frame.
        for rowNum in range(1, 13):
            mlf = MoreLessFrame(frame.ssmListStyleFrame,
                                name=f'Multiplet_{rowNum}',
                                grid=(rowNum, 0),
                                showMore=False)
            multipletFrame = mlf.contentsFrame
            frame.multipletWidgetsFrames[f'Multiplet_{rowNum}'] = mlf
            Label(multipletFrame,
                  text=f'Protons',
                  grid=(0, 0),
                  hAlign='right')
            widget = self.createProtonCountSpinbox(frame, multipletFrame, rowNum, (0, 1))
            frame.spinBoxes[f'ssmList_protonCount_{rowNum}'] = widget
            Label(multipletFrame,
                  text=f'Chemical Shift (ppm)',
                  grid=(0, 2),
                  hAlign='right')
            widget = self._createSsmGridSpinbox(frame, multipletFrame, rowNum, rowNum, (0, 3))
            frame.spinBoxes[f'ssmList_chemicalShift_{rowNum}'] = widget
            couplingsFrame = Widget(multipletFrame,
                                    setLayout=True,
                                    grid=(1, 2),
                                    gridSpan=(1, 2),
                                    showMore=False)
            for index in range(1, 13):
                if index == rowNum:
                    continue
                label = Label(couplingsFrame,
                              text=f'Coupling to: multiplet {index}',
                              grid=(index, 0),
                              hAlign='right')
                frame.labels[f'ssmList_coupling_{rowNum}_{index}'] = label
                widget = self._createSsmGridSpinbox(frame, couplingsFrame, rowNum, index, (index, 1))
                frame.spinBoxes[f'ssmList_coupling_{rowNum}_{index}'] = widget

        # Labels and spinboxes for the ssmGridStyleFrame.
        Label(frame.ssmGridStyleFrame,
              text=f'Proton Counts',
              grid=(0, 0),
              hAlign='right')
        HLine(frame.ssmGridStyleFrame,
              style='DashLine',
              colour=getColours()[DIVIDER],
              grid=(1, 0),
              gridSpan=(1, 13))
        Label(frame.ssmGridStyleFrame,
              text=f'Chemical Shifts / Couplings',
              grid=(2, 0),
              hAlign='right')
        for rowNum in range(1, 13):
            widget = self.createProtonCountSpinbox(frame, frame.ssmGridStyleFrame, rowNum, (0, rowNum + 2))
            frame.spinBoxes[f'ssmGrid_protonCount_{rowNum}'] = widget
            frame.simulatedSpectrum.multiplets.loc[str(rowNum)] = {'center': float(0), 'ssm_indices': [rowNum]}
            for colNum in range(1, 13):
                if rowNum <= colNum:
                    widget = self._createSsmGridSpinbox(frame, frame.ssmGridStyleFrame, rowNum, colNum, (rowNum + 1, colNum + 2))
                    if rowNum == colNum:
                        frame.spinBoxes[f'ssmGrid_chemicalShift_{rowNum}'] = widget
                    else:
                        frame.spinBoxes[f'ssmGrid_coupling_{rowNum}_{colNum}'] = widget
        # If there is loaded data, set the values of the created spinboxes (to be implemented). Or default to one spin at 0ppm.
        if fileData is not None:
            ssmTable = self.nefReader.load_ccpn_datatable(self.project, fileData['ccpn_datatable_ssmTable'])
            self.simplifySsmDataFromNef(ssmTable)
            frame.ssmTable = ssmTable
        else:
            frame.ssmSize = 1
            frame.ssmValues = np.zeros((12, 12))
            columns = [f'multiplet_{i + 1}' for i in range(12)]
            frame.ssmTable = pd.DataFrame(frame.ssmValues, columns=columns)
        # Call the multipletChange function to hide any spinboxes that are not needed.
        multipletChange(frame.ssmSize)

    def setupPeakListWidgets(self, frame, fileData):
        """
        Called from the _createNewSimulation method.
        Creates the simulation widgets for a peak list based simulation.
        Contains many nested functions for the multiple levels of nested frames and their spinboxes.
        As the number of peaks is unlimited, we have to allow creation of widgets as needed.
        """
        # If peaks and multiplets are detected in the reference spectrum. Offer to automatically create a simulation.
        frame.autoGenerated = False
        if len(self.referenceSpectrum.multiplets) > 0 and len(self.referenceSpectrum.peaks) > 0:
            frame.autoGenerated = showYesNo(title='Build simulation from peaks?',
                                            message='Reference spectrum contains peak and multiplets. Would you like to automatically generate the simulation from these?')

        frame.multipletCount = 0
        frame.peakCount = 0
        frame.unassignedPeakCount = 0

        def addMultiplet(includePeak=True):
            """Callback for the add multiplet button."""

            def addPeak():
                """Callback for the add peak buttons in the multiplet frames."""

                def changePeakCenter():
                    """Callback for the peak chemical shift spinboxes."""
                    peakCenter = peakCenterSpinbox.value()
                    frame.simulatedSpectrum.movePeak(peakId, peakCenter)

                def changePeakHeight():
                    """Callback for the peak height spinboxes."""
                    peakHieght = peakHeightSpinbox.value()
                    frame.simulatedSpectrum.setPeakHeight(peakId, peakHieght)

                def deletePeak():
                    """Callback for the delete peak buttons."""
                    frame.simulatedSpectrum.signals = frame.simulatedSpectrum.signals.drop(peakId)
                    frame.simulatedSpectrum.setSpectrumLineshape()
                    peakLabel.deleteLater()
                    multipletFrame.peakSpinBoxes.pop(f'Peak_{peakId}')
                    frame.spinBoxes.pop(f'peakList_peak_chemicalShift_{peakId}')
                    frame.spinBoxes.pop(f'peakList_peak_height_{peakId}')
                    peakCenterSpinbox.deleteLater()
                    peakHeightSpinbox.deleteLater()
                    deletePeakButton.deleteLater()

                frame.peakCount += 1
                peakId = frame.peakCount
                frame.simulatedSpectrum.signals.loc[frame.peakCount] = {'chemical_shift': multipletCenterSpinbox.value(),
                                                                        'height'        : 1.0,
                                                                        'width'         : frame.widthSpinbox.value(),
                                                                        'multiplet_id'  : multipletId}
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
                frame.spinBoxes[f'peakList_peak_chemicalShift_{peakId}'] = peakCenterSpinbox
                peakHeightSpinbox = DoubleSpinbox(peaksFrame,
                                                  value=1.0,
                                                  step=0.01,
                                                  grid=(peakId + 1, 2),
                                                  min=0,
                                                  max=10,
                                                  callback=changePeakHeight)
                frame.spinBoxes[f'peakList_peak_height_{peakId}'] = peakHeightSpinbox
                deletePeakButton = Button(parent=peaksFrame,
                                          icon=Icon('icons/window-close'),
                                          grid=(peakId + 1, 3),
                                          callback=deletePeak,
                                          hAlign='right')
                frame.simulatedSpectrum.setSpectrumLineshape()
                # Returns the peakId to allow the automated creation of simulation from an annotated spectrum.
                return peakId

            def changeMultipletCenter():
                """
                Callback for the multiplet chemical shift spinboxes.
                Also changes the appropriate peak widgets and infinite lines by the same amount.
                """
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
                """Callbck for the delete multiplet button."""
                frame.simulatedSpectrum.multiplets = frame.simulatedSpectrum.multiplets.drop(multipletId)
                frame.simulatedSpectrum.signals = frame.simulatedSpectrum.signals.drop(frame.simulatedSpectrum.signals.loc[frame.simulatedSpectrum.signals['multiplet_id'] == multipletId].index)
                frame.simulatedSpectrum.setSpectrumLineshape()
                multipletFrame.deleteLater()
                mlf.deleteLater()
                frame.spinBoxes.pop(f'peakList_chemicalShift_{multipletId}')
                for key in frame.infiniteLines:
                    if key.split('-')[-1] == str(multipletId):
                        self._deleteInfiniteLine(frame, key)

            # Create the widgets for the multiplet frame.
            frame.multipletCount += 1
            multipletId = frame.multipletCount
            mlf = MoreLessFrame(frame.multipletsFrame,
                                name=f'Multiplet {multipletId}',
                                grid=(frame.multipletCount, 0),
                                showMore=True)

            multipletFrame = mlf.contentsFrame
            multipletFrame.peakSpinBoxes = OD()
            frame.simulatedSpectrum.multiplets.loc[multipletId] = {'center': 0.0, 'scale': 1.0}
            frame.multipletWidgetsFrames[f'Multiplet_{multipletId}'] = multipletFrame
            Label(multipletFrame,
                  text=f'Chemical shift (ppm)',
                  grid=(0, 0),
                  hAlign='right')
            multipletCenterSpinbox = DoubleSpinbox(multipletFrame,
                                                   value=0,
                                                   step=0.0001,
                                                   grid=(0, 1),
                                                   min=-2,
                                                   max=12,
                                                   callback=changeMultipletCenter)
            frame.spinBoxes[f'peakList_chemicalShift_{multipletId}'] = multipletCenterSpinbox
            Button(parent=multipletFrame,
                   icon=Icon('icons/window-close'),
                   text='Remove Multiplet',
                   grid=(0, 3),
                   callback=removeMultiplet,
                   hAlign='right')
            peaksFrame = Widget(multipletFrame,
                                setLayout=True,
                                grid=(1, 0),
                                gridSpan=(1, 4))
            Label(peaksFrame,
                  text='Chemical shift (ppm)',
                  grid=(0, 1))
            Label(peaksFrame,
                  text='Height',
                  grid=(0, 2))
            Button(parent=multipletFrame,
                   text='Add peak',
                   icon=Icon('icons/plus-large'),
                   grid=(2, 0),
                   callback=addPeak,
                   hAlign='right')
            # Add infinite lines to any open displays that are in the displays widget.
            for display in self.displaysWidget.getDisplays():
                if frame.simulatedSpectrum.spectrum in display.strips[0].spectra:
                    for strip in display.strips:
                        self._addNewInfiniteLine(strip, multipletId, multipletCenterSpinbox, frame)
            # Call add peak once so that new multiplets start with one peak by default.
            if includePeak:
                addPeak()
            # Returns the multipletId and the addPeak function to
            # This allows the automated creation of simulation from an annotated spectrum.
            return multipletId, addPeak

        def addUnassignedPeak():
            """Placeholder callback for adding peaks that are not assigned to multiplets."""
            pass

        # Create the core widgets for this frame.
        frame.multipletsFrame = Widget(frame.simTypeUniqueWidgets,
                                       setLayout=True,
                                       grid=(0, 0),
                                       gridSpan=(1, 4))
        frame.unassignedPeakFrame = Widget(frame.simTypeUniqueWidgets,
                                           setLayout=True,
                                           grid=(1, 0),
                                           gridSpan=(1, 4))
        frame.addMultipletButton = Button(parent=frame.simTypeUniqueWidgets,
                                          text='Add multiplet',
                                          icon=Icon('icons/plus-large'),
                                          grid=(2, 3),
                                          callback=addMultiplet)
        # frame.addUnassignedPeakButton = Button(parent=frame.simTypeUniqueWidgets,
        #                                        text='Add unassigned peak',
        #                                        grid=(2, 3),
        #                                        callback=addUnassignedPeak,
        #                                        enabled=False)

        # Use the above widgets and methods to automatically build a simulation if requested.
        if frame.autoGenerated:
            for multiplet in self.referenceSpectrum.multiplets:
                multipletId, addPeak = addMultiplet(includePeak=False)
                frame.spinBoxes[f'peakList_chemicalShift_{multipletId}'].setValue(multiplet.position[0])
                for peak in multiplet.peaks:
                    peakId = addPeak()
                    frame.spinBoxes[f'peakList_peak_chemicalShift_{peakId}'].setValue(peak.position[0])
                    frame.spinBoxes[f'peakList_peak_height_{peakId}'].setValue(peak.height / 10**frame.scaleWidget.value())
        else:
            addMultiplet()

    def _clearAllInfiniteLines(self):
        """Properly deletes all infinite line widgets from all frames and removes them from the ODs."""
        for frame in [self._specParamTabsWidget.widget(i) for i in range(self._specParamTabsWidget.count())]:
            self._deleteFrameInfiniteLines(frame)

    def _deleteFrameInfiniteLines(self, frame):
        """Properly deletes all infinite line widgets from a frame and removes them from the OD"""
        for key in list(frame.infiniteLines.keys()):
            self._deleteInfiniteLine(frame, key)

    def _deleteInfiniteLine(self, frame, key):
        """Properly deletes a single infinite line and removes it from the OD"""
        line = frame.infiniteLines.pop(key)
        line.parent()._CcpnGLWidget.removeInfiniteLine(line)
        line.deleteLater()

    def simplifySsmDataFromNef(self, ssmTable):
        """
        Converts the ssm data that is stored in a NEF file to a useable state. Aka a dense numpy array.
        Only used when reading from a database entry. Not currently in use.
        """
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

    def createProtonCountSpinbox(self, frame, multipletFrame, index, grid):
        """
        Method for creating a single spinbox that controls proton counts in the ssm layout.
        This allows for simplification of the ssm gui.
        Prevents the need for adding the same chemical shift and couplings for multiple spins, such as with methyl groups.
        """

        # Creates a spinbox to change the proton count for a given multiplet.
        def changeProtonCount():
            """Callback for the proton count spinbox."""
            count = widget.value()
            protonCounts = frame.protonCounts
            protonCounts[index - 1] = count
            frame.protonCounts = protonCounts
            self._guiGridToRealSsm(frame)
            frame.simulatedSpectrum.updateLineshapeFromSpinSystem()

        widget = Spinbox(multipletFrame,
                         value=frame.protonCounts[index - 1],
                         step=1,
                         grid=grid)
        widget.setRange(1, 6)
        widget.valueChanged.connect(changeProtonCount)
        return widget
        frame.spinBoxes[f'ProtonSpinbox-{index}'] = widget

    def _createSsmGridSpinbox(self, frame, widgetFrame, row, column, grid):
        """
        Creates a single spinbox that represents a location in the functional ssm grid.
        Controls chemical shift of a multiplet if row == column.
        Otherwise it controls a coupling constant between spins [row] and [column].
        """
        ssmRow = row - 1
        ssmColumn = column - 1

        def changeMultipletCenter():
            """
            Callback for the spinbox if row == column.
            Also calls the production of the appropriate infinite lines.
            """
            shift = widget.value()
            shifts = frame.ssmShifts
            shifts[ssmRow] = shift
            frame.ssmShifts = shifts
            frame.ssmValues[ssmRow][ssmRow] = shift
            self._guiGridToRealSsm(frame)
            frame.simulatedSpectrum.updateLineshapeFromSpinSystem()
            frame.simulatedSpectrum.multiplets.loc[multipletId, 'center'] = shift
            for lineWidget in [frame.infiniteLines[key] for key in frame.infiniteLines if key.split('-')[-1] == (str(column))]:
                lineWidget.setValue(shift)
            if widgetFrame == frame.ssmGridStyleFrame:
                frame.spinBoxes[f'ssmList_chemicalShift_{row}'].setValue(shift)

        def changeCouplingConstant():
            """Callback for the spinbox if row != column."""
            coupling = widget.value()
            frame.ssmValues[ssmColumn][ssmRow] = coupling
            frame.ssmValues[ssmRow][ssmColumn] = coupling
            self._guiGridToRealSsm(frame)
            frame.simulatedSpectrum.updateLineshapeFromSpinSystem()
            if widgetFrame == frame.ssmGridStyleFrame:
                frame.spinBoxes[f'ssmList_coupling_{row}_{column}'].setValue(coupling)
                frame.spinBoxes[f'ssmList_coupling_{column}_{row}'].setValue(coupling)
            elif row < column:
                frame.spinBoxes[f'ssmGrid_coupling_{row}_{column}'].setValue(coupling)
            elif column < row:
                frame.spinBoxes[f'ssmGrid_coupling_{column}_{row}'].setValue(coupling)

        # Create the spinbox widget.
        widget = DoubleSpinbox(widgetFrame,
                               value=frame.ssmValues[ssmRow][ssmColumn],
                               decimals=4,
                               step=0.0001,
                               grid=grid,
                               gridSpan=(1, 1))
        # Choose the appropriate callback.
        if row == column:
            multipletId = str(column)
            widget.valueChanged.connect(changeMultipletCenter)
            widget.setRange(-2, 12)
        else:
            widget.valueChanged.connect(changeCouplingConstant)
            widget.setRange(-20, 20)
            widget.setSingleStep(0.1)
        widget.coordinates = (ssmRow, ssmColumn)
        return widget

    def _guiGridToRealSsm(self, frame):
        """Converts the values in the spinbox widgets from a simplified view into the true ssm for signal calculation."""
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
        frame.ssmTable = pd.DataFrame(ss_matrix, columns=[f'multiplet_{i + 1}' for i in range(len(ss_matrix))])

    def _loadDatabaseEntry(self):
        """Method for loading a simulation from a database entry. Currently not in use."""
        self.dialog = NefFileDialog(directory=self._getValue(self.databaseLocationLineEdit))
        self.dialog.exec_()
        fileData = self.nefReader.getNefData(path=self.dialog.selectedFile())
        self._createNewSimulation(fileData=fileData)

    def _getValue(self, widget):
        """Get the current value of the widget:"""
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
        """Empty callback method reserved for an instance where creating a display needs to notify."""
        pass

    def _stripCreated(self, data):
        """Empty callback method reserved for an instance where creating a strip needs to notify."""
        pass

    def _spectrumViewCreated(self, data):
        """
        Callback for the spectrum view creation notifier.
        Sets up a QTimer before calling _defferedSpectrumViewCreate.
        This allows the GUI to finish setting up before trying to create any infinite lines.
        """
        QtCore.QTimer.singleShot(0, partial(self._defferedSpectrumViewCreate, data))

    def _defferedSpectrumViewCreate(self, data):
        """
        Deffered callback for the spectrum view creation notifier.
        Checks if the spectrum view is in the spectrum displays widget and if it contains a simulated spectrum.
        If so, the infinite line method is called.
        """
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
        """Empty callback method reserved for an instance where creating a peak needs to notify."""
        # print('peak created')
        pass

    def _displayDeleted(self, data):
        """Empty callback method reserved for an instance where deleting a display needs to notify."""
        pass

    def _stripDeleted(self, data):
        """Empty callback method reserved for an instance where deleting a strip a display needs to notify"""
        pass

    def _spectrumViewDeleted(self, data):
        """
        Callback for the spectrum view deletion notifier.
        Handles the proper deletion of the appropriate infinite lines when a spectrum view is deleted.
        """
        spectrumView = data[Notifier.OBJECT]
        tabFrames = [self._specParamTabsWidget.widget(i) for i in range(self._specParamTabsWidget.count()) if self._specParamTabsWidget.widget(i).simulatedSpectrum.spectrum == spectrumView.spectrum]
        if len(tabFrames) < 1:
            return
        else:
            tabFrame = tabFrames[0]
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

    def _peakDeleted(self, data):
        """Empty callback method reserved for an instance where deleting a peak needs to notify."""
        # print('peak deleted')
        pass

    def _peakChanged(self, data):
        """Empty callback method reserved for an instance where changing a peak needs to notify."""
        # Callback method for if a peak is moved. Idea was to be able to edit the simulations using peak objects but
        # this added a lot of complications.
        # print('peak changed')
        pass
        # peak = data[Notifier.OBJECT]
        # for index, spinbox in enumerate([self.temporarySpinboxes[key] for key in self.temporarySpinboxes if key.endswith('ChemicalShift') and key.split('_')[1] == peak.id.split('.')[-1]]):
        #     if spinbox.value != peak.position[-1]:
        #         spinbox.setValue(peak.position[-1])
        # for index, spinbox in enumerate([self.temporarySpinboxes[key] for key in self.temporarySpinboxes if key.endswith('Height') and key.split('_')[1] == peak.id.split('.')[-1]]):
        #     if spinbox.value != peak.height:
        #         spinbox.setValue(peak.height)

    def _getTabFrames(self):
        """Convenience method for returning a list of all the currently open tab frames in the module."""
        return [self._specParamTabsWidget.widget(i) for i in range(self._specParamTabsWidget.count())]

    def _addInfiniteLinesToDisplay(self, display):
        """Adds all the infinite lines to all strips in a display."""
        tabFrames = self._getTabFrames()
        simulatedSpectra = [tabFrame.simulatedSpectrum for tabFrame in tabFrames]
        for spectrumView in [spectrumView for spectrumView in display.spectrumViews if spectrumView.spectrum in [simspec.spectrum for simspec in simulatedSpectra]]:
            tabFrame = [self._specParamTabsWidget.widget(i) for i in range(self._specParamTabsWidget.count()) if self._specParamTabsWidget.widget(i).simulatedSpectrum.spectrum == spectrumView.spectrum][0]
            self._addInfiniteLinesToStrip(spectrumView.strip, tabFrame)

    def _addInfiniteLinesToStrip(self, strip, tabFrame):
        """Adds all the infinite lines to a strip."""
        for key in [key for key in tabFrame.spinBoxes if key.split('_')[1] == 'chemicalShift' and not key.startswith('ssmList')]:
            multipletNum = key.split('_')[-1]
            spinbox = tabFrame.spinBoxes[key]
            self._addNewInfiniteLine(strip, multipletNum, spinbox, tabFrame)

    def _addNewInfiniteLine(self, strip, multipletNum, spinbox, tabFrame):
        """
        Creates a single infinite line in a given strip.
        Must also be given a spinbox to manipulate.
        Index refers to which multiplet it manipulates and allows the spinbox to find it.
        """

        def lineValueChange():
            """Callback for moving the infinite line widget."""
            shift = newLineWidget.values
            if spinbox.value() != shift:
                spinbox.setValue(shift)

        # Create the infinite line widget and set its colour to match the spectrum.
        brush = hexToRgbRatio(tabFrame.simulatedSpectrum.spectrum.sliceColour) + (0.3,)
        newLineWidget = strip._CcpnGLWidget.addInfiniteLine(values=spinbox.value(),
                                                            colour=brush,
                                                            movable=True,
                                                            lineStyle='dashed',
                                                            lineWidth=2.0,
                                                            obj=tabFrame.simulatedSpectrum.spectrum,
                                                            orientation='v')
        newLineWidget.valuesChanged.connect(lineValueChange)
        tabFrame.infiniteLines[f'Line-{strip.id}-{multipletNum}'] = newLineWidget
        if tabFrame.simType == 'Spin System':
            if int(multipletNum) > tabFrame.multipletSpinbox.value():
                newLineWidget.visible = False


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
