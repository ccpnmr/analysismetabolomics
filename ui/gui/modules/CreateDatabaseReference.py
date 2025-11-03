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
__dateModified__ = "$dateModified: 2025-10-29 13:46:17 +0000 (Wed, October 29, 2025) $"
__version__ = "$Revision: 3.3.3 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: Morgan Hayward $"
__date__ = "$Date: 2023-05-26 16:22:00 +0000 (Fri, May 26, 2023) $"
#=========================================================================================
# Start of code
#=========================================================================================


import os
import numpy as np
import pandas as pd

from collections import OrderedDict as OD
from math import log10
from functools import partial
from PyQt5 import QtCore, QtWidgets, QtGui

from ccpn.AnalysisMetabolomics.lib.simulationTools import createSimulatedSpectrum, spectrumFromScratch
from ccpn.core.lib.Notifiers import Notifier
from ccpn.framework.lib.ccpnNef.CcpnNefIo import CcpnNefReader, CcpnNefWriter
from ccpn._old_plugins.development.pluginAddons import _addRow, _addColumn, _addVerticalSpacer, _setWidth, _setWidgetProperties
from ccpn.ui.gui.modules.CcpnModule import CcpnModule
from ccpn.ui.gui.guiSettings import getColours, DIVIDER
from ccpn.ui.gui.popups.SampleComponentPropertiesPopup import SampleComponentPopup
from ccpn.ui.gui.popups.SamplePropertiesPopup import SamplePropertiesPopup
from ccpn.ui.gui.popups.NefDataBaseSearchPopup import NefDatabaseSearchPopup
from ccpn.ui.gui.popups.SubstancePropertiesPopup import SubstancePropertiesPopup
from ccpn.ui.gui.widgets.Icon import Icon
from ccpn.ui.gui.widgets.Widget import Widget
from ccpn.ui.gui.widgets.Tabs import Tabs
from ccpn.ui.gui.widgets.Label import Label
from ccpn.ui.gui.widgets.LineEdit import LineEdit
from ccpn.ui.gui.widgets.DoubleSpinbox import DoubleSpinbox
from ccpn.ui.gui.widgets.Spinbox import Spinbox
from ccpn.ui.gui.widgets.RadioButtons import RadioButtons
from ccpn.ui.gui.widgets.Button import Button
from ccpn.ui.gui.widgets.ButtonList import ButtonList
from ccpn.ui.gui.widgets.HLine import HLine
from ccpn.ui.gui.widgets.SettingsWidgets import SpectrumDisplaySelectionWidget
from ccpn.ui.gui.widgets.MessageDialog import showWarning, showYesNo
from ccpn.ui.gui.widgets.PulldownList import PulldownList
from ccpn.ui.gui.widgets.Spacer import Spacer
from ccpn.ui.gui.widgets.ScrollArea import ScrollArea
from ccpn.ui.gui.widgets.Frame import Frame
from ccpn.ui.gui.widgets.MoreLessFrame import MoreLessFrame
from ccpn.ui.gui.widgets.MessageDialog import showInfo
from ccpn.ui.gui.widgets.FileDialog import NefFileDialog
from ccpn.ui.gui.widgets.InputDialog import askString
from ccpn.util.Colour import hexToRgbRatio
from ccpn.util.Logging import getLogger
from ccpn.util.Path import aPath
from ccpn.util.nef.StarIo import NmrLoop
from ccpn.AnalysisMetabolomics.lib.NefDatabaseCaller import NefDatabaseCaller
from ccpn.AnalysisMetabolomics.ui.gui.modules.ProfileByReference import getNefDatabase
from ccpn.AnalysisMetabolomics.ui.gui.widgets.CompoundWidgets import MultiPathCompoundWidget


ALL = '<Use all>'
Select = '> select <'
NewSample = '> new sample <'
NewSubstance = '> new substance <'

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

        self.databaseDirectoryPaths = mainWindow.application.preferences.modules.createDatabaseReference.databasePaths

        self.project = mainWindow.project
        self.current = mainWindow.current
        # setup database caller
        self.caller = NefDatabaseCaller(self.project, self.databaseDirectoryPaths)

        # Set up notifiers for key changes that the module needs to follow.
        self.setNotifier(self.project, [Notifier.CREATE], targetName='SpectrumDisplay', onceOnly=True, callback=self._displayCreated)
        self.setNotifier(self.project, [Notifier.CREATE], targetName='Strip', onceOnly=True, callback=self._stripCreated)
        self.setNotifier(self.project, [Notifier.CREATE], targetName='SpectrumView', onceOnly=False, callback=self._spectrumViewCreated)
        self.setNotifier(self.project, [Notifier.CREATE], targetName='Peak', onceOnly=False, callback=self._peakCreated)
        self.setNotifier(self.project, [Notifier.CREATE], targetName='Sample', onceOnly=True, callback=self._sampleCreated)
        self.setNotifier(self.project, [Notifier.CREATE], targetName='Substance', onceOnly=True, callback=self._substanceCreated)
        self.setNotifier(self.project, [Notifier.DELETE], targetName='SpectrumDisplay', onceOnly=True, callback=self._displayDeleted)
        self.setNotifier(self.project, [Notifier.DELETE], targetName='Strip', onceOnly=True, callback=self._stripDeleted)
        self.setNotifier(self.project, [Notifier.DELETE], targetName='SpectrumView', onceOnly=True, callback=self._spectrumViewDeleted)
        self.setNotifier(self.project, [Notifier.DELETE], targetName='Peak', onceOnly=True, callback=self._peakDeleted)
        self.setNotifier(self.project, [Notifier.DELETE], targetName='Sample', onceOnly=True, callback=self._sampleDeleted)
        self.setNotifier(self.project, [Notifier.DELETE], targetName='Substance', onceOnly=True, callback=self._substanceDeleted)
        self.setNotifier(self.project, [Notifier.CHANGE], targetName='Peak', onceOnly=True, callback=self._peakChanged)
        self.setNotifier(self.project, [Notifier.RENAME], targetName='Sample', onceOnly=True, callback=self._sampleRenamed)
        self.setNotifier(self.project, [Notifier.RENAME], targetName='Substance', onceOnly=True, callback=self._substanceRenamed)

        #### Settings widgets
        self._setSettingsWidgets(self.databaseDirectoryPaths)

        # setup database reader/writer
        self.nefReader = CcpnNefReader(self.project.application)
        self.nefReader.project = self.project
        self.nefWriter = CcpnNefWriter(self.project)

        # Create the GUI
        self.scrollArea = ScrollArea(self.mainWidget, grid=(0, 0))
        self.scrollArea.setWidgetResizable(True)
        self.scrollAreaLayout = Frame(None, setLayout=True)
        self.scrollArea.setWidget(self.scrollAreaLayout)
        self.scrollAreaLayout.setContentsMargins(20, 20, 20, 20)
        grid = (0, 0)
        self.setupWidgets = Widget(self.scrollAreaLayout,
                                   setLayout=True,
                                   grid=grid)
        # Set up the GUI.
        sGrid = (0, 0)
        # Pull down for choosing the reference spectrum
        leftColumnFrame = Widget(self.setupWidgets, setLayout=True, grid=sGrid)
        Label(leftColumnFrame,
              text='Reference Spectrum',
              grid=(0, 0),
              hAlign='right')
        self.spectrumIdPullDown = PulldownList(leftColumnFrame,
                                               grid=(0, 1),
                                               callback=self._selectSpectrum,
                                               clickToShowCallback=self._fillSpectrumIdPullDownListWidget)
        self._fillSpectrumIdPullDownListWidget()
        self.referenceSpectrum = None

        # Radio buttons to select simulation type
        Label(leftColumnFrame,
              text='Simulation Type',
              grid=(1, 0),
              hAlign='right')
        self.simTypeRadioButtons = RadioButtons(leftColumnFrame,
                                                grid=(1, 1),
                                                texts=['Peak List', 'Spin System'],
                                                selectedInd=0,
                                                callback=self._chooseSimulationType)

        sGrid = _addColumn(sGrid)
        rightColumnFrame = Widget(self.setupWidgets, setLayout=True, grid=sGrid)

        # Pulldown widgets for selecting samples. Defaulted as new.
        Label(rightColumnFrame,
              text='Sample',
              grid=(0, 0),
              hAlign='right')
        self.sampleWidget = PulldownList(rightColumnFrame,
                                         grid=(0, 1),
                                         texts=[NewSample] + [sample.pid for sample in self.project.samples])

        # Pulldown widgets for selecting substances. Defaulted as new.
        Label(rightColumnFrame,
              text='Substance',
              grid=(1, 0),
              hAlign='right')
        self.substanceWidget = PulldownList(rightColumnFrame,
                                            grid=(1, 1),
                                            texts=[NewSubstance] + [substance.pid for substance in self.project.substances])
        self._chooseSimulationType()

        # Button to create a new simulation.
        sGrid = _addRow(sGrid)
        self.createSimulationButton = Button(parent=self.setupWidgets,
                                             text='Create New Simulation',
                                             grid=sGrid,
                                             callback=self._createNewSimulation)

        # Button to load a simulation from the database
        sGrid = _addColumn(sGrid)
        self.loadDatabaseEntryButton = Button(parent=self.setupWidgets,
                                              text='Import Sim From NEF File',
                                              grid=sGrid,
                                              callback=self._loadDatabaseEntry)

        # Simulation parameter tabs.
        grid = _addRow(grid)
        self._specParamTabsWidget = Tabs(self.scrollAreaLayout,
                                         grid=grid,
                                         # gridSpan=(1, 2)
                                         )
        self._specParamTabsWidget.setTabsClosable(True)
        self._specParamTabsWidget.setTabClickCallback(self._changeSimulationTab)
        self._specParamTabsWidget.tabCloseRequested.connect(self._closeTab)

        # Export substance file button - currently not in use.
        grid = _addRow(grid)
        self.exportSubstanceFileButton = Button(parent=self.scrollAreaLayout,
                                                text='Export Substance Sims',
                                                grid=grid,
                                                hAlign='right',
                                                callback=self._exportSubstanceFile)
        self.exportSubstanceFileButton.hide()

        # Need to add ALL here so that _specParamTabsWidget can be set up first.
        self.displaysWidget.listWidget.addItem(ALL)

    def _setSettingsWidgets(self, databaseDirectoryPaths):
        """
        Creates all the settings widgets
        """
        sGrid = (0, 0)
        self.databaseDirectoryWidget = MultiPathCompoundWidget(self.settingsWidget,
                                                               self.mainWindow,
                                                               labelText='Import Directory',
                                                               grid=sGrid,
                                                               compoundKwds={'fileMode': 'directoryOnly'},
                                                               itemsChangedCallback=self._databaseDirectoryWidgetChanged,
                                                               buttonCallback=self._databaseDirectoryWidgetChanged)
        for item in databaseDirectoryPaths:
            self.databaseDirectoryWidget.listWidget.addItem(item)
        self.databaseDirectoryWidget.listWidget.cleared.connect(self._databaseDirectoryWidgetChanged)

        sGrid = _addRow(sGrid)
        displayText = [display.pid for display in self.mainWindow.spectrumDisplays]
        self.displaysWidget = SpectrumDisplaySelectionWidget(parent=self.settingsWidget,
                                                             mainWindow=self.mainWindow,
                                                             grid=sGrid,
                                                             texts=([ALL] + displayText),
                                                             displayText=[],
                                                             labelText='Display(s)',
                                                             hAlign=None,
                                                             vPolicy=None)
        self.displaysWidget._objectWidgetChangedCallback = self._displayWidgetChanged

    #=========================================================================================
    # Widget Callback Methods
    #=========================================================================================

    def _displayWidgetChanged(self, data=None):
        """Handle adding/removing items from display selection
        """
        self._clearAllInfiniteLines()
        tabFrames = [self._specParamTabsWidget.widget(i) for i in range(self._specParamTabsWidget.count())]
        simulatedSpectra = [tabFrame.simulatedSpectrum for tabFrame in tabFrames]
        for display in self.displaysWidget.getDisplays():
            if any([simulatedSpectrum.spectrum in display.strips[0].spectra for simulatedSpectrum in simulatedSpectra]):
                self._addInfiniteLinesToDisplay(display)

    def _databaseDirectoryWidgetChanged(self):
        self.databaseDirectoryPaths = self.databaseDirectoryWidget.listWidget.getTexts()
        self.caller._setUpData(self.databaseDirectoryPaths)
        self.mainWindow.application.preferences.modules.createDatabaseReference.databasePaths = self.databaseDirectoryPaths

    def _selectSpectrum(self, spectrumPid):
        """
        Callback for the referenceSpectrum selection pull down widget.
        Selects which experimental spectrum is the reference to make simulations from.
        """
        if spectrumPid == Select:
            self.referenceSpectrum = None
        else:
            self.referenceSpectrum = self.project.getByPid(spectrumPid)

    def _fillSpectrumIdPullDownListWidget(self):
        """Fill the pulldownList with the currently available objects
              """
        currentSelectionPid = self.spectrumIdPullDown.getText()
        ll = [Select]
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

    def _createNewSimulation(self, ):
        """
        The callback for the createNewSimulation button.
        Creates the simulated spectrum objects, as well as spectrum, sample and substance objects.
        Calls the methods to build the appropriate GUI at the end of this method.
        """
        if self.referenceSpectrum is None:
            showInfo(title='No Reference Spectrum Selected',
                     message='Please select an experimental reference spectrum to base the simulated reference from.')
            return
        sample = self._setUpSample()
        if not sample:
            return
        substance = self._setUpSubstance()
        if not substance:
            # self.project.deleteObjects(sample)
            return
        sampleComponent = self._setUpSampleComponent(sample, substance)
        if not sampleComponent:
            # self.project.deleteObjects(sample, substance)
            return
        simulatedSpectrum = self._setUpSimulatedSpectrum(name=f'{substance.name}_standard_sim')
        tabFrame = self._setupSimulationTab(self.simulationType, substance, sample, sampleComponent, simulatedSpectrum)
        self._setupTabWidgets(tabFrame, simulatedSpectrum, self.simulationType)
        self._addSpectrumToDisplays(simulatedSpectrum.spectrum)

    def _loadDatabaseEntry(self):
        if self.referenceSpectrum is None:
            showInfo(title='No Reference Spectrum Selected',
                     message='Please select an experimental reference spectrum to base the simulated reference from.')
            return
        self._setUpImportDirectories()
        dialog = NefDatabaseSearchPopup(self.project, self.caller, self.referenceSpectrum, title='Import Simulation From NEF File')
        if dialog.exec_() == 0:
            return
        fileData = dialog.fileData
        sampleName = dialog.sampleName
        simulatedSpectrumId = dialog.simulatedSpectrumId
        if fileData is None:
            return
        substance = self._loadSubstance(fileData)
        if substance is None:
            return
        sample = self._loadSample(fileData, sampleName, simulatedSpectrumId)
        if sample is None:
            return
        sampleComponent = sample.newSampleComponent(name=substance.name)
        simulationData = self._loadSimulationData(fileData, simulatedSpectrumId)
        if simulationData is None:
            return
        simulationType = fileData[simulatedSpectrumId]['ccpn_spectrum_type']
        frequency = self.referenceSpectrum.spectrometerFrequencies[0]
        if simulationType != 'spin_system':
            frequency = round(float(fileData[simulatedSpectrumId]['nef_spectrum_dimension'].data[0]['spectrometer_frequency']) / 10) * 10
        points = self.referenceSpectrum.pointCounts[0]
        referenceValue = self.referenceSpectrum.referenceValues[0]
        spectralWidth = self.referenceSpectrum.spectralWidths[0]
        limits = (referenceValue, referenceValue - spectralWidth)
        simulatedSpectrum = createSimulatedSpectrum(self.project,
                                                    name=substance.name,
                                                    multiplets=simulationData[0],
                                                    signals=simulationData[1],
                                                    ssm=simulationData[2],
                                                    widthScale=1.0,
                                                    referenceOffset=0.0,
                                                    frequency=frequency,
                                                    temperature=None,
                                                    points=points,
                                                    limits=limits,
                                                    noiseLevel=self.referenceSpectrum.noiseLevel,
                                                    spectrum=None)
        tabFrame = self._setupSimulationTab(simulationType, substance, sample, sampleComponent, simulatedSpectrum)
        self._setupTabWidgets(tabFrame, simulatedSpectrum, simulationType, loaded=True)
        self._addSpectrumToDisplays(simulatedSpectrum.spectrum)

    def _setUpImportDirectories(self):
        if self.databaseDirectoryPaths == [] or not all([aPath(databaseDirectoryPath).exists() for databaseDirectoryPath in self.databaseDirectoryPaths]):
            showInfo('Info', 'Select import directory location')
            self.databaseDirectoryPaths = [getNefDatabase()]
            if self.databaseDirectoryPaths[0] is None:
                self.databaseDirectoryPaths = []
            self.mainWindow.application.preferences.modules.createDatabaseReference.databasePaths = self.databaseDirectoryPaths
        self.databaseDirectoryPaths = [databaseDirectoryPath for databaseDirectoryPath in self.databaseDirectoryPaths if aPath(databaseDirectoryPath).exists()]
        for item in self.databaseDirectoryPaths:
            self.databaseDirectoryWidget.listWidget.addItem(item)

    def _exportSubstanceFile(self):
        """Export widget method in place for when multiple spectra exporting is supported."""
        pass

    #=========================================================================================
    # Internal Methods
    #=========================================================================================

    def _setUpSample(self):
        sample = None
        if self.sampleWidget.getText() == NewSample:
            if popup := SamplePropertiesPopup(parent=self, mainWindow=self.mainWindow, editMode=False, useNone=True):
                if popup.exec_() == 1:
                    sample = popup.obj
                self.samplePopupObject = popup.obj
        else:
            sample = self.project.getByPid(self.sampleWidget.getText())
        if sample is None:
            showInfo(title='No Sample',
                     message='Creating a simulated spectrum requires a Sample')
        return sample

    def _setUpSubstance(self):
        substance = None
        if self.substanceWidget.getText() == NewSubstance:
            if popup := SubstancePropertiesPopup(parent=self, mainWindow=self.mainWindow, newSubstance=True, substance=None):
                popup.selectSource.radioButtons.setIndex(0)
                popup.currentSubstances.setEnabled(False)
                if popup.exec_() == 1:
                    substance = popup.obj
        else:
            substance = self.project.getByPid(self.substanceWidget.getText())
        if substance is None:
            showInfo(title='No Substance',
                     message='Creating a simulated spectrum requires a Substance')
        return substance

    def _setUpSampleComponent(self, sample, substance):
        sampleComponent = None
        if substance in sample.getSubstances():
            sampleComponent = [sampleComponent for sampleComponent in sample.sampleComponents if sampleComponent.substance == substance][0]
        elif popup := SampleComponentPopup(parent=self, mainWindow=self.mainWindow, sample=sample, newSampleComponent=True, substance=None):
            index = popup.currentSubstances.pulldownList.texts.index(substance.id)
            popup.currentSubstances.pulldownList.setCurrentIndex(index)
            popup._fillInfoFromSubstance(0)
            index = popup.role.pulldownList.texts.index('Metabolite')
            popup.role.pulldownList.setCurrentIndex(index)
            if popup.exec_() == 1:
                sampleComponent = popup.obj
        if sampleComponent is None:
            showInfo(title='No Sample Component',
                     message='Creating a simulated spectrum requires a Sample Component')
        return sampleComponent

    def _loadSample(self, fileData, sampleName, simulatedSpectrumId):
        # Make the sample object.
        try:
            if sampleName is None:
                sampleName = fileData[simulatedSpectrumId].get('ccpn_sample').removeprefix('ccpn_sample_')
            sample = self.caller.nefReader.load_ccpn_sample(self.project, fileData[f'ccpn_sample_{sampleName}'])
        except Exception as es:
            getLogger().warning(f'Could not load sample data for simulation: {es}')
            return None
        return sample

    def _loadSubstance(self, fileData):
        # Make the substance object.
        try:
            substance = self.caller.nefReader.load_ccpn_substance(self.project, self.caller.getMetaboliteData(fileData))
        except Exception as es:
            getLogger().warning(f'Could not load substance data for simulation: {es}')
            return None
        return substance

    def _loadSimulationData(self, fileData, simulatedSpectrumId):
        # Check for the target simulation.
        try:
            multiplets, signals, ssm = self.caller.getSimulationData(fileData, simulatedSpectrumId)
        except Exception as es:
            getLogger().warning(f'Could not load spectrum parameter data for simulation: {es}')
            return None
        return (multiplets, signals, ssm)

    def _setUpSimulatedSpectrum(self, name):
        frequency = self.referenceSpectrum.spectrometerFrequencies[0]
        points = len(self.referenceSpectrum.positions)
        limits = (max(self.referenceSpectrum.positions), min(self.referenceSpectrum.positions))
        temperature = self.referenceSpectrum.temperature
        simulatedSpectrum = spectrumFromScratch(self.project,
                                                name,
                                                frequency,
                                                temperature,
                                                points,
                                                limits)
        simulatedSpectrum.spectrum.scale = float(max(self.referenceSpectrum.intensities))
        return simulatedSpectrum

    def _setupSimulationTab(self, simulationType, substance, sample, sampleComponent, simulatedSpectrum):
        """
        Creates a tab frame for the tab widget which will store all the simulation widgets.
        Contains nested functions for the callbacks of each widget that is built for this specific tab.
        """
        frame = Frame(self.scrollAreaLayout,
                      setLayout=True)
        frame.substance = substance
        frame.sample = sample
        frame.sampleComponent = sampleComponent
        frame.simulatedSpectrum = simulatedSpectrum
        if simulationType == 'spin_system':
            simulationType = 'Spin System'
        if simulationType == 'peak_list':
            simulationType = 'Peak List'
        frame.simType = simulationType
        frame.referenceSpectrum = self.referenceSpectrum
        frame.multipletWidgetsFrames = OD()
        frame.labels = OD()
        frame.spinBoxes = OD()
        frame.buttons = OD()
        frame.infiniteLines = OD()
        frame.multipletSpinboxLabel = None
        frame.multipletSpinbox = None

        self._specParamTabsWidget.addTab(frame, simulatedSpectrum.spectrum.name)
        self._specParamTabsWidget.setCurrentIndex(self._specParamTabsWidget.count() - 1)

        # Callbacks for tab-based widgets
        def widthChange(width):
            """Global peak width scale spinbox callback."""
            # simulatedSpectrum.setGlobalWidthScale(width)
            simulatedSpectrum.setGlobalWidth(width / simulatedSpectrum.frequency)

        def scaleChange(scale):
            """Simulated spectrum scale spinbox callback."""
            scale = 10**scale
            simulatedSpectrum.spectrum.scale = scale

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
            block = self.nefWriter.exportObjects(substances=[frame.substance],
                                                 samples=[frame.sample],
                                                 peakLists=[pl],
                                                 multipletLists=[ml],
                                                 dataTables=[])
            # Modify the data block
            saveFrame = block[f'ccpn_substance_{frame.substance.name}.{frame.substance.labelling}']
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

        frameGrid = (0, 0)

        # Add column titles
        widget = Label(frame, text='Object Assignments', grid=frameGrid, gridSpan=(1, 2), hAlign='center', bold=True)
        frameGrid = _addColumn(_addColumn(frameGrid))
        widget = Label(frame, text='Global Simulation Parameters', grid=frameGrid, gridSpan=(1, 2), hAlign='center', bold=True)

        # Add a widget for showing the reference spectrum PID
        frameGrid = _addRow(frameGrid)
        widget = Label(frame, text=f'Reference Spectrum PID', grid=frameGrid, hAlign='right')
        frameGrid = _addColumn(frameGrid)
        frame.referenceSpectrumWidget = Label(frame, text=self.referenceSpectrum.pid, grid=frameGrid, hAlign='left')

        # Add a widget for the simulated spectrum frequency
        frameGrid = _addColumn(frameGrid)
        widget = Label(frame, text=f'Frequency (MHz)', grid=frameGrid, hAlign='right')
        frameGrid = _addColumn(frameGrid)
        frequency = round(self.referenceSpectrum.spectrometerFrequencies[0] / 10) * 10
        frame.frequencyWidget = Label(frame, text=str(frequency), grid=frameGrid, hAlign='left')

        # Add a widget for displaying the sample PID
        frameGrid = _addRow(frameGrid)
        sampleName = sample.pid
        widget = Label(frame, text=f'Sample PID', grid=frameGrid, hAlign='right')
        frameGrid = _addColumn(frameGrid)
        frame.samplePidWidget = Label(frame, text=sampleName, grid=frameGrid, hAlign='left')

        # Add a widget for the simulated spectrum peak width
        frameGrid = _addColumn(frameGrid)
        widget = Label(frame, text=f'Peak Width (Hz)', grid=frameGrid, hAlign='right')
        frameGrid = _addColumn(frameGrid)
        frame.widthSpinbox = DoubleSpinbox(frame, value=1, decimals=1, step=0.1, grid=frameGrid, min=0.1, max=5, callback=widthChange)

        # Add a widget for displaying the metabolite name
        frameGrid = _addRow(frameGrid)
        substanceName = substance.pid
        widget = Label(frame, text=f'Metabolite Substance PID', grid=frameGrid, hAlign='right')
        frameGrid = _addColumn(frameGrid)
        frame.metabolitePidWidget = Label(frame, text=substanceName, grid=frameGrid, hAlign='left')

        # Add a widget for the simulated spectrum scale
        frameGrid = _addColumn(frameGrid)
        widget = Label(frame, text='Scale (10^n)', grid=frameGrid, hAlign='right')
        frameGrid = _addColumn(frameGrid)
        frame.scaleWidget = DoubleSpinbox(frame, value=log10(max(self.referenceSpectrum.intensities)), decimals=3, step=0.001, grid=frameGrid, min=-10, max=10, callback=scaleChange)
        scaleChange(log10(max(self.referenceSpectrum.intensities)))

        # Frames to store the widgets for manipulating the simulation
        frameGrid = _addRow(frameGrid)
        frame.simTypeUniqueWidgets = Widget(frame, setLayout=True, grid=frameGrid, gridSpan=(1, 4))

        # Export button at the bottom of the tab frame.
        frameGrid = _addRow(frameGrid)
        exportSimulationButton = Button(parent=frame, text='Export Simulation', grid=frameGrid, callback=exportToNef)

        # Spacer widget to keep all the widgets together.
        frameGrid = _addRow(frameGrid)
        Spacer(frame, width=1, height=1, grid=frameGrid, gridSpan=(1, 4))

        frame.setContentsMargins(10, 10, 10, 10)
        return frame

    def _setupTabWidgets(self, tabFrame, simulatedSpectrum, simulationType, loaded=False):
        if simulationType == 'Spin System' or simulationType == 'spin_system':
            if simulatedSpectrum.ssm is None:
                simulatedSpectrum.ssm = np.zeros((1, 1))
            self._setupSsmWidgets(tabFrame, simulatedSpectrum, loaded)
        elif simulationType == 'Peak List' or simulationType == 'peak_list':
            self._setupPeakListWidgets(tabFrame, simulatedSpectrum, loaded)

    def _addSpectrumToDisplays(self, spectrum):
        # Add the new spectra to the active displays
        for display in self.displaysWidget.getDisplays():
            display.displaySpectrum(spectrum=spectrum)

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

    def _setupSsmWidgets(self, frame, simulatedSpectrum, loaded=False):
        """
        Called from the _createNewSimulation method.
        Creates the simulation widgets for a spin-system based simulation.
        """
        frame.ssmSize = len(simulatedSpectrum.ssm)
        frame.protonCounts = [1] * 12
        frame.ssmShifts = [0] * 12
        frame.ssmShifts[0:len(simulatedSpectrum.ssm)] = list(simulatedSpectrum.ssm.diagonal())
        frame.ssmValues = np.zeros((12, 12))
        frame.ssmValues[:simulatedSpectrum.ssm.shape[0], :simulatedSpectrum.ssm.shape[1]] = simulatedSpectrum.ssm
        valuesCopy = np.copy(frame.ssmValues)
        for i, shift in enumerate(frame.ssmShifts):
            valuesCopy[i][i] = shift
        protonCounts, ssmShifts, ssmValues, ssmSize = self.simplifySsm(valuesCopy[0:frame.ssmSize, 0:frame.ssmSize])
        frame.protonCounts = protonCounts
        frame.ssmShifts = ssmShifts
        frame.ssmValues = ssmValues
        frame.ssmSize = ssmSize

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
            self._showHideSsmWidgets(frame, multiplets)

        # Build the tab-unique widgets.
        # Radio buttons for choosing what view the user wants to see the ssm grid in.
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
        # Call the multipletChange function to hide any spinboxes that are not needed.
        multipletChange(frame.ssmSize)

    def _showHideSsmWidgets(self, tabFrame, multipletCount):
        self._showHideSsmSpinboxes(tabFrame, multipletCount)
        self._showHideSsmFrames(tabFrame, multipletCount)
        self._showHideSsmInfiniteLines(tabFrame, multipletCount)

    def _showHideSsmSpinboxes(self, tabFrame, multipletCount):
        for key in tabFrame.spinBoxes.keys():
            keyNum = int(key.split('_')[-1])
            if keyNum <= multipletCount:
                tabFrame.spinBoxes[key].show()
                if key.startswith('ssmList_coupling'):
                    tabFrame.labels[key].show()
            else:
                tabFrame.spinBoxes[key].hide()
                if key.startswith('ssmList_coupling'):
                    tabFrame.labels[key].hide()

    def _showHideSsmFrames(self, tabFrame, multipletCount):
        for key in tabFrame.multipletWidgetsFrames.keys():
            keyNum = int(key.split('_')[-1])
            if keyNum <= multipletCount:
                tabFrame.multipletWidgetsFrames[key].show()
            else:
                tabFrame.multipletWidgetsFrames[key].hide()

    def _showHideSsmInfiniteLines(self, tabFrame, multipletCount):
        for key in tabFrame.infiniteLines.keys():
            keyNum = int(key.split('-')[-1])
            tabFrame.infiniteLines[key].visible = keyNum <= multipletCount

    def _setupPeakListWidgets(self, frame, simulatedSpectrum, loaded=False):
        """
        Called from the _createNewSimulation method.
        Creates the simulation widgets for a peak list based simulation.
        Contains many nested functions for the multiple levels of nested frames and their spinboxes.
        As the number of peaks is unlimited, we have to allow creation of widgets as needed.
        """
        # If peaks and multiplets are detected in the reference spectrum. Offer to automatically create a simulation.
        frame.autoGenerated = False
        if len(self.referenceSpectrum.multiplets) > 0 and len(self.referenceSpectrum.peaks) > 0 and not loaded:
            frame.autoGenerated = showYesNo(title='Build simulation from peaks?',
                                            message='Reference spectrum contains peak and multiplets. Would you like to automatically generate the simulation from these?')

        frame.multipletCount = 0
        frame.peakCount = 0
        frame.unassignedPeakCount = 0
        frequency = frame.simulatedSpectrum.spectrum.spectrometerFrequencies[0]

        def addMultipletWidgets(multipletId, multipletPosition=0.0, includePeak=True):
            """Callback for the add multiplet button."""

            def addPeakWidgets(peakId, peakPosition=multipletPosition, peakHeight=1.0):
                """Callback for the add peak buttons in the multiplet frames."""

                def changePeakCenter():
                    """Callback for the peak chemical shift spinboxes."""
                    peakCenter = peakCenterSpinbox.value()
                    frame.simulatedSpectrum.movePeak(peakId, peakCenter)

                def changePeakHeight():
                    """Callback for the peak height spinboxes."""
                    peakHeight = peakHeightSpinbox.value()
                    frame.simulatedSpectrum.setPeakHeight(peakId, peakHeight)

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

                peakLabel = Label(peaksFrame,
                                  text=f'Peak {peakId}',
                                  grid=(peakId + 1, 0),
                                  hAlign='right')
                peakCenterSpinbox = DoubleSpinbox(peaksFrame,
                                                  value=peakPosition,
                                                  step=0.0001,
                                                  grid=(peakId + 1, 1),
                                                  min=-2,
                                                  max=12,
                                                  callback=changePeakCenter)
                multipletFrame.peakSpinBoxes[f'Peak_{peakId}'] = peakCenterSpinbox
                frame.spinBoxes[f'peakList_peak_chemicalShift_{peakId}'] = peakCenterSpinbox
                peakHeightSpinbox = DoubleSpinbox(peaksFrame,
                                                  value=peakHeight,
                                                  step=0.001,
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

            def addPeak(peakPosition=None, peakHeight=None):
                if not peakPosition:
                    peakPosition = multipletCenterSpinbox.value()
                if not peakHeight:
                    peakHeight = 1.0
                frame.peakCount += 1
                peakId = frame.peakCount
                frame.simulatedSpectrum.signals.loc[frame.peakCount] = {'chemical_shift': peakPosition,
                                                                        'height'        : peakHeight,
                                                                        'width'         : frame.widthSpinbox.value() / frequency,
                                                                        'multiplet_id'  : multipletId}
                addPeakWidgets(peakId, peakPosition=peakPosition, peakHeight=peakHeight)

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
                for key in list(frame.infiniteLines.keys()):
                    if key.split('-')[-1] == str(multipletId):
                        self._deleteInfiniteLine(frame, key)

            # Create the widgets for the multiplet frame.
            mlf = MoreLessFrame(frame.multipletsFrame,
                                name=f'Multiplet {multipletId}',
                                grid=(frame.multipletCount, 0),
                                showMore=True)

            multipletFrame = mlf.contentsFrame
            multipletFrame.peakSpinBoxes = OD()
            frame.multipletWidgetsFrames[f'Multiplet_{multipletId}'] = multipletFrame
            Label(multipletFrame,
                  text=f'Chemical shift (ppm)',
                  grid=(0, 0),
                  hAlign='right')
            multipletCenterSpinbox = DoubleSpinbox(multipletFrame,
                                                   value=multipletPosition,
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
            return addPeak, addPeakWidgets

        def addMultiplet(multipletPosition=0.0, includePeak=True):
            frame.multipletCount += 1
            multipletId = frame.multipletCount
            frame.simulatedSpectrum.multiplets.loc[multipletId] = {'center': multipletPosition, 'scale': 1.0}
            addPeak, addPeakWidgets = addMultipletWidgets(multipletId, multipletPosition, includePeak=includePeak)
            return addPeak, addPeakWidgets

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
                addPeak, addPeakWidgets = addMultiplet(multipletPosition=multiplet.position[0], includePeak=False)
                # frame.spinBoxes[f'peakList_chemicalShift_{multipletId}'].setValue(multiplet.position[0])
                for peak in multiplet.peaks:
                    height = peak.height / 10**frame.scaleWidget.value()
                    addPeak(peakPosition=peak.position[0], peakHeight=height)
        else:
            for multipletIndex, row in simulatedSpectrum.multiplets.iterrows():
                frame.multipletCount += 1
                addPeak, addPeakWidgets = addMultipletWidgets(multipletIndex, row['center'])
                for signalIndex, row in simulatedSpectrum.signals.iterrows():
                    if str(row['multiplet_id']) == str(multipletIndex):
                        frame.peakCount += 1
                        addPeakWidgets(frame.peakCount, row['chemical_shift'], row['height'])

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

    def simplifySsm(self, ssm):
        """
        Converts the ssm data that is stored in a NEF file to a useable state. Aka a dense numpy array.
        Only used when reading from a database entry. Not currently in use.
        """
        ssmSize = len(ssm)
        protonCounts = [1] * 12
        ssmShifts = [0] * 12
        ssmValues = np.zeros((12, 12))
        groups = {}
        shiftsCollected = []
        count = 1
        # relevantArray = ssmTable.data.to_numpy()
        for i, shift in enumerate(np.diagonal(ssm)):
            if shift not in shiftsCollected:
                groups[f'multiplet{count}'] = [i]
                shiftsCollected.append(shift)
                count += 1
            else:
                for mIndex in [j for j in range(len(shiftsCollected)) if shiftsCollected[j] == shift]:
                    otherCouplings = [
                        np.delete(ssm[index], groups[f'multiplet{shiftsCollected.index(shift) + 1}'] + [i]) for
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
            protonCounts[index] = len(groups[group])
            ssmShifts[index] = shiftsCollected[index]
            if len(groups[group]) > 1:
                indexTargets = list(np.array(groups[group][1:]) - penalty)
                ssm = np.delete(np.delete(ssm, indexTargets, 0), indexTargets, 1)
                penalty += len(groups[group][1:])
        ssmValues = np.pad(ssm, [(0, 12 - ssmSize), (0, 12 - ssmSize)], mode='constant')
        ssmSize = len(groups)
        return protonCounts, ssmShifts, ssmValues, ssmSize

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
            if multipletFrame == frame.ssmGridStyleFrame:
                frame.spinBoxes[f'ssmList_protonCount_{index}'].setValue(count)
            else:
                frame.spinBoxes[f'ssmGrid_protonCount_{index}'].setValue(count)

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
            else:
                frame.spinBoxes[f'ssmGrid_chemicalShift_{row}'].setValue(shift)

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

    def _sampleCreated(self, data):
        """Callback for the sample created notifier"""
        self._refreshSampleWidget()

    def _substanceCreated(self, data):
        """Callback for the substance created notifier"""
        self._refreshSubstanceWidget()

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

    def _sampleDeleted(self, data):
        """Callback for the sample deleted notifier."""
        samplePid = data[Notifier.OBJECT].pid
        self._refreshSampleWidget(exception=samplePid)

    def _substanceDeleted(self, data):
        """Callback for the substance deleted notifier."""
        substancePid = data[Notifier.OBJECT].pid
        self._refreshSubstanceWidget(exception=substancePid)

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

    def _sampleRenamed(self, data):
        """Callback for the sample changed notifier."""
        self._refreshSampleWidget()
        for tabFrame in self._specParamTabsWidget.tabs:
            samplePid = tabFrame.sample.pid
            tabFrame.samplePidWidget.setText(samplePid)

    def _substanceRenamed(self, data):
        """Callback for the substance changed notifier."""
        self._refreshSubstanceWidget()
        for tabFrame in self._specParamTabsWidget.tabs:
            substancePid = tabFrame.substance.pid
            tabFrame.metabolitePidWidget.setText(substancePid)

    def _refreshSampleWidget(self, exception=None):
        """Method for setting the sample widget pulldown texts. Exception allows for the delete and rename notifier."""
        self.sampleWidget.setData(texts=[NewSample] + [sample.pid for sample in self.project.samples if sample.pid != exception])

    def _refreshSubstanceWidget(self, exception=None):
        """Method for setting the substance widget pulldown texts. Exception allows for the delete and rename notifier."""
        self.substanceWidget.setData(texts=[NewSubstance] + [substance.pid for substance in self.project.substances if substance.pid != exception])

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
        if tabFrame.simType == 'Spin System':
            self._showHideSsmWidgets(tabFrame, tabFrame.ssmSize)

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

    def _closeModule(self):
        for tabFrame in self._specParamTabsWidget.tabs:
            # Clean up infinite line associated with the tab.
            for key in list(tabFrame.infiniteLines.keys()):
                line = tabFrame.infiniteLines.pop(key)
                line.parent()._CcpnGLWidget.removeInfiniteLine(line)
                line.deleteLater()
        # self._specParamTabsWidget.removeTab(index)
        super(CreateDatabaseReferenceModule, self)._closeModule()



if __name__ == '__main__':
    from PyQt5 import QtWidgets
    from ccpn.ui.gui.widgets.Application import TestApplication
    from ccpn.ui.gui.widgets.CcpnModuleArea import CcpnModuleArea


    n = 300
    pos = np.random.normal(size=(2, n), scale=1e-5)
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
