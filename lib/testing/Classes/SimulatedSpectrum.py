"""
Module Documentation here

A wrapper-esque class for manipulating the intensity array of a spectrum object based on simulation data.
    Parameters
    ----------
    spectrum : spectrum.
        A 1D 1H ccpn spectrum object. Typically an empty spectrum or a new HDF5 spectrum.
    signals : pandas array or None.
        The data for generating the line shape. Must follow the signalColumns guides.
    multiplets : pandas array or None.
        The multiplet assignment data for the peak data in signals. Must follow the multipletColumns guides.
    ssm : numpy array or None.
        The spin system matrix of the simulation. A 2D array of floats. Diagonal elements refer to chemical shift. Other elements refer to J coupling constants.
    function: string
        Plotting function for the peak shape, either lorentzian or gaussian.
"""
#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
_copyright_ = ""
_credits_ = ""
_licence_ = ("")
_reference_ = ("")
#=========================================================================================
# Last code modification:
#=========================================================================================
_modifiedBy_ = "$modifiedBy: Morgan Hayward $"
_dateModified_ = "$dateModified: 2023-11-24 11:31:38 +0000 (Fri, November, 24, 2023) $"
_version_ = "$Revision: 3.2.0 $"
#=========================================================================================
# Created:
#=========================================================================================
_author_ = "$Author: Morgan Hayward $"
_date_ = "$Date: 2023-11-08 11:59:00 +0000 (Wed, November, 08, 2023) $"
#=========================================================================================
# Start of code
#=========================================================================================


from ccpn.AnalysisMetabolomics.lib.testing.Functions.LineshapeCreator import createLineshape
from ccpn.AnalysisMetabolomics.lib.testing.Functions.SpinSystemMatrixCreator import peakListFromSpinSystemMatrix
import numpy as np
import pandas as pd
from ccpn.core.Spectrum import Spectrum


signalColumns = ['chemical_shift', 'height', 'width', 'multiplet_id']
multipletColumns = ['center', 'scale', 'ssm_indices']


class SimulatedSpectrum:
    def __init__(self, spectrum, signals=None, multiplets=None, ssm=None, function='lorentzian', storedLineshape=None):
        if not isinstance(spectrum, Spectrum):
            raise ValueError(f'SimulatedSpectrum requires a spectrum for spectrum. Got {type(spectrum)}')
        if signals is not None:
            if not isinstance(signals, pd.DataFrame):
                raise ValueError(f'SimulatedSpectrum requires a pandas dataframe for signals. Got {type(signals)}')
            if list(signals.columns) != signalColumns:
                raise ValueError(f'Signals dataframe columns are incompatible. Need {signalColumns} Got {list(signals.columns)}')
            self.signals = signals
        else:
            self.signals = pd.DataFrame(data=None, columns=signalColumns)
        self.originalSignals = self.signals.copy()

        if multiplets is not None:
            if not isinstance(multiplets, pd.DataFrame):
                raise ValueError(f'SimulatedSpectrum requires a pandas dataframe for multiplets. Got {type(multiplets)}')
            if list(multiplets.columns) != multipletColumns:
                raise ValueError(f'Multiplets dataframe columns are incompatible. Need {multipletColumns} Got {list(multiplets.columns)}')
            self.multiplets = multiplets
        else:
            self.multiplets = pd.DataFrame(data=None, columns=multipletColumns)
        self.originalMultiplets = self.multiplets.copy()

        self.ssm = None
        self.originalSsm = None
        if ssm is not None:
            if not isinstance(ssm, np.ndarray):
                raise ValueError(f'SimulatedSpectrum requires a numpy ndarray for ssm. Got {type(ssm)}')
            self.ssm = ssm
            self.originalSsm = np.copy(ssm)

        self.spectrum = spectrum
        self.points = len(spectrum.positions)
        self.limits = (max(spectrum.positions), min(spectrum.positions))
        self.frequency = spectrum.spectrometerFrequencies[0]
        self.function = function
        self.heightScale = 1
        self.widthScale = 1
        self.globalShift = 0
        self.storedLineshape = storedLineshape
        self.setSpectrumLineshape()

    # def __init__(self, peakList=[], multiplets={}, spinSystemMatrix=None, frequency=None, points=65536, limits=(12, -2), function='lorentzian'):
    #     from copy import deepcopy
    #     self.signals = peakList
    #     self.originalMultiplets = multiplets
    #     self.multiplets = deepcopy(multiplets)
    #     self.ssm = spinSystemMatrix
    #     if spinSystemMatrix is not None:
    #         self.originalSpinSystemMatrix = spinSystemMatrix.copy()
    #     self.heightScale = 1
    #     self.frequency = frequency
    #     self.width = 1
    #     self.globalShift = 0
    #     self.points = points
    #     self.limits = limits
    #     self.function = function

    #####################################
    # Global simulated spectrum methods #
    #####################################

    def scaleSpectrum(self, scale):
        self.heightScale = scale
        self.setSpectrumLineshape()

    def setFrequency(self, frequency):
        self.signals = peakListFromSpinSystemMatrix(self.ssm, frequency, 1)
        self.frequency = frequency
        self.setSpectrumLineshape()

    def setGlobalWidth(self, width):
        self.signals = self.signals.assign(width=float(width))
        self.setSpectrumLineshape()

    def setGlobalWidthScale(self, width):
        self.widthScale = width
        self.setSpectrumLineshape()

    def resetSpectrum(self):
        self.multiplets = self.originalMultiplets
        self.signals = self.originalSignals
        self.ssm = self.originalSsm
        self.setSpectrumLineshape()

    def setGlobalShift(self, shift):
        totalShift = self.globalShift + shift
        self.globalShift = shift
        for multipletId in self.multiplets.index:
            newShift = self.originalMultiplets.loc[multipletId, 'center'] + totalShift
            self.moveMultiplet(multipletId, newShift, update=False)
        self.setSpectrumLineshape()

    ##################################
    # Multiplet manipulation methods #
    ##################################

    def moveMultiplet(self, multipletId, newShift, update=True):
        if self.ssm is not None:
            for index in self.multiplets.loc[multipletId]['ssm_indices']:
                self.ssm[index][index] = newShift
            if update:
                self.signals = peakListFromSpinSystemMatrix(self.ssm, self.frequency, 1)
        else:
            oldShift = self.multiplets.loc[multipletId]['center']
            diff = newShift - oldShift
            self.signals.loc[self.signals['multiplet_id'] == multipletId, 'chemical_shift'] += diff
        self.multiplets.loc[multipletId, 'center'] = newShift
        if update:
            self.setSpectrumLineshape()

    def resetMultipletPosition(self, multipletId):
        self.moveMultiplet(multipletId, self.originalMultiplets.loc[multipletId]['center'])

    def scaleMultiplet(self, multipletId, newScale):
        oldScale = self.multiplets.loc[multipletId]['scale']
        scaleDiff = newScale / oldScale
        self.multiplets.loc[multipletId, 'scale'] = newScale
        self.signals.loc[self.signals['multiplet_id'] == multipletId, 'height'] *= scaleDiff
        self.setSpectrumLineshape()

    def resetMultipletScale(self, multipletId):
        self.scaleMultiplet(multipletId, newScale=1)

    def setMultipletWidth(self, multipletId, newWidth):
        self.signals.loc[self.signals['multiplet_id'] == multipletId, 'width'] = newWidth
        self.setSpectrumLineshape()

    def resetMultipletWidth(self, multipletId):
        self.signals.loc[self.signals['multiplet_id'] == multipletId, 'width'] = self.originalSignals.loc[self.originalSignals['multiplet_id'] == multipletId, 'width']
        self.setSpectrumLineshape()

    def setCouplingConstant(self, column, row, coupling):
        self.ssm[column][row] = coupling
        self.ssm[row][column] = coupling
        self.signals = peakListFromSpinSystemMatrix(self.ssm, self.frequency, self.width / self.frequency)
        self.setSpectrumLineshape()

    #############################
    # Peak manipulation methods #
    ##############################

    def movePeak(self, peakIndex, newShift):
        if self.ssm is not None:
            return
        else:
            self.signals.loc[peakIndex]['chemical_shift'] = newShift
            self.setSpectrumLineshape()

    def resetPeakPosition(self, peakIndex):
        origShift = self.originalSignals.loc[peakIndex]['chemical_shift']
        self.movePeak(origShift)

    def setPeakHeight(self, peakIndex, newHeight):
        if self.ssm is not None:
            return
        else:
            self.signals.loc[peakIndex]['height'] = newHeight
            self.setSpectrumLineshape()

    def resetPeakHeight(self, peakIndex):
        origHeight = self.originalSignals.loc[peakIndex]['height']
        self.setPeakHeight(origHeight)

    def setPeakWidth(self, peakIndex, newWidth):
        if self.ssm is not None:
            return
        else:
            self.signals.loc[peakIndex]['width'] = newWidth
            self.setSpectrumLineshape()

    def resetPeakWidth(self, peakIndex):
        origWidth = self.originalSignals.loc[peakIndex]['width']
        self.setPeakHeight(origWidth)

    ##############################
    # Line shape setting methods #
    ##############################

    def updateLineshapeFromSpinSystem(self):
        self.signals = peakListFromSpinSystemMatrix(self.ssm, self.frequency, 1)
        self.setSpectrumLineshape()

    def setSpectrumLineshape(self):
        """Checks the classes stored data and sets the lineshape accordingly"""
        signalList = [(row['chemical_shift'], row['height'], (row['width'] / self.frequency) * self.widthScale) for index, row in self.signals.iterrows()]
        x, y = createLineshape(signalList, points=self.points, limits=self.limits)
        y *= self.heightScale
        self.spectrum.intensities = y
        self.spectrum.positions = x

    ##############################
    # Convenience of use methods #
    ##############################

    def createPeakListFromSpectrumObject(self, spectrum, width=None):
        """Creates a list peaks for the lineshape creator.
        Takes a CCPN Analysis spectrum object and an optional value for width.
        Returns a list of tuples containing (position, height, width) for each peak."""
        pass
