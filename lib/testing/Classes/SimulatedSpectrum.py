from ccpn.AnalysisMetabolomics.lib.testing.Functions.LineshapeCreator import createLineshape
from ccpn.AnalysisMetabolomics.lib.testing.Functions.SpinSystemMatrixCreator import peakListFromSpinSystemMatrix
from copy import deepcopy

"""Class file for a data object that holds the ccpn spectrum object for manipulating its shape after creation"""


class SimulatedSpectrum:
    def __init__(self, peakList=[], multiplets={}, spinSystemMatrix=None, frequency=None, points=65536, limits=(12, -2), function='lorentzian'):
        self.peakList = peakList
        self.originalMultiplets = multiplets
        self.multiplets = deepcopy(multiplets)
        self.spinSystemMatrix = spinSystemMatrix
        if spinSystemMatrix is not None:
            self.originalSpinSystemMatrix = spinSystemMatrix.copy()
        self.scale = 1
        self.frequency = frequency
        self.width = 1
        self.globalShift = 0
        self.points = points
        self.limits = limits
        self.function = function

    #####################################
    # Global simulated spectrum methods #
    #####################################

    def scaleSpectrum(self, scale):
        self.scale = scale
        self.setSpectrumLineshape()

    def setFrequency(self, frequency):
        self.peakList = peakListFromSpinSystemMatrix(self.spinSystemMatrix, frequency, self.width/frequency)
        self.frequency = frequency
        self.setSpectrumLineshape()

    def setWidth(self, width):
        for index, peak in enumerate(self.peakList):
            self.peakList[index] = (self.peakList[index][0], self.peakList[index][1], width/self.frequency, self.peakList[index][-1])
        self.width = width
        self.setSpectrumLineshape()

    ##################################
    # Multiplet manipulation methods #
    ##################################

    def moveMultiplet(self, multipletId, newShift, update=True):
        if self.spinSystemMatrix is not None:
            for index in self.multiplets[multipletId]['indices']:
                self.spinSystemMatrix[index][index] = newShift
            if update:
                self.peakList = peakListFromSpinSystemMatrix(self.spinSystemMatrix, self.frequency, self.width/self.frequency)
        else:
            oldShift = self.multiplets[multipletId]['center']
            diff = newShift - oldShift
            for index, peak in enumerate(self.peakList):
                if peak[-1] == multipletId:
                    self.peakList[index] = (self.peakList[index][0]+diff, self.peakList[index][1],
                                            self.peakList[index][2], self.peakList[index][-1])
        self.multiplets[multipletId]['center'] = newShift
        self.setSpectrumLineshape()

    def scaleMultiplet(self, multipletId, newScale):
        self.multiplets[multipletId]['scale'] = newScale
        for index, peak in enumerate(self.peakList):
            if peak[-1] == multipletId:
                self.peakList[index] = (self.peakList[index][0], 1*newScale,
                                        self.peakList[index][2], self.peakList[index][-1])
        self.setSpectrumLineshape()

    def resetMultiplet(self, multipletId):
        self.moveMultiplet(multipletId, self.originalMultiplets[multipletId]['center'])

    def setMultipletWidth(self):
        pass

    def resetMultipletWidth(self):
        pass

    def editCouplingConstant(self, column, row, coupling):
        self.spinSystemMatrix[column][row] = coupling
        self.spinSystemMatrix[row][column] = coupling
        self.peakList = peakListFromSpinSystemMatrix(self.spinSystemMatrix, self.frequency, self.width / self.frequency)
        self.setSpectrumLineshape()

    #############################
    # Peak manipulation methods #
    ##############################

    def movePeak(self, peakIndex, newShift):
        if self.spinSystemMatrix is not None:
            return
        else:
            oldPeak = self.peakList[int(peakIndex)]
            self.peakList[int(peakIndex)] = (newShift, oldPeak[1], oldPeak[2], oldPeak[-1])
            self.setSpectrumLineshape()

    def resetPeakPosition(self):
        pass

    def scalePeak(self):
        pass

    def resetPeakScale(self):
        pass

    def setPeakWidth(self):
        pass

    def resetPeakWidth(self):
        pass

    ##############################
    # Line shape setting methods #
    ##############################

    def updateLineshapeFromSpinSystem(self):
        self.peakList = peakListFromSpinSystemMatrix(self.spinSystemMatrix, self.frequency, self.width / self.frequency)
        self.setSpectrumLineshape()

    def setSpectrumLineshape(self):
        """Checks the classes stored data and sets the lineshape accordingly"""
        x, y = createLineshape(self.peakList, points=self.points, limits=self.limits)
        y *= self.scale
        self.spectrum.intensities = y
        self.spectrum.positions = x

    ##############################
    # Convenience of use methods #
    ##############################

    def createPeakListFromSpectrumObject(self, spectrum, width=None):
        """Creates a list peaks for the lineshape creator.
        Takes a CCPN Analysis spectrum object and an optional value for width.
        Returns a list of tuples containing (position, height, width) for each peak."""
        if not width:
            peaklist = [(peak.position[0], peak.height, peak.lineWidths[0], None) for peak in spectrum.peakLists[0].peaks]
        else:
            peaklist = [(peak.position[0], peak.height, width, None) for peak in spectrum.peakLists[0].peaks]
            for peak in spectrum.peakLists[0].peaks:
                peak.lineWidths = (width,)
        return peaklist

