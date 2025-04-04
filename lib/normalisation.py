"""
Module Documentation here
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
__modifiedBy__ = "$modifiedBy: Ed Brooksbank $"
__dateModified__ = "$dateModified: 2025-04-04 14:56:14 +0100 (Fri, April 04, 2025) $"
__version__ = "$Revision: 3.2.12 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: TJ Ragan $"
__date__ = "$Date: 2016-06-06 14:54:04 +0100 (Mon, June 6, 2016) $"
#=========================================================================================
# Start of code
#=========================================================================================

import numpy as np


def pqn(spectrumCluster):
    totalNormed = tsa(spectrumCluster)
    avg = totalNormed.mean(axis=0)
    quotients = totalNormed / avg
    medians = np.nanmedian(quotients, axis=1)
    pqn = (totalNormed.T / medians).T
    return pqn


def tsa(spectra):
    sums = spectra.sum(axis=1)
    tsa = (spectra.T / sums).T
    return tsa


def getSpectrumCluster(spectra):
    pointCount = spectra[0].pointCounts[0]
    array1 = np.empty([len(spectra), pointCount])
    for i in range(len(spectra)):
        array1[i] = spectra[i].getSliceData()

    return array1


def updateSpectrumCluster(spectra, spectrumCluster):
    for i in range(len(spectra)):
        plot = spectra[i].spectrumViews[0].plot
        xData = spectra[i].spectrumViews[0].data[0]
        yData = spectrumCluster[i]
        plot.setData(xData, yData)
