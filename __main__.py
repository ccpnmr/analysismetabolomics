#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (https://www.ccpn.ac.uk) 2014 - 2022"
__credits__ = ("Ed Brooksbank, Joanna Fox, Victoria A Higman, Luca Mureddu, Eliza Płoskoń",
               "Timothy J Ragan, Brian O Smith, Gary S Thompson & Geerten W Vuister")
__licence__ = ("CCPN licence. See https://ccpn.ac.uk/software/licensing/")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, http://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Ed Brooksbank $"
__dateModified__ = "$dateModified: 2022-07-07 12:47:13 +0100 (Thu, July 07, 2022) $"
__version__ = "$Revision: 3.1.0 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: TJ! $"
__date__ = "$Date: 2017-04-07 10:28:45 +0000 (Fri, April 07, 2017) $"
#=========================================================================================
# Start of code
#=========================================================================================

import os
import sys
from PyQt5 import QtGui, QtWidgets

from ccpn.framework.Application import defineProgramArguments
from ccpn.AnalysisMetabolomics.AnalysisMetabolomics import Metabolomics as Application


def main():
    # from ccpn.util.GitTools import getAllRepositoriesGitCommit

    # argument parser
    parser = defineProgramArguments()

    # add any additional commandline argument here
    commandLineArguments = parser.parse_args()

    # viewportFormat = QtGui.QSurfaceFormat()
    # viewportFormat.setSwapInterval(0)  #disable VSync - this works here!
    # QtGui.QSurfaceFormat().setDefaultFormat(viewportFormat)
    os.environ["QTWEBENGINE_CHROMIUM_FLAGS"] = "--enable-logging --log-level=3"

    application = Application(commandLineArguments)

    application._startApplication()
    QtWidgets.QApplication.quit()

    if sys.platform.startswith('win'):
        os._exit(0)


if __name__ == '__main__':
    main()
