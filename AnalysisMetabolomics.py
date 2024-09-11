"""
AnalysisMetabolomics Program
"""
#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (https://www.ccpn.ac.uk) 2014 - 2024"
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
__modifiedBy__ = "$modifiedBy: Geerten Vuister $"
__dateModified__ = "$dateModified: 2024-09-11 16:39:03 +0100 (Wed, September 11, 2024) $"
__version__ = "$Revision: 3.2.5 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: TJ Ragan $"
__date__ = "$Date: 2017-04-07 10:28:45 +0000 (Fri, April 07, 2017) $"
#=========================================================================================
# Start of code
#=========================================================================================

from ccpn.framework.Version import applicationVersion
from ccpn.framework.Application import ANALYSIS_METABOLOMICS
from ccpn.AnalysisAssign.AnalysisAssign import Assign
from ccpn.util.decorators import logCommand



class Metabolomics(Assign):
    """Root class for Metabolomics application
    """
    applicationName = ANALYSIS_METABOLOMICS
    applicationVersion = applicationVersion

    def _getUI(self):
        """Get the user interface
        :return a Ui instance
        """
        if self.args.interface == 'Gui':
            from ccpn.AnalysisMetabolomics.ui.gui.Gui import AnalysisMetabolomicsGui
            ui = AnalysisMetabolomicsGui(application=self)

        else:
            from ccpn.ui.Ui import NoUi
            ui = NoUi(application=self)

        return ui

    # GWV 9/2/24: Now in Metabolomics/ui/gui/Gui.py
    # def _setupMenus(self):
    #     super()._setupMenus()
    #     menuSpec = ('Metabolomics', [("Decomposition (PCA)", self.showDecompositionModule), [('shortcut', 'de')],
    #                                  ("Create Database Reference", self.showCreateDatabaseReferenceModule, [('shortcut', 'cr')]),
    #                                  ("Profile By Reference", self.showProfileByReferenceModule, [('shortcut', 'pr')]),
    #                                  ("Pipeline", self.showMetabolomicsPipeline,),
    #                                  ])
    #     self._addApplicationMenuSpec(menuSpec)
    #
    # @logCommand('application.')
    # def showMetabolomicsPipeline(self, position='bottom', relativeTo=None):
    #     """Display the Metabolomics Pipeline module
    #     """
    #     from ccpn.ui.gui.modules.PipelineModule import GuiPipeline
    #
    #     pipes = None
    #     mainWindow = self.ui.mainWindow
    #     guiPipeline = GuiPipeline(mainWindow=mainWindow, pipes=pipes)
    #
    #     mainWindow._addModule(guiPipeline, position='bottom')
    #
    # @logCommand('application.')
    # def showCreateDatabaseReferenceModule(self, position='bottom', relativeTo=None):
    #     """Display the Create Database Reference module
    #     """
    #     from ccpn.AnalysisMetabolomics.ui.gui.modules.CreateDatabaseReference import CreateDatabaseReferenceModule
    #
    #     CreateDatabaseReferenceModule = CreateDatabaseReferenceModule(mainWindow=self.ui.mainWindow)
    #     self.ui.mainWindow._addModule(CreateDatabaseReferenceModule, position='bottom')
    #
    # @logCommand('application.')
    # def showProfileByReferenceModule(self, position='bottom', relativeTo=None):
    #     """
    #     Display the Profile By Reference module.
    #     Only opens if the project is not a temporary project.
    #     """
    #     from ccpn.ui.gui.widgets.MessageDialog import showWarning, showInfo, showOkCancel
    #     from ccpn.ui.gui.widgets.FileDialog import NefFileDialog
    #     import os
    #     from ccpn.AnalysisMetabolomics.ui.gui.modules.ProfileByReference import ProfileByReferenceModule, getNefDatabase
    #
    #     if self.ui.mainWindow.project.isTemporary:
    #         showWarning('Save Project',
    #                     'Profile By Reference requires a saved project to function.\nPlease save the project or open a previously saved project before using Profile By Reference.')
    #         return
    #     if len(self.ui.mainWindow.project.spectrumGroups) < 1:
    #         dialog = showOkCancel('Create a Spectrum Group',
    #                               'Profile By Reference requires at least one spectrum group to function.\nPlease create at least one spectrum group of 1D1H spectra.')
    #         if not dialog:
    #             return
    #
    #     showInfo('Disclaimer',
    #              'The Profile By Reference module is in alpha state, therefore some processes may be slow and have bugs that can effect the quality of data interpretation. As such we do not yet recommend this module for large projects.')
    #
    #     profileByReferenceModule = ProfileByReferenceModule(mainWindow=self.ui.mainWindow)
    #     self.ui.mainWindow._addModule(profileByReferenceModule, position='bottom')
    #
    # @logCommand('application.')
    # def showDecompositionModule(self):
    #     """Opens the PCA module. if you need to get the PCA module or the Decomposition base class:
    #     get the specific instance from the current ccpnModules. This allows to have multiple PCA modules at the same time
    #     """
    #     from ccpn.AnalysisMetabolomics.ui.gui.modules.PcaModule import PcaModule
    #
    #     pcaModule = PcaModule(mainWindow=self.ui.mainWindow)
    #     self.ui.mainWindow._addModule(pcaModule, position='bottom')
