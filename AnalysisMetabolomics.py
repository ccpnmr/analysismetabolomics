"""
AnalysisMetabolomics Program
"""
#=========================================================================================
# Licence, Reference and Credits
#=========================================================================================
__copyright__ = "Copyright (C) CCPN project (https://www.ccpn.ac.uk) 2014 - 2024"
__credits__ = ("Ed Brooksbank, Joanna Fox, Morgan Hayward, Victoria A Higman, Luca Mureddu",
               "Eliza Płoskoń, Timothy J Ragan, Brian O Smith, Gary S Thompson & Geerten W Vuister")
__licence__ = ("CCPN licence. See https://ccpn.ac.uk/software/licensing/")
__reference__ = ("Skinner, S.P., Fogh, R.H., Boucher, W., Ragan, T.J., Mureddu, L.G., & Vuister, G.W.",
                 "CcpNmr AnalysisAssign: a flexible platform for integrated NMR analysis",
                 "J.Biomol.Nmr (2016), 66, 111-124, https://doi.org/10.1007/s10858-016-0060-y")
#=========================================================================================
# Last code modification
#=========================================================================================
__modifiedBy__ = "$modifiedBy: Geerten Vuister $"
__dateModified__ = "$dateModified: 2024-02-09 12:14:28 +0000 (Fri, February 09, 2024) $"
__version__ = "$Revision: 3.2.2 $"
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
from ccpn.ui.gui.Gui import Gui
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

    # GWV 9/2/24: Now in Gui.py
    # def _setupMenus(self):
    #     super()._setupMenus()
    #     menuSpec = ('Metabolomics', [("Decomposition (PCA)", self.showDecompositionModule), [('shortcut', 'de')],
    #                                  ("Create Database Reference", self.showCreateDatabaseReferenceModule, [('shortcut', 'cr')]),
    #                                  ("Profile By Reference", self.showProfileByReferenceModule, [('shortcut', 'pr')]),
    #                                  ("Pipeline", self.showMetabolomicsPipeline,),
    #                                  ])
    #     self._addApplicationMenuSpec(menuSpec)

    @logCommand('application.')
    def showMetabolomicsPipeline(self, position='bottom', relativeTo=None):
        """Display the Metabolomics Pipeline module
        """
        from ccpn.ui.gui.modules.PipelineModule import GuiPipeline

        pipes = None
        mainWindow = self.ui.mainWindow
        guiPipeline = GuiPipeline(mainWindow=mainWindow, pipes=pipes)

        mainWindow.moduleArea.addModule(guiPipeline, position='bottom')

    @logCommand('application.')
    def showCreateDatabaseReferenceModule(self, position='bottom', relativeTo=None):
        """Display the Profile By Reference module
        """
        from ccpn.AnalysisMetabolomics.ui.gui.modules.CreateDatabaseReference import CreateDatabaseReferenceModule

        CreateDatabaseReferenceModule = CreateDatabaseReferenceModule(mainWindow=self.ui.mainWindow)
        self.ui.mainWindow.moduleArea.addModule(CreateDatabaseReferenceModule, position='bottom')

    @logCommand('application.')
    def showProfileByReferenceModule(self, position='bottom', relativeTo=None):
        """Display the Profile By Reference module
        """
        from ccpn.AnalysisMetabolomics.ui.gui.modules.ProfileByReference import ProfileByReferenceModule

        profileByReferenceModule = ProfileByReferenceModule(mainWindow=self.ui.mainWindow)
        self.ui.mainWindow.moduleArea.addModule(profileByReferenceModule, position='bottom')

    @logCommand('application.')
    def showDecompositionModule(self):
        """Opens the PCA module. if you need to get the PCA module or the Decomposition base class:
        get the specific instance from the current ccpnModules. This allows to have multiple PCA modules at the same time
        """
        from ccpn.AnalysisMetabolomics.ui.gui.modules.PcaModule import PcaModule

        pcaModule = PcaModule(mainWindow=self.ui.mainWindow)
        self.ui.mainWindow.moduleArea.addModule(pcaModule, position='bottom')
