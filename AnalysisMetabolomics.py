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
__modifiedBy__ = "$modifiedBy: Morgan Hayward $"
__dateModified__ = "$dateModified: 2024-12-12 19:49:48 +0000 (Thu, December 12, 2024) $"
__version__ = "$Revision: 3.2.11 $"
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

            # menuSpec = ('Metabolomics', [("Decomposition (PCA)", self.showDecompositionModule), [('shortcut', 'de')],
            #                              ("Create Database Reference", self.showCreateDatabaseReferenceModule, [('shortcut', 'cr')]),
            #                              ("Profile By Reference", self.showProfileByReferenceModule, [('shortcut', 'pr')]),
            #                              ("Pipeline", self.showMetabolomicsPipeline,),
            #                              ])

        else:
            from ccpn.ui.Ui import NoUi
            ui = NoUi(application=self)

        return ui

    # TODO: MH - check with AnalysisMetabolomicsGui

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
    #     # Check if the project is saved or prompt the user otherwise.
    #     if self.ui.mainWindow.project.isTemporary:
    #         showWarning('Save Project',
    #                     'Profile By Reference requires a saved project to function.\nPlease save the project or open a previously saved project before using Profile By Reference.')
    #         self.ui.mainWindow.application.saveProjectAs(newPath=None, overwrite=False)
    #         if self.ui.mainWindow.project.isTemporary:
    #             return
    #     # Check if there are suitable spectrum groups or prompt the user otherwise.
    #     from ccpn.ui.gui.popups.SpectrumGroupEditor import SpectrumGroupEditor
    #     while len([group for group in self.ui.mainWindow.project.spectrumGroups if not any([spectrum.axisCodes != ['H'] for spectrum in group.spectra]) and len(group.spectra) > 0]) < 1:
    #         showInfo('Create a Spectrum Group',
    #                  'Profile By Reference requires at least one spectrum group to function.\nPlease create at least one spectrum group of 1D1H spectra.')
    #         popup = SpectrumGroupEditor(parent=self.ui.mainWindow, mainWindow=self.ui.mainWindow, editMode=False)
    #         val = popup.exec()
    #         popup.raise_()
    #         if len([group for group in self.ui.mainWindow.project.spectrumGroups if not any([spectrum.axisCodes != ['H'] for spectrum in group.spectra]) and len(group.spectra) > 0]) > 1:
    #             break
    #         elif val == 0:
    #             return
    #     showInfo('Info',
    #              'The Profile By Reference module is in beta state, therefore some processes may be slow and have bugs that can effect the quality of data interpretation. As such we recommend regular committing of data to the profile table and saving the project.')
    #     profileByReferenceModule = ProfileByReferenceModule(mainWindow=self.ui.mainWindow)
    #     dialog = profileByReferenceModule._openDefaultLineWidthDialog()
    #     if dialog is False:
    #         profileByReferenceModule.defaultLineWidths = {spectrum.pid: 1.0 for spectrum in profileByReferenceModule.spectrumGroupWidget.getSpectra()}
    #     self.ui.mainWindow.moduleArea.addModule(profileByReferenceModule, position='bottom')


    # GWV 9/2/24: Now in Metabolomics/ui/gui/Gui.py
    # @logCommand('application.')
    # def showCreateDatabaseReferenceModule(self, position='bottom', relativeTo=None):
    #     """Display the Create Database Reference module
    #     """
    #     from ccpn.AnalysisMetabolomics.ui.gui.modules.CreateDatabaseReference import CreateDatabaseReferenceModule
    #     from ccpn.ui.gui.widgets.MessageDialog import showWarning, showInfo
    #
    #     if self.ui.mainWindow.project.isTemporary:
    #         showWarning('Save Project',
    #                     'Create Database Reference requires a saved project to function.\nPlease save the project or open a previously saved project before using Create Database Reference.')
    #         self.ui.mainWindow.application.saveProjectAs(newPath=None, overwrite=False)
    #         if self.ui.mainWindow.project.isTemporary:
    #             return
    #     # showInfo(title='Info',
    #     #          message='The Create Database Reference module is in beta state, therefore some process may be slow and have bugs that can effect the quality of data interpretation.')
    #     CreateDatabaseReferenceModule = CreateDatabaseReferenceModule(mainWindow=self.ui.mainWindow)
    #     self.ui.mainWindow.moduleArea.addModule(CreateDatabaseReferenceModule, position='bottom')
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
    #         self.ui.mainWindow.application.saveProjectAs(newPath=None, overwrite=False)
    #         if self.ui.mainWindow.project.isTemporary:
    #             return
    #     if len(self.ui.mainWindow.project.spectrumGroups) < 1:
    #         dialog = showOkCancel('Create a Spectrum Group',
    #                               'Profile By Reference requires at least one spectrum group to function.\nPlease create at least one spectrum group of 1D1H spectra.')
    #         if not dialog:
    #             return
    #     showInfo('Info',
    #              'The Profile By Reference module is in beta state, therefore some processes may be slow and have bugs that can effect the quality of data interpretation. As such we recommend regular committing of data to the profile table and saving the project.')
    #     profileByReferenceModule = ProfileByReferenceModule(mainWindow=self.ui.mainWindow)
    #     dialog = profileByReferenceModule._openDefaultLineWidthDialog()
    #     if dialog is False:
    #         profileByReferenceModule.defaultLineWidths = {spectrum.pid: 1.0 for spectrum in profileByReferenceModule.spectrumGroupWidget.getSpectra()}
    #     self.ui.mainWindow.moduleArea.addModule(profileByReferenceModule, position='bottom')
    #
    # @logCommand('application.')
    # def showDecompositionModule(self):
    #     """Opens the PCA module. if you need to get the PCA module or the Decomposition base class:
    #     get the specific instance from the current ccpnModules. This allows to have multiple PCA modules at the same time
    #     """
    #     from ccpn.AnalysisMetabolomics.ui.gui.modules.PcaModule import PcaModule
    #
    #     pcaModule = PcaModule(mainWindow=self.ui.mainWindow)
    #     self.ui.mainWindow.moduleArea.addModule(pcaModule, position='bottom')
