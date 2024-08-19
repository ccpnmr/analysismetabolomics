"""
AnalysisMetabolomics Gui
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
__dateModified__ = "$dateModified: 2024-08-19 15:19:58 +0100 (Mon, August 19, 2024) $"
__version__ = "$Revision: 3.2.5 $"
#=========================================================================================
# Created
#=========================================================================================
__author__ = "$Author: gvuister $"
__date__ = "$Date: 2024-02-09 10:28:40 +0000 (Fri, Feb 09, 2024) $"
#=========================================================================================
# Start of code
#=========================================================================================

from ccpn.AnalysisAssign.gui.Gui import AnalysisAssignGui
from ccpn.ui.gui.menus.MenuDefs import MACRO_MENU


class AnalysisMetabolomicsGui(AnalysisAssignGui):
    """Extended Gui interface for AnalysisMetabolomics
    """

    def _getMenuDefs(self):
        """:return the MenuDefs instance; modified with AnalysisMetabolomics menu additions
        """
        menuDefs = super()._getMenuDefs()

        app = self.application
        menuDef = ('Metabolomics', [("Decomposition (PCA)", app.showDecompositionModule), [('shortcut', 'de')],
                                     ("Create Database Reference", app.showCreateDatabaseReferenceModule, [('shortcut', 'cr')]),
                                     ("Profile By Reference", app.showProfileByReferenceModule, [('shortcut', 'pr')]),
                                     (),
                                     ("Pipeline", app.showMetabolomicsPipeline,),
                                     ])

        # put it before the MACRO_MENU
        menuDefs.insertBefore([MACRO_MENU], menuDef=menuDef)

        return menuDefs
