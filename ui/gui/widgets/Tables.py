from PyQt5 import QtWidgets

from ccpn.ui.gui.widgets.MessageDialog import showYesNoWarning
from ccpn.ui.gui.widgets.table._TableAdditions import TableMenuABC
from ccpn.ui.gui.widgets.table._TableModel import _TableModel
from ccpn.ui.gui.widgets.table.Table import Table


_REMOVERECORD_OPTION = 'Remove Selected Record From Profile'
_REMOVESPECTRUM_OPTION = 'Remove Spectrum From Profile'
_REMOVESUBSTANCE_OPTION = 'Remove Substance From Profile'


class TableCellRemoveValue(TableMenuABC):
    """Class to handle value removal option on a menu
    """
    name = "RemoveValue"

    def addMenuOptions(self, menu: QtWidgets.QMenu):
        """Add remove-value option to the right-mouse menu
        """
        self._removeSelectedCellValue = menu.addAction(_REMOVERECORD_OPTION, self._removeSelectedCellValue)

    def setMenuOptions(self, menu: QtWidgets.QMenu):
        """Update copy-cell option in the right-mouse menu
        """
        # disable the remove cell options if not available
        if (actions := [act for act in menu.actions() if act.text() == _REMOVERECORD_OPTION]):
            actions[0].setEnabled(self._enabled)

    #=========================================================================================
    # Properties
    #=========================================================================================

    @property
    def isEnabled(self) -> bool:
        """Return True if the options are enabled in the table menu
        """
        return self._enabled

    @property
    def enabled(self) -> bool:
        """Return True if the options are enabled in the table menu
        """
        return self._enabled

    @enabled.setter
    def enabled(self, value: bool):
        """Enable/disable the option.

        :param bool value: enabled True/False
        """
        if not isinstance(value, bool):
            raise TypeError(f'{self.__class__.__name__}.enabled: value must be True/False')

        self._enabled = value

    #=========================================================================================
    # Class methods
    #=========================================================================================

    pass

    #=========================================================================================
    # Implementation
    #=========================================================================================

    def _removeSelectedCellValue(self):
        """
        Remove the current cell-value from the profile table.
        """
        idx = self._parent.currentIndex()
        if idx is not None and (data := idx.data()) is not None:
            if idx.column() == 0:
                return
            row = self._parent._df.iloc[idx.row()]
            substanceName = self._parent._df.columns[idx.column()]
            simSpecId = self._parent.pbr.profileTable.data.loc[self._parent.pbr.profileTable.data['substance'] == f'SU:{substanceName}.metabolite']['simulated_spectrum'].iloc[0]
            # Warn the user.
            dialog = showYesNoWarning(title='Remove a record from the profile?',
                                      message=f'Are you sure you want to remove the measurement of {substanceName} for {row["spectrum"]} from the profile?')
            if not dialog:
                return
            self._parent.pbr._removeRecordFromProfile(row['spectrum'], simSpecId)


class TableRemoveRow(TableMenuABC):
    """Class to handle value removal option on a menu
    """
    name = "RemoveRow"

    def addMenuOptions(self, menu: QtWidgets.QMenu):
        """
        Add remove-row option to the right-mouse menu
        """
        menu.addSeparator()
        # Choose the appropriate text for the right click menu depending on the type of table.
        if self._parent.profileTableType == 'Simplified':
            self._removeSelectedRow = menu.addAction(_REMOVESPECTRUM_OPTION, self._removeSelectedRow)
        elif self._parent.profileTableType == 'Advanced':
            self._removeSelectedRow = menu.addAction(_REMOVERECORD_OPTION, self._removeSelectedRow)
        else:
            self._removeSelectedRow = menu.addAction(_REMOVESUBSTANCE_OPTION, self._removeSelectedRow)

    def setMenuOptions(self, menu: QtWidgets.QMenu):
        """
        Update remove-row option in the right-mouse menu
        """
        # disable the removeRow options if not available
        if (actions := [act for act in menu.actions() if act.text() == _REMOVESPECTRUM_OPTION]):
            actions[0].setEnabled(self._enabled)

    #=========================================================================================
    # Properties
    #=========================================================================================

    @property
    def isEnabled(self) -> bool:
        """Return True if the options are enabled in the table menu
        """
        return self._enabled

    @property
    def enabled(self) -> bool:
        """Return True if the options are enabled in the table menu
        """
        return self._enabled

    @enabled.setter
    def enabled(self, value: bool):
        """Enable/disable the option.

        :param bool value: enabled True/False
        """
        if not isinstance(value, bool):
            raise TypeError(f'{self.__class__.__name__}.enabled: value must be True/False')

        self._enabled = value

    #=========================================================================================
    # Class methods
    #=========================================================================================

    pass

    #=========================================================================================
    # Implementation
    #=========================================================================================

    def _removeSelectedRow(self):
        """Remove the current row from the profile table."""
        idx = self._parent.currentIndex()
        if idx is not None and (data := idx.data()) is not None:
            row = self._parent._df.iloc[idx.row()]
            # Action for the simplified table.
            if self._parent.profileTableType == 'Simplified':
                # Warn the user.
                dialog = showYesNoWarning(title='Remove a spectrum from the profile?',
                                          message=f'Are you sure you want to remove {row["spectrum"]} from the profile?')
                if not dialog:
                    return
                for substanceName in self._parent._df.columns[1:]:
                    simSpecId = self._parent.pbr.profileTable.data.loc[self._parent.pbr.profileTable.data['substance'] == f'SU:{substanceName}.metabolite']['simulated_spectrum'].iloc[0]
                    self._parent.pbr._removeRecordFromProfile(row['spectrum'], simSpecId, removeSpectrum=True)
            # Action for the advanced table.
            elif self._parent.profileTableType == 'Advanced':
                # Warn the user.
                dialog = showYesNoWarning(title='Remove a record from the profile?',
                                          message=f'Are you sure you want to remove the measurement of {row["substance"]} for {row["spectrum"]} from the profile?')
                if not dialog:
                    return
                self._parent.pbr._removeRecordFromProfile(row['spectrum'], row['simulated_spectrum'])
            # Action for the simulation in profile table
            elif self._parent.profileTableType == 'Simulations_In_Profile':
                simulationId = row["simulation_id"]
                substanceName = self._parent.pbr.profileTable.data.loc[self._parent.pbr.profileTable.data['simulated_spectrum'] == simulationId].iloc[0]['substance'].removeprefix('SU:').removesuffix('.metabolite')
                # Warn the user.
                dialog = showYesNoWarning(title='Remove a substance from the profile?',
                                          message=f'Are you sure you want to remove {substanceName} from the profile?')
                if not dialog:
                    return
                spectraPids = self._parent.pbr.profileTable.data.loc[self._parent.pbr.profileTable.data['simulated_spectrum'] == simulationId]['spectrum'].to_list()
                for spectrumPid in spectraPids:
                    self._parent.pbr._removeRecordFromProfile(spectrumPid, simulationId)


class TableRemoveColumn(TableMenuABC):
    """Class to handle value removal option on a menu
    """
    name = "RemoveColumn"

    def addMenuOptions(self, menu: QtWidgets.QMenu):
        """Add remove-value option to the right-mouse menu
        """
        self._removeSelectedColumn = menu.addAction(_REMOVESUBSTANCE_OPTION, self._removeSelectedColumn)

    def setMenuOptions(self, menu: QtWidgets.QMenu):
        """Update copy-cell option in the right-mouse menu
        """
        # disable the removeColumn options if not available
        if (actions := [act for act in menu.actions() if act.text() == _REMOVESUBSTANCE_OPTION]):
            actions[0].setEnabled(self._enabled)

    #=========================================================================================
    # Properties
    #=========================================================================================

    @property
    def isEnabled(self) -> bool:
        """Return True if the options are enabled in the table menu
        """
        return self._enabled

    @property
    def enabled(self) -> bool:
        """Return True if the options are enabled in the table menu
        """
        return self._enabled

    @enabled.setter
    def enabled(self, value: bool):
        """Enable/disable the option.

        :param bool value: enabled True/False
        """
        if not isinstance(value, bool):
            raise TypeError(f'{self.__class__.__name__}.enabled: value must be True/False')

        self._enabled = value

    #=========================================================================================
    # Class methods
    #=========================================================================================

    pass

    #=========================================================================================
    # Implementation
    #=========================================================================================

    def _removeSelectedColumn(self):
        """Remove the selected column from the profile table.
        """
        idx = self._parent.currentIndex()
        if idx is not None and (data := idx.data()) is not None:
            if idx.column() == 0:
                return
            substanceName = self._parent._df.columns[idx.column()]
            simSpecId = self._parent.pbr.profileTable.data.loc[self._parent.pbr.profileTable.data['substance'] == f'SU:{substanceName}.metabolite']['simulated_spectrum'].iloc[0]
            # Warn the user.
            dialog = showYesNoWarning(title='Remove a substance from the profile?',
                                      message=f'Are you sure you want to remove {substanceName} from the profile?')
            if not dialog:
                return
            for spectrumPid in self._parent._df['spectrum']:
                self._parent.pbr._removeRecordFromProfile(spectrumPid, simSpecId)


class SimplifiedProfileTable(Table):
    def addTableMenuOptions(self, menu):
        self.profileTableType = 'Simplified'
        self.rowRemovalMenu = TableRemoveRow(self, True)
        self.columnRemovalMenu = TableRemoveColumn(self, True)
        self.cellValueRemovalMenu = TableCellRemoveValue(self, True)
        self._tableMenuOptions.append(self.rowRemovalMenu)
        self._tableMenuOptions.append(self.columnRemovalMenu)
        self._tableMenuOptions.append(self.cellValueRemovalMenu)
        super().addTableMenuOptions(menu)


class AdvancedProfileModel(_TableModel):
    def _isColumnEditable(self, col):
        cols = list(self.df.columns)
        if 'comment' in cols:
            return col == cols.index('comment')
        return False


class AdvancedProfileTable(Table):
    TableModelClass = AdvancedProfileModel
    def addTableMenuOptions(self, menu):
        self.profileTableType = 'Advanced'
        self.rowRemovalMenu = TableRemoveRow(self, True)
        self._tableMenuOptions.append(self.rowRemovalMenu)
        super().addTableMenuOptions(menu)


class SimulationsInProfileTable(Table):
    def addTableMenuOptions(self, menu):
        self.profileTableType = 'Simulations_In_Profile'
        self.rowRemovalMenu = TableRemoveRow(self, True)
        self._tableMenuOptions.append(self.rowRemovalMenu)
        super().addTableMenuOptions(menu)