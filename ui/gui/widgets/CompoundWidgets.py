import os

from ccpn.core.Spectrum import Spectrum
from ccpn.ui.gui.widgets.Button import Button
from ccpn.ui.gui.widgets.CompoundBaseWidget import CompoundBaseWidget
from ccpn.ui.gui.widgets.FileDialog import LineEditButtonDialog
from ccpn.ui.gui.widgets.Icon import Icon
from ccpn.ui.gui.widgets.Label import Label
from ccpn.ui.gui.widgets.ListWidget import ListWidget
from ccpn.ui.gui.widgets.SettingsWidgets import SpectrumGroupSelectionWidget, ObjectSelectionWidget
from ccpn.ui.gui.widgets.Widget import Widget


ALL = '<Use all>'
UseCurrent = '<Use active>'
IncludeCurrent = '<Current Strip>'
UseLastOpened = '<Use last opened>'  # used for last opened display
NO_STRIP = 'noStrip'
SelectToAdd = '> select-to-add <'

help = {'DbDirectoriesRefresh': 'Re-check the metadata files for changes'
        }


class Proton1DSpectrumGroupSelectionWidget(SpectrumGroupSelectionWidget):
    def getSpectrumGroups(self):
        """Return list of selected spectrum groups"""
        if not self.application:
            return []

        spectrumGroups = []
        gids = self.getTexts()
        if len(gids) == 0:
            return spectrumGroups
        if ALL in gids:
            return [group for group in self.mainWindow.project.spectrumGroups if not any([spectrum.axisCodes != ['H'] for spectrum in group.spectra])]
        if UseCurrent in gids:
            spectrumGroup = self.application.current.spectrumGroup
            if spectrumGroup:
                return [spectrumGroup]
        if UseLastOpened in gids:
            pass
        else:
            spectrumGroups = self._getObjects()
            if IncludeCurrent in gids:
                if (spectrumGroup := self.application.current.spectrumGroup):
                    spectrumGroups += [spectrumGroup]  # fix for the minute - must check return type
        return spectrumGroups

    def getSpectra(self):
        """Returns a list of all the spectra from all the spectrum groups."""
        return list(dict.fromkeys([sp for sg in self.getSpectrumGroups() for sp in sg.spectra]))

    def _fillPulldownListWidget(self):
        """Fill the pulldownList with the currently available objects
        """
        ll = [SelectToAdd] + self.standardListItems
        pulldownObjs = [None] * len(ll)
        if self.project:
            objects = [group for group in list(getattr(self.project, self.KLASS._pluralLinkName, [])) if not any([spectrum.axisCodes != ['H'] for spectrum in group.spectra])]
            ll += [obj.pid for obj in objects]
            pulldownObjs += objects
        self.pulldownList.setData(texts=ll, )  # objects=pulldownObjs)

    def _addToListWidget(self, item):
        """Callback for Pulldown, adding the selcted item to the listWidget"""

        if item is not None and self.pulldownList.getSelectedIndex() != 0:
            # Replace all values if ALL is being added.
            if item == ALL:
                self.listWidget.clear()
            # Replace the ALL if another value is being added.
            elif ALL in self.listWidget.getTexts():
                self.listWidget.clear()
            self.addText(item)

        # reset to first > select-to-add < entry
        with self.blockWidgetSignals(recursive=False, additionalWidgets=[self.pulldownList, ]):
            self.pulldownList.setIndex(0)
        if self.pulldownListAdditionalCallback:
            self.pulldownListAdditionalCallback()


class SpectrumFromGroupSelectionWidget(ObjectSelectionWidget):
    KLASS = Spectrum

    def __init__(self, pbr, parent=None, mainWindow=None, vAlign='top', stretch=(0, 0), hAlign=None,
                 vPolicy=None, fixedWidths=(None, None, None), orientation='top',
                 labelText=None, tipText=None,
                 texts=None, callback=None, objectWidgetChangedCallback=None,
                 defaultListItem=None, displayText=None,
                 standardListItems=None,
                 **kwds):
        super().__init__(parent=parent, mainWindow=mainWindow, vAlign=vAlign, stretch=stretch, hAlign=hAlign,
                         vPolicy=vPolicy, fixedWidths=fixedWidths, orientation=orientation,
                         labelText=labelText, tipText=tipText,
                         texts=texts, callback=callback, objectWidgetChangedCallback=objectWidgetChangedCallback,
                         defaultListItem=defaultListItem, displayText=displayText,
                         standardListItems=standardListItems,
                         **kwds)
        self.pbr = pbr

    def getSpectra(self):
        """Return list of selected spectra."""
        if not self.application:
            return []
        spectra = []
        gids = self.getTexts()
        if len(gids) == 0:
            return spectra
        if ALL in gids:
            return list(dict.fromkeys([sp for sg in self.pbr.spectrumGroupWidget.getSpectrumGroups() for sp in sg.spectra]))
            # return sum([list(i.spectra) for i in self.pbr.spectrumGroupWidget.getSpectrumGroups()], [])
        else:
            spectra = self._getObjects()
        return spectra

    def _fillPulldownListWidget(self):
        """Fill the pulldownList with the currently available objects
        """
        ll = [SelectToAdd] + self.standardListItems
        pulldownObjs = [None] * len(ll)
        if self.project:
            objects = list(dict.fromkeys([sp for sg in self.pbr.spectrumGroupWidget.getSpectrumGroups() for sp in sg.spectra]))
            ll += [obj.pid for obj in objects]
            pulldownObjs += objects
        self.pulldownList.setData(texts=ll, )  # objects=pulldownObjs)

    def _addToListWidget(self, item):
        """Callback for Pulldown, adding the selcted item to the listWidget"""

        if item is not None and self.pulldownList.getSelectedIndex() != 0:
            # Replace all values if ALL is being added.
            if item == ALL:
                self.listWidget.clear()
            # Replace the ALL if another value is being added.
            elif ALL in self.listWidget.getTexts():
                self.listWidget.clear()
            self.addText(item)

        # reset to first > select-to-add < entry
        with self.blockWidgetSignals(recursive=False, additionalWidgets=[self.pulldownList, ]):
            self.pulldownList.setIndex(0)
        if self.pulldownListAdditionalCallback:
            self.pulldownListAdditionalCallback()


class MultiPathCompoundWidget(CompoundBaseWidget):
    """
        Compound class comprising a Label and a Entry widget, combined in a CompoundBaseWidget (i.e. a Frame)

          orientation       widget layout
          ------------      ------------------------
          left:             Label       Entry

          right:            Entry       Label

          top:              Label
                            Entry

          bottom:           Entry
                            Label

        """
    layoutDict = dict(
            # grid positions for label, entry and listWidget for the different orientations
            left=[(0, 0), (0, 1), (1, 1)],
            centreLeft=[(1, 0), (0, 1), (1, 1)],
            right=[(0, 1), (0, 0), (1, 0)],
            centreRight=[(1, 1), (0, 0), (1, 0)],
            top=[(0, 0), (1, 0), (2, 0)],
            bottom=[(2, 0), (0, 0), (1, 0)],
            horizontal=[(0, 0), (0, 1), (0, 2)],
            )

    def __init__(self, parent=None, mainWindow=None,
                 showBorder=False, orientation='left',
                 minimumWidths=None, maximumWidths=None, fixedWidths=None,
                 labelText='', entryText='', callback=None, itemsChangedCallback=None, buttonCallback=None, default=None, editable=True,
                 sizeAdjustPolicy=None, compoundKwds=None, tipText=None,
                 defaults=None, uniqueList=True, objectName='',
                 **kwds):
        """
                :param parent: parent widget
                :param showBorder: flag to display the border of Frame (True, False)
                :param orientation: flag to determine the orientation of the labelText relative to the Entry widget.
                                    Allowed values: 'left', 'right', 'top', 'bottom'
                :param minimumWidths: tuple of two values specifying the minimum width of the Label and Entry widget, respectively
                :param maximumWidths: tuple of two values specifying the maximum width of the Label and Entry widget, respectively
                :param labelText: Text for the Label
                :param callback: (optional) callback for the Entry
                :param default: (optional) initial text of the Entry
                :param editable: (optional) set Entry to editable
                :param kwds: (optional) keyword, value pairs for the gridding of Frame
                """

        CompoundBaseWidget.__init__(self, parent=parent, layoutDict=self.layoutDict, orientation=orientation,
                                    showBorder=showBorder, **kwds)

        compoundKwds = compoundKwds or {}
        self.label = Label(parent=self, text=labelText, vAlign='center')
        self._addWidget(self.label)
        if tipText:
            self.label.setToolTip(tipText)

        self.entry = LineEditButtonDialog(parent=self, textLineEdit=entryText, **compoundKwds)
        self.entry.lineEdit.returnPressed.connect(self.addLineText)
        self._addWidget(self.entry)
        self.listButtonFrame = Widget(parent=self,
                                      setLayout=True)
        self.listWidget = ListWidget(parent=self.listButtonFrame, callback=callback,
                                     objectName=objectName,
                                     grid=(0, 0),
                                     **(compoundKwds or {}))
        self.listWidget.changed.connect(itemsChangedCallback)
        self.refereshButton = Button(parent=self.listButtonFrame,
                                     callback=buttonCallback,
                                     grid=(0, 1),
                                     icon=Icon('icons/update'),
                                     tipText=help['DbDirectoriesRefresh'])
        # self.listWidget.setSizePolicy(QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Expanding)
        self._uniqueList = uniqueList
        self._addWidget(self.listButtonFrame)

        if default is not None:
            self.setText(default)

        if minimumWidths is not None:
            self.setMinimumWidths(minimumWidths)

        if maximumWidths is not None:
            self.setMinimumWidths(maximumWidths)

        if fixedWidths is not None:
            self.setFixedWidths(fixedWidths)

        if sizeAdjustPolicy is not None:
            self.Entry.setSizeAdjustPolicy(sizeAdjustPolicy)

        # if spacer:
        #     Spacer(self, getFontHeight() + 8, 5,
        #            QtWidgets.QSizePolicy.Fixed, QtWidgets.QSizePolicy.Fixed, grid=(0, 2))

    def getText(self):
        """Convenience: Return text of Entry"""
        return self.entry.getText()

    def setText(self, text):
        """Convenience: set text of Entry"""
        self.entry.setText(text)

    def _getSaveState(self):
        """
        Internal. Called for saving/restoring the widget state.
        """
        return self.getText()

    def _setSavedState(self, value):
        """
        Internal. Called for saving/restoring the widget state.
        """
        return self.setText(value)

    def addLineText(self):
        if os.path.isdir(self.entry.lineEdit.text()):
            self.addText(self.entry.lineEdit.text())

    def clearList(self):
        self.listWidget._deleteAll()

    def select(self, item, blockSignals=False):
        """Convenience: Set item in Pulldown; works with text or item"""
        if blockSignals:
            with self.blockWidgetSignals(recursive=False, additionalWidgets=[self.pulldownList, ]):
                self.pulldownList.select(item)
        else:
            self.pulldownList.select(item)

    def setIndex(self, index, blockSignals=False):
        """Convenience: set item in Pulldown by index"""

        if blockSignals:
            with self.blockWidgetSignals():
                self.pulldownList.setIndex(index)
        else:
            self.pulldownList.setIndex(index)

    def setLabelText(self, label):
        """Set the text for the list widget label
        """
        self.label.setText(label)

    def setTexts(self, ll: list = []):
        self.listWidget.clear()
        for i in ll:
            if isinstance(i, str):
                self.listWidget.addItem(i)

    def modifyListWidgetTexts(self, texts):
        """Modify the listWidget texts, with signal-blocking
        """
        with self.blockWidgetSignals():
            self.setTexts(texts)

    def getTexts(self):
        """Convenience: Return list of texts in listWidget"""
        return [self.listWidget.item(i).text() for i in range(self.listWidget.count())]

    def addText(self, text):
        """Convenience: Add text to listWidget"""
        if text is None:
            return
        if self._uniqueList and text in self.getTexts():
            return
        self.listWidget.addItem(text)

    def removeTexts(self, texts, blockSignals=False):
        """Convenience: Remove texts to listWidget"""
        if blockSignals:
            with self.blockWidgetSignals(recursive=False, additionalWidgets=[self.pulldownList, self.listWidget]):
                self.listWidget.removeTexts(texts)
        else:
            self.listWidget.removeTexts(texts)

    def renameText(self, oldText, newText):
        self.listWidget.renameItem(oldText, newText)

    def _addToListWidget(self, item):
        """Callback for Pulldown, adding the selcted item to the listWidget"""

        if item is not None and self.pulldownList.getSelectedIndex() != 0:
            self.addText(item)

        # reset to first > select-to-add < entry
        with self.blockWidgetSignals(recursive=False, additionalWidgets=[self.pulldownList, ]):
            self.pulldownList.setIndex(0)
        if self.pulldownListAdditionalCallback:
            self.pulldownListAdditionalCallback()
