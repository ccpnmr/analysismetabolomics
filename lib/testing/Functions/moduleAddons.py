'''File to store useful functions for simulation-based modules'''

from ccpn.ui.gui.widgets.Button import Button
from ccpn.ui.gui.widgets.ButtonList import ButtonList
from ccpn.ui.gui.widgets.Label import Label
from ccpn.ui.gui.widgets.DoubleSpinbox import DoubleSpinbox
from ccpn._old_plugins.development.pluginAddons import _addRow, _addColumn, _addVerticalSpacer, _setWidth, _setWidgetProperties
from ccpn.util.Colour import hexToRgbRatio


columnWidths = [200, 150]


def _getValue(self, widget):
    # Get the current value of the widget:
    if isinstance(widget, str):
        value = widget
    if not isinstance(widget, Button) and not isinstance(widget, ButtonList):
        if hasattr(widget, 'get'):
            value = widget.get()
        elif hasattr(widget, 'isChecked'):
            value = widget.isChecked()
        elif hasattr(widget, 'value'):
            value = widget.value()
    return value

    def addLabelWidget(self, text, grid, location):
        labelWidget = Label(self.scrollAreaLayout, text=text.split('_')[0], grid=grid)
        _setWidgetProperties(labelWidget, _setWidth(columnWidths, grid))
        self.guiDict[location][f'{text}_label'] = labelWidget

    def addDoubleSpinboxWidget(self, value, decimals, step, grid, gridSpan, min, max, callback, label, location, sublocation=None):
        doubleSpinboxWidget = DoubleSpinbox(self.scrollAreaLayout, value=value, decimals=decimals, step=step, grid=grid,
                                            gridSpan=gridSpan, min=min, max=max)
        _setWidgetProperties(doubleSpinboxWidget, _setWidth(columnWidths, grid), hAlign='r')
        doubleSpinboxWidget.valueChanged.connect(callback)
        if not sublocation:
            self.settings[location][label] = self._getValue(doubleSpinboxWidget)
            self.guiDict[location][label] = doubleSpinboxWidget
        else:
            self.settings[location][sublocation][label] = self._getValue(doubleSpinboxWidget)
            self.guiDict[location][sublocation][label] = doubleSpinboxWidget
        return doubleSpinboxWidget

    def addButtonWidget(self, text, grid, callback, label, location):
        buttonWidget = Button(parent=self.scrollAreaLayout, text=text, grid=grid)
        _setWidgetProperties(buttonWidget, heightType='Minimum')
        buttonWidget.clicked.connect(callback)
        self.guiDict[location][label] = buttonWidget
        return buttonWidget

    def addInfiniteLineWidget(self, strip, values, callback, label):
        brush = hexToRgbRatio(self.simspec.spectrum.sliceColour) + (0.3,)
        lineWidget = strip._CcpnGLWidget.addInfiniteLine(values=values, colour=brush, movable=True, lineStyle='dashed',
                                                         lineWidth=2.0, obj=self.simspec.spectrum, orientation='v')
        lineWidget.valuesChanged.connect(callback)
        self.guiDict['TemporaryWidgets']['MultipletLines'][label] = (lineWidget, strip)
        return lineWidget