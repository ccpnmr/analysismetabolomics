'''File to store useful functions for simulation-based modules'''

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