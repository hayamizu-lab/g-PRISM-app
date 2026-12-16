"""Helper so standalone explanatory GUI labels wrap cleanly."""

from PySide6.QtWidgets import QLabel, QSizePolicy


def wrap_label(label: QLabel) -> QLabel:
    """Allow a standalone explanatory *label* to wrap onto multiple lines.

    Use this only for explanatory sentences and notes (not for compact
    label + input rows or inline formulas that should stay on one line).

    Parameters
    ----------
    label : QLabel
        Explanatory label to wrap.

    Returns
    -------
    QLabel
        The same label, for call-site chaining.
    """
    label.setWordWrap(True)
    label.setMinimumWidth(1)
    label.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Preferred)
    return label
