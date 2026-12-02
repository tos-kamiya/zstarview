"""Checkbox shared by search dialogs to keep the current view center."""
from __future__ import annotations

from PySide6.QtWidgets import QCheckBox, QWidget

from ..search.models import SearchViewCenterMode


class KeepViewCenterCheckBox(QCheckBox):
    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__("Do not change Alt/Az", parent)

    def view_center_mode(self) -> SearchViewCenterMode:
        if self.isChecked():
            return SearchViewCenterMode.CURRENT
        return SearchViewCenterMode.TARGET
