"""One dialog for every pre-check a preparation runs, instead of a dialog per gap.

A check is a `Section`: what was found (already counted), how the run should treat it
(`choices`, a radio group) and, where there is something to go fix, a `fix` button that leaves
the dialog to open the tool that fixes it. Sections with nothing to report are not built, so
the dialog shows only the ones that hit; `ask_checks` returns the choices as plain keys, which
the caller turns into job parameters.

The same sections work in a modal, in a panel and in the workflow step editor: they carry text
and keys, no widgets (`extra` aside, for a section that needs its own controls).
"""
from __future__ import annotations

from dataclasses import dataclass, field

from PySide6.QtGui import Qt  # QtGui's Qt carries mightBeRichText
from PySide6.QtWidgets import (
    QDialog,
    QDialogButtonBox,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QRadioButton,
    QStyle,
    QVBoxLayout,
    QWidget,
)


@dataclass(frozen=True)
class Choice:
    key: str
    label: str
    hint: str = ""


@dataclass(frozen=True)
class Section:
    key: str
    headline: str  # what was found, counted and named: "3 receptors have no active search box"
    detail: str = ""
    choices: tuple[Choice, ...] = ()  # empty: the section only warns
    default: str = ""  # the choice selected when the dialog opens (the first one otherwise)
    fix: tuple[str, str] | None = None  # (button text, key) -> leave the dialog to go fix it
    extra: QWidget | None = field(default=None, compare=False)


class PrepCheckDialog(QDialog):
    """The pre-checks of one preparation, one section each."""

    def __init__(self, parent, title: str, sections: list[Section]) -> None:
        super().__init__(parent)
        self.setWindowTitle(title)
        self.setModal(True)
        self.fix = ""
        self._buttons: dict[str, dict[str, QRadioButton]] = {}
        self.sections = list(sections)
        # Wide enough for a sentence a line: narrower, every headline and detail wraps to three.
        self.setMinimumWidth(self.fontMetrics().averageCharWidth() * 90)
        layout = QVBoxLayout(self)
        for section in self.sections:
            layout.addWidget(self._section_box(section))
        bar = QDialogButtonBox(self)
        run = bar.addButton("Run", QDialogButtonBox.AcceptRole)  # the title says which run
        bar.addButton(QDialogButtonBox.Cancel)
        run.setDefault(True)
        bar.accepted.connect(self.accept)
        bar.rejected.connect(self.reject)
        layout.addWidget(bar)

    def _section_box(self, section: Section) -> QGroupBox:
        # The headline is a label, not the box title: a title is one plain line, and headlines
        # wrap, name receptors on a line of their own and may bold a cofactor code.
        # Every check is a warning, shown as a message box shows one: the icon beside the text.
        box = QGroupBox(self)
        row = QHBoxLayout(box)
        icon = QLabel(box)
        size = self.style().pixelMetric(QStyle.PM_MessageBoxIconSize, None, self)
        icon.setPixmap(self.style().standardIcon(QStyle.SP_MessageBoxWarning, None, self).pixmap(size))
        row.addWidget(icon, 0, Qt.AlignTop)
        form = QVBoxLayout()
        row.addLayout(form, 1)
        rich = Qt.mightBeRichText(section.headline)
        headline = QLabel(section.headline.replace("\n", "<br>") if rich else section.headline, box)
        headline.setTextFormat(Qt.RichText if rich else Qt.PlainText)
        headline.setWordWrap(True)
        font = headline.font()
        font.setBold(True)
        headline.setFont(font)
        form.addWidget(headline)
        if section.detail:
            detail = QLabel(section.detail, box)
            detail.setWordWrap(True)
            form.addWidget(detail)
        buttons: dict[str, QRadioButton] = {}
        for index, choice in enumerate(section.choices):
            button = QRadioButton(choice.label, box)
            button.setToolTip(choice.hint)
            button.setChecked(choice.key == section.default or (not section.default and index == 0))
            form.addWidget(button)
            buttons[choice.key] = button
        self._buttons[section.key] = buttons
        if section.extra is not None:
            section.extra.setParent(box)
            form.addWidget(section.extra)
        if section.fix is not None:
            text, key = section.fix
            fix = QDialogButtonBox(box)
            fix.addButton(text, QDialogButtonBox.ActionRole).clicked.connect(lambda _=False, k=key: self._go_fix(k))
            form.addWidget(fix)
        return box

    def _go_fix(self, key: str) -> None:
        self.fix = key
        self.reject()  # the run does not start: the user is off to fix what the check found

    def decisions(self) -> dict[str, str]:
        """{section key: chosen key} for the sections that offered a choice."""
        return {key: next((k for k, button in buttons.items() if button.isChecked()), "")
                for key, buttons in self._buttons.items() if buttons}


def ask_checks(parent, title: str, sections: list[Section]) -> tuple[bool, dict[str, str], str]:
    """Show the checks that hit: `(run it, decisions, fix asked for)`. No section: nothing to
    ask, so it runs."""
    if not sections:
        return True, {}, ""
    dialog = PrepCheckDialog(parent, title, sections)
    accepted = dialog.exec() == QDialog.Accepted
    dialog.deleteLater()  # a child of the panel: without this every run leaves one behind
    return accepted, dialog.decisions(), dialog.fix


__all__ = ["Choice", "PrepCheckDialog", "Section", "ask_checks"]
