# #########################################################################
# Copyright (c) , UChicago Argonne, LLC. All rights reserved.             #
#                                                                         #
# See LICENSE file.                                                       #
# #########################################################################
"""
Qt Instrument tab for APS 34-ID-E (aps_34ide).

cohere_ui/cohere_gui.py imports cohere_beamlines.<beamline>.beam_tabs and uses
InstrTab with this interface: name, conf_name, init(tabs, main_window),
load_tab(conf_map), clear_conf(), run_tab(), save_conf(), toggle_config().

Unlike aps_34idc/beam_tabs.py (hand-written widgets, SPEC file driver) this
tab builds its widgets from instr_schema.INSTR_FIELDS, so the Qt GUI, the
Jupyter GUI and the config verifier all use one field list. Metadata is parsed
from the scan folders under data_dir by calling the beamline Instrument's
parse_metadata(first_scan) with the driver values in config_instr, the same
way cohere_ui/jupyter_gui/tabs/instr.py does it.

Colour/saving rule (same as aps_34idc):
  blue  - value parsed from metadata; not written to config_instr
  black - value loaded from config_instr or typed/selected by the user;
          written to config_instr (overrides parsed metadata)
"""

import os
import ast
import inspect
from pathlib import Path
from PyQt6.QtCore import QUrl
from PyQt6.QtWidgets import (QWidget, QMessageBox, QFileDialog, QDialog, QFormLayout,
                             QVBoxLayout, QHBoxLayout, QLineEdit, QPushButton, QComboBox,
                             QLabel)
import cohere_core.utilities as ut
import cohere_core.utilities.config_verifier as ver
import cohere_beamlines.aps_34ide.instr_schema as instr_schema
import cohere_beamlines.aps_34ide.instrument as instr
import cohere_beamlines.aps_34ide.diffractometers as diff
import cohere_beamlines.aps_34ide as bl
from cohere_beamlines.common.instr import Instrument

STR_TYPES = ('str', 'text', 'dir', 'file', 'choice')


def msg_window(text):
    msg = QMessageBox()
    msg.setIcon(QMessageBox.Icon.Information)
    msg.setText(text)
    msg.setWindowTitle("Info")
    msg.exec()


def select_file(start_dir):
    start_dir = start_dir.replace(os.sep, '/')
    dialog = QFileDialog(None, 'select file', start_dir)
    dialog.setFileMode(QFileDialog.FileMode.ExistingFile)
    dialog.setSidebarUrls([QUrl.fromLocalFile(start_dir)])
    if dialog.exec() == QDialog.DialogCode.Accepted:
        return str(dialog.selectedFiles()[0]).replace(os.sep, '/')
    return None


def select_dir(start_dir):
    start_dir = start_dir.replace(os.sep, '/')
    dialog = QFileDialog(None, 'select dir', start_dir)
    dialog.setFileMode(QFileDialog.FileMode.Directory)
    dialog.setSidebarUrls([QUrl.fromLocalFile(start_dir)])
    if dialog.exec() == QDialog.DialogCode.Accepted:
        return str(dialog.selectedFiles()[0]).replace(os.sep, '/')
    return None


def detector_names():
    """Class-level .name attributes of the detectors defined in aps_34ide/detectors.py."""
    try:
        import cohere_beamlines.aps_34ide.detectors as dets
    except Exception:
        return []
    names = set()
    for _, cls in inspect.getmembers(dets, inspect.isclass):
        name = getattr(cls, 'name', None)
        if cls.__module__ == dets.__name__ and isinstance(name, str) and name:
            names.add(name)
    return sorted(names)


def instrument_class():
    """The Instrument subclass defined in aps_34ide/instrument.py."""
    for _, cls in inspect.getmembers(instr, inspect.isclass):
        if issubclass(cls, Instrument) and cls is not Instrument and cls.__module__ == instr.__name__:
            return cls
    return None


def format_value(value, ftype):
    if ftype in STR_TYPES:
        return str(value)           # keep spaces in paths
    return str(value).replace(" ", "")


def convert_text(text, ftype):
    """Convert widget text to the config value. Raises ValueError/SyntaxError on bad input."""
    if ftype in STR_TYPES:
        return text
    value = ast.literal_eval(text.replace(os.linesep, ''))
    if ftype == 'float' and isinstance(value, int) and not isinstance(value, bool):
        value = float(value)
    return value


class InstrTab(QWidget):
    def __init__(self, parent=None):
        super(InstrTab, self).__init__(parent)
        self.name = 'Instrument'
        self.conf_name = 'config_instr'

    # ------------------------------------------------------------------ setup
    def init(self, tabs, main_window):
        self.tabs = tabs
        self.main_win = main_window
        self.add_config = not self.scans_split()

        schema = instr_schema.get_config_schema()
        self.fields = {}        # key -> field definition (dict)
        self.widgets = {}       # key -> widget
        self.user_set = {}      # key -> True if value came from config or the user
        self.general_keys = [f['key'] for f in schema.get('general', [])]
        self.spec_keys = [f['key'] for f in schema.get('spec', [])]
        self.drivers = tuple(getattr(instr_schema, 'SPEC_DRIVERS', ()))

        tab_layout = QVBoxLayout()
        gen_layout = QFormLayout()
        for f in schema.get('general', []):
            gen_layout.addRow(self.label(f), self.make_widget(f))
        tab_layout.addLayout(gen_layout)

        self.spec_widget = QWidget()
        spec_layout = QFormLayout()
        spec_layout.addRow(QLabel('<b>parsed from scan metadata</b> (blue = parsed, black = override)'))
        for f in schema.get('spec', []):
            spec_layout.addRow(self.label(f), self.make_widget(f))
        self.spec_widget.setLayout(spec_layout)
        tab_layout.addWidget(self.spec_widget)
        if not self.add_config:
            self.spec_widget.hide()

        cmd_layout = QHBoxLayout()
        self.set_instr_conf_from_button = QPushButton("Load instr conf from")
        self.set_instr_conf_from_button.setStyleSheet("background-color:rgb(205,178,102)")
        self.save_instr_conf = QPushButton('save config', self)
        self.save_instr_conf.setStyleSheet("background-color:rgb(175,208,156)")
        cmd_layout.addWidget(self.set_instr_conf_from_button)
        cmd_layout.addWidget(self.save_instr_conf)
        tab_layout.addLayout(cmd_layout)
        tab_layout.addStretch()
        self.setLayout(tab_layout)

        self.save_instr_conf.clicked.connect(self.save_conf)
        self.set_instr_conf_from_button.clicked.connect(self.load_instr_conf)

    def scans_split(self):
        mw = self.main_win
        return mw.multipeak.isChecked() or mw.separate_scans.isChecked() or mw.separate_scan_ranges.isChecked()

    @staticmethod
    def label(f):
        text = f.get('label', f['key'])
        if f.get('unit'):
            text += f" ({f['unit']})"
        lbl = QLabel(text)
        if f.get('description'):
            lbl.setToolTip(f['description'])
        return lbl

    def make_widget(self, f):
        key, ftype = f['key'], f.get('type', 'str')
        if ftype in ('dir', 'file'):
            w = QPushButton()
            w.setStyleSheet("Text-align:left")
            w.clicked.connect(lambda _=False, k=key: self.select_path(k))
        elif ftype == 'choice':
            w = QComboBox()
            w.setEditable(True)
            choices = list(f.get('choices') or [])
            if not choices and f.get('auto_choices') == 'detector':
                choices = detector_names()
            w.addItems([''] + [str(c) for c in choices])
            w.activated.connect(lambda _=0, k=key: self.mark_user_set(k))
            w.lineEdit().textEdited.connect(lambda _='', k=key: self.mark_user_set(k))
        else:
            w = QLineEdit()
            if f.get('placeholder'):
                w.setPlaceholderText(f['placeholder'])
            w.textEdited.connect(lambda _='', k=key: self.mark_user_set(k))
        if f.get('description'):
            w.setToolTip(f['description'])
        self.fields[key] = f
        self.widgets[key] = w
        self.user_set[key] = False
        return w

    # --------------------------------------------------------- widget helpers
    def get_text(self, key):
        w = self.widgets[key]
        return (w.currentText() if isinstance(w, QComboBox) else w.text()).strip()

    def set_text(self, key, text, user_set):
        w = self.widgets[key]
        if isinstance(w, QComboBox):
            w.setCurrentText(text)
        else:
            w.setText(text)
        self.user_set[key] = user_set and len(text) > 0
        w.setStyleSheet(("Text-align:left;" if isinstance(w, QPushButton) else '') +
                        ('color: black' if user_set else 'color: blue'))

    def mark_user_set(self, key):
        self.user_set[key] = True
        w = self.widgets[key]
        w.setStyleSheet('color: black')

    def select_path(self, key):
        ftype = self.fields[key].get('type')
        if ftype == 'dir':
            path = select_dir(os.getcwd())
        else:
            start_dir = os.path.join(Path(bl.__file__).parents[0], 'detector_corrections')
            if not os.path.isdir(start_dir):
                start_dir = os.getcwd()
            path = select_file(start_dir)
        self.set_text(key, path if path is not None else '', True)
        if key in self.drivers:
            if self.add_config:
                self.parse_metadata(force=True)
            if self.main_win.is_exp_exists():
                self.save_conf()

    # ---------------------------------------------------------- GUI interface
    def run_tab(self):
        pass

    def toggle_config(self):
        if self.scans_split():
            # metadata differs between separately processed scans, do not keep one scan's values
            self.add_config = False
            self.clear_keys(self.spec_keys)
            self.spec_widget.hide()
        else:
            self.add_config = True
            self.spec_widget.show()
            self.parse_metadata()
        if self.main_win.loaded:
            self.save_conf()

    def load_tab(self, conf_map):
        keys = self.general_keys + (self.spec_keys if self.add_config else [])
        for key in keys:
            ftype = self.fields[key].get('type', 'str')
            if key not in conf_map:
                self.set_text(key, '', False)
                continue
            value = conf_map[key]
            if ftype == 'dir' and not os.path.isdir(str(value)):
                msg_window(f'The {key} directory {value} in config_instr does not exist')
            elif ftype == 'file' and not os.path.isfile(str(value)):
                msg_window(f'The {key} file {value} in config_instr does not exist')
            self.set_text(key, format_value(value, ftype), True)
        if self.add_config:
            # configured values win over parsed ones
            self.parse_metadata()

    def clear_keys(self, keys):
        for key in keys:
            self.set_text(key, '', False)

    def clear_conf(self):
        self.clear_keys(self.general_keys + self.spec_keys)

    def load_instr_conf(self):
        instr_file = select_file(os.getcwd())
        if instr_file is not None:
            self.load_tab(ut.read_config(instr_file))
        else:
            msg_window('please select valid instrument config file')

    def get_instr_config(self, lenient=False):
        """
        Returns dict of values that came from config or the user (black).
        With lenient=True values that do not convert are skipped instead of raising.
        """
        keys = self.general_keys + (self.spec_keys if self.add_config else [])
        conf_map = {}
        for key in keys:
            text = self.get_text(key)
            if not self.user_set[key] or len(text) == 0:
                continue
            try:
                conf_map[key] = convert_text(text, self.fields[key].get('type', 'str'))
            except (ValueError, SyntaxError):
                if not lenient:
                    raise ValueError(f'cannot read value "{text}" of {key}')
        return conf_map

    def parse_metadata(self, force=False):
        """
        Reads metadata of the first scan from data_dir and shows it in blue in fields
        that the user or config did not set. With force=True parsed values also
        replace earlier parsed (blue) values; black values are never replaced.
        """
        if not self.main_win.loaded and not self.main_win.is_exp_set():
            return
        scan = str(self.main_win.scan_widget.text()).strip()
        if len(scan) == 0:
            return
        for d in self.drivers:
            if len(self.get_text(d)) == 0:
                return
        try:
            first_scan = int(scan.split('-')[0].split(',')[0])
        except ValueError:
            msg_window(f'cannot parse metadata, scan {scan} is not valid')
            return
        instr_cls = instrument_class()
        if instr_cls is None:
            msg_window('no Instrument class found in aps_34ide.instrument')
            return
        config_instr = self.get_instr_config(lenient=True)
        for d in self.drivers:
            config_instr[d] = self.get_text(d)
        try:
            instrument = instr_cls(None, diff.Diffractometer(),
                                   {'config': {}, 'config_instr': config_instr})
            md = instrument.parse_metadata(first_scan)
        except Exception as e:
            msg_window(f'cannot parse metadata for scan {first_scan}: {e}')
            return
        if not md:
            return
        for key, value in md.items():
            if key not in self.widgets or self.user_set[key]:
                continue
            if key in self.spec_keys and not self.add_config:
                continue
            if force or len(self.get_text(key)) == 0:
                self.set_text(key, format_value(value, self.fields[key].get('type', 'str')), False)

    def save_conf(self):
        if not self.main_win.is_exp_exists():
            msg_window('the experiment does not exist, cannot save the config_instr file')
            return
        try:
            conf_map = self.get_instr_config()
        except ValueError as e:
            msg_window(str(e))
            return
        if len(conf_map) == 0:
            return

        if self.add_config and self.main_win.state == 'cloning':
            # reload parsed values for the cloned experiment
            for key in self.spec_keys:
                if not self.user_set[key]:
                    self.set_text(key, '', False)
            self.parse_metadata()

        er_msg = ver.verify_types(instr_schema.get_config_schema(), conf_map)
        if len(er_msg) > 0:
            msg_window(er_msg)
            if not self.main_win.no_verify:
                return
        ut.write_config(conf_map, ut.join(self.main_win.experiment_dir, 'conf', 'config_instr'))
