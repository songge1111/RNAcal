from PyQt5.QtWidgets import (QDialog, QVBoxLayout, QHBoxLayout, QTableWidget, 
                             QTableWidgetItem, QPushButton, QScrollArea, 
                             QWidget, QMessageBox, QLabel, QDialogButtonBox,
                             QHeaderView)
from PyQt5.QtCore import Qt, QPoint, pyqtSignal
from PyQt5.QtGui import QFont
import re
import inspect
from functools import wraps

from place_holder_textedit import PlaceholderTextEdit
from configpath import prime5_termini_ini_path


class Prime5TerminiDialog(QDialog):
    termini5_changed = pyqtSignal()

    def error_handler(func):
        @wraps(func)
        def wrapper(self, *args, **kwargs):
            try:
                return func(self, *args, **kwargs)
            except Exception as e:
                self.showError(f"Error in {func.__name__}: {str(e)}")
        return wrapper

    def __init__(self, parent=None):
        try:
            super().__init__(parent)
            self.setWindowTitle("5' Termini Configuration")
            self.setGeometry(200, 100, 800, 600)
            self.initUI()
            self.load_data()
        except Exception as e:
            current_function = inspect.currentframe().f_code.co_name
            self.showError(f"Error in {current_function}: {str(e)}")

    @error_handler
    def showError(self, message, *args, **kwargs):
            error_dialog = QMessageBox()
            error_dialog.setIcon(QMessageBox.Critical)
            error_dialog.setText(message)
            error_dialog.setWindowTitle("Error")
            error_dialog.exec_()

    @error_handler    
    def initUI(self, *args, **kwargs):
        layout = QVBoxLayout(self)

        # 创建表格
        self.table = QTableWidget()
        self.table.setColumnCount(3)
        self.table.setHorizontalHeaderLabels(["Name", "Chemical Formula", "Mono Mass"])
        header = self.table.horizontalHeader()
        header.setSectionResizeMode(QHeaderView.ResizeToContents)
        header.setStretchLastSection(True)
        layout.addWidget(self.table)

        # 创建按钮
        button_layout = QHBoxLayout()
        self.add_button = QPushButton("Add")
        self.delete_button = QPushButton("Delete")
        self.save_button = QPushButton("Save")
        
        button_layout.addStretch()
        button_layout.addWidget(self.add_button)
        button_layout.addWidget(self.delete_button)
        button_layout.addWidget(self.save_button)
        button_layout.addStretch()

        layout.addLayout(button_layout)

        # 连接按钮信号
        self.add_button.clicked.connect(self.add_termini)
        self.delete_button.clicked.connect(self.delete_termini)
        self.save_button.clicked.connect(self.save_termini)

    @error_handler
    def load_data(self, *args, **kwargs):
        with open(prime5_termini_ini_path, 'r') as file:
            lines = file.readlines()
        
        for line in lines:
            if line.startswith('T'):
                parts = line.strip().split('=')[1].split('|')
                if len(parts) >= 3:
                    self.table.insertRow(self.table.rowCount())
                    self.table.setItem(self.table.rowCount()-1, 0, QTableWidgetItem(parts[0]))
                    self.table.setItem(self.table.rowCount()-1, 1, QTableWidgetItem(parts[1]))
                    self.table.setItem(self.table.rowCount()-1, 2, QTableWidgetItem(parts[2]))

    @error_handler
    def add_termini(self, *args, **kwargs):
        dialog = AddTerminiDialog(self)
        if dialog.exec_():
            values = dialog.get_values()
            self.table.insertRow(self.table.rowCount())
            for i, value in enumerate(values):
                self.table.setItem(self.table.rowCount()-1, i, QTableWidgetItem(value))
            self.setWindowTitle("5' Termini Configuration* (Unsaved Edit)")

    @error_handler
    def delete_termini(self, *args, **kwargs):
        current_row = self.table.currentRow()
        if current_row >= 0:
            msg_box = QMessageBox()
            msg_box.setIcon(QMessageBox.Question)
            msg_box.setText("Are you sure to delete this item?")
            msg_box.setWindowTitle("Confirm Deletion")
            msg_box.setStandardButtons(QMessageBox.Yes | QMessageBox.Cancel)
            msg_box.setDefaultButton(QMessageBox.Cancel)
            if msg_box.exec_() == QMessageBox.Yes:
                self.table.removeRow(current_row)
                self.setWindowTitle("5' Termini Configuration* (Unsaved Edit)")

    @error_handler
    def save_termini(self, *args, **kwargs):
        msg_box = QMessageBox()
        msg_box.setIcon(QMessageBox.Question)
        msg_box.setText("Are you sure to save this edit?")
        msg_box.setWindowTitle("Confirm Save")
        msg_box.setStandardButtons(QMessageBox.Yes | QMessageBox.Cancel)
        msg_box.setDefaultButton(QMessageBox.Cancel)
        if msg_box.exec_() == QMessageBox.Yes:
            with open(prime5_termini_ini_path, 'w') as file:
                file.write(f"@PRIME5_TERMINI_NUM={self.table.rowCount()}\n\n")
                for row in range(self.table.rowCount()):
                    name = self.table.item(row, 0).text()
                    formula = self.table.item(row, 1).text()
                    mass = self.table.item(row, 2).text()
                    file.write(f"T{row+1}={name}|{formula}|{mass}|\n")
            self.setWindowTitle("5' Termini Configuration")
            self.termini5_changed.emit()  # 发射信号


class AddTerminiDialog(QDialog):
    def error_handler(func):
        @wraps(func)
        def wrapper(self, *args, **kwargs):
            try:
                return func(self, *args, **kwargs)
            except Exception as e:
                self.showError(f"Error in {func.__name__}: {str(e)}")
        return wrapper

    def __init__(self, parent=None):
        try:
            super().__init__(parent)
            self.setWindowTitle("Add New 5' Termini")
            self.initUI()
        except Exception as e:
            current_function = inspect.currentframe().f_code.co_name
            self.showError(f"Error in {current_function}: {str(e)}")

    @error_handler
    def showError(self, message, *args, **kwargs):
        error_dialog = QMessageBox()
        error_dialog.setIcon(QMessageBox.Critical)
        error_dialog.setText(message)
        error_dialog.setWindowTitle("Error")
        error_dialog.exec_()

    @error_handler
    def initUI(self, *args, **kwargs):
        layout = QVBoxLayout(self)

        self.name_edit = PlaceholderTextEdit(placeholderText="Enter name")
        self.formula_edit = PlaceholderTextEdit(placeholderText="Enter chemical formula")
        self.mass_edit = PlaceholderTextEdit(placeholderText="Enter mono mass")

        for edit in [self.name_edit, self.formula_edit, self.mass_edit]:
            edit.setFixedHeight(30)
            
        layout.addWidget(QLabel("Name:"))
        layout.addWidget(self.name_edit)
        layout.addWidget(QLabel("Chemical Formula:"))
        layout.addWidget(self.formula_edit)
        layout.addWidget(QLabel("Mono Mass:"))
        layout.addWidget(self.mass_edit)

        button_box = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        button_box.accepted.connect(self.validate_and_accept)
        button_box.rejected.connect(self.reject)
        layout.addWidget(button_box)

    @error_handler
    def validate_and_accept(self, *args, **kwargs):
        name = self.name_edit.toPlainText()
        formula = self.formula_edit.toPlainText()
        mass = self.mass_edit.toPlainText()

        error_messages = []

        if not name:
            error_messages.append("Name cannot be empty.")

        elements = re.findall(r'([A-Z][a-z]*)(?:\(([+-]?\d+)\))?', formula)
        if not elements:
            error_messages.append("Invalid chemical formula. Format should be like C(10)H(12)N(5)O(7)P(1).")
        elif all(not count for _, count in elements):
            suggested_formula = ''.join(f"{element}(1)" for element, _ in elements)
            error_messages.append(f"Element counts are missing. Did you mean: {suggested_formula}?")

        try:
            float(mass)
        except ValueError:
            error_messages.append("Mass must be a number.")

        if error_messages:
            QMessageBox.warning(self, "Validation Error", "\n".join(error_messages))
        else:
            self.accept()

    @error_handler
    def get_values(self, *args, **kwargs):
        return [
            self.name_edit.toPlainText(),
            self.formula_edit.toPlainText(),
            self.mass_edit.toPlainText()
        ]