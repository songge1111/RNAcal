from PyQt5.QtWidgets import (QDialog, QVBoxLayout, QHBoxLayout, QTableWidget, 
                             QTableWidgetItem, QPushButton, QScrollArea, 
                             QWidget, QMessageBox, QLabel, QDialogButtonBox,
                             QHeaderView)
from PyQt5.QtCore import Qt, pyqtSignal
from functools import wraps
import inspect
import re

from place_holder_textedit import PlaceholderTextEdit
from configpath import rna_residue_ini_path


class RNAResidueConfigDialog(QDialog):
    residues_changed = pyqtSignal()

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
            self.setWindowTitle("RNA Residue Configuration")
            self.resize(800, 400)
            self.initUI()
            self.load_data()
        except Exception as e:
            current_function = inspect.currentframe().f_code.co_name
            self.showError(f"Error in {current_function}: {str(e)}")

    def showError(self, message):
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
        self.table.setColumnCount(5)
        self.table.setHorizontalHeaderLabels(["Name", "Chemical Formula", "Mass", 
                                              "Neutral Base Formula", "Neutral Base Monomass"])
        # 根据列标题长度调整列宽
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
        self.add_button.clicked.connect(self.add_residue)
        self.delete_button.clicked.connect(self.delete_residue)
        self.save_button.clicked.connect(self.save_residues)

    @error_handler
    def load_data(self, *args, **kwargs):
        # 从 rna_residue.ini 文件加载数据
        with open(rna_residue_ini_path, 'r') as file:
            lines = file.readlines()
        
        for line in lines:
            if line.startswith('NT'):
                values = line.split('=')[1].strip().split('|')
                self.add_row_to_table(values)

    @error_handler
    def add_row_to_table(self, values, *args, **kwargs):
        row = self.table.rowCount()
        self.table.insertRow(row)
        for col, value in enumerate(values):
            item = QTableWidgetItem(value)
            self.table.setItem(row, col, item)

    @error_handler
    def add_residue(self, *args, **kwargs):
        dialog = AddRNAResidueDialog(self)
        if dialog.exec_():
            values = dialog.get_values()
            self.add_row_to_table(values)
            self.setWindowTitle("RNA Residue Configuration * (Unsaved Edit)")

    @error_handler
    def delete_residue(self, *args, **kwargs):
        current_row = self.table.currentRow()
        if current_row >= 0:
            reply = QMessageBox.question(self, 'Delete Confirmation', 
                                         "Are you sure to delete this item?",
                                         QMessageBox.Yes | QMessageBox.Cancel, 
                                         QMessageBox.Cancel)
            if reply == QMessageBox.Yes:
                self.table.removeRow(current_row)
                self.setWindowTitle("RNA Residue Configuration * (Unsaved Edit)")

    @error_handler
    def save_residues(self, *args, **kwargs):
        reply = QMessageBox.question(self, 'Save Confirmation', 
                                     "Are you sure to save this edit?",
                                     QMessageBox.Yes | QMessageBox.Cancel, 
                                     QMessageBox.Cancel)
        if reply == QMessageBox.Yes:
            # 保存到 rna_residue.ini 文件
            residues = []
            for row in range(self.table.rowCount()):
                values = [self.table.item(row, col).text() for col in range(self.table.columnCount())]
                residue = '|'.join(values)+'|'  # 末尾另加一个｜
                residues.append(residue)

            with open(rna_residue_ini_path, 'w') as f:
                f.write(f"@RESIDUE_NUM={len(residues)}\n\n")
                for i, residue in enumerate(residues, 1):
                    f.write(f"NT{i}={residue}\n")
            
            self.setWindowTitle("RNA Residue Configuration")
            # 保存完成后发射信号
            self.residues_changed.emit()


class AddRNAResidueDialog(QDialog):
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
            self.setWindowTitle("Add New RNA Residue")
            self.initUI()
        except Exception as e:
            current_function = inspect.currentframe().f_code.co_name
            self.showError(f"Error in {current_function}: {str(e)}")

    def showError(self, message):
        error_dialog = QMessageBox()
        error_dialog.setIcon(QMessageBox.Critical)
        error_dialog.setText(message)
        error_dialog.setWindowTitle("Error")
        error_dialog.exec_()
    
    @error_handler
    def initUI(self, *args, **kwargs):
        layout = QVBoxLayout(self)

        # 创建输入字段
        self.name_edit = PlaceholderTextEdit(placeholderText="Enter name")
        self.formula_edit = PlaceholderTextEdit(placeholderText="Enter chemical formula, e.g., C(10)H(12)N(5)O(7)P(1)")
        self.mass_edit = PlaceholderTextEdit(placeholderText="Enter mono mass")
        self.neutral_base_formula_edit = PlaceholderTextEdit(placeholderText="Enter neutral base formula, e.g. adenine (C(5)H(5)N(5)) for adenosine")
        self.neutral_base_mass_edit = PlaceholderTextEdit(placeholderText="Enter mono mass of neutral base formula")

        for edit in [self.name_edit, self.formula_edit, self.mass_edit, self.neutral_base_formula_edit, self.neutral_base_mass_edit]:
            edit.setFixedHeight(30)

        layout.addWidget(QLabel("Name:"))
        layout.addWidget(self.name_edit)
        layout.addWidget(QLabel("Chemical Formula:"))
        layout.addWidget(self.formula_edit)
        layout.addWidget(QLabel("Mass:"))
        layout.addWidget(self.mass_edit)
        layout.addWidget(QLabel("Neutral Base Formula:"))
        layout.addWidget(self.neutral_base_formula_edit)
        layout.addWidget(QLabel("Neutral Base Mass:"))
        layout.addWidget(self.neutral_base_mass_edit)

        # 创建按钮
        button_box = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        button_box.accepted.connect(self.validate_and_accept)
        button_box.rejected.connect(self.reject)
        layout.addWidget(button_box)

    @error_handler
    def validate_and_accept(self, *args, **kwargs):
        # 验证输入
        name = self.name_edit.toPlainText()
        formula = self.formula_edit.toPlainText()
        mass = self.mass_edit.toPlainText()
        neutral_base_formula = self.neutral_base_formula_edit.toPlainText()
        neutral_base_mass = self.neutral_base_mass_edit.toPlainText()

        error_messages = []

        if not name:
            error_messages.append("Name cannot be empty.")

        # 验证化学式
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
            self.mass_edit.toPlainText(),
            self.neutral_base_formula_edit.toPlainText(),
            self.neutral_base_mass_edit.toPlainText()
        ]