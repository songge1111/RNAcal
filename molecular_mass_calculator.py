from PySide6.QtWidgets import (QWidget, QVBoxLayout, QHBoxLayout, QPushButton,
                             QLabel, QMessageBox, QApplication)
from PySide6.QtCore import Qt
from place_holder_textedit import PlaceholderTextEdit
from RNA_utils_vcurrent import mono_molecular_mass_calculator, average_molecular_mass_calculator
from functools import wraps


class MolecularMassCalculator(QWidget):
    def error_handler(func):
        @wraps(func)
        def wrapper(self, *args, **kwargs):
            try:
                return func(self, *args, **kwargs)
            except Exception as e:
                self.showError(f"Error in {func.__name__}: {str(e)}")
        return wrapper
    
    def showError(self, message):
        error_dialog = QMessageBox()
        error_dialog.setIcon(QMessageBox.Critical)
        error_dialog.setText(message)
        error_dialog.setWindowTitle("Error")
        error_dialog.exec_()

    @error_handler
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Molecular Mass Calculator")
        self.setWindowFlags(Qt.Window)
        self.resize(400, 200)  # 设置初始窗口大小为200x200像素
        self.initUI()
    
    @error_handler
    def initUI(self, *args, **kwargs):
        layout = QVBoxLayout()
        # 为什么窗口中没有实际展示placeholdertextEdit的占位文字
        # 当点开molecular mass calculator窗口，焦点就在这个窗口上，这时焦点仿佛自动就在formula_input上，所以导致没有显示molecular mass calculator，请帮我解决。我希望点开这个窗口就能看到place holder文本
        self.formula_input = PlaceholderTextEdit(placeholderText="Enter molecular formula (e.g., H(2)O(1))")
        self.formula_input.setMaximumHeight(30)  # 限制文本框高度
        # self.formula_input.clearFocus()  # 清除焦点，确保占位符文本可见
        layout.addWidget(self.formula_input)

        self.calculate_button = QPushButton("Calculate")
        self.calculate_button.clicked.connect(self.calculate_mass)
        button_layout = QHBoxLayout()
        button_layout.addStretch()
        button_layout.addWidget(self.calculate_button)
        button_layout.addStretch()
        layout.addLayout(button_layout)

        self.mono_mass_label = QLabel("Mono Mass: ")
        layout.addWidget(self.mono_mass_label)

        self.average_mass_label = QLabel("Average Mass: ")
        layout.addWidget(self.average_mass_label)

        self.setLayout(layout)
    
    @error_handler
    def calculate_mass(self, *args, **kwargs):
        formula = self.formula_input.toPlainText()
        try:
            mono_mass = mono_molecular_mass_calculator(formula)
            average_mass = average_molecular_mass_calculator(formula)
            self.mono_mass_label.setText(f"Mono Mass: {mono_mass:.6f}")
            self.average_mass_label.setText(f"Average Mass: {average_mass:.6f}")
        except Exception as e:
            self.mono_mass_label.setText(f"Error: {str(e)}")
            self.average_mass_label.setText("")
    
    @error_handler
    def closeEvent(self, event, *args, **kwargs):
        # 当主窗口关闭时，这个窗口也会关闭
        event.accept()