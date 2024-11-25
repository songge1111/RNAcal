from PyQt5.QtWidgets import (QDialog, QTabWidget, QVBoxLayout, QHBoxLayout, 
                             QTableWidget, QTableWidgetItem, QPushButton, 
                             QScrollArea, QWidget, QMessageBox, QComboBox,
                             QLabel, QDialogButtonBox, QSizePolicy, QHeaderView,
                             QCheckBox)
from PyQt5.QtCore import Qt
import configparser
from functools import wraps
import inspect
from PyQt5.QtCore import Qt, pyqtSignal

from place_holder_textedit import PlaceholderTextEdit
from configpath import losstype_ini_path


class PeakConfigDialog(QDialog):
    peak_loss_changed = pyqtSignal()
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
            self.setWindowFlags(self.windowFlags() & ~Qt.WindowContextHelpButtonHint | Qt.WindowMinMaxButtonsHint)
            self.setWindowModality(Qt.NonModal)  # 设置为非模态

            self.setWindowTitle("Peak Configuration")
            # self.resize(1500, 600)
            self.setGeometry(50, 100, 1500, 600)  # 设置窗口位置和大小
            
            layout = QVBoxLayout(self)
            
            # 创建标签页
            self.tab_widget = QTabWidget()
            layout.addWidget(self.tab_widget)
            
            # 创建三个标签页
            self.create_tab("Parent Peak Loss", "parent peak loss")
            self.create_tab("Sequencing & Internal Ion Loss", "sequencing internal loss")
            self.create_tab("Low m/z Range Peaks", "low mz range peaks")
            
            self.setLayout(layout)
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
    def create_tab(self, title, section, *args, **kwargs):
        tab = QWidget()
        layout = QVBoxLayout(tab)
        
        # 创建表格
        table = QTableWidget()
        table.setMinimumSize(1500, 450)  # 16:9 比例
        
        # 设置列宽以适应长列名
        header = table.horizontalHeader()
        header.setSectionResizeMode(QHeaderView.ResizeToContents)
        header.setStretchLastSection(True)
        
        # 设置列
        columns = ["Main Seq Type", "Main Name", "Main Neutral Formula", "Main Charge", 
                   "Main Ion Mode", "Main Neutral Mass", "Loss Seq Type", "Loss Ion Mode", 
                   "Loss Name", "Loss Neutral Formula", "Loss Charge", "Loss Num", "Loss Ion Mass"]
        table.setColumnCount(len(columns))
        table.setHorizontalHeaderLabels(columns)
        table.verticalHeader().setVisible(True)
        
        # 从配置文件加载数据
        self.load_data(table, section)
        
        # 创建滚动区域
        # scroll_area = QScrollArea()
        # scroll_area.setWidget(table)
        # scroll_area.setWidgetResizable(True)
        layout.addWidget(table)
        
        # 创建按钮
        button_layout = QHBoxLayout()
        add_button = QPushButton("Add")
        delete_button = QPushButton("Delete")
        save_button = QPushButton("Save")
        # 设置按钮的大小策略
        for button in [add_button, delete_button, save_button]:
            button.setSizePolicy(QSizePolicy.Fixed, QSizePolicy.Fixed)
        
        add_button.clicked.connect(lambda: self.add_item(table, section))
        delete_button.clicked.connect(lambda: self.delete_item(table))
        save_button.clicked.connect(lambda: self.save_data(table, section))

        self.unsaved_changes = False
        table.itemChanged.connect(self.mark_unsaved_changes)
        add_button.clicked.connect(self.mark_unsaved_changes)
        delete_button.clicked.connect(self.mark_unsaved_changes)
        
        # 添加弹性空间
        button_layout.addStretch()
        button_layout.addWidget(add_button)
        button_layout.addWidget(delete_button)
        button_layout.addWidget(save_button)
        button_layout.addStretch()
        
        layout.addLayout(button_layout)
        
        self.tab_widget.addTab(tab, title)
    
    @error_handler
    def mark_unsaved_changes(self, *args, **kwargs):
        self.unsaved_changes = True
        self.setWindowTitle("Peak Configuration * (Unsaved Changes)")
    
    @error_handler
    def load_data(self, table, section, *args, **kwargs):
        config = configparser.ConfigParser()
        # 在Python中使用相对路径的规则:
        # 1. 相对路径是相对于当前脚本文件的位置
        # 2. './' 表示当前目录, '../' 表示上一级目录
        # 3. 使用 os.path.join() 可以更安全地构建路径
        # 4. 使用 __file__ 可以获取当前脚本的路径

        # 假设 configfiles 目录与当前脚本在同一目录下
        config.read(losstype_ini_path)
        # configparser 默认会忽略 ini 文件中以 # 开头的注释行
        # 如果需要保留注释，可以使用 ConfigParser 的 comment_prefixes 参数
        # 例如：config = configparser.ConfigParser(comment_prefixes='/', allow_no_value=True)
        # 然后使用 config.read('losstype_vcurrent.ini')
        if section in config:
            for key, value in config[section].items():
                # 获取当前表格的行数
                row = table.rowCount()
                # 在表格末尾插入一个新行
                table.insertRow(row)
                main_part, loss_part = value.split('|')
                
                # 处理main部分
                main_values = main_part.split(',')
                for col, v in enumerate(main_values):
                    item = QTableWidgetItem(v)
                    table.setItem(row, col, item)
                
                # 处理loss部分
                loss_seq_type, loss_data = loss_part.split(':')
                loss_ion_mode = loss_seq_type.split(',')[1]
                loss_kinds = loss_data.split(';')
                loss_kind_num = len(loss_kinds)
                
                # 设置Loss Seq Type和Loss Ion Mode
                table.setItem(row, 6, QTableWidgetItem(loss_seq_type.split(',')[0]))
                table.setItem(row, 7, QTableWidgetItem(loss_ion_mode))
                
                # 处理每种loss
                loss_info = [[] for _ in range(5)]  # 对应Loss Name, Loss Neutral Formula, Loss Charge, Loss Num, Loss Ion Mass
                for loss in loss_kinds:
                    loss_values = loss.split(',')
                    for i, v in enumerate(loss_values):
                        loss_info[i].append(v)
                
                # 将loss信息写入表格
                for col, info in enumerate(loss_info, start=8):
                    item = QTableWidgetItem(';'.join(info))
                    table.setItem(row, col, item)
    
    @error_handler
    def add_item(self, table, section, *args, **kwargs):
        dialog = AddItemDialog(self, table.columnCount(), section)
        dialog.setWindowModality(Qt.NonModal)  # 设置为非模态
        dialog.show()  # 显示对话框
        dialog.data_ready.connect(lambda data: self.add_item_to_table(table, data))
        # if dialog.exec_():
        #     new_data = dialog.get_data()
        #     row = table.rowCount()
        #     table.insertRow(row)
        #     for col, value in enumerate(new_data):
        #         item = QTableWidgetItem(value)
        #         table.setItem(row, col, item)
    
    @error_handler
    def add_item_to_table(self, table, new_data):
        row = table.rowCount()
        table.insertRow(row)
        for col, value in enumerate(new_data):
            item = QTableWidgetItem(value)
            table.setItem(row, col, item)
        self.mark_unsaved_changes()
    
    @error_handler
    def delete_item(self, table, *args, **kwargs):
        #todo: 增加对话框，以防止用户误删
        #todo：检查是否save后才起作用
        selected_rows = set(index.row() for index in table.selectedIndexes())
        if not selected_rows:
            return  # 如果没有选中的行,直接返回

        # 创建确认对话框
        confirm_dialog = QMessageBox(self)
        confirm_dialog.setWindowTitle("Confirm Deletion")
        confirm_dialog.setText("Are you sure to delete this item?")
        confirm_dialog.setStandardButtons(QMessageBox.Yes | QMessageBox.Cancel)
        confirm_dialog.setDefaultButton(QMessageBox.Cancel)  # 设置默认按钮为Cancel
        
        # 设置对话框的大小
        confirm_dialog.setFixedSize(250, 100)  # 您可以根据需要调整这个大小

        # 显示对话框并获取用户响应
        response = confirm_dialog.exec_()

        # 如果用户点击Yes,则执行删除操作
        if response == QMessageBox.Yes:
            for row in sorted(selected_rows, reverse=True):
                table.removeRow(row)

    @error_handler
    def save_data(self, table, section, *args, **kwargs):
        # 创建确认对话框
        confirm_dialog = QMessageBox(self)
        confirm_dialog.setWindowTitle("Save Confirm")
        confirm_dialog.setText("Are you sure to save this edit?")
        confirm_dialog.setStandardButtons(QMessageBox.Yes | QMessageBox.Cancel)
        confirm_dialog.setDefaultButton(QMessageBox.Cancel)  # 设置默认按钮为Cancel
        
        # 设置按钮居中对齐
        confirm_dialog.setStyleSheet("QDialogButtonBox { alignment: center; }")
        
        # 显示对话框并获取用户响应
        response = confirm_dialog.exec_()

        # 如果用户点击Yes,则执行保存操作
        if response == QMessageBox.Yes:
            config = configparser.ConfigParser()
            config.read(losstype_ini_path)
            if section in config:
                config.remove_section(section)
                config.add_section(section)
            
            for row in range(table.rowCount()):
                key = f"s{row+1}"
                values = [table.item(row, col).text() for col in range(table.columnCount())]
                main_part = ','.join(values[:6])
                loss_values = values[8:]
                loss_lists = [[] for _ in range(5)]
                for i, value in enumerate(loss_values):
                    loss_lists[i % 5].extend(value.split(';'))
                n = len(loss_lists[0])
                loss_strings = [','.join([lst[i] for lst in loss_lists if i < len(lst)]) for i in range(n)]
                loss_part = ':'.join([','.join(values[6:8])] + [';'.join(loss_strings)])
                config[section][key] = f"{main_part}|{loss_part}"
                
            with open(losstype_ini_path, 'w') as in_f:
                sections_order = ['parent peak loss', 'sequencing internal loss', 'low mz range peaks']
                for section in sections_order:
                    if section in config.sections():
                        in_f.write(f"[{section}]\n")
                        in_f.write("# iontype=mainseqtype,mainname,mainneutralformula,maincharge,mainionmode,mainneutralmass|\n")
                        in_f.write("# lossseqtype,lossionmode:\n")
                        in_f.write("# lossname,lossnutralformula,losscharge,lossnum,lossionmass;lossname1,lossnutralformula1,losscharge1,lossnum1,lossionmass1;\n")
                        for key, value in config[section].items():
                            in_f.write(f"{key} = {value}\n")
                        in_f.write("\n")
            
            # 修改窗口标题
            current_title = self.windowTitle()
            if current_title.endswith("* (Unsaved Changes)"):
                new_title = current_title.replace("* (Unsaved Changes)", "")
                self.setWindowTitle(new_title)
                # 保存完成后发射信号
                self.peak_loss_changed.emit()


class AddItemDialog(QDialog):
    data_ready = pyqtSignal(list)

    def error_handler(func):
        @wraps(func)
        def wrapper(self, *args, **kwargs):
            try:
                return func(self, *args, **kwargs)
            except Exception as e:
                self.showError(f"Error in {func.__name__}: {str(e)}")
        return wrapper
    
    def __init__(self, parent=None, column_count=0, section=None):
        try: 
            super().__init__(parent)
            self.setWindowTitle("Add New Item")
            self.setWindowModality(Qt.NonModal)  # 设置为非模态
            self.resize(400, 700)  # 稍微增加高度以适应新的控件
            
            main_layout = QVBoxLayout(self)

            # 创建滚动区域
            scroll_area = QScrollArea()
            scroll_area.setWidgetResizable(True)
            main_layout.addWidget(scroll_area)
            
            # 创建一个容器widget来包含所有输入控件
            container = QWidget()
            scroll_area.setWidget(container)
            layout = QVBoxLayout(container)
            
            self.inputs = []
            columns = ["Main Seq Type", "Main Name", "Main Neutral Formula", "Main Charge", 
                    "Main Ion Mode", "Main Neutral Mass", "Loss Seq Type", "Loss Ion Mode", 
                    "Loss Name", "Loss Neutral Formula", "Loss Charge", "Loss Num",
                    "Loss Ion Mass"]
            # 本来想再Loss Ion Mode之后增加一个"Loss Serial Num"的项。但是最后决定不增加冗余信息故放弃。
            input_examples = ["AUCG...", "", "C2H5O1", "2", 
                            "", "", "", "", 
                            "", "C2H5O1", "0, 1, 2,... (0 means neutral loss)", "1 or 2,... (a value >= 1)",
                            ""]

            # 添加Is Main Info和Is Loss Info控件
            self.is_main_info = QCheckBox("Is Main Info")
            self.is_loss_info = QCheckBox("Is Loss Info")
            layout.addWidget(self.is_main_info)
            layout.addWidget(self.is_loss_info)

            # 根据section设置默认值
            if section == "parent peak loss" or section == "sequencing internal loss":
                self.is_main_info.setChecked(False)
                self.is_loss_info.setChecked(True)
            elif section == "low mz range peaks":
                self.is_main_info.setChecked(True)
                self.is_loss_info.setChecked(False)

            for i in range(column_count):
                if columns[i] in ["Main Seq Type", "Loss Seq Type"]:
                    input_widget = QComboBox()
                    input_widget.addItems(["RNA", "DNA"])
                    input_widget.setCurrentText("RNA")  # 设置默认值
                elif columns[i] in ["Main Ion Mode", "Loss Ion Mode"]:
                    input_widget = QComboBox()
                    input_widget.addItems(["+", "-"])
                    input_widget.setCurrentText("-")  # 设置默认值
                else:
                    if columns[i] == "Loss Name":
                        layout.addWidget(QLabel("If there are multiple loss series, please split them with a semicolon ';' in the fields below."))
                
                    input_widget = PlaceholderTextEdit(placeholderText=f"Enter {columns[i]}... " + \
                                                        (f", e.g., {input_examples[i]}" if input_examples[i] else ""))
                    input_widget.setMaximumHeight(30)  # 限制文本框高度
                
                layout.addWidget(QLabel(columns[i]))
                layout.addWidget(input_widget)
                self.inputs.append(input_widget)
            
            buttons = QDialogButtonBox()
            ok_button = buttons.addButton(QDialogButtonBox.Ok)
            cancel_button = buttons.addButton(QDialogButtonBox.Cancel)
            buttons.setCenterButtons(True)
            buttons.accepted.connect(self.validate_and_accept)
            buttons.rejected.connect(self.close)
            main_layout.addWidget(buttons)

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
    def validate_and_accept(self, *args, **kwargs):
        if self.validate_input():
            data = self.get_data()
            self.data_ready.emit(data)
            self.close()
    

    @error_handler
    def validate_input(self, *args, **kwargs):
        # 检查Main相关信息
        if self.is_main_info.isChecked():
            main_neutral_formula = self.inputs[2].toPlainText()
            if not self.validate_formula(main_neutral_formula):
                QMessageBox.warning(self, "Wrong Input", f"The 'Main Neutral Formula': {main_neutral_formula} is incorrectly formatted. Please use the format where letters are followed by numbers, such as C3H5.")
                return
            
            # 检查Main Charge
            main_charge = self.inputs[3].toPlainText()
            if not main_charge.isdigit() or int(main_charge) < 0:
                QMessageBox.warning(self, "Wrong Input", "'Main Charge' must be 0 or a positive integer.")
                return

            # 检查Main Ion Mass
            main_ion_mass = self.inputs[5].toPlainText()
            if not self.validate_number(main_ion_mass):
                QMessageBox.warning(self, "Wrong Input", "'Main Ion Mass' must be a float number, an integer, or 0.")
                return

        # 检查Loss相关信息
        if self.is_loss_info.isChecked():
            loss_values_counts = [len(self.inputs[i].toPlainText().split(';')) for i in range(8, len(self.inputs))]
            if len(set(loss_values_counts)) != 1:
                QMessageBox.warning(self, "Wrong Input", "Please ensure that the number of entries for 'Loss name', 'Loss neutral formula', 'Loss charge', 'Loss num', and 'Loss ion mass' are consistent. Separate multiple values with a semicolon ';'.")
                return
            
            # 检查Loss Neutral Formula
            loss_neutral_formulas = self.inputs[9].toPlainText().split(';')
            for formula in loss_neutral_formulas:
                if not self.validate_formula(formula):
                    QMessageBox.warning(self, "Wrong Input", f"The 'Loss Neutral Formula': {formula} is incorrectly formatted. Please use the format where letters are followed by numbers, such as C3H5.")
                    return
            
            # 检查Loss Charge
            loss_charges = self.inputs[10].toPlainText().split(';')
            for charge in loss_charges:
                if not charge.isdigit() or int(charge) < 0:
                    QMessageBox.warning(self, "Wrong Input", "'Loss Charge' must be 0 or a positive integer.")
                    return

            # 检查Loss Ion Mass
            loss_ion_masses = self.inputs[12].toPlainText().split(';')
            for mass in loss_ion_masses:
                if not self.validate_number(mass):
                    QMessageBox.warning(self, "Wrong Input", f"'Loss Ion Mass': {mass} must be a floating-point number, an integer, or 0.")
                    return

        # self.accept()
        return True
    
    @error_handler
    def validate_formula(self, formula, *args, **kwargs):
        import re
        pattern = r'^([A-Z][a-z]?\d*)+$'
        return re.match(pattern, formula) is not None
    
    @error_handler
    def validate_number(self, number, *args, **kwargs):
        try:
            float(number)
            return True
        except ValueError:
            return False
    
    @error_handler
    def get_data(self, *args, **kwargs):
        data = []
        for i, input_widget in enumerate(self.inputs):
            if i < 6:  # Main Info
                if self.is_main_info.isChecked():
                    data.append(input_widget.currentText() if isinstance(input_widget, QComboBox) else input_widget.toPlainText())
                else:
                    data.append("")
            else:  # Loss Info
                if self.is_loss_info.isChecked():
                    data.append(input_widget.currentText() if isinstance(input_widget, QComboBox) else input_widget.toPlainText())
                else:
                    data.append("")
        return data
