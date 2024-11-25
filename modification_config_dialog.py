from PyQt5.QtWidgets import (QDialog, QTabWidget, QVBoxLayout, QHBoxLayout, 
                             QTableWidget, QTableWidgetItem, QPushButton, 
                             QScrollArea, QWidget, QMessageBox, QComboBox,
                             QLabel, QDialogButtonBox, QSizePolicy, QHeaderView,
                             QCheckBox)
from PyQt5.QtCore import Qt, pyqtSignal
import configparser
from functools import wraps
import inspect
import re

from place_holder_textedit import PlaceholderTextEdit
from configpath import rna_mod_ini_path, dna_mod_ini_path


class ModificationConfigDialog(QDialog):
    # 添加一个新的信号
    # 在Python中,定义在__init__方法内部的变量是实例变量,只属于特定的实例,不能被其他实例共享。
    # pyqtSignal()通常定义为类变量,以便所有实例可以共享同一个信号。
    # 当modification改变时,modification_changed信号被发出:
    # 1. 发送方(this class)调用self.modification_changed.emit()
    # 2. 接收方之前通过connect()方法连接到这个信号
    # 3. 信号发出后,接收方的相应槽函数会被异步调用。这意味着:
    #    a. 当modifications_changed信号被发出时,程序不会立即停下来等待槽函数执行完毕
    #    b. 相反,槽函数会被加入到Qt的事件循环中,在当前代码执行完毕后尽快执行
    #    c. 例如,如果主窗口连接了这个信号:
    #       main_window.modifications_changed.connect(main_window.update_modifications)
    #       当信号发出时,update_modifications()不会立即执行,而是在当前函数返回后执行
    # 这种异步机制有几个优点:
    # 1. 提高了程序的响应性,避免了长时间的阻塞操作
    # 2. 允许多个接收方独立地响应同一个信号,而不会相互干扰
    # 3. 发送方和接收方之间实现了解耦,增强了代码的模块化和可维护性
    modifications_changed = pyqtSignal()
    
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
            self.setWindowTitle("Modification Configuration")
            self.setWindowFlags(self.windowFlags() & ~Qt.WindowContextHelpButtonHint | Qt.WindowMinMaxButtonsHint)
            self.setWindowModality(Qt.NonModal)  # 设置为非模态
            self.resize(1500, 600)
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
        
        # 创建一个 QTabWidget
        self.tab_widget = QTabWidget()
        layout.addWidget(self.tab_widget)

        # 创建 RNA Modification tab
        self.rna_tab, self.rna_table, self.rna_add_button, \
            self.rna_delete_button, self.rna_save_button = self.create_modification_tab()
        self.tab_widget.addTab(self.rna_tab, "RNA Modification")
        
        # 创建 DNA Modification tab
        self.dna_tab, self.dna_table, self.dna_add_button, \
            self.dna_delete_button, self.dna_save_button = self.create_modification_tab()
        self.tab_widget.addTab(self.dna_tab, "DNA Modification")

        self.load_data(rna_mod_ini_path, self.rna_table)
        self.load_data(dna_mod_ini_path, self.dna_table)

    def create_modification_tab(self):
        tab = QWidget()
        layout = QVBoxLayout(tab)
        table = QTableWidget()
        table.setColumnCount(9)
        table.setHorizontalHeaderLabels(["Name", "Short Name", "Mod Type", "Site(s)", 
                                         "Moiety", "Formula", "Mono Mass", 
                                         "Average Mass", "MODOMICS Database ID"])
        header = table.horizontalHeader()
        header.setSectionResizeMode(QHeaderView.ResizeToContents)
        header.setStretchLastSection(True)
        layout.addWidget(table)

        button_layout = QHBoxLayout()
        add_button = QPushButton("Add")
        delete_button = QPushButton("Delete")
        save_button = QPushButton("Save")
        
        button_layout.addStretch()
        button_layout.addWidget(add_button)
        button_layout.addWidget(delete_button)
        button_layout.addWidget(save_button)
        button_layout.addStretch()

        layout.addLayout(button_layout)

        add_button.clicked.connect(lambda: self.add_modification(table))
        delete_button.clicked.connect(lambda: self.delete_modification(table))
        save_button.clicked.connect(lambda: self.save_modifications(table))

        return tab, table, add_button, delete_button, save_button

    @error_handler
    def load_data(self, mod_ini_path, table, *args, **kwargs):
        # 从 modification.ini 文件加载数据到table里面
        with open(mod_ini_path, 'r') as file:
            lines = file.readlines()
        
        # 遍历文件中的所有行
        for line in lines:
            # 检查行是否以'Name'开头（不区分大小写）
            if line.lower().startswith('name'):
                # 按制表符分割行内容
                values = line.strip().split('=')[1].split('\t')
                # values中的第一个值的格式是[name][short name]
                name_parts = values[0].strip('[]').split('][')
                name = name_parts[0]
                short_name = name_parts[1]
                values = [name, short_name] + values[1:]
                # 将分割后的值添加到表格中
                self.add_row_to_table(values, table)

    @error_handler
    def add_row_to_table(self, values, table, *args, **kwargs):
        try:
            if not isinstance(table, QTableWidget):
                raise TypeError("table 参数必须是 QTableWidget 类型")
            
            row = table.rowCount()
            table.insertRow(row)
            for col, value in enumerate(values):
                item = QTableWidgetItem(str(value))  # 确保值被转换为字符串
                table.setItem(row, col, item)
        except Exception as e:
            QMessageBox.critical(self, "错误", f"添加行时发生错误: {str(e)}")
            # 如果发生错误，删除可能部分添加的行
            # if isinstance(table, QTableWidget) and table.rowCount() > row:
            #     table.removeRow(row)

    @error_handler
    def add_modification(self, table, *args, **kwargs):
        dialog = AddModificationDialog(self)
        dialog.setWindowModality(Qt.NonModal)  # 设置为非模态
        dialog.show()  # 显示对话框
        dialog.data_ready.connect(lambda values: self.add_new_modification(table, values))

        # if dialog.exec_():
        #     values = dialog.get_values()
        #     self.add_row_to_table(values, table)
        #     self.setWindowTitle("Modification Configuration * (Unsaved Edit)")

    @error_handler
    def add_new_modification(self, table, values):
        self.add_row_to_table(values, table)
        self.setWindowTitle("Modification Configuration * (Unsaved Edit)")


    @error_handler
    def delete_modification(self, table, *args, **kwargs):
        current_row = table.currentRow()
        if current_row >= 0:
            reply = QMessageBox.question(self, 'Delete Confirmation', 
                                         "Are you sure to delete this item?",
                                         QMessageBox.Yes | QMessageBox.Cancel, 
                                         QMessageBox.Cancel)
            if reply == QMessageBox.Yes:
                table.removeRow(current_row)
                self.setWindowTitle("Modification Configuration * (Unsaved Edit)")

    @error_handler
    def save_modifications(self, table, *args, **kwargs):
        # 判断当前tab是RNA还是DNA tab
        current_tab = self.tab_widget.currentWidget()
        mod_ini_path = rna_mod_ini_path
        if current_tab == self.dna_tab:
            mod_ini_path = dna_mod_ini_path
        
        reply = QMessageBox.question(self, 'Save Confirmation', 
                                     "Are you sure to save this edit?",
                                     QMessageBox.Yes | QMessageBox.Cancel, 
                                     QMessageBox.Cancel)
        if reply == QMessageBox.Yes:
            # 保存到 modification.ini 文件
            modifications = []
            for row in range(table.rowCount()):
                values = [table.item(row, col).text() for col in range(table.columnCount())]
                values[0] = f"[{values[0]}][{values[1]}]"  # 合并第一、二个值并加上方括号
                values.pop(1)  # 删除原来的第二个值
                mod = '\t'.join(values)
                modifications.append(mod)

            with open(mod_ini_path, 'w', encoding='utf-8') as f:
                f.write(f"@MODIFICATION_NUM={len(modifications)}\n")
                # 写入注释
                f.write("\n# Name1=[name][short name]\tModType\tSite\tMoiety\tFormula\tMonoMass\tAverageMass\tMODOMICSDatabaseID\n")
                f.write("# ModType: NORMAL, Oligo 5-term, Oligo 3-term, RNA 5-term, RNA 3-term\n")
                f.write("#          Oligo 5-term: happens on the 5' termini of oligo; Oligo 3-term: happens on the 3' termini of oligo;\n")
                f.write("#          RNA 5-term: happens on the 5' termini of RNA, like cap0, cap1, cap2...; RNA 3-term: happens on the 3' termini of RNA.\n")
                f.write("# Site: The Site(s) on which a certain modification could happen.\n")
                f.write("#       The 'NORMAL' modification happens on the designated site(s).\n")
                f.write("#       The 'Oligo 5-term', 'Oligo 3-term', 'RNA 5-term', and 'RNA 3-term' modifications happens on all concrete NTs recorded in nucleotide.ini\n")
                f.write("# Moiety: base/ribose/phosphate/no. \n")
                f.write("#         If a ; saperate two moiety, it means THIS CERTAIN MODIFICATION happens on both moiety of the site.\n")
                f.write("#         'no' means a certain modification has no moiety to specify.\n")
                f.write("# MonoMass: mono mass of a certain modification.\n")
                f.write("# AverageMass: averate mass of a certain modification.\n")
                f.write("# Formula: eg.C(+1)H(+2), C(-1)H(-2), the element symbol should be followed by a parenthesis, and the number of atoms is written inside the parenthesis.\n")
                f.write("# MODOMICSDatabaseID: If a certain modification is not present in the modomics database and is an DNA modification, record this value as -1.\n")
                f.write("#                     This value is intended to verify the convenience of accessing the MODOMICS database.\n\n")

                for i, mod in enumerate(modifications, 1):
                    f.write(f"Name{i}={mod}\n")
            
            self.setWindowTitle("Modification Configuration")
            # 保存完成后发射信号
            self.modifications_changed.emit()


class AddModificationDialog(QDialog):

    data_ready = pyqtSignal(list)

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
            self.setWindowTitle("Add New Modification")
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
        self.short_name_edit = PlaceholderTextEdit(placeholderText="Enter short name")
        self.mod_type_combo = QComboBox()
        self.mod_type_combo.addItems(["NORMAL", "Oligo 5-term", "Oligo 3-term", "RNA 5-term", "RNA 3-term"])
        self.site_edit = PlaceholderTextEdit(placeholderText="Enter site(s), A/U/C/G,... in RNA_residues.ini, A/T/C/G,... in DNA_residues.ini")
        self.moiety_combo = QComboBox()
        self.moiety_combo.addItems(["base", "ribose", "phosphate", "no"])
        self.formula_edit = PlaceholderTextEdit(placeholderText="Enter formula, e.g., C(1)H(1), C(1)H(-1). The element number should be enclosed in a pair of parentheses.")
        self.mono_mass_edit = PlaceholderTextEdit(placeholderText="Enter mono mass")
        self.average_mass_edit = PlaceholderTextEdit(placeholderText="Enter average mass")
        self.modomics_id_edit = PlaceholderTextEdit(placeholderText="Enter MODOMICS Database ID, If the certain modification doesn't have one or is an DNA modification, enter '-1'.")

        for edit in [self.name_edit, self.short_name_edit, self.site_edit, 
                     self.formula_edit, self.mono_mass_edit, self.average_mass_edit, 
                     self.modomics_id_edit]:
            edit.setFixedHeight(30)

        layout.addWidget(QLabel("Name:"))
        layout.addWidget(self.name_edit)
        layout.addWidget(QLabel("Short Name:"))
        layout.addWidget(self.short_name_edit)
        layout.addWidget(QLabel("Mod Type:"))
        layout.addWidget(self.mod_type_combo)
        layout.addWidget(QLabel("Site(s):"))
        layout.addWidget(self.site_edit)
        layout.addWidget(QLabel("Moiety:"))
        layout.addWidget(self.moiety_combo)
        layout.addWidget(QLabel("Formula:"))
        layout.addWidget(self.formula_edit)
        layout.addWidget(QLabel("Mono Mass:"))
        layout.addWidget(self.mono_mass_edit)
        layout.addWidget(QLabel("Average Mass:"))
        layout.addWidget(self.average_mass_edit)
        layout.addWidget(QLabel("MODOMICS Database ID:"))
        layout.addWidget(self.modomics_id_edit)

        # 创建按钮
        button_box = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        button_box.accepted.connect(self.validate_and_accept)
        button_box.rejected.connect(self.close)  
        layout.addWidget(button_box)

        # button_box.rejected.connect(self.reject) 和 button_box.rejected.connect(self.close) 的区别:
        # 1. self.reject(): 这是QDialog的标准方法。它会关闭对话框并设置结果为Rejected。
        #    通常用于模态对话框，可以通过检查对话框的返回值来确定用户是否取消了操作。
        # 2. self.close(): 这只是简单地关闭窗口，不设置任何结果。
        #    对于非模态对话框或者不需要返回值的情况，使用close()可能更合适。
        # 在这里，使用reject()更合适，因为它明确表示用户取消了操作。

    @error_handler
    def validate_and_accept(self, *args, **kwargs):
        # 验证输入
        name = self.name_edit.toPlainText()
        short_name = self.short_name_edit.toPlainText()
        site = self.site_edit.toPlainText()
        formula = self.formula_edit.toPlainText()
        mono_mass = self.mono_mass_edit.toPlainText()
        average_mass = self.average_mass_edit.toPlainText()
        modomics_id = self.modomics_id_edit.toPlainText()

        if modomics_id == self.modomics_id_edit._placeholder_text or (not modomics_id):
            modomics_id = '-1'

        error_messages = []

        if '\t' in name or '\t' in short_name:
            error_messages.append("Name and Short Name cannot contain tabs.")

        # 这里需要添加检查 site 是否在 rna_residue.ini 中定义的逻辑
        # todo：不是字母不一定是非法字符，应该按照rna_residue.ini文件中定义的元素去判断element是否合法
        if not all(c in '()+-0123456789' or c.isalpha() for c in formula):
            error_messages.append("Invalid characters in Formula.")
        
        # 使用正则表达式从化学式中提取元素符号和对应的原子数
        # 正则表达式解释:
        # ([A-Z][a-z]*) 匹配一个大写字母后跟零个或多个小写字母，用于捕获元素符号
        # (\d*) 匹配零个或多个数字，用于捕获原子数
        # eg，对于化学式 "H2O"，这行代码会返回 [('H', '2'), ('O', '')]
        elements = re.findall(r'([A-Z][a-z]*)(?:\(([+-]?\d+)\))?', formula)
            
            # error_messages.append(f"The count {count} for element {element} should be enclosed in parentheses. For example: {element}({count})")
        
        if not elements:
            error_messages.append("Formula should contain at least one element. For example: C(1)H(1)")
        elif all(not count for _, count in elements):
            suggested_formula = ''.join(f"{element}(1)" for element, _ in elements)
            error_messages.append(f"Element counts are missing. Did you mean: {suggested_formula}?")

        try:
            float(mono_mass)
            float(average_mass)
        except ValueError:
            error_messages.append("Mono Mass and Average Mass must be numbers.")

        if not (modomics_id == '-1' or modomics_id.isdigit()):
            error_messages.append("Default -1. MODOMICS Database ID must be -1 or a positive integer.")

        if error_messages:
            QMessageBox.warning(self, "Validation Error", "\n".join(error_messages))
        else:
            # self.accept()
            values = self.get_values()
            self.data_ready.emit(values)  # 发送数据
            self.close()  # 关闭窗口

    @error_handler
    def get_values(self, *args, **kwargs):
        name = self.name_edit.toPlainText()
        short_name = self.short_name_edit.toPlainText()
        site = self.site_edit.toPlainText()
        formula = self.formula_edit.toPlainText()
        mono_mass = self.mono_mass_edit.toPlainText()
        average_mass = self.average_mass_edit.toPlainText()
        modomics_id = self.modomics_id_edit.toPlainText()

        if modomics_id == self.modomics_id_edit._placeholder_text or (not modomics_id):
            modomics_id = '-1'

        return [
            name,
            short_name,
            self.mod_type_combo.currentText(),
            site,
            self.moiety_combo.currentText(),
            formula,
            mono_mass,
            average_mass,
            modomics_id
        ]