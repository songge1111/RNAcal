import sys
import os
from PyQt5.QtWidgets import (QApplication, QMainWindow, QWidget,
                            QVBoxLayout, QHBoxLayout, QLabel,
                            QLineEdit, QComboBox, QPushButton,
                            QTextEdit, QAction, QSizePolicy, QGridLayout,
                            QScrollArea, QMessageBox, QCheckBox,
                            QFileDialog, QSpinBox, QToolBar,
                            QTableWidget, QTableWidgetItem, QMenu,
                            QGroupBox)
from PyQt5.QtCore import Qt, QSize, pyqtSignal, QSizeF, QTimer, pyqtSlot
from PyQt5.QtGui import (QIcon, QTextDocument, QTextCursor, 
                         QTextTableFormat, QTextLength,
                        QTextCharFormat, QTextTableCellFormat,
                        QFont)
from PyQt5.QtPrintSupport import QPrintDialog, QPrinter, QPrintPreviewDialog
import csv
import xlsxwriter
import inspect
from functools import wraps

import RNA_utils_vcurrent as rnautil
from peak_config_dialog import PeakConfigDialog
from place_holder_textedit import PlaceholderTextEdit
from modification_config_dialog import ModificationConfigDialog
from RNAresidue_config_dialog import RNAResidueConfigDialog
from prime5termini_config_dialog import Prime5TerminiDialog
from prime3termini_config_dialog import Prime3TerminiDialog
from molecular_mass_calculator import MolecularMassCalculator
from isotope_distribution_modeler import IsotopeDistributionModeler

from manual_dialog import ManualDialog
from configpath import rna_mod_ini_path, dna_mod_ini_path, icon_path, prime5_termini_ini_path, prime3_termini_ini_path

import traceback

def exception_hook(exctype, value, tb):
    error_msg = ''.join(traceback.format_exception(exctype, value, tb))
    print(f"An error occurred: {error_msg}")
    with open('error_log.txt', 'w') as f:
        f.write(error_msg)
    sys.exit(1)

sys.excepthook = exception_hook


class CustomPrintPreviewDialog(QPrintPreviewDialog):
    fontSizeChanged = pyqtSignal(int)
    zoomChanged = pyqtSignal(int)

    def __init__(self, printer, parent=None):
        super().__init__(printer, parent)
        self.font_size = 6  # 默认字体大小
        self.zoom = 100  # 默认缩放比例
        self.setup_ui()

    def setup_ui(self):
        # 创建字体大小调整控件
        font_size_layout = QHBoxLayout()
        font_size_label = QLabel("Font Size:")
        self.font_size_spinbox = QSpinBox()
        self.font_size_spinbox.setRange(1, 72)  # 设置字体大小范围
        self.font_size_spinbox.setValue(self.font_size)
        self.font_size_spinbox.valueChanged.connect(self.update_font_size)
        
        font_size_layout.addWidget(font_size_label)
        font_size_layout.addWidget(self.font_size_spinbox)
        
        # 创建缩放控件
        zoom_layout = QHBoxLayout()
        zoom_label = QLabel("Zoom:")
        self.zoom_spinbox = QSpinBox()
        self.zoom_spinbox.setRange(10, 400)  # 设置缩放范围 10% - 400%
        self.zoom_spinbox.setValue(self.zoom)
        self.zoom_spinbox.setSuffix("%")
        self.zoom_spinbox.valueChanged.connect(self.update_zoom)
        
        zoom_layout.addWidget(zoom_label)
        zoom_layout.addWidget(self.zoom_spinbox)

        toolbar = self.findChild(QToolBar)
        if toolbar:
            toolbar.addSeparator()
            font_size_widget = QWidget()
            font_size_widget.setLayout(font_size_layout)
            toolbar.addWidget(font_size_widget)
            
            toolbar.addSeparator()
            zoom_widget = QWidget()
            zoom_widget.setLayout(zoom_layout)
            toolbar.addWidget(zoom_widget)

    def update_font_size(self, size):
        self.font_size = size
        self.fontSizeChanged.emit(size)  # 发出信号
    
    def update_zoom(self, zoom):
        self.zoom = zoom
        self.zoomChanged.emit(zoom)


class ResizableTextEdit(QTextEdit):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        # self.setMinimumSize(20, 10)  # 设置最小尺寸
        # self.setMinimumHeight(10)  # 设置最小高度

    def sizeHint(self):
        # 返回一个建议的尺寸，高度是宽度的1.5倍
        width = self.width()
        return QSize(width, int(width * 0.15))


class ModificationTextEdit(ResizableTextEdit):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        # self.setMinimumSize(200, 50)  # 设置不同的最小尺寸

    def sizeHint(self):
        # 返回一个建议的尺寸，高度是宽度的0.5倍
        width = self.width()
        return QSize(width, int(width * 0.1))


class RNACalculator(QMainWindow):
    # 为了使这个方法在整个类中都可用，创建了一个通用的错误处理装饰器
    def error_handler(func):
        @wraps(func)
        def wrapper(self, *args, **kwargs):
            try:
                return func(self, *args, **kwargs)
            except Exception as e:
                self.showError(f"Error in {func.__name__}: {str(e)}")
        return wrapper
    
    def __init__(self):
        super().__init__()
        self.print_font_size = 6  # 默认打印字体大小
        self.zoom = 100  # 默认缩放比例
        try:
            self.initUI()
            self.modification_config_dialog = None
            self.peak_config_dialog = None
            self.residue_config_dialog = None
            self.termini_config_dialog = None
        except Exception as e:
            current_function = inspect.currentframe().f_code.co_name
            self.show_critical_error(f"Error in {current_function}: {str(e)}")

    @error_handler
    def initUI(self, *args, **kwargs):
        self.setWindowTitle('RNA Mass Calculator')
        self.setGeometry(100, 100, 1200, 1000)
        # self.setStyleSheet("background-color: #F5F5F5;")  # 设置浅灰色背景，F5F5F5
        # 设置应用程序图标
        
        self.setWindowIcon(QIcon(icon_path))  # 设置应用程序图标

        central_widget = QWidget()
        self.setCentralWidget(central_widget)
        main_layout = QVBoxLayout(central_widget)
        
        # 创建滚动区域
        scroll_area = QScrollArea()
        scroll_area.setWidgetResizable(True)
        scroll_content = QWidget()
        scroll_layout = QVBoxLayout(scroll_content)

        # 创建输入区域
        input_widget = QWidget()
        input_layout = QGridLayout(input_widget)
        # input_layout.setFieldGrowthPolicy(QFormLayout.ExpandingFieldsGrow)
        
        # 添加 Task Name 输入
        input_layout.addWidget(QLabel('Task Name:'), 0, 0)
        self.task_name_input = PlaceholderTextEdit(placeholderText="Input your Task Name here,  If you don't have one,  leave it alone.")
        self.task_name_input.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
        self.task_name_input.setMinimumHeight(30)
        self.task_name_input.setMaximumHeight(30)
        input_layout.addWidget(self.task_name_input, 0, 1)

        # Sequence Type选择
        input_layout.addWidget(QLabel('Sequence Type:'), 1, 0)
        self.seq_type_combo = QComboBox()
        self.seq_type_combo.addItems(['RNA', 'DNA'])
        self.seq_type_combo.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
        self.seq_type_combo.currentTextChanged.connect(lambda: self.load_modifications_into_UI(self.seq_type_combo.currentText()))
        input_layout.addWidget(self.seq_type_combo, 1, 1)

        # RNA序列输入
        input_layout.addWidget(QLabel('Sequence:'), 2, 0, Qt.AlignTop)
        self.seq_input = ResizableTextEdit()
        self.seq_input.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)
        input_layout.addWidget(self.seq_input, 2, 1)

        # 5'端和3'端基团选择
        prime_widget = QWidget()
        prime_layout = QHBoxLayout(prime_widget)
        prime_layout.setContentsMargins(0, 0, 0, 0)
        self.prime5_combo = QComboBox()
        prime5_names = rnautil.get_termini_info_ls(termini=5)
        self.prime5_combo.addItems(prime5_names)
        # self.prime5_combo.addItems(['OH', 'P', 'cap0', 'cap1', 'cap2'])
        self.prime3_combo = QComboBox()
        prime3_names = rnautil.get_termini_info_ls(termini=3)
        self.prime3_combo.addItems(prime3_names)
        # self.prime3_combo.addItems(['OH', 'P', 'cP'])
        prime_layout.addWidget(QLabel("5' termini:"))
        prime_layout.addWidget(self.prime5_combo)
        prime_layout.addWidget(QLabel("3' termini:"))
        prime_layout.addWidget(self.prime3_combo)
        prime_layout.addStretch()
        input_layout.addWidget(QLabel('Termini:'), 3, 0)
        input_layout.addWidget(prime_widget, 3, 1)

        # 修饰信息输入
        input_layout.addWidget(QLabel('Modification:'), 4, 0)
        self.mod_input = PlaceholderTextEdit(placeholderText="Enter modification(site) here..., seperate multiple mods with semicolon, e.g., 'Gm(0);Am(1)'.  -1<=Site<=seqlen, -1 means prime5 mod, seqlen means prime3 mod.")
        self.mod_input.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
        self.mod_input.setMinimumHeight(30)  # 设置最小高度
        self.mod_input.setMaximumHeight(30)  # 设置最大高度
        input_layout.addWidget(self.mod_input, 4, 1)
        
        # 创建修饰组
        mod_group = QGroupBox("Rules for your modification setting")
        mod_layout = QVBoxLayout()
        # 设置 GroupBox 的样式
        # #F5F5F5 浅灰色
        mod_group.setStyleSheet("""
            QGroupBox {
                font-size: 14px;
                font-weight: normal;
                border: 1px solid #A9A9A9;
                border-radius: 5px;
                margin-top: 0.1ex;
                background-color: #E0E0E0;
                padding: 1px
            }
            QGroupBox::title {
                subcontrol-origin: margin;
                subcontrol-position: top right;
                padding: 0 3px;
                background-color: #E0E0E0;
                color: black;
                border: 1px solid #A9A9A9;
                border-radius: 5px;
            }
        """)
        
        # 设置 GroupBox 的字体
        title_font = QFont()
        title_font.setPointSize(12)
        title_font.setBold(False)
        mod_group.setFont(title_font)

        # 设置 GroupBox 的对齐方式
        mod_group.setAlignment(Qt.AlignRight)

        # 修饰信息输入
        # mod_input_layout = QHBoxLayout()
        # mod_input_layout.addWidget(QLabel('Modification:'))
        # self.mod_input = PlaceholderTextEdit(placeholderText="Enter modification here..., e.g., 'Gm(0);Am(1)'")
        # self.mod_input.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
        # self.mod_input.setMinimumHeight(30)
        # self.mod_input.setMaximumHeight(30)
        # mod_input_layout.addWidget(self.mod_input)
        # mod_layout.addLayout(mod_input_layout)

        # 添加提示信息
        hint_label = QLabel("The Input Modification name should be 'Short Name' from the following current available modification list:")
        hint_label.setWordWrap(True)
        mod_layout.addWidget(hint_label)

        # 添加修饰选择下拉框
        mod_combo_layout = QHBoxLayout()
        # mod_combo_layout.addWidget(QLabel('Current available modifications:'))
        self.mod_combo = QComboBox()
        # 设置下拉框的样式
        self.mod_combo.setStyleSheet("""
            QComboBox {
                background-color: #E0E0E0;  /* 设置下拉框的背景色为浅灰色 */
                border: 1px solid #A9A9A9;  /* 添加边框 */
                border-radius: 3px;  /* 圆角边框 */
                padding: 1px 18px 1px 3px;  /* 内边距 */
            }
            
            QComboBox QAbstractItemView {
                background-color: #F0F0F0;  /* 设置下拉列表的背景色为更浅的灰色 */
                selection-background-color: #C0C0C0;  /* 设置选中项的背景色为中灰色 */
                selection-color: black;  /* 设置选中项的文字颜色为黑色 */
            }
        """)

        self.mod_combo.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
        self.load_modifications_into_UI(seq_type=self.seq_type_combo.currentText())
        mod_combo_layout.addWidget(self.mod_combo)
        mod_layout.addLayout(mod_combo_layout)

        note_label1 = QLabel("Format of modification in this list: 'Short Name [Name]      [Sites] [Formula] [Mono Mass]'.  If your interested modification is not in this list, please define it through the modification config firstly.")
        note_label1.setWordWrap(True)
        mod_layout.addWidget(note_label1)

        mod_group.setLayout(mod_layout)
        input_layout.addWidget(mod_group, 5, 0, 1, 2)  # 跨两列显示
        input_layout.setContentsMargins(5, 5, 5, 5)  # 设置布局的外边距
        input_layout.setSpacing(5)  # 设置布局中元素之间的间距
        
        # Ion模式选择
        input_layout.addWidget(QLabel('Ion Mode:'), 6, 0)
        self.ion_combo = QComboBox()
        self.ion_combo.addItems(['-', '+'])
        self.ion_combo.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
        input_layout.addWidget(self.ion_combo, 6, 1)

        # Precursor charge
        input_layout.addWidget(QLabel('Precursor charge:'), 7, 0)
        self.precursor_charge = PlaceholderTextEdit(placeholderText="Enter precursor charge, Default oligo length")
        self.precursor_charge.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
        self.precursor_charge.setMinimumHeight(30)  # 设置最小高度
        self.precursor_charge.setMaximumHeight(30)  # 设置最大高度
        input_layout.addWidget(self.precursor_charge, 7, 1)

        # 碎片化方法选择
        input_layout.addWidget(QLabel('Fragmentation method:'), 8, 0)
        self.frag_combo = QComboBox()
        self.frag_combo.addItems(['CID/HCD', 'UVPD', 'ETD/nETD'])
        self.frag_combo.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
        input_layout.addWidget(self.frag_combo, 8, 1)

        input_widget.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)
        scroll_layout.addWidget(input_widget)

        # 添加计算按钮
        button_widget = QWidget()
        button_layout = QHBoxLayout()
        self.calc_button = QPushButton('Calculate')
        self.calc_button.clicked.connect(self.calculate)
        self.calc_button.setSizePolicy(QSizePolicy.Fixed, QSizePolicy.Fixed)
        button_layout.addStretch()
        button_layout.addWidget(self.calc_button)
        button_layout.addStretch()
        button_widget.setLayout(button_layout)
        scroll_layout.addWidget(button_widget)
        
        # 添加勾选框
        checkbox_widget = QWidget()
        checkbox_layout = QHBoxLayout()
        self.precursor_mass_cb = QCheckBox("Precursor Mass")
        self.sequencing_ions_cb = QCheckBox("Sequencing Ions")
        self.internal_ions_cb = QCheckBox("Internal Ions")
        self.low_mz_range_peaks_cb = QCheckBox("Low m/z Range Peaks")
        self.sequencing_ion_base_loss_cb = QCheckBox("Sequencing Ion with Base Loss")

        # 设置默认选中状态
        self.precursor_mass_cb.setChecked(True)
        self.sequencing_ions_cb.setChecked(True)
        self.internal_ions_cb.setChecked(False)
        self.low_mz_range_peaks_cb.setChecked(False)
        self.sequencing_ion_base_loss_cb.setChecked(False)

        checkbox_layout.addWidget(self.precursor_mass_cb)
        checkbox_layout.addWidget(self.sequencing_ions_cb)
        checkbox_layout.addWidget(self.internal_ions_cb)
        checkbox_layout.addWidget(self.low_mz_range_peaks_cb)
        checkbox_layout.addWidget(self.sequencing_ion_base_loss_cb)

        # 创建Decimal Digits输入框
        decimal_digits_label = QLabel("Decimal Digits:")
        self.decimal_digits_input = QLineEdit()
        self.decimal_digits_input.setText("4")  # 设置默认值为4
        self.decimal_digits_input.setFixedWidth(30)  # 设置固定宽度

        # 添加Decimal Digits到布局
        checkbox_layout.addStretch()  # 添加弹性空间
        checkbox_layout.addWidget(decimal_digits_label)
        checkbox_layout.addWidget(self.decimal_digits_input)

        checkbox_widget.setLayout(checkbox_layout)
        scroll_layout.addWidget(checkbox_widget)

        # 添加结果显示区域
        # 创建专门用于结果表格的滚动区域
        self.results_scroll_area = QScrollArea()
        self.results_scroll_area.setWidgetResizable(True)
        self.results_content = QWidget()
        self.results_layout = QVBoxLayout(self.results_content)
        self.results_layout.setContentsMargins(0, 0, 0, 0)  # 移除边距
        self.results_scroll_area.setWidget(self.results_content)
        
        # 创建单个大表格用于显示所有结果
        self.result_table = QTableWidget()
        self.result_table.setEditTriggers(QTableWidget.NoEditTriggers)
        self.result_table.verticalHeader().setVisible(True)
        self.result_table.horizontalHeader().setVisible(True)
        self.results_layout.addWidget(self.result_table)
        # 设置结果滚动区域的大小策略和最小高度
        self.results_scroll_area.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)
        self.results_scroll_area.setMinimumHeight(300)  # 可以根据需要调整

        scroll_layout.addWidget(self.results_scroll_area)

        scroll_area.setWidget(scroll_content)
        main_layout.addWidget(scroll_area)
        # 创建菜单栏
        self.create_menu_bar()

    def showError(self, message):
        error_dialog = QMessageBox()
        error_dialog.setIcon(QMessageBox.Critical)
        error_dialog.setText(message)
        error_dialog.setWindowTitle("Error")
        error_dialog.exec_()
    
    def show_critical_error(self, message):
        QMessageBox.critical(self, "Critical Error", message)
        
        # 记录错误
        self.log_error(message)
        
        # 执行清理操作
        self.cleanup()
        
        # 使用 QTimer 来延迟退出，确保消息框被用户看到
        QTimer.singleShot(100, self.safe_exit)
    
    def log_error(self, message):
        # 这里实现错误日志记录
        # 写入到文件或发送到日志服务器
        print(f"Critical Error: {message}")  # 临时使用 print，实际应用中应该使用proper logging

    def cleanup(self):
        # 执行必要的清理操作
        # 例如：关闭数据库连接，保存未保存的数据等
        try:
            # 关闭所有打开的文件
            for file in self.open_files:
                file.close()
            
            # 保存任何未保存的数据
            self.save_unsaved_data()
            
            # 断开数据库连接
            if hasattr(self, 'db_connection'):
                self.db_connection.close()
            
            # 取消所有正在进行的网络请求
            if hasattr(self, 'network_manager'):
                self.network_manager.cancelAll()
            
            # 释放其他资源
            # ...

        except Exception as e:
            print(f"Error during cleanup: {str(e)}")  # 使用 proper logging 替代 print

    def save_unsaved_data(self):
        # 实现保存未保存数据的逻辑
        pass

    def safe_exit(self):
        # 安全退出应用程序
        QApplication.quit()

    @pyqtSlot()
    def on_rna_residue_changed(self):
        self.load_rna_residues()

    @pyqtSlot()
    def on_prime5_termini_changed(self):
        rnautil.get_termini_info_ls(termini=5)

    @pyqtSlot()
    def on_prime3_termini_changed(self):
        rnautil.get_termini_info_ls(termini=3)

    def load_rna_residues():
        pass

    @pyqtSlot()
    @error_handler
    def on_modifications_changed(self, seq_type, *args, **kwargs):
        self.load_modifications_into_UI(seq_type)
    
    @error_handler
    def load_modifications_into_UI(self, seq_type: str='RNA', *args, **kwargs):
        modifications = rnautil.load_modifications(seq_type)
        self.mod_combo.clear()  # 清除现有项目
        self.mod_combo.addItems(modifications)

    @error_handler
    def create_menu_bar(self, *args, **kwargs):
        menubar = self.menuBar()
        
        # 创建 File 菜单
        file_menu = menubar.addMenu('File')

        # 添加 Print 功能
        # print_action = QAction('Print', self)
        # print_action.triggered.connect(self.direct_print)
        # file_menu.addAction(print_action)
        
        # # 添加 Print Preview 功能
        # preview_action = QAction('Print Preview', self)
        # preview_action.triggered.connect(self.print_result)
        # file_menu.addAction(preview_action)
        
        # 添加 Save As 功能
        save_as_action = QAction('Save As', self)
        save_as_action.triggered.connect(self.save_as)
        file_menu.addAction(save_as_action)
    
        # 创建Tool菜单
        tools_menu = menubar.addMenu('Tool')
        # 添加modification config功能
        modification_action = QAction('Modification Config', self)
        modification_action.triggered.connect(self.open_modification_config)
        tools_menu.addAction(modification_action)

        # 添加Peak Config选项
        peak_config_action = QAction('Peak Config', self)
        peak_config_action.triggered.connect(self.open_peak_config)
        tools_menu.addAction(peak_config_action)

        rna_residue_config_action = QAction('RNA Residue Config', self)
        rna_residue_config_action.triggered.connect(self.open_rna_residue_config)
        tools_menu.addAction(rna_residue_config_action)

        prime5_termini_config_action = QAction('5\' Termini Config', self)
        prime5_termini_config_action.triggered.connect(self.open_prime5_termini_config)
        tools_menu.addAction(prime5_termini_config_action)

        prime3_termini_config_action = QAction('3\' Termini Config', self)
        prime3_termini_config_action.triggered.connect(self.open_prime3_termini_config)
        tools_menu.addAction(prime3_termini_config_action)

        # 添加 Molecular Mass Calculator 动作
        mass_calc_action = QAction("Molecular Mass Calculator", self)
        mass_calc_action.triggered.connect(self.show_mass_calculator)
        tools_menu.addAction(mass_calc_action)
        self.mass_calculator = MolecularMassCalculator(self)

         # 添加 Isotope Distribution Modeler 动作
        isotope_modeler_action = QAction("Isotope Distribution Modeler", self)
        isotope_modeler_action.triggered.connect(self.show_isotope_modeler)
        tools_menu.addAction(isotope_modeler_action)
        self.isotope_modeler = IsotopeDistributionModeler(self)

        
        # 创建 View 菜单
        view_menu = menubar.addMenu('View')

        # 创建 Auto Wrap 动作
        self.auto_wrap_action = QAction('Auto Wrap', self, checkable=True)
        self.auto_wrap_action.setChecked(False)  # 默认不选中
        self.auto_wrap_action.triggered.connect(self.toggle_word_wrap)
        view_menu.addAction(self.auto_wrap_action)

        help_menu = menubar.addMenu('Help')

        manual_action = QAction('Manual', self)
        manual_action.setShortcut('Ctrl+H')
        manual_action.setStatusTip('Open the user manual')
        manual_action.triggered.connect(self.show_manual)

        help_menu.addAction(manual_action)

    @error_handler
    def show_isotope_modeler(self, *args, **kwargs):
        # 初始化 IsotopeDistributionModeler 窗口
        self.isotope_modeler.show()

    @error_handler
    def closeEvent(self, event, *args, **kwargs):
        # 确保在主窗口关闭时，同位素分布建模器窗口也关闭
        self.isotope_modeler.close()
        event.accept()

    
    @error_handler
    def show_mass_calculator(self, *args, **kwargs):
        # 初始化 MolecularMassCalculator 窗口
        self.mass_calculator.show()
    
    @error_handler
    def closeEvent(self, event, *args, **kwargs):
        # 确保在主窗口关闭时，质量计算器窗口也关闭
        self.mass_calculator.close()
        event.accept()

    @error_handler
    def show_manual(self, *args, **kwargs):
        manual_dialog = ManualDialog(self)
        manual_dialog.exec_()

    @error_handler
    def open_peak_config(self, *args, **kwargs):
        # dialog = PeakConfigDialog(self)
        if not self.peak_config_dialog:
            self.peak_config_dialog = PeakConfigDialog(self)
        self.peak_config_dialog.show()
        self.peak_config_dialog.raise_()
        self.peak_config_dialog.activateWindow()
        self.peak_config_dialog.peak_loss_changed.connect(self.update_peak_loss_var_inRNAutil)
    
        # self.peak_config_dialog.exec_()

    @pyqtSlot()
    @error_handler
    def update_peak_loss_var_inRNAutil(self, *args, **kwargs):
        rnautil.update_peak_losses()

    @error_handler
    def open_modification_config(self, *args, **kwargs):
        # dialog = ModificationConfigDialog(self)
        if not self.modification_config_dialog:
            self.modification_config_dialog = ModificationConfigDialog(self)
        self.modification_config_dialog.show()
        self.modification_config_dialog.raise_()
        self.modification_config_dialog.activateWindow()

        self.modification_config_dialog.modifications_changed.connect(lambda: self.on_modifications_changed(self.seq_type_combo.currentText()))
        self.modification_config_dialog.modifications_changed.connect(self.update_modification_var_inRNAutil)
        self.modification_config_dialog.modifications_changed.connect(self.update_modification_var_inIsotopeModeler)
        # self.modification_config_dialog.exec_()

    @pyqtSlot()
    @error_handler
    def update_modification_var_inIsotopeModeler(self, *args, **kwargs):
         if hasattr(self, 'isotope_modeler'):
            self.isotope_modeler.update_modification_var(seq_type=self.seq_type_combo.currentText())
        

    @pyqtSlot()
    @error_handler
    def update_modification_var_inRNAutil(self, *args, **kwargs):
        rnautil.update_modifications()

    @error_handler
    def open_rna_residue_config(self, *args, **kwargs):
        dialog = RNAResidueConfigDialog(self)
        dialog.residues_changed.connect(self.update_residue_var_inRNAutil)
        dialog.exec_()

    @pyqtSlot()
    @error_handler
    def update_residue_var_inRNAutil(self, *args, **kwargs):
        rnautil.update_residue_manager()

    @error_handler
    def open_prime5_termini_config(self, *args, **kwargs):
        dialog = Prime5TerminiDialog(self)
        dialog.termini5_changed.connect(self.on_prime5_termini_changed)
        dialog.termini5_changed.connect(lambda: self.update_termini_var_inUI(termini=5))
        dialog.termini5_changed.connect(lambda: self.update_termini_var_inRNAutil(termini=5))
        dialog.termini5_changed.connect(lambda: self.update_termini_var_inIsotopeModeler(termini=5))
        dialog.exec_()
    
    @error_handler
    def open_prime3_termini_config(self, *args, **kwargs):
        dialog = Prime3TerminiDialog(self)
        dialog.termini3_changed.connect(self.on_prime3_termini_changed)
        dialog.termini3_changed.connect(lambda: self.update_termini_var_inUI(termini=3))
        dialog.termini3_changed.connect(lambda: self.update_termini_var_inRNAutil(termini=3))
        dialog.termini3_changed.connect(lambda: self.update_termini_var_inIsotopeModeler(termini=3))

        dialog.exec_()

    @pyqtSlot()
    @error_handler
    def update_termini_var_inRNAutil(self, termini: int, *args, **kwargs):
        rnautil.update_termini_manager(termini)

    @pyqtSlot()
    @error_handler
    def update_termini_var_inIsotopeModeler(self, termini: int, *args, **kwargs):
        if hasattr(self, 'isotope_modeler'):
            self.isotope_modeler.update_termini_var(termini)
    
    @pyqtSlot()
    @error_handler
    def update_termini_var_inUI(self, termini: int, *args, **kwargs):
        if termini == 5:
            self.prime5_combo.clear()
            prime5_names = rnautil.get_termini_info_ls(termini=5)
            self.prime5_combo.addItems(prime5_names)
        elif termini == 3:
            self.prime3_combo.clear()
            prime3_names = rnautil.get_termini_info_ls(termini=3)
            self.prime3_combo.addItems(prime3_names)

    @error_handler
    def direct_print(self, *args, **kwargs):
        printer = QPrinter(QPrinter.HighResolution)
        dialog = QPrintDialog(printer, self)
        if dialog.exec_() == QPrintDialog.Accepted:
            document = self.create_print_document(printer)
            document.print_(printer)
    
    @error_handler
    def print_result(self, *args, **kwargs):
        printer = QPrinter(QPrinter.HighResolution)
        self.preview_dialog = CustomPrintPreviewDialog(printer, self)
        self.preview_dialog.fontSizeChanged.connect(self.update_print_font_size)
        self.preview_dialog.zoomChanged.connect(self.update_zoom)
        self.preview_dialog.paintRequested.connect(self.print_preview)
        self.preview_dialog.exec_()

    @error_handler
    def print_preview(self, printer, *args, **kwargs):
        document = self.create_print_document(printer)
        if document:
            document.print_(printer)
    
    @error_handler
    def create_print_document(self, printer, *args, **kwargs):
        document = QTextDocument()
        cursor = QTextCursor(document)

        # 创建表格格式
        table_format = QTextTableFormat()
        table_format.setAlignment(Qt.AlignLeft)
        table_format.setBorder(0)  # 设置边框宽度为0，去掉格子线条
        table_format.setCellPadding(1)  # 设置单元格内边距为2

        # 计算缩放后的页面大小
        original_page_rect = printer.pageRect(QPrinter.Point)
        scaled_width = original_page_rect.width() * (self.zoom / 100)
        scaled_height = original_page_rect.height() * (self.zoom / 100)
        
        # 设置文档页面大小
        document.setPageSize(QSizeF(scaled_width, scaled_height))
        
        # 计算并设置缩放后的列宽
        total_width = sum(self.result_table.columnWidth(col) for col in range(self.result_table.columnCount()))
        scale_factor = scaled_width / total_width
        
        column_widths = []
        for col in range(self.result_table.columnCount()):
            width = self.result_table.columnWidth(col) * scale_factor
            column_widths.append(QTextLength(QTextLength.FixedLength, width))
        table_format.setColumnWidthConstraints(column_widths)

        # 插入表格
        table = cursor.insertTable(self.result_table.rowCount(), self.result_table.columnCount(), table_format)

        # 设置字体大小
        font = document.defaultFont()
        scaled_font_size = self.print_font_size * (self.zoom / 100)
        font.setPointSizeF(scaled_font_size)
        document.setDefaultFont(font)
        
        cell_format = QTextTableCellFormat()
        cell_format.setVerticalAlignment(QTextCharFormat.AlignMiddle)

        for row in range(self.result_table.rowCount()):
            # 设置行高
            scaled_row_height = self.result_table.rowHeight(row) * scale_factor
            for col in range(self.result_table.columnCount()):
                cell = table.cellAt(row, col)

                cell.setFormat(cell_format)

                item = self.result_table.item(row, col)
                cell_cursor = cell.firstCursorPosition()
                if item:
                    cell_cursor.insertText(item.text())
                else:
                    cell_cursor.insertText('')

        return document
    
    def update_print_font_size(self, size):
        self.print_font_size = size

    def update_zoom(self, zoom):
        self.zoom = zoom
        # if hasattr(self, 'preview_dialog'):
        #     self.preview_dialog.paintRequested.emit(self.preview_dialog.printer())

    @error_handler
    def save_as(self, *args, **kwargs):
        options = QFileDialog.Options()
        file_name, _ = QFileDialog.getSaveFileName(self, "Save As", "", "Excel Files (*.xlsx);;CSV Files (*.csv);;TSV Files (*.tsv)", options=options)
        if file_name:
            if file_name.endswith('.xlsx'):
                self.save_as_xlsx(file_name)
            elif file_name.endswith('.csv'):
                self.save_as_csv(file_name)
            elif file_name.endswith('.tsv'):
                self.save_as_tsv(file_name)

    @error_handler
    def save_as_xlsx(self, file_name, *args, **kwargs):
        workbook = xlsxwriter.Workbook(file_name)
        worksheet = workbook.add_worksheet()

        for row in range(self.result_table.rowCount()):
            for col in range(self.result_table.columnCount()):
                item = self.result_table.item(row, col)
                if item:
                    worksheet.write(row, col, item.text())
                else:
                    worksheet.write(row, col, "")

        workbook.close()

    @error_handler
    def save_as_csv(self, file_name, *args, **kwargs):
        with open(file_name, 'w', newline='', encoding='utf-8') as file:
            writer = csv.writer(file)
            for row in range(self.result_table.rowCount()):
                row_data = []
                for col in range(self.result_table.columnCount()):
                    item = self.result_table.item(row, col)
                    row_data.append(item.text() if item else '')
                writer.writerow(row_data)

    @error_handler
    def save_as_tsv(self, file_name, *args, **kwargs):
        with open(file_name, 'w', newline='', encoding='utf-8') as file:
            writer = csv.writer(file, delimiter='\t')
            for row in range(self.result_table.rowCount()):
                row_data = []
                for col in range(self.result_table.columnCount()):
                    item = self.result_table.item(row, col)
                    row_data.append(item.text() if item else '')
                writer.writerow(row_data)

    def toggle_word_wrap(self, state):
        try:
            if state:
                self.result_table.setWordWrap(True)
                self.result_table.resizeRowsToContents()
                self.auto_wrap_action.setText('Disable Auto Wrap')
            else:
                self.result_table.setWordWrap(False)
                self.result_table.resizeRowsToContents()
                self.auto_wrap_action.setText('Enable Auto Wrap')
        except Exception as e:
            current_function = inspect.currentframe().f_code.co_name
            self.showError(f"Error in {current_function}: {str(e)}")

    def calculate(self):
        try:
            # 这里添加计算逻辑
            # oligo_name_input
            task_name = self.task_name_input.toPlainText()
            if task_name == self.task_name_input._placeholder_text:
                task_name = ""  # 如果是占位符文本，则视为空
            seq_str = self.seq_input.toPlainText().strip().upper()  # 使用 toPlainText() 而不是 text()
            if not seq_str:
                raise ValueError("Sequence input cannot be empty.")
            seq_type = self.seq_type_combo.currentText()
            prime5 = self.prime5_combo.currentText()
            prime3 = self.prime3_combo.currentText()
            try:
                seq = rnautil.Sequence(seq_str, prime5, prime3, seq_type, error_callback=self.showError)  # Sequence类型
            except Exception as e:
                self.showError(f"Error creating Sequence: {str(e)}")
                return
            ion_mode = self.ion_combo.currentText()
            mod_info = self.mod_input.toPlainText()  # 这里也需要使用 toPlainText()
            if mod_info == self.mod_input._placeholder_text:
                mod_info = ""  # 如果是占位符文本，则视为空
            # e.g. of mod_info: 'Gm(0);Am(1)'
            mod_d = rnautil.get_RNA_mod_d_fm_mod_str(mod_info, len(seq.sequence))
            # print(seq_str)
            # print(seq_type)
            # print(prime5)
            # print(prime3)
            # print(ion_mode)
            # print(mod_info)
            # print(mod_d)

            prec_c = self.precursor_charge.toPlainText()
            if prec_c == self.precursor_charge._placeholder_text:
                prec_c = ""  # 如果是占位符文本，则视为空
            if not prec_c:
                prec_c = len(seq.sequence)
            else:
                prec_c = int(prec_c)

            frag_method = self.frag_combo.currentText()

            # 获取Decimal Digits的值
            try:
                decimal_digits = int(self.decimal_digits_input.text())
            except ValueError:
                decimal_digits = 4  # 如果输入无效，使用默认值4

            if seq_type == 'DNA':
                prec_mass = rnautil.cal_DNA_molecuMass_fm_seq(seq, prime5, prime3, mod_d)
            elif seq_type == 'RNA':
                prec_mass = rnautil.cal_RNA_molecuMass_fm_seq(seq, prime5, prime3, mod_d)
            # print("Precursor mass: ")
            # print(prec_mass)
            sequencing_fragments = rnautil.generate_sequencing_fragments(seq, prime5, prime3, mod_d, ion_mode, prec_mass, prec_c,
                                                             seq_type, is_charge_len_restraint=True,
                                                         is_add_H2O_loss=False, is_add_H3PO4_loss=False, is_add_HPO3_loss=False)
            # print("Sequencing fragments: ")
            # print(sequencing_fragments)
            
            base_loss_sequencing_fragments = rnautil.generate_sequencing_fragments_with_base_loss(sequencing_fragments, seq, prime5, prime3, mod_d, ion_mode, 
                                                                                                prec_mass, prec_c,
                                                                                                seq_type, is_charge_len_restraint=True)
            # print(base_loss_sequencing_fragments)
            internal_fragments = rnautil.generate_internal_ions(seq, prime5, prime3, mod_d, prec_c, ion_mode, seq_type)
            # print(internal_fragments)
            lowmz_peaks = rnautil.generate_low_mz_range_peaks_4_match(seq, prime5, prime3, mod_d, ion_mode, prec_mass, prec_c, seq_type)
            # print(lowmz_peaks)
            mysep = '\t'
            head_str = rnautil.get_oligo_head_info_str(seq, prime5, prime3, mod_d,
                                                            ion_mode, seq_type, sep=mysep)
            
            precursor_str = rnautil.get_precursor_peaks_str(seq, prime5, prime3,
                                            mod_d, prec_c, ion_mode, adduct='', seq_type=seq_type,
                                            round_num=decimal_digits, sep=mysep)
            sequencing_str = rnautil.get_sequencing_fragments_str(sequencing_fragments, seq, prime5, prime3, 
                                                                  mod_d, prec_mass, ion_mode, prec_c, seq_type,
                                                                  round_num=decimal_digits, sep=mysep)
            internal_str = rnautil.get_internal_fragments_style2_str(internal_fragments, seq, prime5, prime3, 
                                                                     mod_d, ion_mode, prec_c, 
                                                                     round_num=decimal_digits, sep=mysep)
            lowermz_str = rnautil.get_lower_mz_range_peaks(lowmz_peaks, seq, prime5, prime3, 
                                                           mod_d, ion_mode, round_num=decimal_digits, sep=mysep)
            
            base_loss_sequencing_str = rnautil.get_baseloss_sequencing_fragments_str(base_loss_sequencing_fragments, 
                                                                                     seq, prime5, prime3, mod_d, 
                                                                                     prec_mass, ion_mode, prec_c, 
                                                                                     seq_type, round_num=decimal_digits, 
                                                                                     sep=mysep)
            # print(internal_str)
            # 计算结果（这里需要添加实际的计算逻辑）
            result1, result2, result3, result4, result5, result6, result7 = \
                "", "", "", "", "", "", ""
            
            result1 = f"Task Name:{mysep}{task_name}\n"
            result1 += f"{seq_type} Sequence:{mysep}{seq.get_sequence_string()}\n"
            result1 += f"5' termini:{mysep}{seq.get_termini5_str()}\n"
            result1 += f"3' termini:{mysep}{seq.get_termini3_str()}\n"
            result1 += f"Modification(s):{mysep}{mod_info}\n"
            result1 += f"Ion Mode:{mysep}{ion_mode}\n"
            result1 += f"Charge:{mysep}{prec_c}\n"
            result1 += f"Fragmentation Method:{mysep}{frag_method}\n"
            # result1 += "+********************************************************************************************+\n"
            # result1 += "+********************************************************************************************+\n"
            # result1 += "+********************************************************************************************+\n"
            result2 = f"{head_str}\n"
            if self.precursor_mass_cb.isChecked():
                result3 = f"{precursor_str}\n"
            if self.sequencing_ions_cb.isChecked():
                result4 = f"{sequencing_str}\n"
            if self.internal_ions_cb.isChecked():
                result5 = f"{internal_str}\n"
            if self.low_mz_range_peaks_cb.isChecked():
                result6 = f"{lowermz_str}\n"
            if self.sequencing_ion_base_loss_cb.isChecked():
                result7 = f"{base_loss_sequencing_str}\n"
            results = [result1, result2, result3, result4, result5, result6, result7]
            maxcolnum = max([self.get_result_maxcolnum(result, mysep) for result in results])

            self.update_result_table(results, mysep, maxcolnum)

            # 根据自动换行选项设置换行模式
            # self.toggle_word_wrap(self.auto_wrap_action.isChecked())

        except ValueError as e:
            self.showError(str(e))
        except Exception as e:
            self.showError(f"Error: {str(e)}")
    
    def get_result_maxcolnum(self, result, mysep):
        maxcolnum = 0
        result_lines = result.strip().split('\n')
        for line in result_lines:
            colnum = len(line.split(mysep))
            if colnum > maxcolnum:
                maxcolnum = colnum
        return maxcolnum
    
    @error_handler
    def update_result_table(self, results, mysep, maxcolnum, *args, **kwargs):
        self.result_table.clear()

        rownum = sum([len(result.strip().split('\n'))+1 for result in results])
        self.result_table.setRowCount(rownum)
        self.result_table.setColumnCount(maxcolnum)
        rowid = 0
        for id, result in enumerate(results):
            if not result:  # 跳过未选中的结果
                continue
            
            rows = result.strip().split('\n')

            for i, row in enumerate(rows):
                columns = row.split(mysep)
                for j, column in enumerate(columns):
                    item = QTableWidgetItem(column.strip())
                    self.result_table.setItem(rowid, j, item)
                rowid += 1
            
            self.result_table.setItem(rowid, 0, QTableWidgetItem(""))
            rowid += 1

        self.result_table.resizeColumnsToContents()
        self.result_table.resizeRowsToContents()

        # 调整列宽和行高
        for row in range(self.result_table.rowCount()):
            self.result_table.setRowHeight(row, 25)  # 设置固定行高，可以根据需要调整
            self.result_table.setColumnWidth(row, 100)  # 设置固定行宽，可以根据需要调整

        # 添加复制功能
        self.result_table.setContextMenuPolicy(Qt.CustomContextMenu)
        self.result_table.customContextMenuRequested.connect(self.show_context_menu)
        self.result_table.keyPressEvent = self.handle_key_press

    @error_handler
    def show_context_menu(self, pos, *args, **kwargs):
        menu = QMenu(self)
        copy_action = menu.addAction("Copy")
        # exec_()函数在PyQt中是一个常见的方法，用于显示模态对话框或菜单并等待用户响应
        # 它的共性包括：
        # 1. 阻塞程序执行，直到用户做出选择或关闭对话框/菜单
        # 2. 通常返回用户的选择结果（如QAction或DialogCode）
        # 3. 用于QMenu、QDialog等类中，确保用户交互完成后才继续执行
        # 在这里，它显示上下文菜单并等待用户选择一个操作
        # mapToGlobal函数用于将控件的局部坐标转换为全局（屏幕）坐标
        # 在这里，它将result_table中的局部位置pos转换为屏幕上的全局位置
        # 这样可以确保菜单在正确的屏幕位置显示，而不是相对于result_table的位置
        action = menu.exec_(self.result_table.mapToGlobal(pos))
        if action == copy_action:
            self.copy_selection()

    @error_handler
    def handle_key_press(self, event, *args, **kwargs):
        # 这段代码检查用户是否按下了复制快捷键
        if event.key() == Qt.Key_C and (event.modifiers() & Qt.ControlModifier or event.modifiers() & Qt.MetaModifier):
            # 如果按下了 'C' 键，并且同时按下了 Ctrl 键（在 Windows/Linux 上）或 Command 键（在 Mac 上）
            # 则调用 copy_selection 方法来复制选中的内容
            self.copy_selection()
        else:
            QTableWidget.keyPressEvent(self.result_table, event)

    @error_handler
    def copy_selection(self, *args, **kwargs):
        selected_ranges = self.result_table.selectedRanges()
        if not selected_ranges:
            return

        copied_text = []
        for selected_range in selected_ranges:
            for row in range(selected_range.topRow(), selected_range.bottomRow() + 1):
                row_text = []
                for col in range(selected_range.leftColumn(), selected_range.rightColumn() + 1):
                    item = self.result_table.item(row, col)
                    if item:
                        row_text.append(item.text())
                    else:
                        row_text.append('')
                copied_text.append('\t'.join(row_text))
        
        QApplication.clipboard().setText('\n'.join(copied_text))


if __name__ == '__main__':
    import platform
    app = QApplication(sys.argv)
    system = platform.system()
    # # 注意字号mac系统设置为13，win系统设置为10
    if system == "Windows":
        font = QFont()
        font.setFamily("Segoe UI, Arial, Calibri")
        font.setPointSize(10)
    # else: # macOS
    #     font = QFont()
    #     font.setFamily("SF Pro, Helvetica, Arial, Calibri")
    #     font.setPointSize(13)
        # font.setLetterSpacing(QFont.PercentageSpacing, 105)  # 增加5%的字母间距
        # font.setWordSpacing(0.2)  # 增加词间距
        app.setFont(font)

    # 替换为您的图标路径
    app.setWindowIcon(QIcon(icon_path))
    ex = RNACalculator()
    ex.show()
    sys.exit(app.exec_())
