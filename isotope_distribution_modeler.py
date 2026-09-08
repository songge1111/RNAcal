import sys, os
import json
os.environ.setdefault('QT_API', 'pyside6')
from PySide6.QtWidgets import (QWidget, QVBoxLayout, QHBoxLayout, QPushButton, QLabel, 
                             QApplication, QTabWidget, QComboBox, QTableWidget, 
                             QTableWidgetItem, QHeaderView, QSizePolicy, QGroupBox,
                             QMessageBox, QScrollArea, QLabel, QColorDialog, QLineEdit,
                             QGridLayout)
from PySide6.QtCore import Qt, QByteArray, QMimeData, QBuffer
from PySide6.QtGui import QClipboard, QFont, QImage, QPainter
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.figure import Figure
import matplotlib.pyplot as plt
from functools import wraps
import matplotlib
matplotlib.use('SVG')
from matplotlib.backends.backend_svg import FigureCanvasSVG

from place_holder_textedit import PlaceholderTextEdit
import emass
from RNA_utils_vcurrent import (get_termini_info_ls, Sequence, get_RNA_formula, 
                                get_DNA_formula, load_modifications,
                                get_RNA_mod_d_fm_mod_str,
                                parse_formula, gen_formula)
from configpath import isotope_modeler_setting_json_path
import io


class IsotopeDistributionModeler(QWidget):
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
    def __init__(self, parent=None, *args, **kwargs):
        super().__init__(parent)
        self.setWindowTitle("Isotope Distribution Modeler")
        self.setWindowFlags(Qt.Window)
        self.load_settings()  # 加载设置
        self.initUI()
        # self.rna_print_peaks, self.formula_print_peaks = None, None
        # self.rna_canvas, self.rna_figure, self.rna_table = None, None, None
        # self.formula_canvas, self.formula_figure, self.formula_table = None, None, None
        # self.update_thread = UpdateThread(self.update_graph)
        # self.update_thread.update_finished.connect(self.on_update_finished)
    

    def on_update_finished(self, rna_print_peaks, formula_print_peaks):
        # 重新计算和显示分布
        if self.tab_widget.currentIndex() == 0:  # RNA标签页
            self.plot_distribution(self.rna_print_peaks, self.rna_figure, self.rna_canvas, self.rna_settings)
        else:  # 分子式标签页
            self.plot_distribution(self.formula_print_peaks, self.formula_figure, self.formula_canvas, self.formula_settings)

    @error_handler
    def load_settings(self, *args, **kwargs):
        self.rna_default_settings = {
            'line_width': 1,
            'marker_size': 10,
            'line_color': 'blue',
            'marker_color': 'blue',
            'figure_width2height': 3
        }
        self.formula_default_settings = {
            'line_width': 1,
            'marker_size': 10,
            'line_color': 'red',
            'marker_color': 'red',
            'figure_width2height': 3
        }
        self.rna_settings = self.load_specific_settings('rna_isotope_modeler_settings.json', self.rna_default_settings)
        self.formula_settings = self.load_specific_settings('formula_isotope_modeler_settings.json', self.formula_default_settings)
    
    @error_handler
    def load_specific_settings(self, file_path, default_settings, *args, **kwargs):
        if os.path.exists(file_path):
            try:
                with open(file_path, 'r') as f:
                    content = f.read()
                    if content.strip(): # 检查文件是否为空
                        return json.loads(content)
                    else:
                        return default_settings
            except json.JSONDecodeError:
                print(f"Error reading {file_path}. Using default settings.")
                return default_settings
        else:
            self.save_specific_settings(file_path, default_settings)
            return default_settings  # 创建默认设置文件

    @error_handler
    def save_settings(self, *args, **kwargs):
        self.save_specific_settings('rna_isotope_modeler_settings.json', self.rna_settings)
        self.save_specific_settings('formula_isotope_modeler_settings.json', self.formula_settings)

    @error_handler
    def save_specific_settings(self, file_path, settings, *args, **kwargs):
        with open(file_path, 'w') as f:
            # json.dump()函数用于将Python对象序列化为JSON格式的字符串，并写入文件
            # self.settings是一个包含设置信息的字典对象
            # f是已打开的文件对象，用于写入序列化后的JSON数据
            # 这行代码将self.settings字典转换为JSON格式，并保存到文件中
            # 这样可以持久化存储程序的设置，以便下次启动时重新加载
            json.dump(settings, f, indent=4)

    @error_handler
    def initUI(self, *args, **kwargs):
        layout = QVBoxLayout()
        
        # Create tab widget
        self.tab_widget = QTabWidget()
        # 添加新的输入字段
        # self.line_width_input = QLineEdit(str(self.settings['line_width']))
        # self.marker_size_input = QLineEdit(str(self.settings['marker_size']))
        # self.line_color_button = QPushButton("Line Color")
        # self.line_color_button.clicked.connect(lambda: self.choose_color('line'))
        # self.marker_color_button = QPushButton("Marker Color")
        # self.marker_color_button.clicked.connect(lambda: self.choose_color('marker'))
        # self.figure_width2height_input = QLineEdit(str(self.settings['figure_width2height']))

        # 添加复制图形为矢量和PNG格式的功能
        self.rna_copy_vector_button = QPushButton("Copy as SVG")
        self.rna_copy_png_button = QPushButton("Copy as PNG")
        self.formula_copy_vector_button = QPushButton("Copy as SVG")
        self.formula_copy_png_button = QPushButton("Copy as PNG")
        self.tab_widget.addTab(self.create_rna_tab(), "RNA Sequence")
        self.tab_widget.addTab(self.create_formula_tab(), "Molecular Formula")
        
        layout.addWidget(self.tab_widget)
        self.setLayout(layout)

    @error_handler
    def choose_color(self, target, settings, *args, **kwargs):
        color = QColorDialog.getColor()
        if color.isValid():
            settings[f'{target}_color'] = color.name()
            getattr(self, f'{target}_color_button').setStyleSheet(f"background-color: {color.name()};")

    @error_handler
    def update_graph(self, *args, **kwargs):

        
        # width_inches, height_inches, dpi = self.get_figure_width_height(self.settings['figure_width2height'])
        # 重新显示分布
        if self.tab_widget.currentIndex() == 0:  # RNA标签页
            # self.rna_figure.clear()
            # # 删除原有的 self.rna_figure
            # if hasattr(self, 'rna_figure'):
            #     del self.rna_figure
            
            # # 从 self.rna_canvas 中移除原有的 figure
            # # 清除self.rna_canvas上的figure内容
            # # 与self.rna_figure.clear()的区别:
            # # 1. self.rna_figure.clear()清除的是Figure对象本身的内容
            # # 2. self.rna_canvas.figure.clear()清除的是画布上Figure对象的内容
            # # 3. 这行代码确保了画布上的图形被清除，即使self.rna_figure已被删除
            # self.rna_canvas.figure.clear()
            
            # # 创建新的 figure 并设置大小
            # self.rna_figure = Figure(figsize=(width_inches, height_inches), dpi=dpi)
            
            # # 将新的 figure 添加到 canvas 中
            # self.rna_canvas.figure = self.rna_figure
            # self.rna_canvas.draw()
            self.update_specific_settings(self.rna_settings)
            self.plot_distribution(self.rna_print_peaks, self.rna_figure, self.rna_canvas, self.rna_settings)
        else:  # 分子式标签页
            self.update_specific_settings(self.formula_settings)
            self.plot_distribution(self.formula_print_peaks, self.formula_figure, self.formula_canvas, self.formula_settings)
            pass

    def update_specific_settings(self, settings):
        settings['line_width'] = float(self.line_width_input.text())
        settings['marker_size'] = float(self.marker_size_input.text())
        settings['figure_width2height'] = float(self.figure_width2height_input.text())
        self.save_settings()
        # ... 其他设置更新 ...

    @error_handler
    def create_rna_tab(self, *args, **kwargs):
        tab = QWidget()
        layout = QHBoxLayout()

        # Left side - Input
        left_layout = QVBoxLayout()
        self.seq_type_combo = QComboBox()
        self.seq_type_combo.addItems(["RNA", "DNA"])
        self.seq_type_combo.currentTextChanged.connect(lambda: self.load_modifications_into_UI(self.seq_type_combo.currentText()))

        left_layout.addWidget(QLabel("Sequence Type:"))
        left_layout.addWidget(self.seq_type_combo)

        self.rna_seq_input = PlaceholderTextEdit(placeholderText="Enter RNA/DNA sequence")
        left_layout.addWidget(QLabel("Sequence:"))
        left_layout.addWidget(self.rna_seq_input)

        self.prime5_combo = QComboBox()
        self.prime5_combo.addItems(get_termini_info_ls(termini=5))
        self.prime3_combo = QComboBox()
        self.prime3_combo.addItems(get_termini_info_ls(termini=3))

        left_layout.addWidget(QLabel("5' Terminus:"))
        left_layout.addWidget(self.prime5_combo)
        left_layout.addWidget(QLabel("3' Terminus:"))
        left_layout.addWidget(self.prime3_combo)

        # 修饰信息输入
        left_layout.addWidget(QLabel('Modification:'))
        self.mod_input = PlaceholderTextEdit(placeholderText="Enter modification(site) here..., seperate multiple mods with semicolon, e.g., 'Gm(0);Am(1)'.  -1<=Site<=seqlen, -1 means prime5 mod, seqlen means prime3 mod.")
        self.mod_input.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
        self.mod_input.setMinimumHeight(30)  # 设置最小高度
        self.mod_input.setMaximumHeight(30)  # 设置最大高度
        left_layout.addWidget(self.mod_input)
        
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
        # left_layout.addWidget(mod_group, 5, 0, 1, 2)  # 跨两列显示
        left_layout.addWidget(mod_group)  # 跨两列显示
        left_layout.setContentsMargins(5, 5, 5, 5)  # 设置布局的外边距
        left_layout.setSpacing(5)  # 设置布局中元素之间的间距

        # 需要根据seq生成charge list加入charge combo中
        self.charge_combo = QComboBox()
        left_layout.addWidget(QLabel("Charge:"))
        left_layout.addWidget(self.charge_combo)
        self.rna_seq_input.textChanged.connect(self.update_charge_combo)

        self.ion_mode_combo = QComboBox()
        self.ion_mode_combo.addItems(["-", "+"])
        left_layout.addWidget(QLabel("Ion Mode:"))
        left_layout.addWidget(self.ion_mode_combo)

        self.rna_model_button = QPushButton("Model Isotope Distribution")
        self.rna_model_button.clicked.connect(self.model_rna_distribution)

        button_layout = QHBoxLayout()
        button_layout.addStretch()
        button_layout.addWidget(self.rna_model_button)
        button_layout.addStretch()
        left_layout.addLayout(button_layout)
        layout.addLayout(left_layout)

        # Right side - Output
        right_layout = QVBoxLayout()
        # 添加设置控件
        settings_layout = self.create_settings_layout(self.rna_settings)
        right_layout.addLayout(settings_layout)
        
        # 设置canvas大小
        # 设置canvas的宽度和高度（像素）
        canvas_width = 500
        canvas_height = 400
        
        width_inches, height_inches, dpi = self.get_figure_width_height(self.rna_settings['figure_width2height'], canvas_width, canvas_height)
       
        self.rna_figure = Figure(figsize=(width_inches, height_inches), dpi=dpi)
        self.rna_canvas = FigureCanvas(self.rna_figure)
        self.rna_canvas.setFixedSize(canvas_width, canvas_height)

        scroll_area = QScrollArea()
        scroll_area.setWidgetResizable(True)
        scroll_area.setAlignment(Qt.AlignCenter)
        
        container = QWidget()
        container_layout = QVBoxLayout(container)
        container_layout.addWidget(self.rna_canvas, alignment=Qt.AlignCenter)
        container_layout.addStretch(1)
        container_layout.addStretch(1)
        
        scroll_area.setWidget(container)
        right_layout.addWidget(scroll_area)
        # 将按钮添加到布局中
        button_layout = QHBoxLayout()
        button_layout.addWidget(self.rna_copy_vector_button)
        button_layout.addWidget(self.rna_copy_png_button)
        right_layout.addLayout(button_layout)
                
        self.rna_copy_vector_button.clicked.connect(lambda: self.copy_figure_to_clipboard(self.rna_figure, 'svg', transparent=True))
        self.rna_copy_png_button.clicked.connect(lambda: self.copy_figure_to_clipboard(self.rna_figure, 'png', transparent=True))

        self.rna_table = QTableWidget()
        self.rna_table.setColumnCount(2)
        self.rna_table.setHorizontalHeaderLabels(["m/z", "Relative Intensity (%)"])
        self.rna_table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        right_layout.addWidget(self.rna_table)

        layout.addLayout(right_layout)
        tab.setLayout(layout)
        return tab

    @error_handler
    def load_modifications_into_UI(self, seq_type: str='RNA', *args, **kwargs):
        # print('seq_type', seq_type)
        modifications = load_modifications(seq_type)
        self.mod_combo.clear()  # 清除现有项目
        self.mod_combo.addItems(modifications)
    
    @error_handler
    def get_figure_width_height(self, figure_width2height_ratio, 
                                canvas_width = 500, canvas_height = 400,
                                *args, **kwargs):
        # setFixedSize中的单位是像素，需要将英寸转换为像素
        # 获取屏幕像素密度
        screen = QApplication.primaryScreen()
        dpi = screen.physicalDotsPerInch()
        
        ratio = figure_width2height_ratio
        
        if ratio >= 1:
            # 以宽度为基准
            width_pixels = canvas_width
            height_pixels = width_pixels / ratio
        else:
            # 以高度为基准
            height_pixels = canvas_height
            width_pixels = height_pixels * ratio
        
        # 将像素转换为英寸
        width_inches = width_pixels / dpi
        height_inches = height_pixels / dpi

        return width_inches, height_inches, dpi
    
    @error_handler
    def create_formula_tab(self, *args, **kwargs):
        tab = QWidget()
        layout = QHBoxLayout()

        # Left side - Input
        left_layout = QVBoxLayout()
        self.formula_input = PlaceholderTextEdit(placeholderText="Enter molecular formula (e.g., C(6)H(12)O(6))")
        left_layout.addWidget(QLabel("Molecular Formula:"))
        left_layout.addWidget(self.formula_input)

        # 默认是1
        self.charge_input = PlaceholderTextEdit(placeholderText="Enter charge (default: 1)")
        left_layout.addWidget(QLabel("Charge:"))
        left_layout.addWidget(self.charge_input)

        self.formula_ion_mode_combo = QComboBox()
        self.formula_ion_mode_combo.addItems(["+", "-"])
        left_layout.addWidget(QLabel("Ion Mode:"))
        left_layout.addWidget(self.formula_ion_mode_combo)

        self.formula_model_button = QPushButton("Model Isotope Distribution")
        self.formula_model_button.clicked.connect(self.model_formula_distribution)
        # self.formula_model_button.addStretch()
        button_layout = QHBoxLayout()
        button_layout.addStretch()
        button_layout.addWidget(self.formula_model_button)
        button_layout.addStretch()
        left_layout.addLayout(button_layout)
        # self.formula_model_button.addStretch()

        layout.addLayout(left_layout)

        # Right side - Output
        right_layout = QVBoxLayout()
        # 添加设置控件
        settings_layout = self.create_settings_layout(self.formula_settings)
        right_layout.addLayout(settings_layout)

        # 设置canvas大小
        # 设置canvas的宽度和高度（像素）
        canvas_width = 500
        canvas_height = 400
        width_inches, height_inches, dpi = self.get_figure_width_height(self.formula_settings['figure_width2height'], canvas_width, canvas_height)
       
        self.formula_figure = Figure(figsize=(width_inches, height_inches), dpi=dpi)
        self.formula_canvas = FigureCanvas(self.formula_figure)
        self.formula_canvas.setFixedSize(canvas_width, canvas_height)

        scroll_area = QScrollArea()
        scroll_area.setWidgetResizable(True)
        scroll_area.setAlignment(Qt.AlignCenter)
        
        container = QWidget()
        container_layout = QVBoxLayout(container)
        container_layout.addWidget(self.formula_canvas, alignment=Qt.AlignCenter)
        container_layout.addStretch(1)
        container_layout.addStretch(1)
        
        scroll_area.setWidget(container)
        right_layout.addWidget(scroll_area)

        # 将按钮添加到布局中
        button_layout = QHBoxLayout()
        button_layout.addWidget(self.formula_copy_vector_button)
        button_layout.addWidget(self.formula_copy_png_button)
        right_layout.addLayout(button_layout)
               
        # 连接按钮到相应的函数
        self.formula_copy_vector_button.clicked.connect(lambda: self.copy_figure_to_clipboard(self.formula_figure, 'svg', transparent=True))
        self.formula_copy_png_button.clicked.connect(lambda: self.copy_figure_to_clipboard(self.formula_figure, 'png', transparent=True))


        self.formula_table = QTableWidget()
        self.formula_table.setColumnCount(2)
        self.formula_table.setHorizontalHeaderLabels(["m/z", "Relative Intensity (%)"])
        self.formula_table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        right_layout.addWidget(self.formula_table)

        layout.addLayout(right_layout)
        tab.setLayout(layout)
        return tab

    @error_handler
    def create_settings_layout(self, settings, *args, **kwargs):
        settings_layout = QGridLayout()

        self.line_width_input = QLineEdit(str(settings['line_width']))
        self.marker_size_input = QLineEdit(str(settings['marker_size']))
        self.line_color_button = QPushButton("Line Color")
        self.line_color_button.clicked.connect(lambda: self.choose_color('line', settings))
        self.dot_color_button = QPushButton("Dot Color")
        self.dot_color_button.clicked.connect(lambda: self.choose_color('dot', settings))
        self.figure_width2height_input = QLineEdit(str(settings['figure_width2height']))

        self.update_button = QPushButton("Update Graph")
        self.update_button.clicked.connect(self.update_graph)

        settings_layout.addWidget(QLabel("Line Width:"), 0, 0)
        settings_layout.addWidget(self.line_width_input, 0, 1)
        settings_layout.addWidget(QLabel("Dot Size:"), 0, 2)
        settings_layout.addWidget(self.marker_size_input, 0, 3)
        settings_layout.addWidget(self.line_color_button, 0, 4)
        settings_layout.addWidget(self.dot_color_button, 0, 5)
        settings_layout.addWidget(QLabel("Figure Width/Height Ratio:"), 0, 6)
        settings_layout.addWidget(self.figure_width2height_input, 0, 7)
        settings_layout.addWidget(self.update_button, 1, 4, 1, 2)

        return settings_layout
    
    @error_handler
    def update_charge_combo(self, *args, **kwargs):
        seq_str = self.rna_seq_input.toPlainText().strip()
        if seq_str == self.rna_seq_input._placeholder_text:
                seq_str = ""  # 如果是占位符文本，则视为空
        
        if seq_str:
            seq = Sequence(seq_str, 
                       self.prime5_combo.currentText(), self.prime3_combo.currentText(),
                       self.seq_type_combo.currentText())
            max_charge = seq.get_len()
            charges = list(range(1, max_charge + 1))
            self.charge_combo.clear()
            self.charge_combo.addItems([str(charge) for charge in charges])
        else:
            self.charge_combo.clear()
            self.charge_combo.addItems(["1"])  # 默认是1


    @error_handler
    def model_rna_distribution(self, *args, **kwargs):
        seq_str = self.rna_seq_input.toPlainText().strip()  # Sequence
        seq_type = self.seq_type_combo.currentText()
        prime5 = self.prime5_combo.currentText()
        prime3 = self.prime3_combo.currentText()
        mod_info = self.mod_input.toPlainText().strip()
        charge = int(self.charge_combo.currentText())
        ion_mode = self.ion_mode_combo.currentText()
        if seq_str == self.rna_seq_input._placeholder_text:
                seq_str = ""  # 如果是占位符文本，则视为空
        seq = Sequence(seq_str, prime5, prime3, seq_type)
        if mod_info == self.mod_input._placeholder_text:
            mod_info = ""  # 如果是占位符文本，则视为空
        # e.g. of mod_info: 'Gm(0);Am(1)'
        mod_d = get_RNA_mod_d_fm_mod_str(mod_info, seq.get_len())

        if seq_type == 'RNA':
            formula = get_RNA_formula(seq, prime5, prime3, mod_d)
        elif seq_type == 'DNA':
            formula = get_DNA_formula(seq, prime5, prime3, mod_d)

        formula_str = gen_formula(formula)

        self.rna_print_peaks = self.calculate_distribution(formula_str, charge, ion_mode)
        self.plot_distribution(self.rna_print_peaks, self.rna_figure, self.rna_canvas, self.rna_settings)
        self.print_distribution_in_table(self.rna_print_peaks, self.rna_table)

    @error_handler
    def model_formula_distribution(self, *args, **kwargs):
        formula_str = self.formula_input.toPlainText()
        # formula_d = parse_formula(formula_str)
        # 这行代码用于获取电荷值：
        # 1. 从self.charge_input文本框获取用户输入的文本
        # 2. 如果用户没有输入任何内容（文本为空），则使用默认值"1"
        # 3. 将获取的文本转换为整数
        # 这样确保了即使用户没有输入电荷值，也会使用默认值1
        if self.charge_input.toPlainText() == self.charge_input._placeholder_text:
            charge = 1
        else:
            charge = int(self.charge_input.toPlainText())

        # charge = int(self.charge_input.toPlainText() or "1")
        ion_mode = self.formula_ion_mode_combo.currentText()

        self.formula_print_peaks = self.calculate_distribution(formula_str, charge, ion_mode)
        self.plot_distribution(self.formula_print_peaks, self.formula_figure, self.formula_canvas, self.formula_settings)
        self.print_distribution_in_table(self.formula_print_peaks, self.formula_table)
        

    @error_handler
    def calculate_distribution(self, formula, charge, ion_mode, *args, **kwargs):
        # Calculate isotope distribution
        e = emass.EMass()
        if ion_mode == "+":
            charge = charge
        elif ion_mode == '-':
            charge = -charge
        result, rel_result = e.calculate(formula, charge=charge)
        
        # 过滤rel_result,止显示rel intensity保留四位小数之后，大于0的peak
        print_peaks = [p for p in rel_result if round(p.rel_area, 4) > 0.0000]
        return print_peaks
    
    @error_handler
    def plot_distribution(self, print_peaks, figure, canvas, settings, *args, **kwargs):
        # 清除画布并重新绘制以提高性能
        figure.clear()
        width_inches, height_inches, dpi = \
            self.get_figure_width_height(settings['figure_width2height'])
        # 设置figure大小
        figure.set_size_inches(width_inches, height_inches)

        # 在画布上添加子图
        ax = figure.add_subplot(111)
        masses = [peak.mass for peak in print_peaks]
        intensities = [peak.rel_area for peak in print_peaks]
        ax.vlines(masses, [0]*len(masses), intensities, 
                  linewidths=settings['line_width'], 
                  colors=settings['line_color'])
        ax.scatter(masses, intensities, 
                   s=settings['marker_size'], 
                   color=settings['marker_color'], 
                   zorder=3)
        ax.set_xlabel("m/z")
        ax.set_ylabel("Relative Intensity")
        ax.spines['bottom'].set_position('zero')  # 将x轴移动到y=0的位置
        # 设置y轴的下限为0，防止向下延伸
        ax.set_ylim(bottom=0)
        
        # 增加tight显示
        canvas.figure.tight_layout()
        canvas.draw()


    @error_handler
    def print_distribution_in_table(self, print_peaks, table, *args, **kwargs):
        # Display results in table
        table.setRowCount(len(print_peaks))
        for i, peak in enumerate(print_peaks):
            table.setItem(i, 0, QTableWidgetItem(f"{peak.mass:.4f}"))
            table.setItem(i, 1, QTableWidgetItem(f"{peak.rel_area:.4f}"))

    @error_handler
    def closeEvent(self, event, *args, **kwargs):
        self.save_settings()
        event.accept()

    @error_handler
    def copy_figure_to_clipboard(self, figure, format='png', transparent=True):
        
        clipboard = QApplication.clipboard()
        # pixmap = self.rna_canvas.grab() if self.tab_widget.currentIndex() == 0 else self.formula_canvas.grab()
        # clipboard.setPixmap(pixmap)
        if format == 'svg':
            
            buffer = io.BytesIO()
            figure.savefig(buffer, format='svg', transparent=transparent, bbox_inches='tight')
            svg_data = buffer.getvalue().decode()
            
            mime_data = QMimeData()
            mime_data.setData('image/svg+xml', QByteArray(svg_data.encode()))
            
            clipboard = QApplication.clipboard()
            clipboard.setMimeData(mime_data)
            
            # print("SVG图像已复制到剪贴板")
            try:
                clipboard.setText(svg_data)
                # print("SVG数据已成功复制为文本")
            except Exception as e:
                # print(f"复制SVG数据时出错: {str(e)}")
                raise e
            
            # print(f"剪贴板内容类型: {clipboard.mimeData().formats()}")
            # print(f"剪贴板SVG数据长度: {len(clipboard.text())}")
            # print("SVG图像已复制到剪贴板")
            # 添加错误处理和日志记录
            try:
                clipboard.setText(svg_data)  # 尝试将SVG数据作为文本复制
                # print("SVG数据已复制到剪贴板")
            except Exception as e:
                # print(f"复制SVG数据时出错: {str(e)}")
                raise e
                
            # 检查剪贴板内容
            # print(f"剪贴板内容类型: {clipboard.mimeData().formats()}")
            # print(f"剪贴板SVG数据长度: {len(clipboard.text())}")
        elif format == 'png':
            buffer = io.BytesIO()
            figure.savefig(buffer, format='png', transparent=transparent, dpi=300)
            qimage = QImage.fromData(buffer.getvalue())
            clipboard.setImage(qimage)
        buffer.close()

    @error_handler
    def update_modification_var(self, seq_type='RNA'):
        # 更新界面上的修饰信息
        self.load_modifications_into_UI(seq_type)

    @error_handler
    def update_termini_var(self, termini):
        # 重新读取末端ini文件
        # rnautil.update_termini_manager(termini)
        # 更新界面上的末端信息
        self.load_termini_into_UI(termini)

    @error_handler
    def load_termini_into_UI(self, termini):
        # 假设有用于显示5'和3'末端的下拉菜单
        if termini == 5 and hasattr(self, 'prime5_combo'):
            self.prime5_combo.clear()
            prime5_termini = get_termini_info_ls(termini=5)
            self.prime5_combo.addItems(prime5_termini)
        elif termini == 3 and hasattr(self, 'prime3_combo'):
            self.prime3_combo.clear()
            prime3_termini = get_termini_info_ls(termini=3)
            self.prime3_combo.addItems(prime3_termini)


from PySide6.QtCore import QThread, Signal

class UpdateThread(QThread):
    update_finished = Signal(object)

    def __init__(self, update_func):
        super().__init__()
        self.update_func = update_func

    def run(self):
        result = self.update_func()
        self.update_finished.emit(result)


# if __name__ == '__main__':
#     app = QApplication(sys.argv)
#     ex = IsotopeDistributionModeler()
#     ex.show()
#     sys.exit(app.exec_())