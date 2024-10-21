import sys
from PyQt5.QtWidgets import (QWidget, QVBoxLayout, QHBoxLayout, QPushButton, QLabel, 
                             QApplication, QTabWidget, QComboBox, QTableWidget, 
                             QTableWidgetItem, QHeaderView, QSizePolicy, QGroupBox,
                             QMessageBox)
from PyQt5.QtSvg import QSvgRenderer
from PyQt5.QtCore import Qt, QByteArray, QMimeData, QBuffer
from PyQt5.QtGui import QClipboard, QFont, QImage, QPainter
from matplotlib.backends.backend_qt5agg import FigureCanvasQTAgg as FigureCanvas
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
        self.initUI()

    @error_handler
    def initUI(self, *args, **kwargs):
        layout = QVBoxLayout()
        
        # Create tab widget
        self.tab_widget = QTabWidget()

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
        # self.rna_model_button.addStretch()
        left_layout.addWidget(self.rna_model_button)
        # self.rna_model_button.addStretch()

        layout.addLayout(left_layout)

        # Right side - Output
        right_layout = QVBoxLayout()
        self.rna_figure = Figure(figsize=(5, 4), dpi=100)
        self.rna_canvas = FigureCanvas(self.rna_figure)
        right_layout.addWidget(self.rna_canvas)
        # 将按钮添加到布局中
        button_layout = QHBoxLayout()
        button_layout.addWidget(self.rna_copy_vector_button)
        button_layout.addWidget(self.rna_copy_png_button)
        right_layout.addLayout(button_layout)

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
        print('seq_type', seq_type)
        modifications = load_modifications(seq_type)
        self.mod_combo.clear()  # 清除现有项目
        self.mod_combo.addItems(modifications)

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
        left_layout.addWidget(self.formula_model_button)
        # self.formula_model_button.addStretch()

        layout.addLayout(left_layout)

        # Right side - Output
        right_layout = QVBoxLayout()
        self.formula_figure = Figure(figsize=(5, 4), dpi=100)
        self.formula_canvas = FigureCanvas(self.formula_figure)
        right_layout.addWidget(self.formula_canvas)
        # 将按钮添加到布局中
        button_layout = QHBoxLayout()
        button_layout.addWidget(self.formula_copy_vector_button)
        button_layout.addWidget(self.formula_copy_png_button)
        right_layout.addLayout(button_layout)

        self.formula_table = QTableWidget()
        self.formula_table.setColumnCount(2)
        self.formula_table.setHorizontalHeaderLabels(["m/z", "Relative Intensity (%)"])
        self.formula_table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        right_layout.addWidget(self.formula_table)

        layout.addLayout(right_layout)
        tab.setLayout(layout)
        return tab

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
            self.charge_combo.addItems(["1"])


    @error_handler
    def model_rna_distribution(self, *args, **kwargs):
        seq_str = self.rna_seq_input.toPlainText()  # Sequence
        seq_type = self.seq_type_combo.currentText()
        prime5 = self.prime5_combo.currentText()
        prime3 = self.prime3_combo.currentText()
        mod_info = self.mod_input.toPlainText()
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

        self.calculate_and_display_distribution(formula_str, charge, ion_mode, self.rna_figure, self.rna_canvas, self.rna_table)

    @error_handler
    def model_formula_distribution(self, *args, **kwargs):
        formula_str = self.formula_input.toPlainText()
        # formula_d = parse_formula(formula_str)
        # 这行代码用于获取电荷值：
        # 1. 从self.charge_input文本框获取用户输入的文本
        # 2. 如果用户没有输入任何内容（文本为空），则使用默认值"1"
        # 3. 将获取的文本转换为整数
        # 这样确保了即使用户没有输入电荷值，也会使用默认值1
        charge = int(self.charge_input.toPlainText() or "1")
        ion_mode = self.formula_ion_mode_combo.currentText()

        self.calculate_and_display_distribution(formula_str, charge, ion_mode, 
                                                self.formula_figure, self.formula_canvas, 
                                                self.formula_table)

    @error_handler
    def calculate_and_display_distribution(self, formula, charge, ion_mode, figure, canvas, table, *args, **kwargs):
        # Calculate isotope distribution
        e = emass.EMass()
        if ion_mode == "+":
            charge = charge
        elif ion_mode == '-':
            charge = -charge
        result, rel_result = e.calculate(formula, charge=charge)
        
        # 过滤rel_result,止显示rel intensity保留四位小数之后，大于0的peak
        print_peaks = [p for p in rel_result if round(p.rel_area, 4) > 0.0000]

        # Plot distribution
        figure.clear()
        ax = figure.add_subplot(111)
        masses = [peak.mass for peak in print_peaks]
        intensities = [peak.rel_area for peak in print_peaks]
        ax.vlines(masses, [0]*len(masses), intensities, linewidths=1)
        ax.scatter(masses, intensities, s=10, color='blue', zorder=3)
        ax.set_xlabel("m/z")
        ax.set_ylabel("Relative Intensity")
        # ax.spines['left'].set_position('zero')  # 将y轴移动到x=0的位置
        ax.spines['bottom'].set_position('zero')  # 将x轴移动到y=0的位置
        # 设置y轴的下限为0，防止向下延伸
        ax.set_ylim(bottom=0)
        # 移除y轴下方的刻度线
        # ax.tick_params(axis='y', which='both', bottom=False, top=False, labelbottom=False)
        # ax.spines['right'].set_visible(False)  # 隐藏右边框
        # ax.spines['top'].set_visible(False)  # 隐藏上边框
        canvas.draw()

        # 连接按钮到相应的函数
        # 区分RNA和分子式标签页
        if self.tab_widget.currentIndex() == 0:  # RNA标签页
            self.rna_copy_vector_button.clicked.connect(lambda: self.copy_figure_to_clipboard(self.rna_figure, 'svg', transparent=True))
            self.rna_copy_png_button.clicked.connect(lambda: self.copy_figure_to_clipboard(self.rna_figure, 'png', transparent=True))
        else:  # 分子式标签页
            self.formula_copy_vector_button.clicked.connect(lambda: self.copy_figure_to_clipboard(self.formula_figure, 'svg', transparent=True))
            self.formula_copy_png_button.clicked.connect(lambda: self.copy_figure_to_clipboard(self.formula_figure, 'png', transparent=True))

        
        # Display results in table
        table.setRowCount(len(print_peaks))
        for i, peak in enumerate(print_peaks):
            table.setItem(i, 0, QTableWidgetItem(f"{peak.mass:.4f}"))
            table.setItem(i, 1, QTableWidgetItem(f"{peak.rel_area:.4f}"))

    @error_handler
    def closeEvent(self, event, *args, **kwargs):
        event.accept()

    @error_handler
    def copy_figure_to_clipboard(self, figure, format='png', transparent=True):
        
        clipboard = QApplication.clipboard()
        # pixmap = self.rna_canvas.grab() if self.tab_widget.currentIndex() == 0 else self.formula_canvas.grab()
        # clipboard.setPixmap(pixmap)
        if format == 'svg':
            
            buffer = io.BytesIO()
            figure.savefig(buffer, format='svg', transparent=transparent)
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


if __name__ == '__main__':
    app = QApplication(sys.argv)
    ex = IsotopeDistributionModeler()
    ex.show()
    sys.exit(app.exec_())