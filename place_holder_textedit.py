from PySide6.QtGui import (QPalette, QColor)
from PySide6.QtWidgets import QTextEdit
from PySide6.QtCore import Qt, QSize


class PlaceholderTextEdit(QTextEdit):
    def __init__(self, *args, **kwargs):
        self._placeholder_text = kwargs.pop('placeholderText', '')
        super().__init__(*args, **kwargs)
        # 设置初始文本颜色为灰色
        palette = self.palette()
        palette.setColor(QPalette.Text, QColor(Qt.gray))
        self.setPalette(palette)

        self._placeholder_active = True
        self.setPlaceholderText(self._placeholder_text)
    
    def sizeHint(self):
        # 返回一个建议的尺寸，高度是宽度的0.1倍
        width = self.width()
        return QSize(width, int(width * 0.05))

    def setPlaceholderText(self, text):
        self._placeholder_text = text
        if self._placeholder_active:
            self.setPlainText(text)
            # self.setTextColor(QColor(Qt.gray))  # 将颜色设置为灰色

    def focusInEvent(self, event):
        if self._placeholder_active:
            self.clear()
            # 设置文本颜色为黑色
            palette = self.palette()
            palette.setColor(QPalette.Text, QColor(Qt.black))
            self.setPalette(palette)
            self._placeholder_active = False
            
        super().focusInEvent(event)

    def focusOutEvent(self, event):
        if self.toPlainText() == '':
            self._placeholder_active = True
            self.setPlainText(self._placeholder_text)
            # 设置文本颜色为灰色
            palette = self.palette()
            palette.setColor(QPalette.Text, QColor(Qt.gray))
            self.setPalette(palette)
            # self.setTextColor(QColor(Qt.gray))  # 将颜色设置为灰色
        super().focusOutEvent(event)

    def keyPressEvent(self, event):
        if self._placeholder_active:
            self.clear()
            self._placeholder_active = False
            # 设置文本颜色为黑色
            palette = self.palette()
            palette.setColor(QPalette.Text, QColor(Qt.black))
            self.setPalette(palette)
        super().keyPressEvent(event)

    # def paintEvent(self, event):
    #     super().paintEvent(event)
    #     if self._placeholder_active:
    #         self.setTextColor(QColor(Qt.gray))  # 确保占位符文本始终为灰色
