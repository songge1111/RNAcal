import markdown
from PySide6.QtWidgets import QDialog, QVBoxLayout, QTextBrowser
from PySide6.QtCore import Qt
import os, sys
from configpath import manual_path, image_path
import inspect
from functools import wraps


class ManualDialog(QDialog):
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
            self.resize(1500, 600)
            self.initUI()
        except Exception as e:
            current_function = inspect.currentframe().f_code.co_name
            self.showError(f"Error in {current_function}: {str(e)}")
    
    @error_handler
    def __init__(self, parent=None, *args, **kwargs):
        super().__init__(parent)
        self.setWindowTitle("RNAcal User Manual")
        self.setGeometry(100, 100, 600, 400)

        layout = QVBoxLayout()
        self.text_browser = QTextBrowser()
        self.text_browser.setOpenExternalLinks(True)
        layout.addWidget(self.text_browser)
        self.setLayout(layout)

        self.load_manual()

    @error_handler
    def load_manual(self, *args, **kwargs):
        try:
            with open(manual_path, 'r', encoding='utf-8') as file:
                md_content = file.read()
            # 将Markdown内容转换为HTML，并传入图片路径
            html_content = markdown.markdown(
                md_content,
                extensions=['md_in_html'],
                output_format='html5',
                extension_configs={
                    'markdown.extensions.extra': {
                        'base_path': image_path
                    }
                }
            )
            
            # 设置 QTextBrowser 的搜索路径
            self.text_browser.setSearchPaths([image_path])

            # manual.md文件的内容不需要改变
            # 这里的代码只是处理现有的manual.md文件内容
            # manual.md文件中的图片路径也不需要改变，因为：
            # 1. 我们在markdown.markdown()函数中设置了base_path
            # 2. 我们为QTextBrowser设置了搜索路径
            # 这两步操作确保了即使manual.md中使用相对路径，图片也能正确显示
            self.text_browser.setHtml(html_content)
        except FileNotFoundError:
            self.text_browser.setPlainText("Manual file not found.")
        except Exception as e:
            self.text_browser.setPlainText(f"Error loading manual: {str(e)}")