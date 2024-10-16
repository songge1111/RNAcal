import markdown
from PyQt5.QtWidgets import QDialog, QVBoxLayout, QTextBrowser
from PyQt5.QtCore import Qt
import os

class ManualDialog(QDialog):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("RNAcal User Manual")
        self.setGeometry(100, 100, 600, 400)

        layout = QVBoxLayout()
        self.text_browser = QTextBrowser()
        self.text_browser.setOpenExternalLinks(True)
        layout.addWidget(self.text_browser)
        self.setLayout(layout)

        self.load_manual()

    def load_manual(self):
        manual_path = os.path.join('configfiles', 'manual.md')
        try:
            with open(manual_path, 'r', encoding='utf-8') as file:
                md_content = file.read()
            html_content = markdown.markdown(md_content)
            self.text_browser.setHtml(html_content)
        except FileNotFoundError:
            self.text_browser.setPlainText("Manual file not found.")
        except Exception as e:
            self.text_browser.setPlainText(f"Error loading manual: {str(e)}")