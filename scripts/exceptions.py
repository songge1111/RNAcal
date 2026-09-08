
class SpectrumViewerError(Exception):
    """spectrumViewer软件中的基础异常类"""
    pass


class InvalidInputError(SpectrumViewerError):
    """当输入无效或不符合预期时抛出"""
    pass


class CalculationError(SpectrumViewerError):
    """计算过程中发生错误时抛出"""
    pass


class DataLoadError(SpectrumViewerError):
    """数据加载失败时抛出"""
    pass
