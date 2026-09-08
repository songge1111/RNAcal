import time, datetime
import pandas as pd
import numpy as np


def get_timestr():
    """
    返回当前时间字符串
    :return: timestr
    """
    # 获取时间戳
    timestamp = time.time()
    # 将时间戳转化成日期时间对象
    datatime_obj = datetime.datetime.fromtimestamp(timestamp)
    # 将日期时间对象格式化为字符串
    timestr = datatime_obj.strftime("%Y-%m-%d_%H-%M-%S")  # e.g. 2023-05-11_15-30-00

    return timestr


# print(get_timestr())

def combine_valuecounts_to_dataframe(x, se, column):
    """
    将value_counts得到的se根据dataframe中的column合并到df中
    :param se: 对dataframe的column列求value_counts得到的series
    :param column: 求value_counts的column
    :return:
    """
    indexes = list(se.index)
    for i in indexes:
        if x[column] == i:
            return se[i]
        else:
            continue

    return np.NAN