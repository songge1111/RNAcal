# 输入序列列表，或者序列的CSV（csv文件要求第一行是Title，‘Sequence’），给定ion mode，输入目标离子类型以及目标长度（目标长度根据离子类型自动计算，abcd就是从5’端算长度，wxyz就是从3‘端算长度）
# 对每条序列计算sequencing ions。从中选择用户需要的目标离子。
# 输出这种离子的目标碎片离子质量
# 总结：这个脚本功能是批量生成特征碎片离子质量。适用于MRM，PRM实验中选择目标碎片离子。

import os
import sys


def batch_fragment_feature_ions(sequence_list, output_file, prime5, prime3, mod_d, prec_c, ion_mode):

    pass

def main():
    sequence_list = [
        'UAUAUGCAAGUCCGGCCAGAC', 
        'UAUAUGCAAGUCCGGCCACAC', 
        'UGUAUGCAAGUCCGGCCAGAC', 
        'UGUAUGCAAGUCCGGCCACAC'
    ]
    output_file = "sg-STD2-2sites-4mix_feature_fragments_results.csv"

    # 这里需要根据实际情况设置其他参数
    prime5 = "OH"
    prime3 = "OH"
    mod_d = {}
    prec_c = None
    ion_mode = "-"

    batch_fragment_feature_ions(sequence_list, output_file, prime5, prime3, mod_d, prec_c, ion_mode)

if __name__ == "__main__":
    main()
    pass