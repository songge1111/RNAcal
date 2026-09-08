#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# 此脚本功能：用户输入序列列表，批量生成每条序列各种价态的母离子mz以及化学式。

import csv
import argparse
import sys
import os
import warnings
import re

# 抑制 Intel MKL 警告信息
os.environ['MKL_SERVICE_FORCE_INTEL'] = '1'
warnings.filterwarnings('ignore', category=UserWarning, module='pandas')
warnings.filterwarnings('ignore', message='.*Intel.*MKL.*')

# 确保能够找到 RNA_utils_vcurrent 模块
# 获取脚本所在目录，并将其添加到 sys.path
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

import RNA_utils_vcurrent as rnautil
import pandas as pd


def batch_process_sequences(sequence_list, output_file, prime5, prime3, mod_d, prec_c, ion_mode, adduct='', seq_type='RNA', decimal_digits=4, mysep='\t'):
    with open(output_file, 'w', newline='') as csvfile:
        csv_writer = csv.writer(csvfile, quoting=csv.QUOTE_MINIMAL)
        all_precursor_peaks = []
        all_precursor_peaks.extend([f"Seq{mysep}Ion Type{mysep}Charge{mysep}Mono MZ{mysep}Highest MZ{mysep}Formula{mysep}Formula Style1"])
        for seq in sequence_list:
            # (self, sequence_str: str, termini5: str, termini3: str, 
                #  seq_type: str, error_callback=None):
            precursor_peaks = rnautil.get_precursor_peaks_str(
                rnautil.Sequence(seq, prime5, prime3, seq_type='RNA'), prime5, prime3, mod_d, len(seq), ion_mode, adduct=adduct,
                seq_type=seq_type, round_num=decimal_digits, sep=mysep
            )
            precursor_peaks_lines = precursor_peaks.strip().split('\n')
            precursor_peaks_with_seq = [f"{seq}{mysep}{line}" for line in precursor_peaks_lines[2:]]
            # 将当前序列的precursor peaks添加到列表中
            all_precursor_peaks.extend(precursor_peaks_with_seq)

        # 处理完所有序列后，将结果写入CSV文件
        for peak in all_precursor_peaks:
            csv_writer.writerow([peak])

    print(f"Batch processing completed. Results saved to {output_file}")


def get_precursor_peaks(name, sequence_list, prime5, prime3, mod_d, ion_mode, adduct='', seq_type='RNA'):
    """
    计算序列列表中每条序列的母离子信息
    
    Args:
        sequence_list: 序列列表
        prime5: 5'端修饰
        prime3: 3'端修饰 
        mod_d: 修饰字典
        ion_mode: 离子模式(+/-)
        adduct: 加合离子
        seq_type: 序列类型
        
    Returns:
        precursor_peaks_list: 包含所有序列母离子信息的列表
    """
    precursor_peaks_list = []
    # (seq, mass, mass_to_id[mass], seq_counts[seq] > 1)
    # (seq, mass, i, mass_to_id[mass], seq_counts[seq] > 1)
    for seq, mass, seqID, massID, isSingleSeq in sequence_list:
        # 为每条序列创建Sequence对象
        seq_obj = rnautil.Sequence(seq, prime5, prime3, seq_type=seq_type)
        
        # 计算mass
        prec_mass = 0.0
        if seq_type == 'RNA':
            prec_mass = rnautil.cal_RNA_molecuMass_fm_seq(seq_obj, prime5, prime3, mod_d)
        elif seq_type == 'DNA':
            prec_mass = rnautil.cal_DNA_molecuMass_fm_seq(seq_obj, prime5, prime3, mod_d)
        elif seq_type == 'RNADNA':
            prec_mass = rnautil.cal_RNADNA_molecuMass_fm_seq(seq_obj, prime5, prime3, mod_d)

        # 计算formula
        formu_d = {}
        if seq_type == 'RNA':
            formu_d = rnautil.get_RNA_formula(seq_obj, prime5, prime3, mod_d)
        elif seq_type == 'DNA':
            formu_d = rnautil.get_DNA_formula(seq_obj, prime5, prime3, mod_d)
        elif seq_type == 'RNADNA':
            formu_d = rnautil.get_RNADNA_formula(seq_obj, prime5, prime3, mod_d)
        
        # 计算highest mass
        formu_str = rnautil.gen_formula(formu_d)
        h_prec_mass = rnautil.get_highest_isotope_mass(formu_str)

        # 获取可能的电荷状态(根据序列长度)
        max_charge = len(seq)
        charges = range(1, max_charge + 1)
        
        # 根据离子模式确定质子的符号
        proton_mass = rnautil.get_proton_mass(ion_mode)
        # 计算每个电荷态的m/z值
        for z in charges:
            # 考虑电性计算m/z值
            mono_mz = (prec_mass + z * proton_mass) / z
            highest_mz = (h_prec_mass + z * proton_mass) / z
            
            peak_info = {
                'name': name,
                'seqID': seqID,
                'massID': massID,
                'isSingleSeq': isSingleSeq,
                'sequence': seq,
                'ion_type': f"M{z}{ion_mode}",
                'charge': z,
                'mono_mz': mono_mz,
                'highest_mz': highest_mz,
                'formula': formu_str
            }
            precursor_peaks_list.append(peak_info)
            
    return precursor_peaks_list


def parse_degenerate_sequence(seq):
    # 如果序列中没有括号,直接返回单个序列的列表
    if '(' not in seq:
        return [seq]
        
    # 找到第一对括号的位置
    start = seq.find('(')
    end = seq.find(')')
    
    # 获取括号前的序列
    prefix = seq[:start]
    # 获取括号中的可变碱基,以逗号分隔
    variants = seq[start+1:end].split(',')
    # 获取括号后的序列
    suffix = seq[end+1:]
    
    # 递归处理剩余部分
    suffix_sequences = parse_degenerate_sequence(suffix)
    
    # 组合所有可能的序列
    result = []
    for variant in variants:
        for suffix_seq in suffix_sequences:
            result.append(prefix + variant + suffix_seq)
            
    return result
    
def filter_precursor_peaks(prec_info_list, ion_mode, negminmz=500, neghighestmz=2000, 
                             posminmz=800, poshighestmz=5000):
    """
    根据离子模式和mz范围筛选母离子信息
    
    Args:
        prec_info_list: 母离子信息列表
        ion_mode: 离子模式 "+" 或 "-"
        negminmz: 负离子模式下的最小mz
        neghighestmz: 负离子模式下的最大mz
        posminmz: 正离子模式下的最小mz 
        poshighestmz: 正离子模式下的最大mz
        
    Returns:
        filtered_list: 筛选后的母离子信息列表
    """
    filtered_list = []
    
    for prec_info in prec_info_list:
        monomz = prec_info.get('mono_mz', 0)
        highestmz = prec_info.get('highest_mz', 0)
        
        if ion_mode == '-':
            if monomz > negminmz and highestmz < neghighestmz:
                filtered_list.append(prec_info)
        elif ion_mode == '+':
            if monomz > posminmz and highestmz < poshighestmz:
                filtered_list.append(prec_info)
                
    return filtered_list


    # 生成QE或者lumos上的inclusion list
def generate_inclusion_list(prec_info_list, instrument_type, ion_mode):
    """
    生成QE或Lumos的inclusion list
    
    Args:
        prec_info_list: 母离子信息列表
        instrument_type: 'QE'或'Lumos'或'both' 
        ion_mode: '+'或'-'
    
    Returns:
        inclusion_lists: 字典,key为仪器类型,value为对应的inclusion list
    """
    # 从prec_info中提取highest mz和charge信息
    mz_charge_pairs = []
    for prec_info in prec_info_list:
        highest_mz = prec_info['highest_mz']  
        charge = prec_info['charge']
        mz_charge_pairs.append((highest_mz, charge))
        
    inclusion_lists = {}
    
    # 生成QE的inclusion list
    if instrument_type in ['QE', 'both']:
        qe_list = []
        for mz, charge in mz_charge_pairs:
            row = [mz, '', '', '', charge]  # mz后空3列
            row.append('Positive' if ion_mode == '+' else 'Negative')
            qe_list.append(row)
        inclusion_lists['QE'] = qe_list
        
    # 生成Lumos的inclusion list  
    if instrument_type in ['Lumos', 'both']:
        lumos_list = []
        for mz, charge in mz_charge_pairs:
            row = ['', '', '', mz, charge]  # 前空3列,再写mz和charge
            lumos_list.append(row)
        inclusion_lists['Lumos'] = lumos_list
        
    return inclusion_lists
    

def sort_sequences_by_mass(sequences, prime5, prime3, mod_d, seq_type='RNA'):
    """
    将序列按照质量从小到大排序
    
    Args:
        sequences: 序列列表
        prime5: 5'端修饰
        prime3: 3'端修饰  
        mod_d: 修饰字典
        
    Returns:
        sorted_sequences: 排序后的序列列表
        seq_mass_pairs: 序列和质量的配对列表
    """
    # 计算每条序列的质量并排序
    seq_mass_pairs = []
    for seq in sequences:
        # 创建Sequence对象
        seq_obj = rnautil.Sequence(seq, prime5, prime3, seq_type=seq_type)
        # 计算序列质量
        if seq_type == 'RNA':
            mass = rnautil.cal_RNA_molecuMass_fm_seq(seq_obj, prime5, prime3, mod_d)
        elif seq_type == 'DNA':
            mass = rnautil.cal_DNA_molecuMass_fm_seq(seq_obj, prime5, prime3, mod_d)
        elif seq_type == 'RNADNA':
            mass = rnautil.cal_RNADNA_molecuMass_fm_seq(seq_obj, prime5, prime3, mod_d)
        seq_mass_pairs.append((seq, mass))
        
    # 统计每个序列出现的次数
    mass_counts = {}
    for _, mass in seq_mass_pairs:
        mass_counts[mass] = mass_counts.get(mass, 0) + 1

    # 按质量排序,保持相同质量序列的原始顺序(使用stable sort) 
    seq_mass_pairs.sort(key=lambda x: x[1])

    # 为每个不同的质量值分配一个唯一的ID
    unique_masses = []
    seen_masses = set()
    for _, mass in seq_mass_pairs:
        if mass not in seen_masses:
            unique_masses.append(mass)
            seen_masses.add(mass)
    mass_to_id = {mass: i+1 for i, mass in enumerate(unique_masses)}
    # 为每个序列添加massID
    # 为每个序列添加isSingleSeq标记
    seq_mass_pairs = [(seq, mass, i+1, mass_to_id[mass], mass_counts[mass] == 1) for i, (seq, mass) in enumerate(seq_mass_pairs)]
    
    # 提取排序后的序列
    sorted_sequences = [pair[0] for pair in seq_mass_pairs]
    
    return sorted_sequences, seq_mass_pairs


def parse_mod_string(mod_str):
    """
    解析修饰字符串为 mod_d 字典
    支持格式: 'Gm(0);Am(1)' 或空字符串/None
    """
    if mod_str is None:
        return {}
    try:
        if pd.isna(mod_str):
            return {}
    except (TypeError, ValueError):
        pass
    
    mod_str = str(mod_str).strip()
    if not mod_str or mod_str == '':
        return {}
    return rnautil.get_RNA_mod_d_fm_mod_str(mod_str)


def detect_sequence_type(sequence_str):
    """
    自动检测序列类型（基于 ini 文件配置）
    返回: 'RNA', 'DNA', 'RNADNA', 或 None（无法确定）
    """
    sequence_str = str(sequence_str).strip().upper()
    if not sequence_str:
        return None
    
    rna_residue_d = rnautil.ResidueManager().rna_n14_residue_d
    dna_residue_d = rnautil.ResidueManager().dna_n14_residue_d
    
    # 合并两个字典用于解析（DNA 的会覆盖 RNA 的同名项，但由于 DNA 有 d 前缀，不会冲突）
    combined_residue_d = {**rna_residue_d, **dna_residue_d}
    
    # 尝试解析序列
    try:
        # 按长度降序排序，确保优先匹配较长的名称
        residue_names = sorted(combined_residue_d.keys(), key=len, reverse=True)
        pattern = '|'.join(re.escape(name) for name in residue_names)
        
        has_rna_residue = False
        has_dna_residue = False
        
        temp_seq = sequence_str
        while temp_seq:
            match = re.match(pattern, temp_seq)
            if match:
                residue_name = match.group(0)
                if residue_name in combined_residue_d:
                    # 检查是 RNA 还是 DNA residue
                    if residue_name in dna_residue_d:
                        has_dna_residue = True
                    if residue_name in rna_residue_d:
                        has_rna_residue = True
                    temp_seq = temp_seq[len(residue_name):]
                else:
                    return None  # 无法解析
            else:
                return None  # 无法解析
        
        # 根据检测到的 residue 类型判断
        if has_dna_residue and has_rna_residue:
            return 'RNADNA'
        elif has_dna_residue:
            return 'DNA'
        elif has_rna_residue:
            return 'RNA'
        else:
            # 默认返回 RNA（向后兼容）
            return 'RNA'
    except Exception:
        return None


def try_parse_sequence(sequence_str, residue_dict):
    """
    尝试用给定的 residue 字典解析序列
    返回: True 如果能够完全解析，False 否则
    """
    try:
        residue_names = sorted(residue_dict.keys(), key=len, reverse=True)
        pattern = '|'.join(re.escape(name) for name in residue_names)
        temp_seq = sequence_str.upper()
        
        while temp_seq:
            match = re.match(pattern, temp_seq)
            if match:
                residue_name = match.group(0)
                if residue_name in residue_dict:
                    temp_seq = temp_seq[len(residue_name):]
                else:
                    return False
            else:
                return False
        return True
    except Exception:
        return False


def process_single_row(row, default_prime5, default_prime3, default_mod_d, default_ion_mode, default_seq_type,
                       use_cmdline_prime5=False, use_cmdline_prime3=False, 
                       use_cmdline_mod_d=False, use_cmdline_ion_mode=False, use_cmdline_seq_type=False):
    """
    处理单行数据，从行中提取参数或使用默认值
    
    Args:
        row: pandas Series，包含一行数据
        default_prime5: 默认的 5' 端修饰
        default_prime3: 默认的 3' 端修饰
        default_mod_d: 默认的修饰字典
        default_ion_mode: 默认的离子模式
        default_seq_type: 默认的序列类型
        use_cmdline_prime5: 是否使用命令行提供的 prime5（如果是，不从 Excel 读取）
        use_cmdline_prime3: 是否使用命令行提供的 prime3（如果是，不从 Excel 读取）
        use_cmdline_mod_d: 是否使用命令行提供的 mod_d（如果是，不从 Excel 读取）
        use_cmdline_ion_mode: 是否使用命令行提供的 ion_mode（如果是，不从 Excel 读取）
        use_cmdline_seq_type: 是否使用命令行提供的 seq_type（如果是，不从 Excel 读取）
        
    Returns:
        tuple: (prime5, prime3, mod_d, ion_mode, seq_type)
    """
    # 尝试从行中读取参数（如果命令行没有提供）
    prime5 = default_prime5
    prime3 = default_prime3
    if isinstance(default_mod_d, dict):
        mod_d = default_mod_d.copy()
    else:
        mod_d = {}
    ion_mode = default_ion_mode
    seq_type = default_seq_type
    
    # 检查是否有 prime5 列（如果命令行没有提供）
    if not use_cmdline_prime5:
        for col in ['prime5', 'Prime5', 'PRIME5', '5prime', '5\'']:
            if col in row.index and pd.notna(row[col]):
                prime5 = str(row[col]).strip()
                break
    
    # 检查是否有 prime3 列（如果命令行没有提供）
    if not use_cmdline_prime3:
        for col in ['prime3', 'Prime3', 'PRIME3', '3prime', '3\'']:
            if col in row.index and pd.notna(row[col]):
                prime3 = str(row[col]).strip()
                break
    
    # 检查是否有 mod 列（支持多种列名，如果命令行没有提供）
    if not use_cmdline_mod_d:
        for col in ['mod', 'Mod', 'MOD', 'modification', 'Modification', 'MODIFICATION', 
                    'mods', 'Mods', 'MODS', 'modifications', 'Modifications', 'MODIFICATIONS']:
            if col in row.index and pd.notna(row[col]):
                mod_str = str(row[col]).strip()
                if mod_str:
                    mod_d = parse_mod_string(mod_str)
                break
    
    # 检查是否有 ion_mode 列（如果命令行没有提供）
    if not use_cmdline_ion_mode:
        for col in ['ion_mode', 'Ion_Mode', 'ION_MODE', 'ionMode', 'IonMode', 
                    'ion', 'Ion', 'ION', 'mode', 'Mode', 'MODE']:
            if col in row.index and pd.notna(row[col]):
                ion_mode_str = str(row[col]).strip()
                if ion_mode_str in ['+', '-', 'pos', 'neg', 'positive', 'negative']:
                    if ion_mode_str in ['+', 'pos', 'positive']:
                        ion_mode = '+'
                    elif ion_mode_str in ['-', 'neg', 'negative']:
                        ion_mode = '-'
            break
    
    # 检查是否有 seq_type 列（如果命令行没有提供）
    if not use_cmdline_seq_type:
        for col in ['seq_type', 'Seq_Type', 'SEQ_TYPE', 'seqType', 'SeqType', 
                    'type', 'Type', 'TYPE', 'sequence_type', 'Sequence_Type', 'SEQUENCE_TYPE']:
            if col in row.index and pd.notna(row[col]):
                seq_type_str = str(row[col]).strip().upper()
                if seq_type_str in ['RNA', 'DNA', 'RNADNA', 'AUTO']:
                    if seq_type_str == 'AUTO':
                        # 自动检测
                        # 尝试多种可能的列名（不区分大小写）
                        sequence = None
                        for col in row.index:
                            if col.strip().lower() == 'sequence':
                                sequence = str(row[col]).strip()
                                break
                        if not sequence:
                            sequence = ''
                        if sequence:
                            detected = detect_sequence_type(sequence)
                            if detected:
                                seq_type = detected
                            else:
                                seq_type = 'RNA'  # 如果无法检测，使用默认值 RNA
                        else:
                            seq_type = 'RNA'
                    else:
                        seq_type = seq_type_str.strip()  # 保持原始值，稍后统一处理
                break
    
    # 统一转换为大写（RNA, DNA, RNADNA）
    if seq_type:
        seq_type_lower = seq_type.lower()
        if seq_type_lower == 'auto':
            # 尝试多种可能的列名（不区分大小写）
            sequence = None
            for col in row.index:
                if col.strip().lower() == 'sequence':
                    sequence = str(row[col]).strip()
                    break
            if not sequence:
                sequence = ''
            if sequence:
                detected = detect_sequence_type(sequence)
                if detected:
                    seq_type = detected
                else:
                    # 如果无法检测，尝试给出更详细的错误信息
                    # 检查序列中是否包含T（没有d前缀），这可能是问题所在
                    if 'T' in sequence.upper() and 'DT' not in sequence.upper():
                        print(f"Warning: Sequence contains 'T' without 'd' prefix. For DNA sequences, use 'dT' instead of 'T'.", file=sys.stderr)
                        print(f"  Sequence: {sequence[:50]}...", file=sys.stderr)
                        print(f"  Attempting to detect as RNADNA...", file=sys.stderr)
                        # 尝试作为RNADNA处理
                        seq_type = 'RNADNA'
                    else:
                        # 如果无法检测，使用默认值 RNA
                        seq_type = 'RNA'
            else:
                seq_type = 'RNA'
        elif seq_type_lower == 'rna':
            seq_type = 'RNA'
        elif seq_type_lower == 'dna':
            seq_type = 'DNA'
        elif seq_type_lower == 'rnadna':
            seq_type = 'RNADNA'
        # 如果已经是正确格式（RNA, DNA, RNADNA），保持不变
    else:
        seq_type = 'RNA'  # 默认值
    
    return prime5, prime3, mod_d, ion_mode, seq_type


def process_sequences_from_dataframe(df, default_prime5, default_prime3, default_mod_d, default_ion_mode, default_seq_type,
                                     use_cmdline_prime5=False, use_cmdline_prime3=False,
                                     use_cmdline_mod_d=False, use_cmdline_ion_mode=False, use_cmdline_seq_type=False,
                                     negminmz=500, neghighestmz=2000, posminmz=800, poshighestmz=5000,
                                     instrument='both'):
    """
    从 DataFrame 中处理所有序列，支持每行不同的参数
    
    Args:
        df: pandas DataFrame，必须包含 'Name' 和 'Sequence' 列
        default_prime5: 默认的 5' 端修饰
        default_prime3: 默认的 3' 端修饰
        default_mod_d: 默认的修饰字典
        default_ion_mode: 默认的离子模式
        default_seq_type: 默认的序列类型
        use_cmdline_prime5: 是否使用命令行提供的 prime5
        use_cmdline_prime3: 是否使用命令行提供的 prime3
        use_cmdline_mod_d: 是否使用命令行提供的 mod_d
        use_cmdline_ion_mode: 是否使用命令行提供的 ion_mode
        use_cmdline_seq_type: 是否使用命令行提供的 seq_type
        negminmz: 负离子模式下的最小 m/z
        neghighestmz: 负离子模式下的最大 m/z
        posminmz: 正离子模式下的最小 m/z
        poshighestmz: 正离子模式下的最大 m/z
        instrument: 仪器类型，'QE'、'Lumos' 或 'both'（默认：'both'）
        
    Returns:
        list: 包含所有处理结果的列表，每个元素是一个字典，包含该序列的所有信息
    """
    # 检查必需的列（不区分大小写）
    # 查找Name列（支持多种大小写格式）
    name_col = None
    for col in df.columns:
        if col.strip().lower() == 'name':
            name_col = col
            break
    if name_col is None:
        raise ValueError("Excel file must contain 'Name' column (case-insensitive)")
    
    # 查找Sequence列（支持多种大小写格式）
    sequence_col = None
    for col in df.columns:
        if col.strip().lower() == 'sequence':
            sequence_col = col
            break
    if sequence_col is None:
        raise ValueError("Excel file must contain 'Sequence' column (case-insensitive)")
    
    # 打印Excel文件的列名和基本信息
    print("="*60, file=sys.stderr)
    print("Excel File Information:", file=sys.stderr)
    print(f"  Total rows: {len(df)}", file=sys.stderr)
    print(f"  Columns found: {list(df.columns)}", file=sys.stderr)
    print(f"  Name column: '{name_col}'", file=sys.stderr)
    print(f"  Sequence column: '{sequence_col}'", file=sys.stderr)
    print("="*60, file=sys.stderr)
    print("", file=sys.stderr)
    
    all_results = []
    
    # 逐行处理
    for idx, row in df.iterrows():
        name = str(row[name_col]).strip()
        sequence = str(row[sequence_col]).strip()
        
        # 打印当前行的信息
        print(f"Processing Row {idx+1}:", file=sys.stderr)
        print(f"  Name: {name}", file=sys.stderr)
        print(f"  Sequence: {sequence}", file=sys.stderr)
        print(f"  Sequence length: {len(sequence)}", file=sys.stderr)
        if len(sequence) > 50:
            print(f"  Sequence (first 50 chars): {sequence[:50]}...", file=sys.stderr)
        print(f"  Sequence (last 50 chars): ...{sequence[-50:] if len(sequence) > 50 else sequence}", file=sys.stderr)
        
        if not name or not sequence:
            print(f"Warning: Row {idx+1} has empty Name or Sequence, skipping", file=sys.stderr)
            continue
        
        # 从当前行获取参数（如果存在且命令行未提供）
        prime5, prime3, mod_d, ion_mode, seq_type = process_single_row(
            row, default_prime5, default_prime3, default_mod_d, default_ion_mode, default_seq_type,
            use_cmdline_prime5, use_cmdline_prime3, use_cmdline_mod_d, use_cmdline_ion_mode, use_cmdline_seq_type
        )
        
        # 打印检测到的参数
        print(f"  Detected parameters:", file=sys.stderr)
        print(f"    prime5: {prime5}", file=sys.stderr)
        print(f"    prime3: {prime3}", file=sys.stderr)
        print(f"    mod_d: {mod_d}", file=sys.stderr)
        print(f"    ion_mode: {ion_mode}", file=sys.stderr)
        print(f"    seq_type: {seq_type}", file=sys.stderr)
        
        # 检查序列中是否包含T（没有d前缀），这可能导致解析错误
        if 'T' in sequence.upper() and 'DT' not in sequence.upper():
            # 检查是否有单独的T（不是dT的一部分）
            import re
            # 使用正则表达式检查是否有独立的T（前后不是d或D）
            if re.search(r'(?<!d)(?<!D)[T](?!\w)', sequence.upper()):
                print(f"Warning: Row {idx+1} (Name: {name}) contains 'T' without 'd' prefix.", file=sys.stderr)
                print(f"  For DNA sequences, use 'dT' instead of 'T'.", file=sys.stderr)
                print(f"  Sequence (first 50 chars): {sequence[:50]}", file=sys.stderr)
                if seq_type == 'RNA':
                    print(f"  Note: RNA sequences should use 'U' instead of 'T'.", file=sys.stderr)
                elif seq_type == 'DNA':
                    print(f"  Note: DNA sequences should use 'dT' instead of 'T'.", file=sys.stderr)
                elif seq_type == 'RNADNA':
                    print(f"  Note: For mixed sequences, DNA residues should use 'dT' instead of 'T'.", file=sys.stderr)
        
        # 对序列进行排序（单个序列也会返回排序后的列表）
        sequences = [sequence]
        print(f"  Attempting to parse sequence with seq_type='{seq_type}'...", file=sys.stderr)
        try:
            sorted_sequences, seq_mass_pairs = sort_sequences_by_mass(sequences, prime5, prime3, mod_d, seq_type)
            print(f"  ✓ Sequence parsed successfully", file=sys.stderr)
        except Exception as e:
            error_msg = str(e)
            print(f"  ✗ Error parsing sequence:", file=sys.stderr)
            print(f"    {error_msg}", file=sys.stderr)
            if 'Unknown residue' in error_msg:
                # 提取错误位置信息
                import re
                pos_match = re.search(r'position (\d+)', error_msg)
                if pos_match:
                    pos = int(pos_match.group(1))
                    print(f"    Error at position {pos} in sequence", file=sys.stderr)
                    if pos <= len(sequence):
                        start = max(0, pos - 10)
                        end = min(len(sequence), pos + 10)
                        print(f"    Context: ...{sequence[start:end]}...", file=sys.stderr)
                        print(f"    Problematic part: '{sequence[max(0,pos-1):min(len(sequence),pos+5)]}'", file=sys.stderr)
            if 'Unknown residue' in error_msg and 'T' in sequence.upper():
                print(f"  Possible issue: Sequence contains 'T' without 'd' prefix.", file=sys.stderr)
                print(f"  Solution: For DNA sequences, use 'dT' instead of 'T'.", file=sys.stderr)
                print(f"  For RNA sequences, use 'U' instead of 'T'.", file=sys.stderr)
            print(f"  Current sequence type: {seq_type}", file=sys.stderr)
            print("", file=sys.stderr)
            raise
        
        # 计算母离子信息
        names_list = [name] * len(seq_mass_pairs)
        prec_info_list = get_precursor_peaks(names_list, seq_mass_pairs, prime5, prime3, mod_d, ion_mode, seq_type=seq_type)
        
        # 筛选母离子信息
        filtered_prec_info = filter_precursor_peaks(
            prec_info_list, ion_mode, 
            negminmz=negminmz, neghighestmz=neghighestmz,
            posminmz=posminmz, poshighestmz=poshighestmz
        )
        
        # 生成 inclusion list
        inclusion_lists = generate_inclusion_list(filtered_prec_info, instrument, ion_mode)
        
        # 保存结果
        result = {
            'name': name,
            'prime5': prime5,
            'prime3': prime3,
            'mod_d': mod_d,
            'ion_mode': ion_mode,
            'seq_type': seq_type,
            'filtered_prec_info': filtered_prec_info,
            'inclusion_lists': inclusion_lists
        }
        all_results.append(result)
        print(f"  ✓ Row {idx+1} processed successfully", file=sys.stderr)
        print("", file=sys.stderr)
    
    return all_results


def save_results(results, output_dir='.'):
    """
    保存处理结果到文件
    
    Args:
        results: process_sequences_from_dataframe 返回的结果列表
        output_dir: 输出目录
    """
    os.makedirs(output_dir, exist_ok=True)
    
    # 用于合并所有序列的结果
    all_filtered_prec_info = []
    all_inclusion_lists = {}  # {instrument: [所有行的inclusion list]}
    ion_mode_str = None
    
    for result in results:
        name = result['name']
        ion_mode = result['ion_mode']
        ion_mode_str = 'pos' if ion_mode == '+' else 'neg'
        filtered_prec_info = result['filtered_prec_info']
        inclusion_lists = result['inclusion_lists']
        
        # 保存 inclusion lists（每个序列单独的文件）
        for instrument, incl_list in inclusion_lists.items():
            output_file = os.path.join(output_dir, f"{name}_{ion_mode_str}_{instrument}.csv")
            with open(output_file, 'w', newline='') as f:
                writer = csv.writer(f)
                writer.writerows(incl_list)
            print(f"Generated {instrument} inclusion list: {output_file}")
            
            # 收集到合并列表中
            if instrument not in all_inclusion_lists:
                all_inclusion_lists[instrument] = []
            all_inclusion_lists[instrument].extend(incl_list)
        
        # 保存目标母离子信息（每个序列单独的文件）
        if filtered_prec_info:
            output_file = os.path.join(output_dir, f"{name}_{ion_mode_str}_targetList.csv")
            fieldnames = filtered_prec_info[0].keys()
            with open(output_file, 'w', newline='') as f:
                writer = csv.DictWriter(f, fieldnames=fieldnames)
                writer.writeheader()
                writer.writerows(filtered_prec_info)
            print(f"Generated target precursor information file: {output_file}")
            
            # 收集到合并列表中
            all_filtered_prec_info.extend(filtered_prec_info)
    
    # 保存合并的文件（所有序列合并在一起）
    if all_filtered_prec_info:
        # 合并的targetList文件
        merged_target_file = os.path.join(output_dir, f"merged_{ion_mode_str}_targetList.csv")
        if all_filtered_prec_info:
            fieldnames = all_filtered_prec_info[0].keys()
            with open(merged_target_file, 'w', newline='') as f:
                writer = csv.DictWriter(f, fieldnames=fieldnames)
                writer.writeheader()
                writer.writerows(all_filtered_prec_info)
            print(f"Generated merged target precursor information file: {merged_target_file}")
    
    # 保存合并的inclusion lists
    for instrument, merged_incl_list in all_inclusion_lists.items():
        if merged_incl_list:
            merged_incl_file = os.path.join(output_dir, f"merged_{ion_mode_str}_{instrument}.csv")
            with open(merged_incl_file, 'w', newline='') as f:
                writer = csv.writer(f)
                writer.writerows(merged_incl_list)
            print(f"Generated merged {instrument} inclusion list: {merged_incl_file}")


def main():
    parser = argparse.ArgumentParser(
        description='Batch process RNA/DNA sequences to generate precursor ion m/z and chemical formulas',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog='''
Input File Format:
  The input file must be an Excel file (.xlsx) with the following columns:
  
  Required columns:
    - Name: Sequence name/identifier
    - Sequence: RNA/DNA sequence string
  
  Optional columns (if not provided via command line):
    - prime5, Prime5, PRIME5, 5prime, 5': 5' terminus modification (e.g., OH, Ac)
    - prime3, Prime3, PRIME3, 3prime, 3': 3' terminus modification (e.g., OH, P)
    - mod, Mod, MOD, modification, Modification, MODIFICATION, mods, Mods, MODS, 
      modifications, Modifications, MODIFICATIONS: Modification string (e.g., "Gm(0);Am(1)")
    - ion_mode, Ion_Mode, ION_MODE, ionMode, IonMode, ion, Ion, ION, mode, Mode, MODE: 
      Ion mode (+ or -, can also be pos/neg/positive/negative)
    - seq_type, Seq_Type, SEQ_TYPE, seqType, SeqType, type, Type, TYPE, 
      sequence_type, Sequence_Type, SEQUENCE_TYPE: Sequence type (RNA, DNA, RNADNA, or auto)
  
  Note: If optional columns are present, each row can have different parameter values.
        If a parameter is provided via command line, the corresponding Excel column will be ignored.
        If a parameter is not provided via command line and the corresponding Excel column is absent,
        the following hardcoded default values will be used:
          - prime5: "OH"
          - prime3: "OH"
          - mod: "" (empty string, parsed as empty dictionary {})
          - ion_mode: "-" (negative ion mode)
          - seq_type: "auto" (automatically detect based on sequence content)
  
  Sequence Type Detection:
    - RNA: Sequences containing only RNA residues (A, U, C, G, etc. from rna_residue.ini)
    - DNA: Sequences containing only DNA residues (dA, dT, dC, dG, etc. from dna_residue.ini)
    - RNADNA: Mixed sequences containing both RNA and DNA residues
    - auto: Automatically detect based on sequence content (default)

Output Files:
  The script generates the following files (based on --instrument parameter):
  
  Individual files (one per sequence):
    - {name}_{ion_mode}_targetList.csv: Target precursor information (always generated)
    - {name}_{ion_mode}_QE.csv: QE instrument inclusion list (if instrument is QE or both)
    - {name}_{ion_mode}_Lumos.csv: Lumos instrument inclusion list (if instrument is Lumos or both)
  
  Merged files (all sequences combined):
    - merged_{ion_mode}_targetList.csv: Merged target precursor information from all sequences
    - merged_{ion_mode}_QE.csv: Merged QE inclusion list from all sequences
    - merged_{ion_mode}_Lumos.csv: Merged Lumos inclusion list from all sequences

Example Usage:
  # Use command line arguments
  python batch_seqList-vcurrent.py -i input.xlsx --prime5 OH --prime3 P --ion_mode +
  
  # Use modification parameter
  python batch_seqList-vcurrent.py -i input.xlsx --mod "Gm(0);Am(1)"
  
  # Read parameters from Excel file
  python batch_seqList-vcurrent.py -i input.xlsx
  
  # Specify output directory (optional)
  python batch_seqList-vcurrent.py -i input.xlsx -o output/
  # If -o is not specified, files will be saved to "targetList" folder in the same directory as the input Excel file
  
  # Define m/z range
  python batch_seqList-vcurrent.py -i input.xlsx --posminmz 600 --poshighestmz 4000 --negminmz 400 --neghighestmz 1800
  
  # Generate inclusion list of specific instruments
  python batch_seqList-vcurrent.py -i input.xlsx --instrument QE
  python batch_seqList-vcurrent.py -i input.xlsx --instrument Lumos
  python batch_seqList-vcurrent.py -i input.xlsx --instrument both  # Default: generate all files
  
  # Specify sequence type
  python batch_seqList-vcurrent.py -i input.xlsx --seq_type RNA
  python batch_seqList-vcurrent.py -i input.xlsx --seq_type DNA
  python batch_seqList-vcurrent.py -i input.xlsx --seq_type RNADNA  # For mixed sequences
  python batch_seqList-vcurrent.py -i input.xlsx --seq_type auto  # Auto-detect (default)
        '''
    )
    
    # Required arguments
    parser.add_argument('-i', '--input', required=True,
                       help='Input Excel file (.xlsx) path. Must contain Name and Sequence columns. '
                            'Optional columns: prime5, prime3, mod/modification, ion_mode. '
                            'See detailed format description below.')
    
    # Optional arguments
    parser.add_argument('--prime5', type=str, default=None,
                       help='5\' terminus modification (e.g., OH). If not provided, will be read from prime5 column in Excel file')
    parser.add_argument('--prime3', type=str, default=None,
                       help='3\' terminus modification (e.g., P). If not provided, will be read from prime3 column in Excel file')
    parser.add_argument('--mod', type=str, default=None, dest='mod_d',
                       help='modification string (e.g.: "Gm(0);Am(1)" or "Gm(0);d[Am(1)]" for DNA modifications). If not provided, will be read from mod/modification column in Excel file')
    parser.add_argument('--ion_mode', type=str, choices=['+', '-', 'pos', 'neg', 'positive', 'negative'],
                       default=None,
                       help='Ion mode: + or - (can also be pos/neg/positive/negative). If not provided, will be read from ion_mode column in Excel file')
    parser.add_argument('--seq_type', type=str, choices=['RNA', 'DNA', 'RNADNA', 'auto'],
                       default='auto',
                       help='Sequence type: RNA, DNA, RNADNA, or auto (default: auto). If auto, will automatically detect based on sequence content. If not provided, will be read from seq_type column in Excel file')
    
    # m/z range parameters
    parser.add_argument('--negminmz', type=float, default=500,
                       help='Minimum m/z for negative ion mode (default: 500)')
    parser.add_argument('--neghighestmz', type=float, default=2000,
                       help='Maximum m/z for negative ion mode (default: 2000)')
    parser.add_argument('--posminmz', type=float, default=800,
                       help='Minimum m/z for positive ion mode (default: 800)')
    parser.add_argument('--poshighestmz', type=float, default=5000,
                       help='Maximum m/z for positive ion mode (default: 5000)')
    
    # Instrument option
    parser.add_argument('--instrument', type=str, choices=['QE', 'Lumos', 'both'],
                       default='both',
                       help='Instrument type for inclusion list generation: QE, Lumos, or both (default: both)')
    
    # Output options
    parser.add_argument('-o', '--output', type=str, default=None,
                       help='Output directory. If not specified, will create a "targetList" folder in the same directory as the input Excel file. All output files will be saved to this directory.')
    
    args = parser.parse_args()
    
    # 检查输入文件是否存在
    if not os.path.exists(args.input):
        print(f"Error: Input file does not exist: {args.input}", file=sys.stderr)
        sys.exit(1)
    
    # 确定输出目录
    # 如果用户没有指定输出目录，使用输入文件所在目录下的targetList文件夹
    if args.output is None or args.output == '.':
        input_file_path = os.path.abspath(args.input)
        input_file_dir = os.path.dirname(input_file_path)
        output_dir = os.path.join(input_file_dir, 'targetList')
    else:
        output_dir = args.output
    
    # 读取 Excel 文件
    try:
        df = pd.read_excel(args.input)
    except Exception as e:
        print(f"Error: Cannot read Excel file: {e}", file=sys.stderr)
        sys.exit(1)
    
    # 检查必需的列
    if 'Name' not in df.columns:
        print("Error: Excel file must contain 'Name' column", file=sys.stderr)
        sys.exit(1)
    if 'Sequence' not in df.columns:
        print("Error: Excel file must contain 'Sequence' column", file=sys.stderr)
        sys.exit(1)
    
    # 确定默认参数值
    # 如果命令行提供了参数，使用命令行参数；然后从 Excel 文件读取相关列（如果存在）；如果excel文件中没有相关列，使用硬编码默认值读取
    if args.prime5:
        default_prime5 = args.prime5
    else:
        default_prime5 = "OH"  # 默认值
    
    if args.prime3:
        default_prime3 = args.prime3
    else:
        default_prime3 = "OH"  # 默认值
    
    if args.mod_d:
        default_mod_d = parse_mod_string(args.mod_d)
    else:
        default_mod_d = parse_mod_string("")  # 默认值：空字符串解析为空字典
    
    if args.ion_mode:
        if args.ion_mode in ['+', 'pos', 'positive']:
            default_ion_mode = '+'
        elif args.ion_mode in ['-', 'neg', 'negative']:
            default_ion_mode = '-'
    else:
        default_ion_mode = "-"  # 默认值，将从 Excel 文件读取（如果存在）
    
    # 处理 seq_type
    if args.seq_type:
        default_seq_type = args.seq_type  # 保持原始值，稍后统一处理
        if default_seq_type not in ['rna', 'dna', 'rnadna', 'auto']:
            print(f"Warning: Invalid seq_type '{args.seq_type}', using 'auto'", file=sys.stderr)
            default_seq_type = "auto"
    else:
        default_seq_type = "auto"  # 默认值，将从 Excel 文件读取（如果存在）或自动检测
    
    print(f"Using parameters:")
    print(f"  prime5: {default_prime5}")
    print(f"  prime3: {default_prime3}")
    print(f"  mod_d: {default_mod_d}")
    print(f"  ion_mode: {default_ion_mode}")
    print(f"  seq_type: {default_seq_type}")
    print(f"  m/z range:")
    print(f"    Negative ion mode: {args.negminmz} - {args.neghighestmz}")
    print(f"    Positive ion mode: {args.posminmz} - {args.poshighestmz}")
    print(f"  Instrument: {args.instrument}")
    print(f"  Input file: {args.input}")
    print(f"  Output directory: {output_dir}")
    print()
    
    # 处理序列
    try:
        results = process_sequences_from_dataframe(
            df, default_prime5, default_prime3, default_mod_d, default_ion_mode, default_seq_type,
            use_cmdline_prime5=args.prime5 is not None,
            use_cmdline_prime3=args.prime3 is not None,
            use_cmdline_mod_d=args.mod_d is not None,
            use_cmdline_ion_mode=args.ion_mode is not None,
            use_cmdline_seq_type=args.seq_type is not None and args.seq_type != 'auto',
            negminmz=args.negminmz,
            neghighestmz=args.neghighestmz,
            posminmz=args.posminmz,
            poshighestmz=args.poshighestmz,
            instrument=args.instrument
        )
        
        # 保存结果
        save_results(results, output_dir)
        
        print(f"\nProcessing completed! Processed {len(results)} sequence group(s).")
        print(f"Output directory: {output_dir}")
        
    except Exception as e:
        print(f"Error: Exception occurred during processing: {e}", file=sys.stderr)
        import traceback
        traceback.print_exc()
        sys.exit(1)


if __name__ == "__main__":
    def _is_spreadsheet(path: str) -> bool:
        return path.lower().endswith(('.xlsx', '.xls'))

    def _prompt(msg: str, default: str = '') -> str:
        suffix = f" [{default}]" if default != '' else ''
        value = input(f"{msg}{suffix}: ").strip().strip("'\"")
        return value if value else default

    def _configure_launch_mode() -> str:
        """cli | dragdrop | interactive"""
        argv = sys.argv[1:]
        if len(argv) == 1 and not argv[0].startswith('-') and _is_spreadsheet(argv[0]):
            sys.argv = [sys.argv[0], '-i', argv[0]]
            return 'dragdrop'
        if len(argv) == 0:
            return 'interactive'
        return 'cli'

    def _run_interactive_prompts() -> None:
        print("=" * 60)
        print("  RNA / DNA Batch SeqList")
        print("  Generate precursor m/z and inclusion lists")
        print("=" * 60)
        print()
        print("Excel must contain columns: Name, Sequence")
        print("(Optional columns: prime5, prime3, mod, ion_mode, seq_type)")
        print()
        while True:
            path = _prompt("Enter Excel (.xlsx) path, or drag the file here")
            if path and os.path.isfile(path) and _is_spreadsheet(path):
                break
            print("  File not found or not .xlsx/.xls, please try again.")
            print()

        ion_mode = _prompt("Ion mode (+ / -)", "-")
        if ion_mode not in ['+', '-', 'pos', 'neg', 'positive', 'negative']:
            print("  Invalid ion mode, using '-'")
            ion_mode = '-'
        instrument = _prompt("Instrument (QE / Lumos / both)", "both")
        if instrument not in ['QE', 'Lumos', 'both']:
            print("  Invalid instrument, using 'both'")
            instrument = 'both'
        output = _prompt("Output directory (empty = <excel_dir>/targetList)", "")

        argv = [sys.argv[0], '-i', path, '--ion_mode', ion_mode, '--instrument', instrument]
        if output:
            argv.extend(['-o', output])
        sys.argv = argv
        print()

    def _pause_before_exit() -> None:
        try:
            input("\nPress Enter to exit...")
        except EOFError:
            pass

    launch_mode = _configure_launch_mode()
    should_pause = launch_mode in ('interactive', 'dragdrop')
    exit_code = 0
    try:
        if launch_mode == 'interactive':
            _run_interactive_prompts()
        main()
    except SystemExit as e:
        exit_code = e.code if isinstance(e.code, int) else (1 if e.code else 0)
    except KeyboardInterrupt:
        print("\nCancelled.")
        exit_code = 130
    except Exception:
        import traceback
        traceback.print_exc()
        exit_code = 1
        should_pause = True
    finally:
        if should_pause or (getattr(sys, 'frozen', False) and launch_mode != 'cli'):
            _pause_before_exit()
    sys.exit(exit_code)
