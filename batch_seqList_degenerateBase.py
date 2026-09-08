# 此脚本功能：用户输入序列列表，批量生成每条序列各种价态的母离子mz以及化学式。

import csv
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

    print(f"批处理完成，结果已保存到 {output_file}")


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

        # 计算formula
        formu_d = {}
        if seq_type == 'RNA':
            formu_d = rnautil.get_RNA_formula(seq_obj, prime5, prime3, mod_d)
        elif seq_type == 'DNA':
            formu_d = rnautil.get_DNA_formula(seq_obj, prime5, prime3, mod_d)
        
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


def main():
    # 读取目标序列xlsx文件中的两列数据，一列是name，另一列是序列中带有括号的序列
    # 对每一个序列，解析括号中的序列

    # 这里需要根据实际情况设置其他参数
    prime5 = "OH"
    prime3 = "OH"
    mod_d = {}
    prec_c = None
    ion_mode = "-"
    # 读取简并碱基序列sequence list
    # 对于每一条简并碱基序列
    #   解析简并碱基序列为单一序列的list
    #   对单一序列list中的序列按照mass从小到大排序，mass相同则不改变原来顺序
    #   计算所有单一序列的母离子信息
    #   根据用户定义的筛选条件筛选所有母离子信息
    #   生成QE或者Lumos的Inclusion List
    #   将单条序列的Inclusion List加入简并碱基序列的总列表中
    # 将这一条简并碱基序列的sequence list写入文件中，文件名为：简并碱基序列名称_电性_仪器.csv
    
    # 读取xlsx文件
    filename = r"/Users/songge/myStorages/GroupMeeting/2025-化学合成RNAoligo数据集/donglab_1000oligo_dataset_sequence.xlsx"
    df = pd.read_excel(filename)
    
    # 获取name列和sequence列的数据
    names = df['AccurateBio-Name'].tolist()
    sequences = df['Variable Sequence'].tolist()
    
    # 打印读取的数据用于验证
    print("读取到以下序列:")
    for name, seq in zip(names, sequences):
        print(f"名称: {name}, 序列: {seq}")

    
    # 处理每一条简并碱基序列
    for name, seq in zip(names, sequences):
        # 解析当前简并碱基序列
        parsed_seqs = parse_degenerate_sequence(seq)
        print(f"\n处理序列 {name}:")
        print(f"原始序列: {seq}")
        print(f"解析得到 {len(parsed_seqs)} 条序列:")
        for parsed_seq in parsed_seqs:
            print(parsed_seq)
        
        # 调用函数进行排序
        parsed_seqs, seq_mass_pairs = sort_sequences_by_mass(parsed_seqs, prime5, prime3, mod_d)
        # parsed_seqs = (seq, mass, i, mass_to_id[mass], seq_counts[seq] > 1)
        print("\n按质量排序后的序列:")
        for i, seq in enumerate(parsed_seqs):
            print(f"{i+1}. {seq} (mass: {seq_mass_pairs[i][1]:.4f})")
        # 对每一条单一序列parsed_seq计算所有其母离子信息
        prec_info_list = get_precursor_peaks(name, seq_mass_pairs, prime5, prime3, mod_d, ion_mode)
        # 筛选母离子信息
        filtered_prec_info = filter_precursor_peaks(prec_info_list, ion_mode)
    
        print("\n筛选后的母离子信息列表:")
        for prec_info in filtered_prec_info:
            print(prec_info)
        
        # 生成inclusion list
        inclusion_lists = generate_inclusion_list(filtered_prec_info, 'both', ion_mode)

        # 输出到文件
        for instrument, incl_list in inclusion_lists.items():
            ion_mode_str = 'pos' if ion_mode == '+' else 'neg'
            output_file = f"{name}_{ion_mode_str}_{instrument}.csv"
            with open(output_file, 'w', newline='') as f:
                writer = csv.writer(f)
                writer.writerows(incl_list)
            print(f"已生成{instrument} inclusion list: {output_file}")

        # 生成目标母离子信息，filtered_prec_info输出到csv文件中，csv文件内的title是filtered_prec_info中字典的key。csv文件名是f"{name}_{ion_mode_str}_targetList.csv"
        # 生成目标母离子信息csv文件
        ion_mode_str = 'pos' if ion_mode == '+' else 'neg'
        output_file = f"{name}_{ion_mode_str}_targetList.csv"
        
        # 获取字典的所有键作为标题行
        if filtered_prec_info:  # 确保列表不为空
            fieldnames = filtered_prec_info[0].keys()
            
            with open(output_file, 'w', newline='') as f:
                writer = csv.DictWriter(f, fieldnames=fieldnames)
                writer.writeheader()  # 写入标题行
                writer.writerows(filtered_prec_info)  # 写入数据行
            
            print(f"已生成目标母离子信息文件: {output_file}")

if __name__ == "__main__":
    main()