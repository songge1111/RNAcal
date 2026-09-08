from itertools import product
from itertools import product
from collections import Counter
from typing import List, Dict, Set
import matplotlib.pyplot as plt
import numpy as np

# 方法1：直接生成所有组合
# n = 3  # 位点数量
# bases = 'AUCG'
# combinations = [''.join(p) for p in product(bases, repeat=n)]
# 定义碱基质量
BASE_MASS = {
    'A': 329.05252,
    'U': 306.02530,
    'C': 305.04129,
    'G': 345.04743
}

def get_base_composition(seq: str) -> Dict[str, int]:
    """获取序列的碱基组成"""
    return dict(Counter(seq))

def generate_combinations(position_bases: List[str]) -> List[str]:
    # 方法2：如果某些位点只能取特定碱基

    specific_combinations = [''.join(p) for p in product(*position_bases)]
    return specific_combinations

    
def calculate_mass(seq: str) -> float:
    """计算序列的总质量"""
    mass = 0
    for base, count in Counter(seq).items():
        mass += BASE_MASS[base] * count
    return mass

def find_sequences_mass_diff(combinations):
    mass_ls = []
    for seq in combinations:
        mass = calculate_mass(seq)
        mass_ls.append(mass)
    
    # 计算所有质量差的最小值
    min_diff = float('inf')
    for i in range(len(mass_ls)):
        for j in range(i+1, len(mass_ls)):
            diff = abs(mass_ls[i] - mass_ls[j])
            min_diff = min(min_diff, diff)
    return min_diff, mass_ls

def plot_mass_distribution(result, position_bases):
    """为给定的n值绘制所有序列组合的质量分布图"""
    
    # 创建散点图
    plt.figure(figsize=(10, 6))
    # 计算每个质量出现的次数
    masses = [m for m in result]
    mass_counts = Counter([round(m, 4) for m in masses])
    
    # 分别获取重复和唯一的质量值的索引
    repeated_indices = [i for i, m in enumerate(masses) if mass_counts[round(m, 4)] > 1]
    unique_indices = [i for i, m in enumerate(masses) if mass_counts[round(m, 4)] == 1]
    
    # 分别绘制重复和唯一的点
    plt.scatter([i+1 for i in repeated_indices], [masses[i] for i in repeated_indices], color='blue', label='Repeated masses')
    plt.scatter([i+1 for i in unique_indices], [masses[i] for i in unique_indices], color='orange', label='Single masses')
    plt.legend()
    # plt.scatter(range(1, len(result)+1), [m for m in result], color='blue')
    # 计算不同质量的数量
    masses = [m for m in result]
    mean_mass = np.mean(masses)
    std_mass = np.std(masses)
    # 计算只出现一次的质量的数量
    
    mass_counts = Counter([round(m, 4) for m in masses])
    unique_mass_count = sum(1 for count in mass_counts.values() if count == 1)
    unique_masses = len(set([round(m, 4) for m in masses]))  # 保留4位小数进行比较
    # 计算重复出现的质量的数量
    repeat_mass_count = sum(1 for count in mass_counts.values() if count > 1)
    plt.title(f"Degenerate bases: {' '.join(position_bases)}, Unique masses: {unique_masses}, Single masses: {unique_mass_count}, Repeated masses: {repeat_mass_count}")
    plt.xlabel('ID')
    plt.ylabel('Mass (Da)')
    plt.xticks(range(1, len(result)+1))
    plt.yticks(np.arange(min(result), max(result)+4, 4))
    plt.grid(True, linestyle='--', alpha=0.7)
    # plt.yticks(range(int(np.floor(min(result))), int(np.ceil(max(result)))+4, 4))
    # 添加均值和标准差的标注

    plt.axhline(mean_mass, color='r', linestyle='dashed', linewidth=1)
    # plt.text(0, mean_mass, f'mean={mean_mass:.1f}', 
    #          horizontalalignment='left',
    #          verticalalignment='bottom')
    # plt.text(0.98, 0.95, f'Mean: {mean_mass:.1f} Da\nstd: {std_mass:.1f} Da',
    #          transform=plt.gca().transAxes, 
    #          horizontalalignment='right',
    #          verticalalignment='top',
    #          bbox=dict(facecolor='white', alpha=0.8))
    # 在每个散点旁边标注质量值
    for i, mass in enumerate(masses):
        plt.annotate(f'{mass:.4f}', 
                    (i+1, mass),
                    xytext=(5, 5),
                    textcoords='offset points',
                    fontsize=8)
    
    # plt.text(0.08, 0.95, 
    #          f'Unique masses: {unique_masses}',
    #          transform=plt.gca().transAxes,
    #          horizontalalignment='right', 
    #          verticalalignment='top',
    #          bbox=dict(facecolor='white', alpha=0.8))
    plt.savefig(f"mass_distribution_{'_'.join(position_bases)}.png", dpi=300, bbox_inches='tight')
    plt.close()

def main_flow(position_bases, base_seq):
    specific_combinations = generate_combinations(position_bases)
    # 示例输出
    print(f"特定位点组合: {specific_combinations}\n共{len(specific_combinations)}个组合\n")
    check_same_seq(specific_combinations)

    # 产生可变碱基序列中包含的所有序列
    # 生成所有可能的序列
    all_sequences = []
    base_seq_parts = base_seq.split('()')  # 按括号分割序列
    
    # 检查分割后的部分数量是否与position_bases数量匹配
    if len(base_seq_parts) != len(position_bases) + 1:
        print(f"错误：碱基序列中的可变位点数量({len(base_seq_parts)-1})与指定的可变碱基组数量({len(position_bases)})不匹配")
        return

    # 对每个特定组合生成完整序列
    result = []
    for combination in specific_combinations:
        # 将组合转换为列表以便按位置访问
        bases = list(combination)
        # 从基础序列开始
        current_seq = base_seq_parts[0]
        # 依次添加每个可变位点的碱基和后续固定片段
        for i in range(len(bases)):
            current_seq += bases[i] + base_seq_parts[i+1]
        result.append(current_seq)
    
    all_sequences = result
    print(f"生成的所有可能序列：{all_sequences}")
    min_mass_diff, mass_ls = find_sequences_mass_diff(specific_combinations)
    print(f"每种组成质量: {mass_ls}")

    print(f"这一组简并碱基形成的oligo的最小质量差为：{min_mass_diff}")

    # plot_mass_distribution(mass_ls, position_bases)

def check_same_seq(seq_list):
    """
    检查输入的序列列表中的所有序列是否相同
    
    Args:
        seq_list: 序列列表
        
    Returns:
        bool: None
    """
    if not seq_list:
        print("non seq in seq_list")
        return None
        
    # 对每个序列进行排序
    sorted_seqs = [''.join(sorted(list(seq))) for seq in seq_list]
    
    # 检查是否有重复序列
    unique_seqs = set(sorted_seqs)
    has_duplicates = len(unique_seqs) < len(sorted_seqs)
    
    if has_duplicates:
        # 统计每个序列出现的次数
        from collections import Counter
        seq_counts = Counter(sorted_seqs)
        duplicates = {seq: count for seq, count in seq_counts.items() if count > 1}
        print(f"发现重复序列:")
        for seq, count in duplicates.items():
            print(f"序列 {seq} 重复了 {count} 次")
            
    return None

if __name__ == '__main__':
    position_bases = [
        'AG',    # 第1个位点取的碱基
        'CG',     # 第2个位点取的碱基
        'AC'              # 第3个位点取的碱基
    ]
    # 简并碱基的位置加空括号
    base_seq = 'AU()UUGAU()CUUC()UG'
    # 1-S: sg-STD2_3sites: U(A,U,G)U(A,C)UGCAAGUCCGGCCA(U,C)AC
    # 3-S: test1_4sites: rArCrArGrUrGrG(rA,rC,rU)rGrG(rC,rG)rA(rU,rG)rUrG(rA,rG)rCrUrGrGrArArG
    # 5-S: sg-STD2_2sites_3actual: rU(rA,rG)rU(rA,rC)rUrGrCrArArGrUrCrCrGrGrCrCrA(rG,rC)rArC
    # 6-S: sg-STD2_2sites: rU(rA,rG)rUrArUrGrCrArArGrUrCrCrGrGrCrCrA(rG,rC)rArC

    main_flow(position_bases, base_seq)


