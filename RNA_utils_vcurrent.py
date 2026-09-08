import numpy as np
import re
from typing import List, Dict, Tuple
from itertools import combinations
from itertools import groupby
import math
import configparser
from scripts.spectrum import MatchIdentity, LossType
from collections import Counter
from scripts.exceptions import CalculationError, InvalidInputError
from enum import Enum
from typing import Dict, Optional
from functools import wraps

try:
    import matplotlib.pyplot as plt
except ImportError:  # CLI / batch package may omit matplotlib
    plt = None

try:
    from PySide6.QtWidgets import QMessageBox
except ImportError:  # CLI / batch package does not need GUI
    QMessageBox = None

from configpath import (rna_mod_ini_path, dna_mod_ini_path, prime5_termini_ini_path, prime3_termini_ini_path, 
                    losstype_ini_path, BASE_DIR, rna_residue_ini_path, dna_residue_ini_path)
import emass


"""
读取aa元素组成ini的工具函数
读取元素质量ini的工具函数
"""

def read_aa_ini(path):
    """
    读取aa.ini文件，返回aa_d，其key是氨基酸str，value是氨基酸的元素组成dict
    aa_d = {'A': {'C': 3, 'H': 5, 'N': 1, 'O': 1, 'S': 0}, 'B': {'H': 0}, 'C': {'C': 3, 'H': 5, 'N': 1, 'O': 1, 'S': 1},
    'D': {'C': 4, 'H': 5, 'N': 1, 'O': 3, 'S': 0}, 'E': {'C': 5, 'H': 7, 'N': 1, 'O': 3, 'S': 0},
    'F': {'C': 9, 'H': 9, 'N': 1, 'O': 1, 'S': 0}, 'G': {'C': 2, 'H': 3, 'N': 1, 'O': 1, 'S': 0},
    'H': {'C': 6, 'H': 7, 'N': 3, 'O': 1, 'S': 0}, 'I': {'C': 6, 'H': 11, 'N': 1, 'O': 1, 'S': 0},
    'J': {'H': 0}, 'K': {'C': 6, 'H': 12, 'N': 2, 'O': 1, 'S': 0}, 'L': {'C': 6, 'H': 11, 'N': 1, 'O': 1, 'S': 0},
    'M': {'C': 5, 'H': 9, 'N': 1, 'O': 1, 'S': 1}, 'N': {'C': 4, 'H': 6, 'N': 2, 'O': 2, 'S': 0}, 'O': {'H': 0},
    'P': {'C': 5, 'H': 7, 'N': 1, 'O': 1, 'S': 0}, 'Q': {'C': 5, 'H': 8, 'N': 2, 'O': 2, 'S': 0},
    'R': {'C': 6, 'H': 12, 'N': 4, 'O': 1, 'S': 0}, 'S': {'C': 3, 'H': 5, 'N': 1, 'O': 2, 'S': 0},
    'T': {'C': 4, 'H': 7, 'N': 1, 'O': 2, 'S': 0}, 'U': {'H': 0}, 'V': {'C': 5, 'H': 9, 'N': 1, 'O': 1, 'S': 0},
    'W': {'C': 11, 'H': 10, 'N': 2, 'O': 1, 'S': 0}, 'X': {'H': 0}, 'Y': {'C': 9, 'H': 9, 'N': 1, 'O': 2, 'S': 0},
    'Z': {'H': 0}}

    """
    in_f = open(path)
    lines = in_f.readlines()
    in_f.close()

    aa_d = {}
    for line in lines:
        if line[0] == 'R':
            comp = {}
            aa, com = line.split('=')[1].strip().split('|')[0:2]
            eles = com.split(')')
            for i in range(len(eles) - 1):
                e, n = eles[i].split('(')
                n = int(n)
                comp[e] = n
            aa_d[aa] = comp

    return aa_d



def read_ele_ini(path):
    """
    读取ele.ini文件，返回ele_d，其key是元素名称，value是元素的high_prob_mass
    ele_d = {'X': 1.0, 'H': 1.0078246, 'He': 4.0026, 'Li': 7.016003, 'Be': 9.012182, 'B': 11.009305, 'C': 12.0, 'N': 14.0030732,
    'O': 15.9949141, 'F': 18.9984032, 'Ne': 19.992435, 'Na': 22.989767, 'Mg': 23.985042, 'Al': 26.981539, 'Si': 27.976927,
    'P': 30.973762, 'S': 31.97207, 'Cl': 34.9688531, 'Ar': 39.962384, 'K': 38.963707, 'Ca': 39.962591, 'Sc': 44.95591,
    'Ti': 47.947947, 'V': 50.943962, 'Cr': 51.940509, 'Mn': 54.938047, 'Fe': 55.934939, 'Co': 58.933198, 'Ni': 57.935346,
    'Cu': 62.939598, 'Zn': 63.929145, 'Ga': 68.92558, 'Ge': 73.921177, 'As': 74.921594, 'Se': 79.91652, 'Br': 78.918336,
    'Kr': 83.911507, 'Rb': 84.911794, 'Sr': 87.905619, 'Y': 88.905849, 'Zr': 89.904703, 'Nb': 92.906377, 'Mo': 97.905406,
    'Tc': 98.0, 'Ru': 101.904348, 'Rh': 102.9055, 'Pd': 105.903478, 'Ag': 106.905092, 'Cd': 113.903357, 'In': 114.90388,
    'Sn': 119.9022, 'Sb': 120.903821, 'Te': 129.906229, 'I': 126.904473, 'Xe': 131.904144, 'Cs': 132.905429, 'Ba': 137.905232,
    'La': 138.906347, 'Ce': 139.905433, 'Pr': 140.907647, 'Nd': 141.907719, 'Pm': 145.0, 'Sm': 151.919729, 'Eu': 152.921225,
    'Gd': 157.924099, 'Tb': 158.925342, 'Dy': 163.929171, 'Ho': 164.930319, 'Er': 165.93029, 'Tm': 168.934212, 'Yb': 173.938859,
    'Lu': 174.94077, 'Hf': 179.946545, 'Ta': 180.947992, 'W': 183.950928, 'Re': 186.955744, 'Os': 191.961467, 'Ir': 192.962917,
    'Pt': 194.964766, 'Au': 196.966543, 'Hg': 201.970617, 'Tl': 204.974401, 'Pb': 207.976627, 'Bi': 208.980374, 'Po': 209.0,
    'At': 210.0, 'Rn': 222.0, 'Fr': 223.0, 'Ra': 226.025, 'Ac': 227.028, 'Th': 232.038054, 'Pa': 231.0359, 'U': 238.050784,
    'Np': 237.048, 'Pu': 244.0, 'Am': 243.0, 'Cm': 247.0, 'Bk': 247.0, 'Cf': 251.0, 'Es': 252.0, 'Fm': 257.0, 'Md': 258.0,
    'No': 259.0, 'Lr': 260.0, '15N': 15.0001088, '14N': 14.0030732, 'Hex': 162.052824, 'HexNAC': 203.079373, 'dHex': 146.057909,
    'NeuAc': 291.095417, 'Pent': 132.042257, '18O': 17.9991616, 'Hep': 192.063388, 'NeuGc': 307.090331, '1H': 1.0078246,
    '2H': 2.0141021, '13C': 13.0033554}
    """
    in_f = open(path)
    lines = in_f.readlines()
    in_f.close()

    ele_d = {}
    for line in lines:
        if line[0] == 'E':
            ele, mass, prob = line.split('=')[1].strip().split('|')[0:3]
            ms = [float(i) for i in mass.split(',')[:-1]]
            ps = [float(i) for i in prob.split(',')[:-1]]
            comb = list(zip(ms, ps))
            high_prob_mass = sorted(comb, key=lambda x: x[1])[-1][0]
            ele_d[ele] = high_prob_mass

    return ele_d


def read_losstype_ini(file_path) -> List[MatchIdentity]:
    """
    iontype=mainseqtype,mainname,mainnutralformula,maincharge,mainionmode|lossseqtype,lossionmode:lossname,lossnutralformula,losscharge,lossnum,lossionmass;lossname1,lossnutralformula1,losscharge1,lossnum1,lossionmass1\n
    :param file_path:
    :return:
    """
    # 初始化一个列表来存储所有的MatchIdentity对象
    match_identities = []

    # 使用configparser来读取INI文件
    config = configparser.ConfigParser()
    config.read(file_path)

    # 遍历所有的sections
    for section in config.sections():
        # 遍历每个section下的所有设置项
        for key, value in config.items(section):
            # 分解主类型信息和损失类型信息
            main_info, loss_info = value.split('|')

            # 分解并提取主类型信息
            main_attrs = main_info.split(',')
            main_seq_type, main_name, main_neutral_formula, main_charge, main_ion_mode, main_neutral_mass = main_attrs
            main_charge = int(main_charge) if main_charge.isdigit() else None  # 确保是整数
            main_neutral_mass = float(main_neutral_mass) if main_neutral_mass else None  # 确保是浮点数

            # 初始化损失类型列表
            losstypes = []

            # 分解并提取所有损失类型信息
            loss_seq_type, loss_ion_mode = loss_info.split(':')[0].split(',')
            if loss_seq_type:
                for loss_attr in loss_info.split(':')[1].split(';'):
                    loss_attrs = loss_attr.split(',')
                    if len(loss_attrs) < 5:  # 防止空或不完整的定义导致错误
                        continue

                    loss_name, loss_neutral_formula, loss_charge, loss_num, loss_ion_mass = loss_attrs
                    loss_charge = int(loss_charge) if loss_charge.isdigit() else None  # 确保是整数
                    loss_num = int(loss_num) if loss_num.isdigit() else None  # 确保是整数
                    loss_ion_mass = float(loss_ion_mass) if loss_ion_mass else None  # 确保是浮点数

                    # 添加到损失类型列表

                    losstypes.append(LossType(loss_seq_type, loss_ion_mode, loss_name, loss_neutral_formula, loss_charge, loss_num,
                                      loss_ion_mass))

            # 根据section和解析出的信息创建MatchIdentity对象
            match_identity = MatchIdentity(
                ion_mode=main_ion_mode,
                iontype=section.replace(' ', '_'),
                mainname=main_name,
                main_neutral_formula=main_neutral_formula,
                seq_type=main_seq_type,
                main_neutral_mass=main_neutral_mass,
                maincharge=main_charge,
                losstypes=losstypes
            )
            # 添加到总列表
            match_identities.append(match_identity)

    # 返回所有的MatchIdentity对象
    return match_identities


class LossTypeManager:
    _instance = None  # 用于存储唯一实例
    def __new__(cls):
        if cls._instance is None:
            # 如果实例不存在，创建一个新实例
            cls._instance = super().__new__(cls)
            # 初始化实例属性
            cls._instance.losstype_ls = read_losstype_ini(losstype_ini_path)  # List[MatchIdentity]
            
        return cls._instance  # 返回唯一实例
    
    def initialize(self):
        self.losstype_ls = read_losstype_ini(losstype_ini_path)
        
    @classmethod
    def reset(cls):
        if cls._instance is not None:
            del cls._instance
        cls._instance = None
        cls._instance = cls()
        cls._instance.initialize()


def update_peak_losses():
    LossTypeManager().reset()

class Termini(Enum):
    PRIME5 = 5
    PRIME3 = 3


class TerminiGroup:
    def __init__(self, name: str, short_name: str, formula: str, mono_mass: float, termini: Termini):
        self.name = name
        self.short_name = short_name
        self.formula = formula
        self.mono_mass = mono_mass
        self.termini = termini


def read_prime5_ini(file_path: str) -> Dict[str, TerminiGroup]:
    prime5_groups = {}
    with open(file_path, 'r') as file:
        lines = file.readlines()
        for line in lines:
            if line.strip() and line.startswith('T'):
                parts = line.strip().split('=')[1].split('|')
                name = parts[0]
                formula = parts[1]
                mono_mass = float(parts[2])
                
                if '[' in name:
                    name, short_name = name.split('[')
                    short_name = short_name.strip(']')
                else:
                    short_name = name
                
                group = TerminiGroup(name, short_name, formula, mono_mass, Termini.PRIME5)
                prime5_groups[short_name] = group
    
    return prime5_groups

def read_prime3_ini(file_path: str) -> Dict[str, TerminiGroup]:
    prime3_groups = {}
    with open(file_path, 'r') as file:
        lines = file.readlines()
        for line in lines:
            if line.strip() and line.startswith('T'):
                parts = line.strip().split('=')[1].split('|')
                name = parts[0]
                formula = parts[1]
                mono_mass = float(parts[2])
                
                if '[' in name:
                    name, short_name = name.split('[')
                    short_name = short_name.strip(']')
                else:
                    short_name = name
                
                group = TerminiGroup(name, short_name, formula, mono_mass, Termini.PRIME3)
                prime3_groups[short_name] = group
    
    return prime3_groups

# 使用示例
# prime5_group_d = read_prime5_ini(prime5_termini_ini_path)
# prime3_group_d = read_prime3_ini(prime3_termini_ini_path)


"""
解析化学式为字典的工具函数
计算化学式mono质量的工具函数
计算化学式average质量的工具函数
"""


def parse_formula(formula_string) -> Dict[str, int]:
    """
    解析化学式到字典，支持读取有无括号的分子式，支持读取元素数目为正数或者是负数的分子式。
    注意不能解析结构式
    :param formula_string:
    :return:
    """
    formula = {}
    # components = re.findall(r'([A-Z][a-z]*)(?:\(([+-]?\d+)\))?(\d+)?', formula_string)
    # 正则表达式找3个group：1，大写字母后面跟或者不跟小写字母；
    # 2，前面跟着+或者-或者什么都没有的数字；
    # 3，括号里面的前面跟着+或者是-或者什么都没有的数字，第三个捕获组是可选的，有这样的组就捕获，没有就不捕获。
    components = re.findall(r'([A-Z][a-z]*)([+-]?\d*)(?:\(([+-]?\d+)\))?', formula_string)

    # 处理元组，去掉为空的元素，使元组大小变为2
    adjusted_components = []
    for component in components:
        # 过滤掉空字符串的元素
        filtered_component = tuple(filter(lambda x: x != '', component))
        # 确保元组大小为2
        if len(filtered_component) == 2:
            adjusted_components.append(filtered_component)
        elif len(filtered_component) == 1:
            # 如果是H2O去解析，components中的O的元组会变成(O, '', '')。这时候需要手动将O的数目补充成1
            adjusted_components.append((filtered_component[0], 1))

    for a in adjusted_components:
        element, count = a
        count = int(count)
        formula[element] = count

    return formula

# f = "C-1H2O"
# f_d = parse_formula(f)
# print(f_d)
#
# f = "H2O"
# f_d = parse_formula(f)
# print(f_d)


def gen_formula(formu_d):
    """
    根据formu_d，产生这个分子的formula str
    :param formu_d: {'C':150, 'H':190, 'N':56, 'O':114, 'P':16}
    :return: C(150)H(190)N(56)O(114)P(16)
    """
    return ''.join([f"{k}({v})" for k,v in formu_d.items()])


def gen_formula_style1(formu_d):
    """
    根据formu_d，产生这个分子的formula str, style是没有括号的style
    :param formu_d: {'C':150, 'H':190, 'N':56, 'O':114, 'P':16}
    :return: C150H190N56O114P16
    """
    return ''.join([f"{k}{v}" for k,v in formu_d.items()])


def average_molecular_mass_calculator(mol_formular):
    """
    计算给定分子式的average mass
    :param mol_formular:
    :return:
    """
    element_masses = {
         'X': [(1.0, 0.9), (2.0, 0.1)], 'H': [(1.00782503214, 0.999885), (2.014101777812, 0.000115)],
         'He': [(3.01603, 1.38e-06), (4.0026, 0.99999862)], 'Li': [(6.015121, 0.075), (7.016003, 0.925)],
         'Be': [(9.012182, 1.0)], 'B': [(10.012937, 0.199), (11.009305, 0.801)],
         'C': [(12.0, 0.98893), (13.00335483507, 0.01107)],
         'N': [(14.00307400443, 0.996337), (15.00010889888, 0.003663)],
         'O': [(15.99491461957, 0.99759), (16.9991317565, 0.000374), (17.99915961286, 0.002036)],
         'F': [(18.9984032, 1.0)], 'Ne': [(19.992435, 0.9048), (20.993843, 0.0027), (21.991383, 0.0925)],
         'Na': [(22.989767, 1.0)], 'Mg': [(23.985042, 0.7899), (24.985837, 0.1), (25.982593, 0.1101)],
         'Al': [(26.981539, 1.0)], 'Si': [(27.976927, 0.9223), (28.976495, 0.0467), (29.97377, 0.031)],
         'P': [(30.973761998, 1.0)],
         'S': [(31.9720711744, 0.9502), (32.9714589098, 0.0075), (33.967867004, 0.0421), (35.96708, 0.0002)],
         'Cl': [(34.9688531, 0.75529), (36.9659034, 0.24471)],
         'Ar': [(35.967545, 0.00337), (37.962732, 0.00063), (39.962384, 0.996)],
         'K': [(38.963707, 0.932581), (39.963999, 0.000117), (40.961825, 0.067302)],
         'Ca': [(39.962591, 0.96941), (41.958618, 0.00647), (42.958766, 0.00135), (43.95548, 0.02086),
                (45.953689, 4e-05), (47.952533, 0.00187)], 'Sc': [(44.95591, 1.0)],
         'Ti': [(45.952629, 0.08), (46.951764, 0.073), (47.947947, 0.738), (48.947871, 0.055), (49.944792, 0.054)],
         'V': [(49.947161, 0.0025), (50.943962, 0.9975)],
         'Cr': [(49.946046, 0.04345), (51.940509, 0.8379), (52.940651, 0.095), (53.938882, 0.02365)],
         'Mn': [(54.938047, 1.0)],
         'Fe': [(53.939612, 0.059), (55.934939, 0.9172), (56.935396, 0.021), (57.933277, 0.0028)],
         'Co': [(58.933198, 1.0)],
         'Ni': [(57.935346, 0.6827), (59.930788, 0.261), (60.931058, 0.0113), (61.928346, 0.0359), (63.927968, 0.0091)],
         'Cu': [(62.939598, 0.6917), (64.927793, 0.3083)],
         'Zn': [(63.929145, 0.486), (65.926034, 0.279), (66.927129, 0.041), (67.924846, 0.188), (69.925325, 0.006)],
         'Ga': [(68.92558, 0.60108), (70.9247, 0.39892)],
         'Ge': [(69.92425, 0.205), (71.922079, 0.274), (72.923463, 0.078), (73.921177, 0.365), (75.921401, 0.078)],
         'As': [(74.921594, 1.0)],
         'Se': [(73.922475, 0.009), (75.919212, 0.091), (76.919912, 0.076), (77.919, 0.236), (79.91652, 0.499),
                (81.916698, 0.089)], 'Br': [(78.918336, 0.5069), (80.916289, 0.4931)],
         'Kr': [(77.914, 0.0035), (79.91638, 0.0225), (81.913482, 0.116), (82.914135, 0.115), (83.911507, 0.57),
                (85.910616, 0.173)], 'Rb': [(84.911794, 0.7217), (86.909187, 0.2783)],
         'Sr': [(83.91343, 0.0056), (85.909267, 0.0986), (86.908884, 0.07), (87.905619, 0.8258)],
         'Y': [(88.905849, 1.0)],
         'Zr': [(89.904703, 0.5145), (90.905644, 0.1122), (91.905039, 0.1715), (93.906314, 0.1738), (95.908275, 0.028)],
         'Nb': [(92.906377, 1.0)],
         'Mo': [(91.906808, 0.1484), (93.905085, 0.0925), (94.90584, 0.1592), (95.904678, 0.1668), (96.90602, 0.0955),
                (97.905406, 0.2413), (99.907477, 0.0963)], 'Tc': [(98.0, 1.0)],
         'Ru': [(95.907599, 0.0554), (97.905287, 0.0186), (98.905939, 0.127), (99.904219, 0.126), (100.905582, 0.171),
                (101.904348, 0.316), (103.905424, 0.186)], 'Rh': [(102.9055, 1.0)],
         'Pd': [(101.905634, 0.0102), (103.904029, 0.1114), (104.905079, 0.2233), (105.903478, 0.2733),
                (107.903895, 0.2646), (109.905167, 0.1172)], 'Ag': [(106.905092, 0.51839), (108.904757, 0.48161)],
         'Cd': [(105.906461, 0.0125), (107.904176, 0.0089), (109.903005, 0.1249), (110.904182, 0.128),
                (111.902758, 0.2413), (112.9044, 0.1222), (113.903357, 0.2873), (115.904754, 0.0749)],
         'In': [(112.904061, 0.043), (114.90388, 0.957)],
         'Sn': [(111.904826, 0.0097), (113.902784, 0.0065), (114.903348, 0.0036), (115.901747, 0.1453),
                (116.902956, 0.0768), (117.901609, 0.2422), (118.90331, 0.0858), (119.9022, 0.3259),
                (121.90344, 0.0463), (123.905274, 0.0579)], 'Sb': [(120.903821, 0.574), (122.904216, 0.426)],
         'Te': [(119.904048, 0.00095), (121.903054, 0.0259), (122.904271, 0.00905), (123.902823, 0.0479),
                (124.904433, 0.0712), (125.903314, 0.1893), (127.904463, 0.317), (129.906229, 0.3387)],
         'I': [(126.904473, 1.0)],
         'Xe': [(123.905894, 0.001), (125.904281, 0.0009), (127.903531, 0.0191), (128.90478, 0.264),
                (129.903509, 0.041), (130.905072, 0.212), (131.904144, 0.269), (133.905395, 0.104),
                (135.907214, 0.089)], 'Cs': [(132.905429, 1.0)],
         'Ba': [(129.906282, 0.00106), (131.905042, 0.00101), (133.904486, 0.0242), (134.905665, 0.06593),
                (135.904553, 0.0785), (136.905812, 0.1123), (137.905232, 0.717)],
         'La': [(137.90711, 0.0009), (138.906347, 0.9991)],
         'Ce': [(135.90714, 0.0019), (137.905985, 0.0025), (139.905433, 0.8843), (141.909241, 0.1113)],
         'Pr': [(140.907647, 1.0)],
         'Nd': [(141.907719, 0.2713), (142.90981, 0.1218), (143.910083, 0.238), (144.91257, 0.083),
                (145.913113, 0.1719), (147.916889, 0.0576), (149.920887, 0.0564)], 'Pm': [(145.0, 1.0)],
         'Sm': [(143.911998, 0.031), (146.914895, 0.15), (147.91482, 0.113), (148.917181, 0.138), (149.917273, 0.074),
                (151.919729, 0.267), (153.922206, 0.227)], 'Eu': [(150.919847, 0.478), (152.921225, 0.522)],
         'Gd': [(151.919786, 0.002), (153.920861, 0.0218), (154.922618, 0.148), (155.922118, 0.2047),
                (156.923956, 0.1565), (157.924099, 0.2484), (159.927049, 0.2186)], 'Tb': [(158.925342, 1.0)],
         'Dy': [(155.925277, 0.0006), (157.924403, 0.001), (159.925193, 0.0234), (160.92693, 0.189),
                (161.926795, 0.255), (162.928728, 0.249), (163.929171, 0.282)], 'Ho': [(164.930319, 1.0)],
         'Er': [(161.928775, 0.0014), (163.929198, 0.0161), (165.93029, 0.336), (166.932046, 0.2295),
                (167.932368, 0.268), (169.935461, 0.149)], 'Tm': [(168.934212, 1.0)],
         'Yb': [(167.933894, 0.0013), (169.934759, 0.0305), (170.936323, 0.143), (171.936378, 0.219),
                (172.938208, 0.1612), (173.938859, 0.318), (175.942564, 0.127)],
         'Lu': [(174.94077, 0.9741), (175.942679, 0.0259)],
         'Hf': [(173.940044, 0.00162), (175.941406, 0.05206), (176.943217, 0.18606), (177.943696, 0.27297),
                (178.945812, 0.13629), (179.946545, 0.351)], 'Ta': [(179.947462, 0.00012), (180.947992, 0.99988)],
         'W': [(179.946701, 0.0012), (181.948202, 0.263), (182.95022, 0.1428), (183.950928, 0.307),
               (185.954357, 0.286)], 'Re': [(184.952951, 0.374), (186.955744, 0.626)],
         'Os': [(183.952488, 0.0002), (185.95383, 0.0158), (186.955741, 0.016), (187.95586, 0.133), (188.958137, 0.161),
                (189.958436, 0.264), (191.961467, 0.41)], 'Ir': [(190.960584, 0.373), (192.962917, 0.627)],
         'Pt': [(189.959917, 0.0001), (191.961019, 0.0079), (193.962655, 0.329), (194.964766, 0.338),
                (195.964926, 0.253), (197.967869, 0.072)], 'Au': [(196.966543, 1.0)],
         'Hg': [(195.965807, 0.0015), (197.966743, 0.1), (198.968254, 0.169), (199.9683, 0.231), (200.970277, 0.132),
                (201.970617, 0.298), (203.973467, 0.0685)], 'Tl': [(202.97232, 0.29524), (204.974401, 0.70476)],
         'Pb': [(203.97302, 0.014), (205.97444, 0.241), (206.975872, 0.221), (207.976627, 0.524)],
         'Bi': [(208.980374, 1.0)], 'Po': [(209.0, 1.0)], 'At': [(210.0, 1.0)], 'Rn': [(222.0, 1.0)],
         'Fr': [(223.0, 1.0)], 'Ra': [(226.025, 1.0)], 'Ac': [(227.028, 1.0)], 'Th': [(232.038054, 1.0)],
         'Pa': [(231.0359, 1.0)], 'U': [(234.040946, 5.5e-05), (235.043924, 0.0072), (238.050784, 0.992745)],
         'Np': [(237.048, 1.0)], 'Pu': [(244.0, 1.0)], 'Am': [(243.0, 1.0)], 'Cm': [(247.0, 1.0)], 'Bk': [(247.0, 1.0)],
         'Cf': [(251.0, 1.0)], 'Es': [(252.0, 1.0)], 'Fm': [(257.0, 1.0)], 'Md': [(258.0, 1.0)], 'No': [(259.0, 1.0)],
         'Lr': [(260.0, 1.0)], '15N': [(14.0030732, 0.01), (15.0001088, 0.99)],
         '14N': [(14.0030732, 0.996337), (15.0001088, 0.003663)], 'Hex': [(162.052824, 1.0)],
         'HexNAc': [(203.079373, 1.0)], 'dHex': [(146.057909, 1.0)], 'NeuAc': [(291.095417, 1.0)],
         'Pent': [(132.042257, 1.0)], '18O': [(15.9949141, 0.005), (16.9991322, 0.005), (17.9991616, 0.99)],
         'Hep': [(192.063388, 1.0)], 'NeuGc': [(307.090331, 1.0)], '2H': [(1.0078246, 0.01), (2.0141021, 0.99)],
         '13C': [(12.0, 0.01), (13.0033554, 0.99)], 'HexN': [(161.068808, 1.0)], 'HexA': [(176.032088, 1.0)],
         'Me': [(14.01565, 1.0)], 'Kdn': [(250.0688675, 1.0)]
    }
    element_average_masses = {}
    for element, isotopes in element_masses.items():
        average_mass = sum([isotope[0] * isotope[1] for isotope in isotopes])
        if element not in element_average_masses.keys():
            element_average_masses[element] = average_mass
    mol_formular_dict = parse_formula(mol_formular)
    mol_average_mass = sum([element_average_masses[a]*i for a, i in mol_formular_dict.items()])

    return mol_average_mass



def mono_molecular_mass_calculator(mol_formular):
    """
    根据用户输入的分子式，计算这个分子的mono质量，并返回。
    :param mol_formular: 可以是字典，可以是str.
    str: OH，H2PO3，H(2)PO(3), H(-1)PO(3)
    dict: {'O':1, 'H': 1}
    :return: mol_mass, float
    """

    atom_mass_dict = {
         'X': 1.0, 'H': 1.00782503214, 'He': 3.01603, 'Li': 6.015121, 'Be': 9.012182, 'B': 10.012937, 'C': 12.0,
         'N': 14.00307400443, 'O': 15.99491461957, 'F': 18.9984032, 'Ne': 19.992435, 'Na': 22.989767, 'Mg': 23.985042,
         'Al': 26.981539, 'Si': 27.976927, 'P': 30.973761998, 'S': 31.9720711744, 'Cl': 34.9688531, 'Ar': 35.967545,
         'K': 38.963707, 'Ca': 39.962591, 'Sc': 44.95591, 'Ti': 45.952629, 'V': 49.947161, 'Cr': 49.946046,
         'Mn': 54.938047, 'Fe': 53.939612, 'Co': 58.933198, 'Ni': 57.935346, 'Cu': 62.939598, 'Zn': 63.929145,
         'Ga': 68.92558, 'Ge': 69.92425, 'As': 74.921594, 'Se': 73.922475, 'Br': 78.918336, 'Kr': 77.914,
         'Rb': 84.911794, 'Sr': 83.91343, 'Y': 88.905849, 'Zr': 89.904703, 'Nb': 92.906377, 'Mo': 91.906808, 'Tc': 98.0,
         'Ru': 95.907599, 'Rh': 102.9055, 'Pd': 101.905634, 'Ag': 106.905092, 'Cd': 105.906461, 'In': 112.904061,
         'Sn': 111.904826, 'Sb': 120.903821, 'Te': 119.904048, 'I': 126.904473, 'Xe': 123.905894, 'Cs': 132.905429,
         'Ba': 129.906282, 'La': 137.90711, 'Ce': 135.90714, 'Pr': 140.907647, 'Nd': 141.907719, 'Pm': 145.0,
         'Sm': 143.911998, 'Eu': 150.919847, 'Gd': 151.919786, 'Tb': 158.925342, 'Dy': 155.925277, 'Ho': 164.930319,
         'Er': 161.928775, 'Tm': 168.934212, 'Yb': 167.933894, 'Lu': 174.94077, 'Hf': 173.940044, 'Ta': 179.947462,
         'W': 179.946701, 'Re': 184.952951, 'Os': 183.952488, 'Ir': 190.960584, 'Pt': 189.959917, 'Au': 196.966543,
         'Hg': 195.965807, 'Tl': 202.97232, 'Pb': 203.97302, 'Bi': 208.980374, 'Po': 209.0, 'At': 210.0, 'Rn': 222.0,
         'Fr': 223.0, 'Ra': 226.025, 'Ac': 227.028, 'Th': 232.038054, 'Pa': 231.0359, 'U': 234.040946, 'Np': 237.048,
         'Pu': 244.0, 'Am': 243.0, 'Cm': 247.0, 'Bk': 247.0, 'Cf': 251.0, 'Es': 252.0, 'Fm': 257.0, 'Md': 258.0,
         'No': 259.0, 'Lr': 260.0, '15N': 14.0030732, '14N': 14.0030732, 'Hex': 162.052824, 'HexNAc': 203.079373,
         'dHex': 146.057909, 'NeuAc': 291.095417, 'Pent': 132.042257, '18O': 15.9949141, 'Hep': 192.063388,
         'NeuGc': 307.090331, '2H': 1.0078246, '13C': 12.0, 'HexN': 161.068808, 'HexA': 176.032088, 'Me': 14.01565,
         'Kdn': 250.0688675
    }
    mol_mass = 0.0
    if isinstance(mol_formular, str):
        mol_formular_dict = parse_formula(mol_formular)
        mol_mass = sum([atom_mass_dict[a]*i for a, i in mol_formular_dict.items()])
    elif isinstance(mol_formular, dict):
        mol_mass = sum([atom_mass_dict[a]*i for a, i in mol_formular.items()])

    return mol_mass

def get_proton_mass(ion_mode):
    """
    获得正电模式、负电模式下的proton_mass
    :param ion_mode: str, '+' or '-'
    :return: proton_mass
    """
    proton_mass = 0.0
    if ion_mode == '+':
        proton_mass = PROTON_MASS
    elif ion_mode == '-':
        proton_mass = -PROTON_MASS

    return proton_mass


def match_nt(s):
    """
    s = '[Gm]'
    :return:
    """
    nt_pattern = re.compile(r'[AGCU]')
    nt_match = nt_pattern.search(s)
    if nt_match:
        nt = nt_match.group(0)
    else:
        nt = None

    return nt


def extract_modification_info(sequence):
    """
    从序列中解析出修饰和原始序列，输入序列不包含prime5和prime3
    # sequence = 'UAUAmUG'
    # amino_acid_position, modification_name, original_sequence = extract_modification_info(sequence)
    #
    # print(f'修饰在第{amino_acid_position}个氨基酸上，修饰名称为{modification_name}，原序列为{original_sequence}')

    :param sequence:
    :return: （mod_d, oriseq)
        mod_d={msite: mname}, msite从0开始计数。
        oriseq：不带有修饰的RNA序列
    """
    # 定义匹配模式的正则表达式
    pattern = re.compile(r'(\[([^\]]+)\])')

    original_sequence = ""
    mod_d = {}
    # 在序列中搜索匹配
    iter = pattern.finditer(sequence)
    if iter:
        start = 0
        delta = 0
        for match in iter:
            # 获取修饰信息
            mname = match.group(2)
            nt = match_nt(mname)
            mpos = match.start()  # 第几个氨基酸上，从0开始数
            mpos -= delta
            mod_d[mpos] = mname
            original_sequence += sequence[start:match.start()] + nt  # 去掉修饰的原序列
            start = match.end()
            delta = match.end()-match.start()-1
            # end = match.end()
        original_sequence += sequence[start:]
    else:
        # 如果没有匹配到修饰，则返回默认值
        pass

    return mod_d, original_sequence


def get_RNA_mod_str(mod_d):
    """
    将传入的mod_d字典先按照mpos排序，也就是按照key从小到大排序，然后再返回成mod_str
    :param mod_d: {0:'Gm', 1:'Am'}
    :return: 'Gm(0);Am(1)', 有多个修饰，就用;分开
    """
    # 将mod_d按照mpos排序
    mod_d = dict(sorted(mod_d.items(), key=lambda x: x[0], reverse=False))
    if not mod_d:
        return "null"
    else:
        return ';'.join([f"{mname}({mpos})" for mpos, mname in mod_d.items()])


def get_RNA_mod_d_fm_mod_str(mod_str, seqlen=None):
    """
    :param mod_str: str, 'Gm(0);Am(1)' 或 'Gm(0);d[Am(1)]' (DNA修饰使用d[修饰名(位点)]格式)
    位点也可能是-1或者oligolen+1, 用来表示5'-termini和3'-termini
    :return: {0:'Gm', 1:'Am'} 或 {0:'Gm', 1:'dAm'}, 根据msite从小到大排序
    注意：DNA修饰会被解析为带d前缀的格式，如 'd[Am(1)]' -> {1:'dAm'}
    """
    mod_d = {}
    if mod_str:
        try:
            for a in mod_str.split(';'):
                a = a.strip()
                if not a:
                    continue
                
                # 检查是否是DNA修饰格式：d[修饰名(位点)]
                if a.startswith('d[') and a.endswith(']'):
                    # DNA修饰格式：d[Am(1)] -> 提取方括号内的内容
                    inner_content = a[2:-1]  # 去掉 'd[' 和 ']'
                    if '(' not in inner_content or ')' not in inner_content:
                        raise ValueError(f"Invalid DNA modification format: {a}. Expected format: d[修饰名(位点)]")
                    
                    mname = inner_content.split('(')[0].strip()
                    msite_str = inner_content.split('(')[1].split(')')[0].strip()
                    
                    # 添加d前缀
                    mname = 'd' + mname
                    
                elif '(' in a and ')' in a:
                    # RNA修饰格式：Am(1) 或兼容旧格式 dAm(1)
                    mname = a.split('(')[0].strip()
                    msite_str = a.split('(')[1].split(')')[0].strip()
                else:
                    raise ValueError(f"Invalid modification format: {a}. Expected format: '修饰名(位点)' or 'd[修饰名(位点)]'")
                
                # 检查msite是否为整数
                try:
                    msite = int(msite_str)
                except ValueError:
                    raise ValueError(f"修饰位点必须是整数: {msite_str}")
                
                # 检查整数是否在目标范围，目标范围为-1<=msite<=seqlen
                # -1代表prime5修饰，seqlen代表prime3修饰
                if msite < -1:
                    raise ValueError(f"Invalid modification site: {msite}. Site must be >= -1.")
                if seqlen and msite > seqlen:
                    raise ValueError(f"Invalid modification site: {msite}. Site must be <= seqlen.")
                
                mod_d[msite] = mname
            return {k:v for k,v in sorted(mod_d.items(), key=lambda x:x[0], reverse=False)}
        except Exception as e:
            raise ValueError(f"Error in parsing modification string: {e}\nPlease input modification string like: 'Gm(0);Am(1)' or 'Gm(0);d[Am(1)]'")
    else:
        return mod_d

# # test
# mod_str = 'Gm(1);Am(0)'
# mod_d = get_RNA_mod_d_fm_mod_str(mod_str)
# print(mod_d)
# exit(0)

def get_RNA_mod_kind_str(mod_d):
    """
    返回修饰名称字符串，多种修饰按照字母表顺序排序，之间用;隔开。
    其中不包括msite信息。
    :param mod_d: {msite: mname}
    :return: ';'.join(mname_ls)
    """
    # 对mname_ls按照字母表序排序
    mname_ls = sorted(list(mod_d.values()))

    return ';'.join(mname_ls)


def get_oligo_str(oriseq, prime5, prime3, mod_d):
    """
    根据prime5, oligoseq, prime3, mod_d得到oligo_str.
    oligo_str = "prime5-oriseq-prime3_mod_str", e.g., OH-GCUAAU-OH_null, OH-UAUGUG-P_Gm(3)
    :param prime5:
    :param oriseq:
    :param prime3:
    :param mod_d: {msite: mname}, msite从0开始计数
    :return: mod_str,
    """
    mod_str = get_RNA_mod_str(mod_d)
    oligo_str = f"{prime5}-{oriseq}-{prime3}_{mod_str}"
    return oligo_str


def get_RNA_prec_str(oriseq, prime5, prime3, mod_d, charge):
    """
    返回RNA_prec_str，格式为prime5-oriseq-prime3_modstr_charge
    :param prime5: str,
    :param oligoseq: str
    :param prime3: str
    :param mod_d: dict, {msite: mname}, msite starts from 0
    :param charge: int
    :return: prec_str,  e.g., OH-GCUAAU-OH_null_3,
    """
    oligo_str = get_oligo_str(oriseq, prime5, prime3, mod_d)
    return f"{oligo_str}_{charge}"


def get_RNA_OSM_str(oriseq, prime5, prime3, mod_d, charge, spectitle):
    """
    返回OSM_str, 格式为prime5-oriseq-prime3_modstr_charge_spectitle
    :param prime5: str
    :param oriseq: str
    :param prime3: str
    :param mod_d: dict
    :param charge: int
    :param spectitle: str
    :return: OSM_str,
    """
    prec_str = get_RNA_prec_str(oriseq, prime5, prime3, mod_d, charge)
    return f"{prec_str}_{spectitle}"


def get_terminalgroup_str(prime5, prime3):
    """
    返回prime5-prime3字符串
    :param prime5: str, OH,P
    :param prime3: str, OH,P
    :return: f"{prime5}-{prime3}", e.g., OH-OH, OH-P, P-OH, P-P, P-cP
    """
    return f"{prime5}-{prime3}"


def get_oligo_length(oriseq):
    return len(oriseq)

# test
# sequence = 'UAU[Am][Um]G'
# mod_d, original_sequence = extract_modification_info(sequence)
#
# print(mod_d)
# print(get_RNA_mod_str(mod_d))
# print(sequence)
# print(original_sequence)



"""
得到rna序列的分子式的工具函数
得到dna序列的分子式的工具函数
"""
# 将错误处理装饰器定义在类的外部，使所有类都能使用
def error_handler(func):
    @wraps(func)
    def wrapper(*args, **kwargs):
        try:
            return func(*args, **kwargs)
        except Exception as e:
            instance = args[0] if args else None
            error_message = f"Error in {func.__name__}: {str(e)}"
            
            if instance and hasattr(instance, 'error_callback') and callable(instance.error_callback):
                instance.error_callback(error_message)
            else:
                raise RuntimeError(error_message)
    return wrapper


class Residue:
    def __init__(self, name: str, formula: Dict[str, int], monomass: float,
                 neutral_base_formula: Dict[str, int], 
                 neutral_base_momomass: float,
                 seq_type:str, idx: int):
        self.name = name
        self.formula = parse_formula(formula)
        self.monomass = monomass
        self.neutral_base_formula = parse_formula(neutral_base_formula)
        self.neutral_base_monomass = neutral_base_momomass
        self.seq_type = seq_type  # 'RNA', 'DNA', 'RNA+DNA'
        self.idx = idx  # nt在rna_residue_ini中的索引，用来代替name构建sequence


def load_residues_from_ini(file_path: str, seq_type: str) -> Dict[str, Residue]:
    residue_dict = {}
    with open(file_path, 'r') as f:
        lines = f.readlines()
        idx = 1  # 从1开始计数，顺序是在residue.ini文件中的residue顺序
        for line in lines:
            if line.strip() and line.startswith("NT"):
                part1, rest = line.strip().split('=')
                # idx = part1.split('NT')[1]
                name, formula, monomass, neutral_base_formula, neutral_base_momomass, _ = rest.split('|')
                residue_dict[name.upper()] = Residue(name.upper(), formula, float(monomass), 
                                             neutral_base_formula, float(neutral_base_momomass),
                                             seq_type, idx)
                idx += 1
    return residue_dict

# 使用单例模式设计管理rna_n14_residue_d和dna_n14_residue_d
# 单例模式是一种设计模式，确保一个类只有一个实例，并提供一个全局访问点。
# 以下是ResidueManager类的单例模式实现：
class ResidueManager:
    _instance = None  # 用于存储唯一实例
    def __new__(cls):
        if cls._instance is None:
            # 如果实例不存在，创建一个新实例
            cls._instance = super().__new__(cls)
            # 初始化实例属性
            cls._instance.rna_n14_residue_d = load_residues_from_ini(rna_residue_ini_path, seq_type='RNA')  # key=name, value=Residue
            cls._instance.rna_n14_idx2residue_d = {residue.idx: residue for _, residue in cls._instance.rna_n14_residue_d.items()}  # key=idx, value=Residue
            cls._instance.rna_n14_idx2basemass_d = {residue.idx: residue.neutral_base_monomass for _, residue in cls._instance.rna_n14_residue_d.items()}  # key=idx, value=Residue
            cls._instance.rna_n14_name2idx_d = {residue.name: residue.idx for _, residue in cls._instance.rna_n14_residue_d.items()}  # key=idx, value=Residue
            
            cls._instance.dna_n14_residue_d = load_residues_from_ini(dna_residue_ini_path, seq_type='DNA')
            cls._instance.dna_n14_idx2residue_d = {residue.idx: residue for _, residue in cls._instance.dna_n14_residue_d.items()}
            cls._instance.dna_n14_idx2basemass_d = {residue.idx: residue.neutral_base_monomass for _, residue in cls._instance.dna_n14_residue_d.items()}
            cls._instance.dna_n14_name2idx_d = {residue.name: residue.idx for _, residue in cls._instance.dna_n14_residue_d.items()}  # key=idx, value=Residue

        return cls._instance  # 返回唯一实例
    
    def initialize(self):
        self.rna_n14_residue_d = load_residues_from_ini(rna_residue_ini_path, seq_type='RNA')
        self.rna_n14_idx2residue_d = {residue.idx: residue for _, residue in self.rna_n14_residue_d.items()}
        self.rna_n14_idx2basemass_d = {residue.idx: residue.neutral_base_monomass for _, residue in self.rna_n14_residue_d.items()}
        self.rna_n14_name2idx_d = {residue.name: residue.idx for _, residue in self.rna_n14_residue_d.items()}
        
        self.dna_n14_residue_d = load_residues_from_ini(dna_residue_ini_path, seq_type='DNA')
        self.dna_n14_idx2residue_d = {residue.idx: residue for _, residue in self.dna_n14_residue_d.items()}
        self.dna_n14_idx2basemass_d = {residue.idx: residue.neutral_base_monomass for _, residue in self.dna_n14_residue_d.items()}
        self.dna_n14_name2idx_d = {residue.name: residue.idx for _, residue in self.dna_n14_residue_d.items()}

    @classmethod
    def reset(cls):
        if cls._instance is not None:
            del cls._instance
        cls._instance = None
        cls._instance = cls()
        cls._instance.initialize()

# 无论创建多少次，residue_manager始终指向同一个实例
# 当调用ResidueManager().reset()时,创建了一个新的ResidueManager实例并重置了它
# 要使residue_manager也能被重置,我们需要在reset后更新这个全局引用
# 在需要使用 residue_manager 的地方，始终使用 ResidueManager() 来获取最新的实例
# ResidueManager()

def update_residue_manager():
    ResidueManager().reset()  # 重新创建单例实例
    

def handle_error(message):
    print(f"Caught error: {message}")


class SequenceError(Exception):
    """用于处理Sequence相关的错误"""
    def __init__(self, message):
        self.message = message
        super().__init__(self.message)

def sequence_error_callback(error_message):
    """用作Sequence实例的错误回调函数"""
    raise SequenceError(error_message)


class NucleicAcidTermini:
    def __init__(self, name: str, short_name: str, formula: Dict[str, int], 
                 monomass: float, idx: int, description: Optional[str] = None, 
                 termini: int = 0):
        self.name = name
        self.short_name = short_name
        self.formula = formula
        self.monomass = monomass
        # 按照prime5_termini.ini或者prime3_termini.ini文件中的顺序来给每个termini一个index，
        # 在sequence中可以用index来代表不同的termini
        self.idx = idx
        self.description = description
        self.termini = termini  # 0表示未指定,5表示5'端,3表示3'端
    
    def get_termini(self):
        return self.termini


def load_termini(file_path: str, termini):
    """返回所有termini的short name的list，需要输入termini file_path, 
    termini: 5 (prime5的termini) or 3 (prime3的termini)"""
    with open(file_path, 'r') as file:
        lines = file.readlines()
    
    termini_d = {}
    idx = 1

    for line in lines:
        if line.strip() and line.startswith('T'):
            parts = line.strip().split('=')[1].split('|')
            if len(parts) >= 3:
                full_name = parts[0]
                if '[' in full_name and ']' in full_name:
                    outer_name, inner_name = full_name.split('[')
                    inner_name = inner_name.strip(']')
                    if len(outer_name) < len(inner_name):
                        short_name, name = outer_name, inner_name
                    else:
                        short_name, name = inner_name, outer_name
                else:
                    name = short_name = full_name
                formula = parts[1]
                monomass = parts[2]
                description = parts[3]  # 目前是空串
            
                new_termini = NucleicAcidTermini(name, short_name, parse_formula(formula), 
                                   float(monomass), idx, description, termini)
                idx += 1
                
                termini_d[short_name] = new_termini
    
    return termini_d


class TerminiManager:
    _instance = None

    def __new__(cls):
        if cls._instance is None:
            cls._instance = super().__new__(cls)
            cls._instance.rna_n14_shortname2termini5_d = load_termini(prime5_termini_ini_path, termini=5)
            cls._instance.rna_n14_idx2termini5_d = {r.idx: r for _,r in cls._instance.rna_n14_shortname2termini5_d.items()}
            cls._instance.rna_n14_idx2termini5formula_d = {r.idx: r.formula for _,r in cls._instance.rna_n14_shortname2termini5_d.items()}
            cls._instance.rna_n14_idx2termini5mass_d = {r.idx: r.monomass for _,r in cls._instance.rna_n14_shortname2termini5_d.items()}
            cls._instance.rna_n14_name2termini5idx_d = {n: r.idx for n,r in cls._instance.rna_n14_shortname2termini5_d.items()}
            
            cls._instance.rna_n14_shortname2termini3_d = load_termini(prime3_termini_ini_path, termini=3)
            cls._instance.rna_n14_idx2termini3_d = {r.idx: r for _,r in cls._instance.rna_n14_shortname2termini3_d.items()}
            cls._instance.rna_n14_idx2termini3formula_d = {r.idx: r.formula for _,r in cls._instance.rna_n14_shortname2termini3_d.items()}
            cls._instance.rna_n14_idx2termini3mass_d = {r.idx: r.monomass for _,r in cls._instance.rna_n14_shortname2termini3_d.items()}
            cls._instance.rna_n14_name2termini3idx_d = {n: r.idx for n,r in cls._instance.rna_n14_shortname2termini3_d.items()}
            
        return cls._instance

    def initialize(self):
        cls = type(self)
        cls._instance.rna_n14_shortname2termini5_d = load_termini(prime5_termini_ini_path, termini=5)
        cls._instance.rna_n14_idx2termini5_d = {r.idx: r for _,r in cls._instance.rna_n14_shortname2termini5_d.items()}
        cls._instance.rna_n14_idx2termini5formula_d = {r.idx: r.formula for _,r in cls._instance.rna_n14_shortname2termini5_d.items()}
        cls._instance.rna_n14_idx2termini5mass_d = {r.idx: r.monomass for _,r in cls._instance.rna_n14_shortname2termini5_d.items()}
        cls._instance.rna_n14_name2termini5idx_d = {n: r.idx for n,r in cls._instance.rna_n14_shortname2termini5_d.items()}
        
        cls._instance.rna_n14_shortname2termini3_d = load_termini(prime3_termini_ini_path, termini=3)
        cls._instance.rna_n14_idx2termini3_d = {r.idx: r for _,r in cls._instance.rna_n14_shortname2termini3_d.items()}
        cls._instance.rna_n14_idx2termini3formula_d = {r.idx: r.formula for _,r in cls._instance.rna_n14_shortname2termini3_d.items()}
        cls._instance.rna_n14_idx2termini3mass_d = {r.idx: r.monomass for _,r in cls._instance.rna_n14_shortname2termini3_d.items()}
        cls._instance.rna_n14_name2termini3idx_d = {n: r.idx for n,r in cls._instance.rna_n14_shortname2termini3_d.items()}

    @classmethod
    def reset(cls):
        if cls._instance is not None:
            del cls._instance
        cls._instance = None
        cls._instance = cls()
        cls._instance.initialize()

    def get_termini_by_name(self, short_name: str, termini) -> NucleicAcidTermini:
        if termini == 5:
            return self.rna_n14_shortname2termini5_d.get(short_name)
        elif termini == 3:
            return self.rna_n14_shortname2termini3_d.get(short_name)
    
    def get_termini_by_idx(self, idx: int, termini) -> NucleicAcidTermini:
        if termini == 5:
            return self.rna_n14_idx2termini5_d.get(idx)
        elif termini == 3:
            return self.rna_n14_idx2termini3_d.get(idx)
        

def update_termini_manager(termini):
    # 实际上没有实现根据termini重新加载的功能。一端termini有修改，会全部加载
    TerminiManager().reset()  # 重新创建单例实例


def get_termini_info_ls(termini):
    if termini == 5:
        inipath = prime5_termini_ini_path
    elif termini == 3:
        inipath = prime3_termini_ini_path
    else:
        raise ValueError("termini must be either 5 or 3")

    short_names = []
    with open(inipath, 'r') as file:
        for line in file:
            if line.strip() and line.startswith('T'):
                full_name = line.split('=')[1].split('|')[0]
                if '[' in full_name and ']' in full_name:
                    outer_name, inner_name = full_name.split('[')
                    inner_name = inner_name.strip(']')
                    short_name = outer_name if len(outer_name) < len(inner_name) else inner_name
                else:
                    short_name = full_name
                short_names.append(short_name.strip())

    return short_names


class Sequence:
    def __init__(self, sequence_str: str, termini5: str, termini3: str, 
                 seq_type: str, error_callback=None):
        self.seq_type = seq_type
        self.error_callback = error_callback or sequence_error_callback  
        # 如果error_callback不是None就使用error_callback，如果是None就使用默认的sequence_error_callback
        self.sequence = self._parse_sequence(sequence_str)
        self.termini5 = self._parse_termini5(termini5)
        self.termini3 = self._parse_termini3(termini3)
    
    @error_handler
    def _parse_termini5(self, termini_name, *args, **kwargs):
        return TerminiManager().get_termini_by_name(termini_name, termini=5).idx

    @error_handler
    def _parse_termini3(self, termini_name, *args, **kwargs):
        return TerminiManager().get_termini_by_name(termini_name, termini=3).idx

    @error_handler
    def _parse_sequence(self, sequence_str: str, *args, **kwargs) -> List[int]:

        # 在Sequence类中使用这些方法
        if self.seq_type == 'RNA':
            n14_residue_d = ResidueManager().rna_n14_residue_d
        elif self.seq_type == 'DNA':
            n14_residue_d = ResidueManager().dna_n14_residue_d
        elif self.seq_type == 'RNADNA':
            # 对于混合序列，合并 RNA 和 DNA 的 residue dictionary
            # 注意：需要处理名称冲突，DNA 的 residue 应该有 d 前缀
            rna_residue_d = ResidueManager().rna_n14_residue_d
            dna_residue_d = ResidueManager().dna_n14_residue_d
            n14_residue_d = {**rna_residue_d, **dna_residue_d}  # DNA 的会覆盖 RNA 的同名项
        else:
            raise ValueError(f"Unsupported sequence type: {self.seq_type}")
        
        parsed_sequence = []
        # 将序列转换为大写，因为 ini 文件中的名称都是大写的
        sequence_str = sequence_str.upper()
        
        # 根据残基名称长度降序排序，确保优先匹配较长的名称
        # 例如，'A*'应该在'A'之前匹配，'dA*'应该在'dA'之前匹配，以避免错误识别修饰核苷酸
        residue_names = sorted(n14_residue_d.keys(), key=len, reverse=True)
        
        # 使用re.escape()转义特殊字符，如'*'
        # 将所有残基名称连接成一个正则表达式模式，用于匹配序列中的残基
        # 使用 word boundary 或更精确的匹配来避免部分匹配问题
        pattern = '|'.join(re.escape(name) for name in residue_names)
        
        while sequence_str:
            match = re.match(pattern, sequence_str)
            if match:
                residue_name = match.group(0)
                # 确保匹配的名称在字典中存在
                if residue_name in n14_residue_d:
                    parsed_sequence.append(n14_residue_d[residue_name].idx)
                    sequence_str = sequence_str[len(residue_name):]
                else:
                    raise ValueError(f"Unknown residue '{residue_name}' at position {len(parsed_sequence) + 1}")
            else:
                # 提供更详细的错误信息
                remaining = sequence_str[:min(10, len(sequence_str))]
                raise ValueError(f"Unknown residue at position {len(parsed_sequence) + 1}: '{remaining}...'")
        
        return parsed_sequence
    
    @error_handler
    def get_termini5(self, *args, **kwargs) -> NucleicAcidTermini:
        return TerminiManager().rna_n14_idx2termini5_d[self.termini5]
    
    @error_handler
    def get_termini3(self, *args, **kwargs) -> NucleicAcidTermini:
        return TerminiManager().rna_n14_idx2termini3_d[self.termini3]
    
    @error_handler
    def get_termini5_monomass(self, *args, **kwargs) -> float:
        return self.get_termini5().monomass
    
    @error_handler
    def get_termini3_monomass(self, *args, **kwargs) -> float:
        return self.get_termini3().monomass
    
    @error_handler
    def get_termini5_formula(self, *args, **kwargs) -> Dict[str, int]:
        return self.get_termini5().formula
    
    @error_handler
    def get_termini3_formula(self, *args, **kwargs) -> Dict[str, int]:
        return self.get_termini3().formula
    
    @error_handler
    def get_termini5_str(self, *args, **kwargs) -> str:
        return self.get_termini5().short_name
    
    @error_handler
    def get_termini3_str(self, *args, **kwargs) -> str:
        return self.get_termini3().short_name
    
    @error_handler
    def get_residue(self, index: int, *args, **kwargs) -> Residue:
        # 这里的index指的是residue在seq中的index，也就是位置索引
        if self.seq_type == 'RNA':
            return ResidueManager().rna_n14_idx2residue_d[self.sequence[index]]
        elif self.seq_type == 'DNA':
            return ResidueManager().dna_n14_idx2residue_d[self.sequence[index]]
        elif self.seq_type == 'RNADNA':
            # 对于混合序列，需要判断 residue 是 RNA 还是 DNA
            # 由于 DNA 和 RNA 的 idx 来自不同的 ini 文件，它们应该是独立的
            # 优先检查 DNA 字典（因为 DNA residue 名称有 d 前缀，更特殊）
            idx = self.sequence[index]
            if idx in ResidueManager().dna_n14_idx2residue_d:
                return ResidueManager().dna_n14_idx2residue_d[idx]
            elif idx in ResidueManager().rna_n14_idx2residue_d:
                return ResidueManager().rna_n14_idx2residue_d[idx]
            else:
                raise ValueError(f"Residue index {idx} not found in RNA or DNA dictionaries")
    
    @error_handler
    def get_modification(self, index: int, *args, **kwargs) -> str:
        return self.modifications.get(index, None)

    @error_handler
    def get_sequence_string(self, *args, **kwargs) -> str:
        if self.seq_type == 'RNA':
            return ''.join([ResidueManager().rna_n14_idx2residue_d[i].name for i in self.sequence])
        elif self.seq_type == 'DNA':
            return ''.join([ResidueManager().dna_n14_idx2residue_d[i].name for i in self.sequence])
        elif self.seq_type == 'RNADNA':
            # 对于混合序列，需要根据每个 residue 的类型来获取名称
            result = []
            for idx in self.sequence:
                # 优先检查 DNA 字典（因为 DNA residue 名称有 d 前缀，更特殊）
                if idx in ResidueManager().dna_n14_idx2residue_d:
                    result.append(ResidueManager().dna_n14_idx2residue_d[idx].name)
                elif idx in ResidueManager().rna_n14_idx2residue_d:
                    result.append(ResidueManager().rna_n14_idx2residue_d[idx].name)
                else:
                    raise ValueError(f"Residue index {idx} not found")
            return ''.join(result)

    @error_handler
    def get_sequence_monomass(self, *args, **kwargs) -> float:
        if self.seq_type == 'RNA':
            return sum([ResidueManager().rna_n14_idx2residue_d[i].monomass for i in self.sequence])
        elif self.seq_type == 'DNA':
            return sum([ResidueManager().dna_n14_idx2residue_d[i].monomass for i in self.sequence])
        elif self.seq_type == 'RNADNA':
            # 对于混合序列，需要根据每个 residue 的类型来计算质量
            total_mass = 0.0
            for idx in self.sequence:
                # 优先检查 DNA 字典（因为 DNA residue 名称有 d 前缀，更特殊）
                if idx in ResidueManager().dna_n14_idx2residue_d:
                    total_mass += ResidueManager().dna_n14_idx2residue_d[idx].monomass
                elif idx in ResidueManager().rna_n14_idx2residue_d:
                    total_mass += ResidueManager().rna_n14_idx2residue_d[idx].monomass
                else:
                    raise ValueError(f"Residue index {idx} not found")
            return total_mass

    @error_handler
    def get_len(self, *args, **kwargs) -> int:
        """
        返回序列的长度
        :return: 序列长度
        """
        return len(self.sequence)
    
    @error_handler
    def get_sequence_formula(self, *args, **kwargs):
        def merge_formula(formula_d_ls):
            merged_formula = {}
            for formula in formula_d_ls:
                for element, count in formula.items():
                    if element in merged_formula:
                        merged_formula[element] += count
                    else:
                        merged_formula[element] = count
            return merged_formula
        
        if self.seq_type == 'RNA':
            rt = merge_formula([ResidueManager().rna_n14_idx2residue_d[i].formula for i in self.sequence])
            
        elif self.seq_type == 'DNA':
            rt = merge_formula([ResidueManager().dna_n14_idx2residue_d[i].formula for i in self.sequence])
        
        elif self.seq_type == 'RNADNA':
            # 对于混合序列，需要根据每个 residue 的类型来获取化学式
            formula_list = []
            for idx in self.sequence:
                # 优先检查 DNA 字典（因为 DNA residue 名称有 d 前缀，更特殊）
                if idx in ResidueManager().dna_n14_idx2residue_d:
                    formula_list.append(ResidueManager().dna_n14_idx2residue_d[idx].formula)
                elif idx in ResidueManager().rna_n14_idx2residue_d:
                    formula_list.append(ResidueManager().rna_n14_idx2residue_d[idx].formula)
                else:
                    raise ValueError(f"Residue index {idx} not found")
            rt = merge_formula(formula_list)

        return rt

    @error_handler
    def get_idx2residue_d(self, *args, **kwargs):
        if self.seq_type == 'RNA':
            return ResidueManager().rna_n14_idx2residue_d
        elif self.seq_type == 'DNA':
            return ResidueManager().dna_n14_idx2residue_d
        elif self.seq_type == 'RNADNA':
            # 对于混合序列，返回合并的字典（DNA 的会覆盖 RNA 的同名项）
            rna_dict = ResidueManager().rna_n14_idx2residue_d
            dna_dict = ResidueManager().dna_n14_idx2residue_d
            return {**rna_dict, **dna_dict}
        

def get_rnan14_residue_formula(nt):
    """
    将核苷酸分子式写死在了函数中，注意，如果之后有特殊nt，需修改里面的rna_residuen14_formu_d
    只支持RNA的nt，不支持DNA的nt
    :return: formu_d
    """
    rna_residuen14_formu_d = {
        'A': {'C':10, 'H':12, 'N':5, 'O':6, 'P':1},
        'U': {'C':9, 'H':11, 'N':2, 'O':8, 'P':1},
        'C': {'C':9, 'H':12, 'N':3, 'O':7, 'P':1},
        'G': {'C':10, 'H':12, 'N':5, 'O':7, 'P':1},
    }
    try:
        formu_d = rna_residuen14_formu_d[nt]
        return formu_d
    except KeyError:
        print(f"{nt} not in rna_residuen14_formu_d")
        return {}


def get_dnan14_residue_formula(nt):
    """
    j将脱氧核糖核苷酸的分子式写死在了函数中，注意，如果之后有特殊nt，需要修改里面的dna_rsiduen14_formu_d
    只支持DNA的nt，不支持RNA的nt
    :param nt:
    :return:

    """
    dna_residuen14_formu_d = {
        'A': {'C':10, 'H':12, 'N':5, 'O':5, 'P':1},
        'T': {'C':10, 'H':13, 'N':2, 'O':7, 'P':1},
        'C': {'C':9, 'H':12, 'N':3, 'O':6, 'P':1},
        'G': {'C':10, 'H':12, 'N':5, 'O':6, 'P':1}
    }
    try:
        formu_d = dna_residuen14_formu_d[nt]
        return formu_d
    except KeyError:
        print(f"{nt} not in rna_residuen14_formu_d")
        return {}
    

class ModType(Enum):
    NORMAL = 'NORMAL'      # 普通的修饰类型，适用于RNA或DNA链中的内部修饰
    RNA_5_TERM = 'RNA 5-term'  # RNA 5'端的修饰类型
    RNA_3_TERM = 'RNA 3-term'  # RNA 3'端的修饰类型
    OLIGO_5_TERM = 'Oligo 5-term'  # 寡核苷酸（可能是RNA或DNA）5'端的修饰类型
    OLIGO_3_TERM = 'Oligo 3-term'  # 寡核苷酸（可能是RNA或DNA）3'端的修饰类型

def parse_modtype(modtype_str):
    modtypes = set()
    for m in modtype_str.split(';'):
        m = m.strip().upper()
        if m == 'NORMAL':
            modtypes.add(ModType.NORMAL)
        elif m == 'RNA 5-TERM':
            modtypes.add(ModType.RNA_5_TERM)
        elif m == 'RNA 3-TERM':
            modtypes.add(ModType.RNA_3_TERM)
        elif m == 'OLIGO 5-TERM':
            modtypes.add(ModType.OLIGO_5_TERM)
        elif m == 'OLIGO 3-TERM':
            modtypes.add(ModType.OLIGO_3_TERM)
        else:
            print(f"Warning: Unknown modification type '{m}' has been ignored")
    return frozenset(modtypes)

# 使用示例：
# modtypes = parse_modtype('NORMAL;RNA 5-TERM')
# if ModType.NORMAL in modtypes:
#     print("包含普通修饰")
# if ModType.RNA_5_TERM in modtypes:
#     print("包含RNA 5'端修饰")
# 
# modtypes = parse_modtype('NORMAL;Invalid Type')
# print(modtypes)  # 输出: frozenset({<ModType.NORMAL: 'NORMAL'>})

class Moiety(Enum):
    BASE = 'base'
    RIBOSE = 'ribose'
    PHOSPHATE = 'phosphate'
    NO = 'no'  # 这个修饰没有moiety
    UNKNOWN = 'unknown'  # 这个修饰发生在未知moiety上

 # 修改read_modification_ini函数中处理moiety的部分
def parse_moiety(moiety_str):
    moieties = set()
    for m in moiety_str.split(';'):
        m = m.strip().lower()
        if m == 'base':
            moieties.add(Moiety.BASE)
        elif m == 'ribose':
            moieties.add(Moiety.RIBOSE)
        elif m == 'phosphate':
            moieties.add(Moiety.PHOSPHATE)
        elif m == 'no':
            moieties.add(Moiety.NO)
        elif m == 'unknown':
            moieties.add(Moiety.UNKNOWN)
        else:
            print(f"Warning: Unknown moiety type '{m}' has been ignored")
    return frozenset(moieties)
# 使用示例：
# moiety = Moiety.BASE
# if moiety == Moiety.BASE:
#     print("这是碱基修饰")
# 
# # 从字符串获取枚举成员
# try:
#     moiety_str = 'ribose'
#     moiety = Moiety[moiety_str.upper()]
# except KeyError:
#     print(f"警告：'{moiety_str}' 不是有效的 Moiety 成员")
#     moiety = Moiety.NO  # 设置默认值
# 
# # 获取枚举成员的值
# moiety_value = Moiety.PHOSPHATE.value  # 返回 'phosphate'
# 
# # 检查某个值是否为有效的枚举成员
# is_valid = 'no' in [m.value for m in Moiety]

# # 使用示例：
# # 1. 创建一个ModType实例
# mod_type = ModType.NORMAL

# # 2. 比较ModType
# if mod_type == ModType.NORMAL:
#     print("这是一个普通的修饰类型")

# # 3. 在函数参数中使用
# def process_modification(mod: Modification):
#     if mod.mod_type == ModType.RNA_5_TERM:
#         print("这是RNA 5'端的修饰")

# # 4. 从字符串转换为ModType
# # ModType 确实类似于字典，但它是一个枚举类型
# # 我们可以通过以下方式理解和使用它：

# # 1. 直接使用枚举成员
# mod_type = ModType.NORMAL

# # 2. 从字符串获取枚举成员
# # 这是一个常见的操作，特别是在处理来自外部源（如配置文件或用户输入）的数据时
# # 字符串必须与枚举类型中定义的成员名称完全匹配，否则会引发 KeyError
# try:
#     mod_type_str = 'NORMAL'
#     mod_type = ModType[mod_type_str]
# except KeyError:
#     print(f"警告：'{mod_type_str}' 不是有效的 ModType 成员")
#     # 可以在这里设置一个默认值或进行其他错误处理
#     mod_type = ModType.NORMAL  # 设置默认值为 NORMAL

# # 另一种安全的方法是使用 getattr()
# # mod_type = getattr(ModType, mod_type_str, ModType.NORMAL)  # 如果不存在，返回默认值 ModType.NORMAL

# # 3. 获取枚举成员的值
# mod_type_value = ModType.NORMAL.value  # 返回 'NORMAL'

# # 4. 检查某个值是否为有效的枚举成员
# is_valid = 'NORMAL' in ModType.__members__

# 这样，ModType 既提供了类似字典的访问方式，又保证了类型安全

# 枚举类型（Enum）的意义：
# 1. 提供了一组有限的、命名的常量值，使代码更易读和维护
# 2. 确保类型安全，防止使用无效的值。类型安全指的是在编程中防止类型错误的发生，
#    例如在这里，ModType枚举确保只能使用预定义的修饰类型，而不能随意传入其他值
# 3. 可以在调试时更容易识别和理解特定的状态
# 4. 提供了一种组织和分类相关常量的方式
# 5. 可以在switch语句中使用，提高代码的可读性和效率
# 在这个例子中，ModType枚举定义了不同类型的修饰，使得在处理不同修饰类型时代码更清晰、更不易出错


class Modification:
    def __init__(self, name: str, short_name: str, mod_type: frozenset[ModType], sites: str, 
                 moiety: frozenset[Moiety], formula: str, mono_mass: float, average_mass: float):
        self.name = name
        self.short_name = short_name
        self.mod_type = mod_type
        self.sites = sites
        self.moiety = moiety
        self.formula = formula
        self.mono_mass = mono_mass
        self.average_mass = average_mass


def read_modification_ini(file_path: str) -> Dict[str, Modification]:

    modifications = {}
    try:
        with open(file_path, 'r') as file:
            lines = file.readlines()
            for line in lines:
                if line.startswith('Name'):
                    try:
                        parts = line.strip().split('=')[1].split('\t')
                        if len(parts) < 8:
                            raise ValueError(f"Invalid line format: {line}")
                        
                        name_parts = parts[0].strip('[]').split('][')
                        if len(name_parts) != 2:
                            raise ValueError(f"Invalid name format: {parts[0]}")
                        
                        name = name_parts[0]
                        short_name = name_parts[1]
                        
                        try:
                            mod_type = parse_modtype(parts[1])
                        except KeyError as e:
                            raise ValueError(f"Invalid mod type: {e}")
                        
                        sites = parts[2]
                        
                        try:
                            moiety = parse_moiety(parts[3])
                        except KeyError as e:
                            raise ValueError(f"Invalid moiety: {e}")
                        
                        formula = parts[4]
                        
                        try:
                            mono_mass = float(parts[5])
                            average_mass = float(parts[6])
                        except ValueError:
                            raise ValueError(f"Unable to convert mass values to float: {parts[5]}, {parts[6]}")
                        
                        mod = Modification(name, short_name, mod_type, sites, moiety, formula, mono_mass, average_mass)
                        modifications[short_name] = mod
                    except Exception as e:
                        print(f"Error processing line: {line}")
                        print(f"Error: {e}")
                        continue
    except FileNotFoundError:
        print(f"File not found: {file_path}")
    except IOError:
        print(f"Error reading file: {file_path}")
    except Exception as e:
        print(f"Unexpected error occurred: {e}")
    
    return modifications

# 在主窗口中连接信号
# main_window.modifications_changed.connect(modification_reader.update_modifications)

"""
RNA修饰字典
一些常用的质量写成了全局变量
"""
rna_modn14_d = read_modification_ini(rna_mod_ini_path)
rna_modn14_mass_d = {short_name: mod.mono_mass for short_name, mod in rna_modn14_d.items()}
rna_modn14_formu_d = {short_name: mod.formula for short_name, mod in rna_modn14_d.items()}
rna_modn14_isbase_d = {short_name: len(mod.moiety) == 1 and Moiety.BASE in mod.moiety for short_name, mod in rna_modn14_d.items()}

dna_modn14_d = read_modification_ini(dna_mod_ini_path)
dna_modn14_mass_d = {short_name: mod.mono_mass for short_name, mod in dna_modn14_d.items()}
dna_modn14_formu_d = {short_name: mod.formula for short_name, mod in dna_modn14_d.items()}
dna_modn14_isbase_d = {short_name: len(mod.moiety) == 1 and Moiety.BASE in mod.moiety for short_name, mod in dna_modn14_d.items()}

def get_modn14_d(seq_type='RNA'):
    if seq_type.upper() == 'RNA':
        return rna_modn14_d
    elif seq_type.upper() == 'DNA':
        return dna_modn14_d
    
def get_modn14_mass_d(seq_type='RNA'):
    if seq_type.upper() == 'RNA':
        return rna_modn14_mass_d
    elif seq_type.upper() == 'DNA':
        return dna_modn14_mass_d
    
def get_modn14_formu_d(seq_type='RNA'):
    if seq_type.upper() == 'RNA':
        return rna_modn14_formu_d
    elif seq_type.upper() == 'DNA':
        return dna_modn14_formu_d

def get_modn14_isbase_d(seq_type='RNA'):
    if seq_type.upper() == 'RNA':
        return rna_modn14_isbase_d
    elif seq_type.upper() == 'DNA':
        return dna_modn14_isbase_d

# 在Python中,可以在文件顶部直接定义全局变量,无需使用global关键字
# 但在函数内部定义或修改全局变量时,需要使用global关键字
# 这里我们假设rna_modn14_d已在文件顶部定义,所以这里使用global是正确的
def update_modification_dicts():
        
    global rna_modn14_d, rna_modn14_mass_d, rna_modn14_formu_d, rna_modn14_isbase_d
    rna_modn14_d = read_modification_ini(rna_mod_ini_path)
    rna_modn14_mass_d = {short_name: mod.mono_mass for short_name, mod in rna_modn14_d.items()}
    rna_modn14_formu_d = {short_name: mod.formula for short_name, mod in rna_modn14_d.items()}
    rna_modn14_isbase_d = {short_name: len(mod.moiety) == 1 and Moiety.BASE in mod.moiety for short_name, mod in rna_modn14_d.items()}

    global dna_modn14_d, dna_modn14_mass_d, dna_modn14_formu_d, dna_modn14_isbase_d
    dna_modn14_d = read_modification_ini(dna_mod_ini_path)
    dna_modn14_mass_d = {short_name: mod.mono_mass for short_name, mod in dna_modn14_d.items()}
    dna_modn14_formu_d = {short_name: mod.formula for short_name, mod in dna_modn14_d.items()}
    dna_modn14_isbase_d = {short_name: len(mod.moiety) == 1 and Moiety.BASE in mod.moiety for short_name, mod in dna_modn14_d.items()}
    # print(dna_modn14_d)

def update_modifications():
    update_modification_dicts()
# 解释global变量的使用
# 在Python中,global关键字用于在函数内部声明一个全局变量。当在一个.py文件中多次使用global声明同一个变量时,它们都指向同一个全局变量。
# 例如,在这个文件中:
# 1. 我们在文件顶部定义了全局变量rna_modn14_d
# 2. 在ModificationReader类中,我们使用global rna_modn14_d来修改这个全局变量
# 3. 在update_modification_dicts()函数中,我们再次使用global来声明要使用的全局变量
# 这些global声明都指向同一个变量。当我们在任何一个地方修改rna_modn14_d时,所有使用这个变量的地方都会看到更新后的值。
# 这种方式允许我们在整个模块中共享和更新同一个变量,但也需要谨慎使用,因为它可能导致代码难以理解和维护。
# 在实际开发中,我们通常会尽量减少使用全局变量,而是通过参数传递或使用类来管理状态。但在某些情况下,如配置信息或共享资源,使用全局变量可能是合适的。
# 需要注意的是,如果我们在函数内部使用global关键字声明一个变量,但这个变量在全局作用域中还不存在,Python会在全局作用域中创建这个变量。
# 总之,在一个.py文件中多次使用global声明同一个变量时,它们确实只有一个引用,都指向同一个全局变量。

# dna_modn14_mass_d = {'m6A': 14.01565, 'm1A':14.01565,
#                 'm1G':14.01565, 'm2G':14.01565}
# dna_modn14_d = {'m6A': 'C(1)H(2)', 'm1A':'C(1)H(2)',
#                 'm1G':'C(1)H(2)', 'm2G':'C(1)H(2)'}
rna_modn15_d = {}
dna_mod15_d = {}

import os

@error_handler
def load_modifications(seq_type: str='RNA', *args, **kwargs):
    """返回modification的信息列表，用于显示modification信息，比如在UI上显示所有可选的modification
    seq_type: str, 'DNA', or 'RNA'
    """
    mod_ini_path = rna_mod_ini_path
    if seq_type == 'DNA':
        mod_ini_path = dna_mod_ini_path
    # 加载modification到界面上的mod提示窗口中
    modifications = []
    
    if not os.path.exists(mod_ini_path):
        print(f"Error: Can not find '{mod_ini_path}'")
    else:
        with open(mod_ini_path, 'r') as file:
            lines = file.readlines()
    
    for line in lines:
        if line.lower().startswith('name'):
            values = line.strip().split('=')[1].split('\t')
            name_parts = values[0].strip('[]').split('][')
            short_name = name_parts[1]
            name = name_parts[0]
            sites = values[2]
            formula = values[4]
            mono_mass = values[5]
            modifications.append(f"{short_name} [{name}]      [{sites}]  [{formula}]  [{float(mono_mass):.4f}]")
    
    return modifications


PROTON_MASS = 1.0072766
ELECTRON_MASS = 0.0005486  # electron mass
mono_mass_h2o = mono_molecular_mass_calculator("H2O")
mono_mass_h3po4 = mono_molecular_mass_calculator('H3PO4')
mono_mass_h2po3 = mono_molecular_mass_calculator('H2PO3')
mono_mass_hpo3 = mono_molecular_mass_calculator('HPO3')
mono_mass_hpo2 = mono_molecular_mass_calculator('HPO2')
mono_mass_po2 = mono_molecular_mass_calculator('PO2')
mono_mass_h = mono_molecular_mass_calculator('H')
mono_mass_o = mono_molecular_mass_calculator('O')
mono_mass_oh = mono_molecular_mass_calculator('OH')
mono_mass_c11h18n5o13p3 = mono_molecular_mass_calculator('C11H18N5O13P3')
mono_mass_c12h20n5o13p3 = mono_molecular_mass_calculator('C12H20N5O13P3')
mono_mass_c13h22n5o13p3 = mono_molecular_mass_calculator('C13H22N5O13P3')

config = {'ppm_ms2': 20.0}



"""
RNA转换成其互补RNA的工具函数
DNA转换成其互补DNA的工具函数
RNA转换成其互补DNA的工具函数
DNA转换成其互补RNA的工具函数
RNA或者DNA序列从小写字母转换成大写字母的工具函数
"""

def get_complementary_ssDNA_of_ssDNA(dna_str):
    """
    根据输入的dna单链序列，生成互补的dna单链序列
    :param dna_str: dna单链序列
    :return:
    """
    DNA2DNA_dict = {'A': 'T',
                    'T': 'A',
                    'C': 'G',
                    'G': 'C'}
    comp_dna_str = ''.join([DNA2DNA_dict[a] for a in list(dna_str)])

    return comp_dna_str


def get_complementary_ssDNA_of_ssRNA(rna_str):
    """
    根据输入的rna单链序列，生成互补的dna单链序列
    :param rna_str: dna单链序列
    :return:
    """
    RNA2DNA_dict = {'A': 'T',
                    'U': 'A',
                    'C': 'G',
                    'G': 'C'}
    dna_str = ''.join([RNA2DNA_dict[a] for a in list(rna_str)])

    return dna_str


def get_complementary_ssRNA_of_ssRNA(rna_str):
    """
    根据碱基互补配对法则，生成输入序列的互补序列
    :param seq_str:
    :return:
    """
    RNA2RNA_dict = {'A': 'U',
                    'U': 'A',
                    'C': 'G',
                    'G': 'C'}
    rt_rna_str = ''.join([RNA2RNA_dict[a] for a in list(rna_str)])

    return rt_rna_str


def get_complementary_ssRNA_of_ssDNA(rna_str):
    """
    根据碱基互补配对法则，生成输入序列的互补序列
    :param seq_str:
    :return:
    """
    RNA2RNA_dict = {'A': 'T',
                    'U': 'A',
                    'C': 'G',
                    'G': 'C'}
    rt_dna_str = ''.join([RNA2RNA_dict[a] for a in list(rna_str)])

    return rt_dna_str


def change_seq_lower2upper_case(seq):
    """
    把序列的小写字母变成大写字母。同时支持DNA序列和RNA序列
    :param seq:
    :return:
    """
    seq = seq.replace('a', 'A')
    seq = seq.replace('t', 'T')
    seq = seq.replace('c', 'C')
    seq = seq.replace('g', 'G')
    seq = seq.replace('u', 'U')

    return seq


"""
生成满足需要的rna序列
1. 指定nt，长度，随机生成
"""

def gen_random_RNA_seq(nt_ls, l) -> str:
    """
    根据给定的RNA碱基，生成只包含这几种碱基的, 指定长度的，随机RNA序列。这里并不考虑RNA二级结构。
    :param nt_d:
    :return: rna_seq, str
    """
    rna_sequence = np.random.choice(nt_ls, size=l)
    return ''.join(rna_sequence)


"""
RNA质量转换成其摩尔量工具函数
根据RNA长度计算大约分子量的工具函数
根据DNA序列计算DNA序列分子量的工具函数
根据RNA序列计算RNA序列分子量的工具函数

"""

def convert_RNA_mass_to_mol(rna_MW: float, rna_mass: float, rna_mass_unit: str):
    """
    根据给定的RNA的MW，以及RNA的质量，将RNA的质量转换成摩尔量。需要给定RNA质量单位。
    :param rna_MW: float, RNA分子量
    :param rna_mass: float, RNA质量
    :param rna_mass_unit: str, RNA质量单位
    :return: str, 含有RNA的摩尔量以及单位的字符串
    """

    rna_mol = rna_mass / rna_MW
    rna_mol_unit = ''
    if rna_mass_unit == 'g' or rna_mass_unit == 'gram':
        rna_mol_unit = 'mol'
    elif rna_mass_unit == 'mg' or rna_mass_unit == 'miligram':
        rna_mol_unit = 'mmol'
    elif rna_mass_unit == 'ug' or rna_mass_unit == 'macrogram':
        rna_mol_unit = 'umol'
    elif rna_mass_unit == 'ng' or rna_mass_unit == 'nanogram':
        rna_mol_unit = 'nmol'
    elif rna_mass_unit == 'pg' or rna_mass_unit == 'picogram':
        rna_mol_unit = 'pmol'
    elif rna_mass_unit == 'fg' or rna_mass_unit == 'femtogram':
        rna_mol_unit = 'fmol'
    rna_mol_unit_ls = ['mol', 'mmol', 'umol',
                    'nmol', 'pmol', 'fmol']
    large_cnt = 0
    while rna_mol < 1:
        rna_mol *= 1000
        large_cnt += 1

    rna_mol_unit_reid = rna_mol_unit_ls.index(rna_mol_unit) + large_cnt
    rna_mol_unit = rna_mol_unit_ls[rna_mol_unit_reid]

    return f"{str(round(rna_mol, 5))} {rna_mol_unit}"


def cal_approximate_RNA_molecuMass_fm_len(rna_len):
    """
    通过RNA的 核苷酸残基平均质量*rna长度，计算给定长度的rna的近似质量。
    :param rna_len:
    :return: int，rna的近似质量
    """
    aver_nt_mass = 320

    return rna_len * aver_nt_mass


def cal_RNADNA_prime5_group_mass(g5):
    m = 0
    try:
        if g5 == 'OH':
            m = mono_molecular_mass_calculator('H')
        elif g5 == 'P' or g5 == 'p':
            m = mono_molecular_mass_calculator('H2PO3')
        elif g5 in ['cap0', 'Cap0']:
            m = mono_molecular_mass_calculator('C11H17N5O13P3')
        elif g5 in ['cap1', 'Cap1']:
            m = mono_molecular_mass_calculator('C12H19N5O13P3')
        elif g5 in ['cap2', 'Cap2']:
            m = mono_molecular_mass_calculator('C13H21N5O13P3')

        return m

    except ValueError:
        print(f"No prime5 group: {g5}")


def cal_RNADNA_prime3_group_mass(g3):
    """
    不确定DNA的prime3是否会有cP基团出现
    :param g3:
    :return:
    """
    m = 0
    try:
        if g3 == 'OH':
            m = mono_molecular_mass_calculator('P(-1)O(-2)')
        elif g3 == 'P' or g3 == 'p':
            m = mono_molecular_mass_calculator('OH')
        elif g3 == 'cP':
            m = mono_molecular_mass_calculator('H(-1)')
        return m

    except ValueError:
        print(f"No prime3 group: {g3}")
    return 0.0


def get_RNADNA_prime5_formula(g5):
    f_d = {}
    try:
        if g5 == 'OH':
            f_d = {'H': 1}
        elif g5 == 'P':
            f_d = {'H': 2, 'P': 1, 'O': 3}
        elif g5 in ['cap0', 'Cap0']:
            # cap0: m7GpppN
            f_d = {'C': 11, 'H': 18, 'N': 5, 'O': 13, 'P': 3}
        elif g5 in ['cap1', 'Cap1']:
            # cap1: m7GpppNm
            f_d = {'C': 12, 'H': 20, 'N': 5, 'O': 13, 'P': 3}
        elif g5 in ['cap2', 'Cap2']:
            # cap2: m7GpppN1mN2m
            f_d = {'C': 13, 'H': 22, 'N': 5, 'O': 13, 'P': 3}
        return f_d

    except ValueError:
        print(f"No prime5 group: {g5}")


def get_RNADNA_prime3_formula(g3):
    """
    不确定DNA的prime3是否会有cP基团出现
    :param g3:
    :return:
    """
    f_d = {}
    try:
        if g3 == 'OH':
            f_d = {'P': -1, 'O': -2}
        elif g3 == 'P':
            f_d = {'O': 1, 'H': 1}
        elif g3 == 'cP':
            f_d = {'H': -1}
        return f_d

    except ValueError:
        print(f"No prime3 group: {g3}")
    return 0.0


def get_RNA_base_formula():
    """
    只支持RNA的base，A、U、C、G
    :return:
    """
    return {"A": "C5H5N5", "G": "C5H5N5O", "C": "C4H5N3O", "U": "C4H4N2O2"}


def get_DNA_base_formula():
    """
    只支持RNA的base，A、T、C、G
    :return:
    """
    return {"A": "C5H5N5", "G": "C5H5N5O", "C": "C4H5N3O", "T": "C5H6N2O2"}


def get_RNA_base_mass():
    """
    只支持RNA的neutral base loss，A、U、C、G
    :return:
    """
    base_formu_d = get_RNA_base_formula()
    base_mass_d = {}
    for k, v in base_formu_d.items():
        m = mono_molecular_mass_calculator(v)
        base_mass_d[k] = m
    return base_mass_d


def get_DNA_base_mass():
    """
    只支持DNA的neutral base loss的formula, A, T, C, G
    :return:
    """
    base_formu_d = get_DNA_base_formula()
    base_mass_d = {}
    for k, v in base_formu_d.items():
        m = mono_molecular_mass_calculator(v)
        base_mass_d[k] = m
    return base_mass_d


def cal_DNA_molecuMass_fm_seq(dna_seq: Sequence, prime5, prime3, mod_d):
    """
    直接把nt质量字典写死在了这里，可以改成读取nt.ini，然后用mono_molecular_mass_calculator计算得到
    :param rna_seq:
    :param prime5:
    :param prime3:
    :param mod_d: {msite: mname}
    :return:
    """
    try:
        # dna_nt_mass_dict = {
        #     'A': 313.05761,
        #     'T': 304.04604,
        #     'C': 289.04637,
        #     'G': 329.05252
        # }
        dna_seq_mass = dna_seq.get_sequence_monomass()
        # dna_seq_mass += cal_RNADNA_prime5_group_mass(prime5)
        # dna_seq_mass += cal_RNADNA_prime3_group_mass(prime3)
        dna_seq_mass += dna_seq.get_termini5_monomass()
        dna_seq_mass += dna_seq.get_termini3_monomass()
        if mod_d:
            try:
                for pos, mod_name in mod_d.items():
                    # 对于纯DNA序列，如果修饰名称以d开头，去掉d前缀后查找
                    # 这样可以兼容用户在混合序列中使用的d前缀格式
                    mod_name_to_lookup = mod_name
                    if mod_name and len(mod_name) > 1 and mod_name[0].lower() == 'd':
                        mod_name_to_lookup = mod_name[1:]  # 去掉d前缀，保持原始大小写
                    if mod_name_to_lookup in dna_modn14_mass_d:
                        dna_seq_mass += dna_modn14_mass_d[mod_name_to_lookup]
                    else:
                        raise ValueError(f"Invalid DNA modification name: {mod_name_to_lookup}")
            except KeyError as e:
                raise ValueError(f"Invalid modification name: {e}")
            except Exception as e:
                raise ValueError(f"Error processing modifications: {e}")
    except KeyError as e:
        raise ValueError(f"Invalid nucleotide in DNA sequence name: {e}")
    except Exception as e:
        raise ValueError(f"Error in calculating DNA molecular mass: {e}")
    return dna_seq_mass


def cal_RNA_molecuMass_fm_seq(rna_seq:Sequence, prime5, prime3, mod_d):
    """
    根据输入的RNA序列,5'端和3'端的基团，RNA上的修饰，计算这一条RNA的摩尔质量。
    :param rna_seq: str，RNA sequence inputted by the user
    :param prime5: str，RNA 5' termini formula inputted by the user，p, P, OH，
    :param prime3: str, RNA 3' termini formula inputted by the user, P, OH，
    :param mod: dict, modification of this RNA, {3: 'Gm'}, 需要增加对-1 (prime5修饰), oligolen+1 (prime3修饰的支持)
    :return: rna_mass, float, Molecular Mass (MW) of this RNA sequence
    """
    try:
        # rna_nt_mass_dict = {
        #     'A': 329.05252,
        #     'U': 306.025302,
        #     'C': 305.041287,
        #     'G': 345.047435
        # }

        rna_seq_mass = rna_seq.get_sequence_monomass()
        # rna_seq_mass += cal_RNADNA_prime5_group_mass(prime5)
        # rna_seq_mass += cal_RNADNA_prime3_group_mass(prime3)
        rna_seq_mass += rna_seq.get_termini5_monomass()
        rna_seq_mass += rna_seq.get_termini3_monomass()
        if mod_d:
            try:
                for pos, mod_name in mod_d.items():
                    # 直接使用原始修饰名称查找，不修改大小写
                    if mod_name in rna_modn14_mass_d:
                        rna_seq_mass += rna_modn14_mass_d[mod_name]
                    else:
                        raise ValueError(f"Invalid RNA modification name: {mod_name}")
            except KeyError as e:
                raise ValueError(f"Invalid modification name: {e}")
            except Exception as e:
                raise ValueError(f"Error processing modifications: {e}")
    except KeyError as e:
        raise ValueError(f"Invalid nucleotide in RNA sequence: {e}")
    except Exception as e:
        raise ValueError(f"Error in calculating RNA molecular mass: {e}")
    
    return rna_seq_mass


def cal_RNADNA_molecuMass_fm_seq(mixed_seq: Sequence, prime5, prime3, mod_d):
    """
    根据输入的 RNADNA 混合序列,5'端和3'端的基团，修饰，计算这一条混合序列的摩尔质量。
    :param mixed_seq: Sequence，RNADNA 混合序列
    :param prime5: str，5' termini formula
    :param prime3: str，3' termini formula
    :param mod_d: dict，修饰字典，{3: 'Gm'} 或 {3: 'dGm'}，DNA 修饰需要 d 前缀
    :return: mixed_mass, float, Molecular Mass (MW) of this mixed sequence
    """
    try:
        mixed_seq_mass = mixed_seq.get_sequence_monomass()
        mixed_seq_mass += mixed_seq.get_termini5_monomass()
        mixed_seq_mass += mixed_seq.get_termini3_monomass()
        
        if mod_d:
            try:
                for pos, mod_name in mod_d.items():
                    # 判断是 RNA 修饰还是 DNA 修饰（DNA 修饰以小写 d 开头，如 dGm）
                    # 注意：这里检查的是原始字符串的第一个字符，因为修饰名称可能区分大小写
                    if mod_name and len(mod_name) > 1 and mod_name[0].lower() == 'd':
                        # DNA 修饰，去掉 d 前缀后查找
                        dna_mod_name = mod_name[1:]  # 去掉 d 前缀，保持原始大小写
                        if dna_mod_name in dna_modn14_mass_d:
                            mixed_seq_mass += dna_modn14_mass_d[dna_mod_name]
                        else:
                            raise ValueError(f"Invalid DNA modification name: {dna_mod_name}")
                    else:
                        # RNA 修饰（不变），直接使用原始修饰名称查找
                        if mod_name in rna_modn14_mass_d:
                            mixed_seq_mass += rna_modn14_mass_d[mod_name]
                        else:
                            raise ValueError(f"Invalid RNA modification name: {mod_name}")
            except KeyError as e:
                raise ValueError(f"Invalid modification name: {e}")
            except Exception as e:
                raise ValueError(f"Error processing modifications: {e}")
    except KeyError as e:
        raise ValueError(f"Invalid nucleotide in mixed sequence: {e}")
    except Exception as e:
        raise ValueError(f"Error in calculating mixed sequence molecular mass: {e}")
    
    return mixed_seq_mass


def get_RNADNA_formula(mixed_seq: Sequence, prime5, prime3, mod_d):
    """
    根据给定的 mixed_seq（RNADNA 混合序列），获得当前这条混合序列的分子式
    :param mixed_seq: Sequence，RNADNA 混合序列
    :param prime5: str，5' termini
    :param prime3: str，3' termini
    :param mod_d: dict，修饰字典，{mpos: mname}，DNA 修饰需要 d 前缀
    :return: formu_d, dict，分子式字典
    """
    formu_d = mixed_seq.get_sequence_formula()

    # 加上prime5和prime3基团的分子式
    p5_f_d = get_RNADNA_prime5_formula(prime5)
    p3_f_d = get_RNADNA_prime3_formula(prime3)
    
    # 合并化学式
    for element, count in p5_f_d.items():
        if element in formu_d:
            formu_d[element] += count
        else:
            formu_d[element] = count
    
    for element, count in p3_f_d.items():
        if element in formu_d:
            formu_d[element] += count
        else:
            formu_d[element] = count

    # 加上修饰的分子式
    if mod_d:
        for mpos, mname in mod_d.items():
            # 判断是 RNA 修饰还是 DNA 修饰（DNA 修饰以小写 d 开头，如 dGm）
            # 注意：这里检查的是原始字符串的第一个字符
            if mname and len(mname) > 1 and mname[0].lower() == 'd':
                # DNA 修饰，去掉 d 前缀后查找
                dna_mod_name = mname[1:]  # 去掉 d 前缀，保持原始大小写
                if dna_mod_name in dna_modn14_formu_d:
                    mod_formu_d = parse_formula(dna_modn14_formu_d[dna_mod_name])
                else:
                    raise ValueError(f"Invalid DNA modification name: {dna_mod_name}")
            else:
                # RNA 修饰（不变），直接使用原始修饰名称查找
                if mname in rna_modn14_formu_d:
                    mod_formu_d = parse_formula(rna_modn14_formu_d[mname])
                else:
                    raise ValueError(f"Invalid RNA modification name: {mname}")
            
            # 合并修饰的化学式
            for element, count in mod_formu_d.items():
                if element in formu_d:
                    formu_d[element] += count
                else:
                    formu_d[element] = count

    return formu_d


def get_DNA_formula(dna_seq:Sequence, prime5, prime3, mod_d):
    """
    根据给定的dna_seq，dna_seq中允许的字符有A、T、C、G
    获得当前这条DNA的分子式
    :param dna_seq:
    :param mod: dict={mpos: mname}, mname必须在此文档支持的修饰字典中。如果无mod，则传入None
    :return:
    """
    formu_d = dna_seq.get_sequence_formula()

    # 加上prime5和prime3基团的分子式
    # p5_f_d = get_RNADNA_prime5_formula(prime5)
    # p3_f_d = get_RNADNA_prime3_formula(prime3)
    p5_f_d = dna_seq.get_termini5_formula()
    p3_f_d = dna_seq.get_termini3_formula()

    for k,v in p5_f_d.items():
        if k in formu_d:
            formu_d[k] += v
        else:
            formu_d[k] = v
    for k,v in p3_f_d.items():
        if k in formu_d:
            formu_d[k] += v
        else:
            formu_d[k] = v

    # 加上修饰的分子式
    if mod_d:
        for mpos, mname in mod_d.items():
            # 对于纯DNA序列，如果修饰名称以d开头，去掉d前缀后查找
            mod_name_to_lookup = mname
            if mname and len(mname) > 1 and mname[0].lower() == 'd':
                mod_name_to_lookup = mname[1:]  # 去掉d前缀，保持原始大小写
            if mod_name_to_lookup in dna_modn14_formu_d:
                mod_formu_d = parse_formula(dna_modn14_formu_d[mod_name_to_lookup])
            else:
                raise ValueError(f"Invalid DNA modification name: {mod_name_to_lookup}")
            for k,v in mod_formu_d.items():
                if k in formu_d:
                    formu_d[k] += v
                else:
                    formu_d[k] = v

    return formu_d



def get_RNA_formula(rna_seq: Sequence, prime5, prime3, mod_d):
    """
    根据给定的rna_seq，rna_seq中允许的字符有A、U、C、G
    获得当前这条RNA的分子式
    :param rna_seq:
    :param mod: dict={mpos: mname}, mname必须在此文档支持的修饰字典中。如果无mod，则传入None
    :return:
    """
    formu_d = rna_seq.get_sequence_formula()

    # 加上prime5和prime3基团的分子式
    # p5_f_d = get_RNADNA_prime5_formula(prime5)
    # p3_f_d = get_RNADNA_prime3_formula(prime3)
    p5_f_d = rna_seq.get_termini5_formula()
    p3_f_d = rna_seq.get_termini3_formula()

    for k,v in p5_f_d.items():
        if k in formu_d:
            formu_d[k] += v
        else:
            formu_d[k] = v
    for k,v in p3_f_d.items():
        if k in formu_d:
            formu_d[k] += v
        else:
            formu_d[k] = v

    # 加上修饰的分子式
    if mod_d:
        for mpos, mname in mod_d.items():
            # 直接使用原始修饰名称查找，不修改大小写
            if mname in rna_modn14_formu_d:
                mod_formu_d = parse_formula(rna_modn14_formu_d[mname])
            else:
                raise ValueError(f"Invalid RNA modification name: {mname}")
            for k,v in mod_formu_d.items():
                if k in formu_d:
                    formu_d[k] += v
                else:
                    formu_d[k] = v

    return formu_d


def cal_RNA_mass(formu_d, prime5, prime3, mod_d):
    m1 = mono_molecular_mass_calculator(formu_d)
    m2 = mono_molecular_mass_calculator(get_RNADNA_prime5_formula(prime5))
    m3 = mono_molecular_mass_calculator(get_RNADNA_prime3_formula(prime3))
    m4 = 0
    for mpos, mname in mod_d.items():
        tmp_formu_d = parse_formula(rna_modn14_formu_d[mname])
        m4 += mono_molecular_mass_calculator(tmp_formu_d)
    return m1+m2+m3+m4


"""
获得酶切规则字典的工具函数
酶切工具函数
打印酶切后产生的所有oligo的工具函数
"""


def non_specific_digest(rna_seq, rna_id, oligo_len) -> List:
    """
    根据给出的oligo_len，进行非特异性酶切，切出给定长度的oligo
    :param rna_seq:
    :param oligo_len:
    :return: 返回酶切后的oligo列表，每条oligo记录（seq，start_id, len, rna_id）
    """
    oligo_ls = []
    l = len(rna_seq)
    for s in range(l):
        e = s + oligo_len
        if e <= l+1:
            oligo_seq = rna_seq[s:e]
            oligo_ls.append((oligo_seq, s, oligo_len, rna_id))
        else:
            break
    return oligo_ls


def non_specific_digest_np(rna_seq, rna_id, minlen, maxlen):
    """
    给定一个oligolen，对rnaseq进行非特异性酶切，只产生oligo长度在[minlen, maxlen）约束中的oligo
    :param rna_seq:
    :param rna_id:
    :param oligo_len:
    :return:
    """
    rnal = len(rna_seq)
    s_ls, e_ls = [], []
    for s in range(0, rnal-minlen+1):
        # 如果e大于了rnal，那么将这个e变成rnal。e变成rnal之后有可能e-s小于minlen，这时就把e置0.
        # 其他情况下e都等于s+oligol
        # e = [0 if (s+oligol > rnal and rnal-s < minlen) else s+oligol for oligol in range(minlen, maxlen)]
        e = [s+oligol for oligol in range(minlen, maxlen)]
        s_ls.extend([s for _ in e])
        e_ls.extend(e)
    return np.array(s_ls), np.array(e_ls)


def get_enzyme_rule_dict(enzyme):
    enzyme_rules_dict = {
        'T1': {'site': "G", 'cut_prime3_or_5': 3, '3prime_termini': ['P','cP'], '5prime_termini': ['OH']},
        'A': {'site': '[CU]', 'cut_prime3_or_5': 3, '3prime_termini': ['P','cP'], '5prime_termini': ['OH']},
        'PhyM': {'site': 'A', 'cut_prime3_or_5': 3, '3prime_termini': ['P','cP'], '5prime_termini': ['OH']},
        'MC1': {'site': '[^G]U', 'cut_prime3_or_5': 5, '3prime_termini': ['P','cP'], '5prime_termini': ['OH']},
        'MazF': {'site': 'ACA', 'cut_prime3_or_5': 5, '3prime_termini': ['P','cP'], '5prime_termini': ['OH']},
        'U2': {'site': '[AG]', 'cut_prime3_or_5': 3, '3prime_termini': ['P','cP'], '5prime_termini': ['OH']},
        'Cus': {'site': 'C[^C]', 'cut_prime3_or_5': 3, '3prime_termini': ['P','cP'], '5prime_termini': ['OH']},
        'none': {'site': '', 'cut_prime3_or_5': 3, '3prime_termini': '', '5prime_termini': ''},
        None: {'site': '', 'cut_prime3_or_5': 3, '3prime_termini': '', '5prime_termini': ''}
    }
    """
    'PhyM': ["A*"], #
    'MC1': ["A*U, U*U, C*U"],
    'MazF': ["*ACA"], # if *AmCA, do not recognize # todo: check
    'U2': ["A*, G*"], #
    'Cus': ["C*A, C*G, C*U"] #
    """
    return enzyme_rules_dict[enzyme]


def cleave(rna_id, rna_seq, prime5, prime3, enzyme, miss_clv_site, oligo_min_length, oligo_max_length):
    """
    生成末端是P和末端是cP的oligo
    :param self:
    :param rna: instance of class RNA
    :return: oligo_ls[(oligo_seq, clv_frag_5prime_termini, clv_frag_3prime_termini,
                  oligo_mono_mass, start, miss_clv_site, rna_id, specificity), ...]
    """
    enzyme_rule_d = get_enzyme_rule_dict(enzyme)
    clv_site = enzyme_rule_d['site']
    cut_prime3_or_5 = enzyme_rule_d['cut_prime3_or_5']
    clv_frag_5prime_terminis = enzyme_rule_d['5prime_termini']
    clv_frag_3prime_terminis = enzyme_rule_d['3prime_termini']

    oligos = []
    clv_pos = [0]
    if clv_site != '':
        clv_pos.extend([match.start() for match in re.finditer(clv_site, rna_seq)])
    else:
        clv_pos = [0]
    clv_pos.append(len(rna_seq)-1)
    # 特异性酶切
    clv_specificity = 0
    if cut_prime3_or_5 == 3 or cut_prime3_or_5 == -1:
        # oligos = [rna_seq[(clv_pos[i]+1):(clv_pos[i+1]+1)] for i in range(len(clv_pos)-1)]
        for i in range(len(clv_pos)-1):
            for j in range(miss_clv_site+1):
                if i+j+1 < len(clv_pos):
                    if i == 0:
                        oligo = rna_seq[(clv_pos[i]):(clv_pos[i+j+1]+1)]
                        start = clv_pos[i]+1  # human read index start from 1
                        end = clv_pos[i+j+1]+1  # human read index start from 1
                    else:
                        oligo = rna_seq[(clv_pos[i]+1):(clv_pos[i+j+1]+1)]
                        start = clv_pos[i]+1+1
                        end = clv_pos[i+j+1]+1
                    if (oligo, start, end) not in oligos:
                        oligos.append((oligo, start, end, clv_specificity))
    elif cut_prime3_or_5 == 5:
        # oligos = [rna_seq[clv_pos[i]:(clv_pos[i+1])] for i in range(len(clv_pos)-1)]
        for i in range(len(clv_pos)-1):
            for j in range(miss_clv_site+1):
                if i+j+1 < len(clv_pos):
                    if i+j+1 == len(clv_pos)-1:
                        oligo = rna_seq[clv_pos[i]:clv_pos[i+j+1]+1]
                        start = clv_pos[i]+1
                        end = clv_pos[i+j+1]+1
                    else:
                        oligo = rna_seq[clv_pos[i]:clv_pos[i+j+1]]
                        start = clv_pos[i]+1
                        end = clv_pos[i+j+1]
                    if (oligo, start, end) not in oligos:
                        oligos.append((oligo, start, end, clv_specificity))

    rna_oligos = [a for a in oligos if oligo_min_length <= len(a[0]) <= oligo_max_length]

    my_oligos = []
    for a in rna_oligos:
        oligo_seq, start, end, specificity = a
        for clv_frag_5prime_termini in clv_frag_5prime_terminis:
            for clv_frag_3prime_termini in clv_frag_3prime_terminis:
                oligo_formu_d = get_RNA_formula(oligo_seq, clv_frag_5prime_termini, clv_frag_3prime_termini, mod=None)
                oligo_mono_mass = mono_molecular_mass_calculator(oligo_formu_d)
                # Get miss cleave site of this peptide
                clv_site_num_tmp = len(re.findall(clv_site, oligo_seq))
                miss_clv_site = 0
                if cut_prime3_or_5 == 3:
                    miss_clv_site = clv_site_num_tmp - 1
                elif cut_prime3_or_5 == 5:
                    miss_clv_site = clv_site_num_tmp
                # Initiated theo oligo
                my_oligo = [oligo_seq, clv_frag_5prime_termini, clv_frag_3prime_termini,
                          oligo_mono_mass, start, miss_clv_site, rna_id, specificity]

                my_oligos.append(my_oligo)
    # print(rna_oligos)

    remove_ls = []
    for i in range(len(my_oligos)):
        oligo = my_oligos[i]
        if oligo[4] == 1:
            if my_oligos[i][1] != prime5:
                remove_ls.append(i)
        if oligo[4] + len(oligo[0]) - 1 == len(rna_seq):
            if my_oligos[i][2] != prime3:
                remove_ls.append(i)

    # 除去因为末端不合适而不应该出现的oligo
    remove_ls = sorted(remove_ls, reverse=True)
    for i in remove_ls:
        my_oligos.remove(my_oligos[i])

    return my_oligos


def print_oligos(oligos, enzyme, max_miss_clv_site, rna_id, rna_prime5, rna_prime3,
                 ion_mode, max_charge, sep=',', round_num=4):
    """
    给定oligo，和酶切的相关信息，打印当前酶切条件下的所有oligo
    按照规则格式打印oligos列表中的所有oligo。
    :param oligos:
    :return:
    """
    rt_str = ""
    # 打印RNA信息
    rt_str += f"RNA ID{sep}{rna_id}\n"
    rt_str += f"Enzyme{sep}{enzyme}\n"
    rt_str += f"Max Missed Cleavage Site{sep}{max_miss_clv_site}\n"
    rt_str += f"RNA 5' Term{sep}{rna_prime5}\n"
    rt_str += f"RNA 3' Term{sep}{rna_prime3}\n"
    rt_str += f"Oligo Number{sep}{len(oligos)}\n"
    if ion_mode == '+':
        rt_str += f"Ion Mode{sep}Positive\n"
    elif ion_mode == '-':
        rt_str += f"Ion Mode{sep}Negative\n"

    # 打印表头
    rt_str += f"Sequence{sep}Start{sep}End{sep}Calc.MW{sep}"
    for c in range(1, max_charge+1):
        rt_str += f"M{ion_mode}H({c}{ion_mode}){sep}"
    rt_str += f"{rna_id}\n"

    # proton mass支持正电模式和负电模式
    proton_mass = 0.0
    if ion_mode == '+':
        proton_mass = PROTON_MASS
    elif ion_mode == '-':
        proton_mass = -PROTON_MASS

    # 打印oligo
    for oligo in oligos:
        o_s, oprime5, oprime3, omass, ostart, omiss_clv_site, ornaid, _ = oligo
        rt_str += f"{oprime5}_{o_s}_{oprime3}{sep}{ostart}{sep}{ostart+len(o_s)-1}{sep}{round(omass, round_num)}{sep}"
        omaxc = len(o_s)
        for c in range(1, max_charge+1):
            if c <= omaxc:
                rt_str += f"{round((omass+c*proton_mass)/c, round_num)}{sep}"
            else:
                break

        rt_str += ''.join([f" {sep}" for _ in range(max_charge-omaxc)])

        rt_str += f"{ornaid}\n"

    return rt_str


"""
一些帮助打印的小工具函数
"""


"""
计算RNA oligo碎片离子质量工具函数
打印当前RNA oligo的所有fragments的工具函数
获得RNA碎片离子分子式工具函数
"""

def cal_oligo_mass_ls(oligo_seq: Sequence, prime5, prime3, mod_d, seq_type='RNA'):
    """
    也支持DNA，RNA的oligo mass ls的计算，包括了prime5和prime3的质量
    :param oligo_seq: Sequence
    :param prime5:
    :param prime3:
    :param mod_d:
    :param seq_type: 'RNA' or 'DNA', 默认是RNA分子
    :return:
    """
    oligo_mass_ls = []
    if seq_type == 'RNA':
        # nt2masses = {'A': 329.05252,
        #                 'U': 306.025302,
        #                 'C': 305.041287,
        #                 'G': 345.047435,
        #              }
        oligo_mass_ls = [ResidueManager().rna_n14_idx2residue_d[i].monomass for i in oligo_seq.sequence]
        
    elif seq_type == 'DNA':
        # nt2masses = {
        #     'A': 313.05761,
        #     'T': 304.04604,
        #     'C': 289.04637,
        #     'G': 329.05252
        # }
        oligo_mass_ls = [ResidueManager().dna_n14_idx2residue_d[i].monomass for i in oligo_seq.sequence]
    # 加上修饰的质量
    # 处理位置索引为-1和oligolen的修饰，也就是prime5和prime3的修饰
    modn14_mass_d = get_modn14_mass_d(seq_type)
    
    if -1 in mod_d:
        oligo_mass_ls[0] += modn14_mass_d[mod_d[-1]]
    if len(oligo_seq.sequence) in mod_d:
        oligo_mass_ls[-1] += modn14_mass_d[mod_d[len(oligo_seq.sequence)]]

    # 处理其他位置的修饰
    for i, m in enumerate(oligo_mass_ls):
        if i in mod_d:
            oligo_mass_ls[i] += modn14_mass_d[mod_d[i]]
    
    oligo_mass_ls[0] += oligo_seq.get_termini5_monomass()
    oligo_mass_ls[-1] += oligo_seq.get_termini3_monomass()
    
    return oligo_mass_ls


def generate_all_MS1_MS2_fragments_4print(oligo_seq, prime5, prime3, mod_d, ion_mode, prec_mass, charge, seq_type='RNA') -> Dict[str, List[float]]:
    """
    给出RNA序列，计算这个片段在二级质谱中的碎裂
    usage:
    :param charge: 母离子电荷
    :param seq_type: 序列类型, 默认是RNA，也可以传入DNA
    :return:
        fragments, dict, {
                        'M': mz_float_1, mz_float_2, ...
                        'M-B'： mz_float_1, mz_float_2, ...
                        'a(charge)(ion_mode)': mz_float_1, mz_float_2, ...
                        'a-B(charge)(ion_mode): mz_float_1, mz_float_2, ...
                        'b(charge)(ion_mode)': mz_float_1, mz_float_2, ...
                        'c(charge)(ion_mode)': mz_float_1, mz_float_2, ...
                        ...
                        'z(charge)(ion_mode)': mz_float_1, mz_float_2, ...
                          }
    """
    # generate parent-A/U/C/G peaks, fragments-A/U/C/G
    # generate parent-A-/U-/C-/G- peaks, fragments-2B peaks
    print_fragments = []
    fragments = {}
    seq_len = len(oligo_seq)

    # base2masses也需要根据seq_type进行选择，DNA和RNA的不同
    base2masses = {}
    if seq_type == 'RNA':
        base2masses = get_RNA_base_mass()
    elif seq_type == 'DNA':
        base2masses = get_DNA_base_mass()

    # 需要传入seq_type, oligo mass ls需要根据seq_type来判断是计算DNA的质量还是计算RNA的质量
    oligo_mass_ls = cal_oligo_mass_ls(oligo_seq, prime5, prime3, mod_d, seq_type)

    # 计算正离子或负离子模式下的质子质量
    if ion_mode == '+':
        proton_mass = PROTON_MASS
    else:
        proton_mass = -PROTON_MASS

    electron_mass = ELECTRON_MASS

    # parent_minus_masses也需要考虑传入的分子是DNA还是RNA
    parent_minus_masses = {
        "M-H2O": prec_mass - mono_mass_h2o,
        "M-H3PO4": prec_mass - mono_mass_h3po4,
        "M-HPO3": prec_mass - mono_mass_hpo3,
        "M-2H2O": prec_mass - 2 * mono_mass_h2o,
        "M-2H3PO4": prec_mass - 2 * mono_mass_h3po4,
        "M-2HPO3": prec_mass - 2 * mono_mass_hpo3,
        "M-A": prec_mass - (base2masses['A'] + mono_mass_h),
        "M-C": prec_mass - (base2masses['C'] + mono_mass_h),
        "M-G": prec_mass - (base2masses['G'] + mono_mass_h),
        "M-2A": prec_mass - 2 * (base2masses['A'] + mono_mass_h),
        "M-2C": prec_mass - 2 * (base2masses['C'] + mono_mass_h),
        "M-2G": prec_mass - 2 * (base2masses['G'] + mono_mass_h),
        f"M-[A{ion_mode}]": prec_mass - (base2masses['A'] + mono_mass_h + proton_mass),
        f"M-[C{ion_mode}]": prec_mass - (base2masses['C'] + mono_mass_h + proton_mass),
        f"M-[G{ion_mode}]": prec_mass - (base2masses['G'] + mono_mass_h + proton_mass),
        f"M-2[A{ion_mode}]": prec_mass - 2 * (base2masses['A'] + mono_mass_h + proton_mass),
        f"M-2[C{ion_mode}]": prec_mass - 2 * (base2masses['C'] + mono_mass_h + proton_mass),
        f"M-2[G{ion_mode}]": prec_mass - 2 * (base2masses['G'] + mono_mass_h + proton_mass),
        "M-HCNO": prec_mass - mono_molecular_mass_calculator("HCHO"),
        f"M-[CNO{ion_mode}]": prec_mass - (mono_molecular_mass_calculator("CNO") + electron_mass),
        "M-2[HCNO]": prec_mass - 2 * mono_molecular_mass_calculator("HCHO"),
        f"M-2[CNO{ion_mode}]": prec_mass - 2 * (mono_molecular_mass_calculator("CNO") + electron_mass),
        f"M-HCNO-[CNO{ion_mode}]": prec_mass - mono_molecular_mass_calculator("HCHO") - (mono_molecular_mass_calculator("CNO") + electron_mass)
    }
    if seq_type == 'RNA':
        parent_minus_masses["M-U"] = prec_mass - (base2masses['U'] + mono_mass_h)
        parent_minus_masses["M-2U"] = prec_mass - 2 * (base2masses['U'] + mono_mass_h)
        parent_minus_masses[f"M-[U{ion_mode}]"] = prec_mass - (base2masses['U'] + mono_mass_h + proton_mass)
        parent_minus_masses[f"M-2[U{ion_mode}]"] = prec_mass - 2 * (base2masses['U'] + mono_mass_h + proton_mass)

    elif seq_type == 'DNA':
        parent_minus_masses["M-T"] = prec_mass - (base2masses['T'] + mono_mass_h)
        parent_minus_masses["M-2T"] = prec_mass - 2 * (base2masses['T'] + mono_mass_h)
        parent_minus_masses[f"M-[T{ion_mode}]"] = prec_mass - (base2masses['T'] + mono_mass_h + proton_mass)
        parent_minus_masses[f"M-2[T{ion_mode}]"] = prec_mass - 2 * (base2masses['T'] + mono_mass_h + proton_mass)
        pass


    # 计算母离子和修饰后的母离子的mz
    for ion_type, mass in {"M": prec_mass, **parent_minus_masses}.items():
        # 用来打印所有信息的时候，需要枚举所有的charge
        for charge_state in range(1, charge + 1):
            mz = (mass + charge_state * proton_mass) / charge_state

            ion_type_str = f"{ion_type}({charge_state}{ion_mode})"
            print_fragments.append(f"{ion_type_str}\tmz: {round(mz, 6)}")

            if ion_type_str not in fragments.keys():
                fragments[ion_type_str] = []
            if round(mz, 6) not in fragments[ion_type_str]:
                fragments[ion_type_str].append(round(mz, 6))

    # 定义测序离子的质量修饰
    seqion_mass_modifications = {
        "": 0,
        "-H2O": -mono_mass_h2o,
        "-H3PO4": -mono_mass_h3po4,
        "-HPO3": -mono_mass_hpo3,
        # "-A": - (base2masses['A'] + mono_mass_h),
        # "-C": - (base2masses['C'] + mono_mass_h),
        # "-U": - (base2masses['U'] + mono_mass_h),
        # "-G": - (base2masses['G'] + mono_mass_h),
        # f"-[A{ion_mode}]": -(mono_molecular_mass_calculator("C5H4N5")-electron_mass),
        # f"-[C{ion_mode}]": -(mono_molecular_mass_calculator("C4H4N3O")-electron_mass),
        # f"-[U{ion_mode}]": -(mono_molecular_mass_calculator("C4H3N2O2")-electron_mass),
        # f"-[G{ion_mode}]": -(mono_molecular_mass_calculator("C5H4N5O")-electron_mass)
    }
    charge_base_loss_d = {}
    if seq_type == 'RNA':
        charge_base_loss_d = {
            'A': -(mono_molecular_mass_calculator("C5H4N5")-electron_mass),
            'C': -(mono_molecular_mass_calculator("C4H4N3O")-electron_mass),
            'U': -(mono_molecular_mass_calculator("C4H3N2O2")-electron_mass),
            'G': -(mono_molecular_mass_calculator("C5H4N5O")-electron_mass)
        }
    elif seq_type == 'DNA':
        charge_base_loss_d = {
            'A': -(mono_molecular_mass_calculator("C5H4N5")-electron_mass),
            'C': -(mono_molecular_mass_calculator("C4H4N3O")-electron_mass),
            'T': -(mono_molecular_mass_calculator("C5H5N2O2")-electron_mass),
            'G': -(mono_molecular_mass_calculator("C5H4N5O")-electron_mass)
        }

    # generate a,b,c,d,w,x,y,z ion m over z
    # 产生测序离子的mz
    for i in range(seq_len - 1):
        # 5'端碎片
        prime5_masses = {
            "a": sum(oligo_mass_ls[:i + 1]) - mono_mass_hpo3 - mono_mass_h,  # 减去PO3H的质量
            "a-B": sum(oligo_mass_ls[:i + 1]) - mono_mass_hpo3 - mono_mass_h - base2masses[oligo_seq[i]]
                   - mono_mass_h,  # 减去对应碱基质量和H的质量
            "b": sum(oligo_mass_ls[:i + 1]) - mono_mass_hpo2 + mono_mass_h,  # 减去PO2H的质量
            "c": sum(oligo_mass_ls[:i + 1]) - mono_mass_h,
            "d": sum(oligo_mass_ls[:i + 1]) + mono_mass_o + mono_mass_h  # 加上O的质量
        }

        # 3'端碎片
        prime3_masses = {
            "w": sum(oligo_mass_ls[i + 1:]) + mono_mass_hpo3 + mono_mass_h,  # 加上PO3H的质量
            "x": sum(oligo_mass_ls[i + 1:]) + mono_mass_hpo2 - mono_mass_h,  # 加上PO2H的质量
            "y": sum(oligo_mass_ls[i + 1:]) + mono_mass_h,
            "z": sum(oligo_mass_ls[i + 1:]) - mono_mass_o - mono_mass_h  # 减去O的质量
        }

        for charge_state in range(1, charge+1):
            # prime5 离子质量
            for ion_type, mass in prime5_masses.items():
                for mod_name, mod_mass in seqion_mass_modifications.items():
                    # if ion_type.find("a") != -1 and mod_name.find("") != -1:
                    #     continue
                    mz = (mass + mod_mass + charge_state * proton_mass) / charge_state
                    print_fragments.append(
                        f"{ion_type}{mod_name}{i + 1}({charge_state}{ion_mode})\tmz: {round(mz, 6)}")

                    ion_type_str = f"{ion_type}{mod_name}({charge_state}{ion_mode})"
                    if ion_type_str not in fragments.keys():
                        fragments[ion_type_str] = []
                    # if round(mz, 6) not in fragments[ion_type_str]:  # 没有必要去判断，每个碎裂位置，在固定charge的离子类型处，肯定不同
                    fragments[ion_type_str].append(round(mz, 6))
            # prime3 离子质量
            for ion_type, mass in prime3_masses.items():
                for mod_name, mod_mass in seqion_mass_modifications.items():
                    mz = (mass + mod_mass + charge_state * proton_mass) / charge_state
                    print_fragments.append(
                        f"{ion_type}{mod_name}{len(oligo_seq) - i - 1}({charge_state}{ion_mode})\tmz: {round(mz, 6)}")

                    ion_type_str = f"{ion_type}{mod_name}({charge_state}{ion_mode})"
                    if ion_type_str not in fragments.keys():
                        fragments[ion_type_str] = []
                    # if round(mz, 6) not in fragments[ion_type_str]:  # 没有必要去判断，每个碎裂位置，在固定charge的离子类型处，肯定不同
                    fragments[ion_type_str].append(round(mz, 6))

            # sorted w,x,y,z fragments ions
            for k, v in fragments.items():
                if len(re.findall(r"[wxyz]", k)) != 0:
                    fragments[k] = sorted(v, reverse=False)

    # # temp_fragments用来打印
    # temp_fragments = [a for a in print_fragments if
    #                   (a.find('H2O') == -1 and a.find('H3PO4') == -1 and a.find('HPO3') == -1)]
    # print('\n'.join(temp_fragments))

    return fragments


def generate_low_mz_range_peaks_4_match(oligo_seq, prime5, prime3, mod_d, ion_mode, prec_mass, prec_c, seq_type='RNA'):
    """
    产生RNA或者DNA二级谱图低质量区的带电碱基peak，这些peak与测序无关
    :param oligo_seq:
    :param prime5:
    :param prime3:
    :param mod_d:
    :param ion_mode:
    :param prec_mass:
    :param prec_c:
    :param seq_type: 默认输入的分子是RNA，也可以输入DNA
    :return: neg_lowrange_peaks_style2 = {
            ('A', 1): [134.0472],
            ('U', 1): [111.0200],
            ('C', 1): [110.0360],
            ('G', 1): [150.0421],
            ('PO3', 1): [78.9591],
            ('H2PO4', 1): [96.9696],
            ('HP2O6', 1): [158.9254]
        }
        # key = (pname, charge), value = pmass
    """
    # key = pname_withcharge
    # value = pmass
    low_mz_range_peaks = {}
    LOSSTYPES = LossTypeManager().losstype_ls
    lowmz_peaks = [l for l in LOSSTYPES if l.iontype == 'low_mz_range_peaks' \
                   and l.ion_mode == ion_mode \
                   and l.seq_type == seq_type]
    proton_mass = get_proton_mass(ion_mode)
    for p in lowmz_peaks:
        p.iontype = 'low_mz_range_peaks'
        m = p.main_neutral_mass + p.maincharge*proton_mass + sum([l.loss_ion_mass for l in p.losstypes])
        z = p.maincharge - sum([l.loss_num*l.loss_charge for l in p.losstypes])
        low_mz_range_peaks[p] = [m/z]

    return low_mz_range_peaks


def get_oligo_head_info_str(oligoseq: Sequence, prime5, prime3, mod_d, ion_mode, seq_type='RNA', sep='\t'):
    """
    返回oligo头信息：
    e.g.:
    DNA	Sequence	OH-CGGTGCTCGGAGATACCTTAT-OH_null
    Length	21
    Ion Mode	-
    :param oligoseq:
    :param prime5:
    :param prime3:
    :param mod_d:
    :param ion_mode:
    :param seq_type:
    :param sep:
    :return:
    """
    try:
        oligo_str = get_oligo_str(oligoseq.get_sequence_string(), oligoseq.get_termini5_str(), oligoseq.get_termini3_str(), mod_d)
        rt_str = f"{seq_type}{sep}Sequence{sep}{oligo_str}\n"
        rt_str += f"Length{sep}{len(oligoseq.sequence)}\n"
        rt_str += f"Ion Mode{sep}{ion_mode}\n"
    except Exception as e:
        raise ValueError(f"Error in generating oligo head info string: {e}")
    return rt_str


def get_precursor_peaks_str(oligo_seq: Sequence, prime5, prime3, mod_d, prec_c, ion_mode, adduct,
                            seq_type='RNA', sep='\t',
                            round_num=4):
    """
    将precursor_peaks打印出来，不打印precursor的各种loss，只打印各种价态的precursor
    :param oligo_seq:
    :param prime5:
    :param prime3:
    :param mod_d:
    :param prec_c:
    :parem ion_mode:
    :param seq_type: 默认是RNA，也可以是DNA
    :param adduct: List[str], 默认生成H的adduct，也支持NH3，Na, K 的adduct
    :return: Precursors
            Charge	monoMZ	highestMZ formula
            0	1254.2543	C(40)H(49)N(20)O(22)P(3)
            1	1253.247	C(40)H(48)N(20)O(22)P(3)
            2	626.1199	C(40)H(47)N(20)O(22)P(3)
            3	417.0775	C(40)H(46)N(20)O(22)P(3)
    """
    try:# rt_str = get_oligo_head_info_str(oligo_seq, prime5, prime3, mod_d, ion_mode, seq_type)
        rt_str = f"Precursors\n"
        rt_str += f"Ion Type{sep}Charge{sep}Mono MZ{sep}Highest MZ{sep}Formula{sep}Formula Style1\n"
        # 计算mass
        prec_mass = 0.0
        if seq_type == 'RNA':
            prec_mass = cal_RNA_molecuMass_fm_seq(oligo_seq, prime5, prime3, mod_d)
        elif seq_type == 'DNA':
            prec_mass = cal_DNA_molecuMass_fm_seq(oligo_seq, prime5, prime3, mod_d)

        # 计算formula
        formu_d = {}
        if seq_type == 'RNA':
            formu_d = get_RNA_formula(oligo_seq, prime5, prime3, mod_d)
        elif seq_type == 'DNA':
            formu_d = get_DNA_formula(oligo_seq, prime5, prime3, mod_d)
        
        # 计算highest mass
        formu_str = gen_formula(formu_d)
        h_prec_mass = 0.0
        h_prec_mass = get_highest_isotope_mass(formu_str)

        precursor_peaks = {}
        # 计算正离子或负离子模式下的质子质量
        if ion_mode == '+':
            proton_mass = PROTON_MASS
        else:
            proton_mass = -PROTON_MASS
        # 计算母离子所有可能的MZ，Z从1枚举到输入的prec_c
        ion_type = "M"
        for charge_state in range(1, prec_c + 1):

            mz = (prec_mass + charge_state * proton_mass) / charge_state
            h_mz = (h_prec_mass + charge_state * proton_mass) / charge_state
            # ion_type_str = f"{ion_type}({charge_state}{ion_mode})"
            precursor_peaks[(ion_type, charge_state)] = [round(mz, 6), round(h_mz, 6)]

        proton_num_factor = 1
        if ion_mode == '+':
            proton_num_factor = 1
        elif ion_mode == '-':
            proton_num_factor = -1

        rt_str += f"M{sep}0{sep}{round(prec_mass, round_num)}{sep}{round(h_prec_mass, round_num)}{sep}{gen_formula_style1(formu_d)}{sep}{gen_formula(formu_d)}\n"

        for (iontype, c), v in precursor_peaks.items():
            mz, h_mz = v[0], v[1]
            rt_str += f"{iontype}({c}{ion_mode}){sep}{c}{sep}{round(mz, round_num)}{sep}{round(h_mz, round_num)}{sep}"
            tmp_d = formu_d.copy()
            tmp_d['H'] = tmp_d['H'] + c * proton_num_factor
            rt_str += f"{gen_formula_style1(tmp_d)}{sep}{gen_formula(tmp_d)}\n"
    except Exception as e:
        raise ValueError(f"Error in generating precursor peaks: {e}")
    return rt_str

def get_highest_isotope_mass(formu_str):
    """formu_str = 'C(1)H(2)O(3)N(4)'"""
    h_mass = 0.0
    em = emass.EMass()
    _, rel_result = em.calculate(formu_str)
    mzs = [p.mass for p in rel_result]
    intens = [p.rel_area for p in rel_result]
    h_mass = mzs[intens.index(max(intens))]

    return h_mass

def get_precursor_peaks_highestIsotope_str(oligo_seq: Sequence, prime5, prime3, mod_d, 
                                           prec_c, ion_mode, adduct,
                                           seq_type='RNA', sep='\t',
                                            round_num=4):
    """
    将precursor_peaks打印出来，不打印precursor的各种loss，只打印各种价态的precursor
    注意这里计算的质量是每个precursor peak的isotope cluster中强度最高的peak的mz
    :param oligo_seq:
    :param prime5:
    :param prime3:
    :param mod_d:
    :param prec_c:
    :parem ion_mode:
    :param seq_type: 默认是RNA，也可以是DNA
    :param adduct: List[str], 默认生成H的adduct，也支持NH3，Na, K 的adduct
    :return: Precursors
            Charge	MZ	formula
            0	1254.2543	C(40)H(49)N(20)O(22)P(3)
            1	1253.247	C(40)H(48)N(20)O(22)P(3)
            2	626.1199	C(40)H(47)N(20)O(22)P(3)
            3	417.0775	C(40)H(46)N(20)O(22)P(3)
    """
    try:# rt_str = get_oligo_head_info_str(oligo_seq, prime5, prime3, mod_d, ion_mode, seq_type)
        rt_str = f"Precursors\n"
        rt_str += f"Ion Type{sep}Charge{sep}Highest MZ{sep}Formula{sep}Formula Style1\n"
        
        # 计算formula
        formu_d = {}
        if seq_type == 'RNA':
            formu_d = get_RNA_formula(oligo_seq, prime5, prime3, mod_d)
        elif seq_type == 'DNA':
            formu_d = get_DNA_formula(oligo_seq, prime5, prime3, mod_d)
        formu_str = gen_formula(formu_d)
        # 计算highest mass
        h_prec_mass = 0.0
        h_prec_mass = get_highest_isotope_mass(formu_str)
        prec_mass = h_prec_mass

        precursor_peaks = {}
        # 计算正离子或负离子模式下的质子质量
        if ion_mode == '+':
            proton_mass = PROTON_MASS
        else:
            proton_mass = -PROTON_MASS

        # 计算母离子所有可能的MZ，Z从1枚举到输入的prec_c
        ion_type = "M"
        for charge_state in range(1, prec_c + 1):

            mz = (prec_mass + charge_state * proton_mass) / charge_state

            # ion_type_str = f"{ion_type}({charge_state}{ion_mode})"
            precursor_peaks[(ion_type, charge_state)] = [round(mz, 6)]


        proton_num_factor = 1
        if ion_mode == '+':
            proton_num_factor = 1
        elif ion_mode == '-':
            proton_num_factor = -1

        rt_str += f"M{sep}0{sep}{round(prec_mass, round_num)}{sep}{gen_formula_style1(formu_d)}{sep}{gen_formula(formu_d)}\n"

        for (iontype, c), v in precursor_peaks.items():
            rt_str += f"{iontype}({c}{ion_mode}){sep}{c}{sep}{round(v[0], round_num)}{sep}"
            tmp_d = formu_d.copy()
            tmp_d['H'] = tmp_d['H'] + c * proton_num_factor
            rt_str += f"{gen_formula_style1(tmp_d)}{sep}{gen_formula(tmp_d)}\n"
    except Exception as e:
        raise ValueError(f"Error in generating precursor peaks: {e}")
    return rt_str
    

def get_precursor_peaks_wtloss(oligo_seq, prime5, prime3, mod_d, prec_c, ion_mode, adduct,
                            seq_type='RNA', sep='\t',
                            round_num=4):
    """
    将precursor_peaks打印出来，不打印precursor的各种loss，只打印各种价态的precursor
    :param oligo_seq:
    :param prime5:
    :param prime3:
    :param mod_d:
    :param prec_c:
    :parem ion_mode:
    :param seq_type: 默认是RNA，也可以是DNA
    :param adduct: List[str], 默认生成H的adduct，也支持NH3，Na, K 的adduct
    :return:
         precursor_peaks = {
         ('M', 1): [mz1],
         ('M', 2): [mz2],
         ('M', 3): [mz3],
         ('M', 4): [mz4],
         }

    """
    # rt_str = get_oligo_head_info_str(oligo_seq, prime5, prime3, mod_d, ion_mode, seq_type)
    rt_str = f"Precursors\n"
    rt_str += f"Ion Type{sep}MZ{sep}Formula{sep}Formula Style1\n"
    # 计算mass
    prec_mass = 0.0
    if seq_type == 'RNA':
        prec_mass = cal_RNA_molecuMass_fm_seq(oligo_seq, prime5, prime3, mod_d)
    elif seq_type == 'DNA':
        prec_mass = cal_DNA_molecuMass_fm_seq(oligo_seq, prime5, prime3, mod_d)

    precursor_peaks = {}
    # 计算正离子或负离子模式下的质子质量
    if ion_mode == '+':
        proton_mass = PROTON_MASS
    else:
        proton_mass = -PROTON_MASS

    # 计算母离子所有可能的MZ，Z从1枚举到输入的prec_c
    ion_type = "M"
    for charge_state in range(1, prec_c + 1):

        mz = (prec_mass + charge_state * proton_mass) / charge_state

        # ion_type_str = f"{ion_type}({charge_state}{ion_mode})"
        precursor_peaks[(ion_type, charge_state)] = [round(mz, 6)]

    return precursor_peaks


def judge_loss_can_occured(target_seqmodstr_ls: List[str], c, losses:List[LossType], seq_type):
    if seq_type == 'RNA':
        possible_base_loss_ls = [r.name for _,r in ResidueManager().rna_n14_residue_d.items()]
        # n14_id2residue_d = residue_manager.rna_n14_idx2residue_d
    elif seq_type == 'DNA':
        possible_base_loss_ls = [r.name for _,r in ResidueManager().dna_n14_residue_d.items()]
        # n14_id2residue_d = residue_manager.dna_n14_idx2residue_d
    occur_flag = True
    # cseq_str_ls = ['_'.join([n14_id2residue_d[nt].name, target_mod_d[i]]) for i,nt in enumerate(oriseq) if i in target_mod_d and target_mod_d[i].moiety == Moiety.BASE]
    cseq_str_d = Counter(target_seqmodstr_ls)
    # 如果发生丢失的碱基原序列中没有，那么这个丢失不能发生
    # print('\t\t'.join([f'MainType:{match_idt.iontype}, LossName:{loss.loss_name}, LossNum:{loss.loss_num}, LossCharge:{loss.loss_charge}' for loss in losses]))
    # print(sum([loss.loss_ion_mass for loss in losses]))
    
    for loss in losses:
        # if loss.loss_name in ['A', 'U', 'C', 'G', 'T']:
        if loss.loss_name in possible_base_loss_ls:
            # 这里只主要考察碱基丢失能否发生
            if loss.loss_name in target_seqmodstr_ls and cseq_str_d[loss.loss_name] >= loss.loss_num:
                occur_flag = True
                for _ in range(loss.loss_num):
                     target_seqmodstr_ls.remove(loss.loss_name)
            else:
                occur_flag = False
    # 如果发生带电丢失的电荷之和大于等于原序列所带总电荷，那么这个丢失不能发生
    lc = sum([loss.loss_charge*loss.loss_num for loss in losses])
    if lc >= c:
        occur_flag = False  # 必须先赋值，有可能之前先将其置为True了
    return occur_flag


def generate_precursor_peaks_4_match(oligoseq: Sequence, prime5: str, prime3: str, mod_d:Dict[int, str],
                                     ion_mode, prec_mass, prec_c, seq_type='RNA', fragmentation_method='CID') \
        -> Dict[MatchIdentity, List[float]]:
    """
    废弃函数
    计算precursor peaks，包括M, M-B, M-HCNO, M-CNO-, M-2B, M-2B-, ...
    此函数返回的字典中的M的电荷只有prec_c的价态，不需要全部枚举，用来后续匹配谱图。但是如果算上碱基丢失，则需要减少价态。
    支持正负电，支持DNA/RNA。
    :param oligoseq: AACCUG
    :param prime5: 'OH' or 'P'
    :param prime3: 'OH' or 'P' or 'cP'
    :param mod_d: {msite: mname}
    :param ion_mode: '+' or '-'
    :param prec_mass: float, 母离子的中性质量
    :param prec_c: int
    :param seq_type: 默认输入的分子是RNA，也可以改成DNA
    :return: {('M', charge): [mz1],
            ('M-H2O', charge): [mz2],
            ('M-HPO3', charge): [mz3],
            ('M-H3PO4', charge): [mz4],
            ('M-A', charge): [mz4],
            ...}
    """
    precursor_peaks = {}
    LOSSTYPES = LossTypeManager().losstype_ls
    # print(len(LOSSTYPES))
    parent_loss = [l for l in LOSSTYPES if l.iontype == 'parent_peak_loss' \
                   and l.losstypes[0].ion_mode == ion_mode \
                   and l.losstypes[0].seq_type == seq_type]

    # 计算正离子或负离子模式下的质子质量
    proton_mass = get_proton_mass(ion_mode)

    temp_identity = MatchIdentity(mainname='M', iontype='parent_peaks', ion_mode=ion_mode,
                                  maincharge=prec_c)
    prec_mz = (prec_mass + prec_c*proton_mass) / prec_c
    precursor_peaks[temp_identity] = [prec_mz]
    # 得到RNA序列的seqmodstr_ls时，不考虑端部基团，因为不需要考虑端部丢失，只考虑核苷上的丢失
    idx2residue = oligoseq.get_idx2residue_d()
    target_seqstr_ls = [(oligoseq.get_residue(i).name, i) for i in range(oligoseq.sequence)]
    target_seqmodstr_ls = ['_'.join([s, mod_d[i]]) for s,i in target_seqstr_ls if i in mod_d]
    # 计算母离子和修饰后的母离子的质量
    # 不需要对电荷进行枚举，只有parent_minue_masses_charge中有某个离子类型时，减去相应的电荷数
    for l in parent_loss:
        l.mainname = 'M'
        l.ion_mode = ion_mode
        l.iontype = 'parent_peaks'
        l.maincharge = prec_c
        # 如果能够当前的precursor能够发生这种离子类型的丢失
        if judge_loss_can_occured(target_seqmodstr_ls, prec_c, l.losstypes, seq_type):
            loss_mass = sum([a.loss_ion_mass for a in l.losstypes])
            l.main_neutral_mass = prec_mass + loss_mass
            # 筛选parent_loss的时候，已经根据ion_mode选过了，所以计算电荷的时候直接相减就可以
            # 中性丢失的电荷数记为0
            pcharge = prec_c - sum([a.loss_charge*a.loss_num for a in l.losstypes])
            l.maincharge = prec_c
            mz = (l.main_neutral_mass + prec_c * proton_mass) / pcharge
            precursor_peaks[l] = [mz]

    if (fragmentation_method in ['ETD'] and ion_mode == '+') or (fragmentation_method in ['NETD'] and ion_mode == '-'):
        # generate charge reduced peaks
        reduce_c = prec_c-1
        electron_mass = ELECTRON_MASS
        if ion_mode == '-':
            electron_mass = -ELECTRON_MASS
        n = reduce_c
        while n > 0:
            creducr_peak_mz = (prec_mass + prec_c * proton_mass + electron_mass * n) / (prec_c-n)
            pidentity = MatchIdentity(ion_mode=ion_mode, iontype='charge_reduced_peaks', mainname="MH", maincharge=prec_c-n)
            precursor_peaks[pidentity] = [creducr_peak_mz]
            n -= 1
    # print([(p.generate_match_str(), round(v[0],4)) for p, v in precursor_peaks.items()])
    # print(len(precursor_peaks))

    return precursor_peaks


def generate_sequencing_fragments(oligo_seq: Sequence, prime5, prime3, mod_d, ion_mode, prec_mass, prec_c, seq_type='RNA',
                                  is_charge_len_restraint=True, is_add_H2O_loss=False, is_add_H3PO4_loss=False,
                                  is_add_HPO3_loss=False) \
        -> Dict[Tuple[str, int], List[float]]:
    """
    给出RNA序列，计算这个片段在二级质谱中的测序离子
    首先计算出测序离子的价态，测序离子的价态是range(1, min(prec_charge, len(sequencing_ion))+1)
    :param charge: 母离子电荷
    :param seq_type: 序列类型, 默认是RNA，也可以传入DNA
    :parem is_charge_len_restraint: 默认True，也就是产生的离子要符合charge和len约束
    :param is_add_H2O_loss: 默认False，不加H2O loss
    :param is_add_H3PO4_loss: 默认False，不加H3PO4 loss
    :param is_add_HPO3_loss: 默认False，不加HPO3 loss
    :return:
        fragments, dict, {
                        ('a', charge): mz_float_1, mz_float_2, ...
                        ('a-B', charge): mz_float_1, mz_float_2, ...
                        ('b', charge)': mz_float_1, mz_float_2, ...
                        ('c', charge): mz_float_1, mz_float_2, ...
                        ...
                        ('z', charge): mz_float_1, mz_float_2, ...
                        }
    """
    # todo：generate fragments-A/U/C/G
    # todo: generate fragments-2B
    try:
        fragments = {}
        seq_len = len(oligo_seq.sequence)

        # 计算正离子或负离子模式下的质子质量
        proton_mass = get_proton_mass(ion_mode)

        # 定义测序离子的质量修饰
        seqion_mass_modifications = {}
        if not is_add_H2O_loss and not is_add_H3PO4_loss and not is_add_HPO3_loss:
            seqion_mass_modifications = {
                "": 0
            }
        elif is_add_H2O_loss and is_add_H3PO4_loss and is_add_HPO3_loss:
            seqion_mass_modifications = {
                "": 0,
                "-H2O": -mono_mass_h2o,
                "-H3PO4": -mono_mass_h3po4,
                "-HPO3": -mono_mass_hpo3
            }
        elif not is_add_H2O_loss and is_add_H3PO4_loss and is_add_HPO3_loss:
            seqion_mass_modifications = {
                "": 0,
                "-H3PO4": -mono_mass_h3po4,
                "-HPO3": -mono_mass_hpo3
            }
        elif is_add_H2O_loss and not is_add_H3PO4_loss and is_add_HPO3_loss:
            seqion_mass_modifications = {
                "": 0,
                "-H2O": -mono_mass_h2o,
                "-HPO3": -mono_mass_hpo3
            }
        elif is_add_H2O_loss and is_add_H3PO4_loss and not is_add_HPO3_loss:
            seqion_mass_modifications = {
                "": 0,
                "-H2O": -mono_mass_h2o,
                "-H3PO4": -mono_mass_h3po4
            }
        elif not is_add_H2O_loss and not is_add_H3PO4_loss and is_add_HPO3_loss:
            seqion_mass_modifications = {
                "": 0,
                "-HPO3": -mono_mass_hpo3
            }
        elif is_add_H2O_loss and not is_add_H3PO4_loss and not is_add_HPO3_loss:
            seqion_mass_modifications = {
                "": 0,
                "-H2O": -mono_mass_h2o
            }
        elif not is_add_H2O_loss and is_add_H3PO4_loss and not is_add_HPO3_loss:
            seqion_mass_modifications = {
                "": 0,
                "-H3PO4": -mono_mass_h3po4
            }
            
        prime5_masses_ls, prime3_masses_ls = generate_prime5_prime3_masses(oligo_seq, prime5, prime3, mod_d, seq_type)

        # todo: generate a,b,c,d,w,x,y,z ion m over z
        for i in range(seq_len - 1):

            prime5_masses, prime3_masses = {'a':0.0, 'a-B':0.0, 'b':0.0, 'c':0.0, 'd':0.0}, {'w':0.0, 'x':0.0, 'y':0.0, 'z':0.0}
            for k,v in prime5_masses_ls.items():
                prime5_masses[k] = v[i]
            for k,v in prime3_masses_ls.items():
                prime3_masses[k] = v[-(i+1)]

            # seqlen-1-(i+1)+1 = seqlen-1-i-1+1 = seqlen-1-i
            # prime5 离子m/z
            prime5_max_charge = prec_c  # i+1是prime5碎片的长度
            for charge_state in range(1, prime5_max_charge+1):
                for ion_type, mass in prime5_masses.items():
                    for mod_name, mod_mass in seqion_mass_modifications.items():
                        # if ion_type.find("a") != -1 and mod_name.find("") != -1:
                        #     continue
                        mz = (mass + mod_mass + charge_state * proton_mass) / charge_state
                        # matchid = MatchIdentity(mainname=ion_type, maincharge=charge_state,
                        #                         ion_mode=ion_mode,
                        #                         iontype='sequencing_ions')
                        # print(ion_type)
                        # ion_type_str = f"{ion_type}{mod_name}({charge_state}{ion_mode})"
                        ion_type_key = (f"{ion_type}{mod_name}", charge_state)
                        if ion_type_key not in fragments.keys():
                            fragments[ion_type_key] = []
                        # if matchid not in fragments:
                        #     fragments[matchid] = []
                        # if round(mz, 6) not in fragments[ion_type_key]:  # 没有必要去判断，每个碎裂位置，在固定charge的离子类型处，肯定不同
                        fragments[ion_type_key].append(round(mz, 6))
            # prime3 离子m/z
            prime3_max_charge = prec_c  # seq_len-i+1是prime3碎片的长度
            for charge_state in range(1, prime3_max_charge+1):
                for ion_type, mass in prime3_masses.items():
                    for mod_name, mod_mass in seqion_mass_modifications.items():
                        mz = (mass + mod_mass + charge_state * proton_mass) / charge_state
                        # matchid = MatchIdentity(mainname=ion_type, maincharge=charge_state,
                        #                         ion_mode=ion_mode,
                        #                         iontype='sequencing_ions')
                        # print(ion_type)
                        # ion_type_str = f"{ion_type}{mod_name}({charge_state}{ion_mode})"
                        ion_type_key = (f"{ion_type}{mod_name}", charge_state)
                        if ion_type_key not in fragments.keys():
                            fragments[ion_type_key] = []
                        # if match_id not in fragments:
                        #     fragments[match_id] = []
                        fragments[ion_type_key].append(round(mz, 6))

        # 将全部碎片离子mz计算完之后，对prime3的离子按照mz排序。sorted w,x,y,z fragments ions
        for (iontype, c), v in fragments.items():
            if len(re.findall(r"[wxyz]", iontype)) != 0:
                fragments[(iontype, c)] = sorted(v, reverse=False)

        # 将fragments按照charge_len约束进行修改，不满足charge_len约束的都将理论fragments的mz置成-1
        if is_charge_len_restraint:
            # 默认需要进行charge_len约束，也就是fragments的charge不能超过其len
            for (iontype, c), v in fragments.items():
                for i in range(len(v)):
                    oligolen = i+1
                    if oligolen < c:
                        fragments[(iontype, c)][i] = -1.0  # 更改mz为-1时，也记录float，也就是-1.0
        # for (iontype, c), v in fragments.items():
        #     print(f'{iontype} {c}')
        #     print(' '.join([str(round(m, 4)) for m in v]))
    except ValueError as e:
        raise ValueError(f"Invalue value in generate_sequencing_fragments: {e}") from None
    except IndexError as e:
        raise IndexError(f"Index Error in generate_sequencing_fragments: {e}") from None
    return fragments


def generate_sequencing_fragments_with_base_loss(sequencing_fragments, oligo_seq:Sequence, prime5, prime3, mod_d, ion_mode, prec_mass, prec_c,
                                                 seq_type='RNA', is_charge_len_restraint=True) -> Dict[Tuple[str, int, int], List[float]]:

    """
    此方法生成包括各种base loss的sequencing fragments
    :param oligo_seq:
    :param prime5:
    :param prime3:
    :param mod_d:
    :param ion_mode:
    :param prec_mass:
    :param prec_c:
    :param seq_type:
    :param is_charge_len_restraint:
    :return:
    """
    
    LOSSTYPES = LossTypeManager().losstype_ls
    seqlosses = [l for l in LOSSTYPES if l.iontype == 'sequencing_internal_loss' \
                 and l.losstypes[0].ion_mode == ion_mode \
                 and l.losstypes[0].seq_type == seq_type]
    
    proton_mass = get_proton_mass(ion_mode)
    if seq_type == 'RNA':
        possible_base_loss_ls = [r.name for _,r in ResidueManager().rna_n14_residue_d.items()]
        n14_id2residue_d = ResidueManager().rna_n14_idx2residue_d
    elif seq_type == 'DNA':
        possible_base_loss_ls = [r.name for _,r in ResidueManager().dna_n14_residue_d.items()]
        n14_id2residue_d = ResidueManager().dna_n14_idx2residue_d
    
    modified_sequencing_fragments = {}
    for (iontype, c), seqmzs in sequencing_fragments.items():
        # 对每个sequencing_fragments生成一个碱基的丢失，不去做两个碱基的丢失了
        # if iontype.find('a-B') != -1:
        #     # 对a-B离子就不用再做了
        #     continue
        # 加入中性碱基丢失和带电碱基丢失
        for i in range(len(seqmzs)):
            if iontype not in ['w','x','y','z']:
                # # prime5离子
                seqionnt = oligo_seq.sequence[:i+1]
                # 也要把到i+1的修饰加进去，因为修饰会影响碱基丢失，也就是某个碱基上有丢失，那么丢失某碱基的时候就要加上修饰的质量？
                # 也比较合理：常见的碱基是A、U、C、G的碱基丢失，那么如果某个碱基带上了修饰，那么如果我希望得到所有离子丢A碱基的质量，
                # 但是目标序列中存在modified A，不存在A，那么就不能得到这种情况，可以在界面上增加一个选项：是否允许碱基修饰自动适配修饰，
                # 如果勾选了这个，也就是说：如果你就使用原来的丢失设置，也能自动得到修饰后碱基的情况。
                
                # 获取目标范围内的修饰
                # target_mod_d = {site: mod for site, mod in mod_d.items() if site <= i+1}
                target_seqstr_ls = [(n14_id2residue_d[nt].name, ii) for ii,nt in enumerate(oligo_seq.sequence) if ii <= i+1]
            else:
                # # prime3离子
                seqionnt = oligo_seq.sequence[-i-1:]  # 在计算sequencing_ions的时候，已经将prime3的离子mz列表从小到大排序了
                # 获取目标范围内的修饰
                # target_mod_d = {site: mod for site, mod in mod_d.items() if  oligo_seq.get_len()-(i+1) <= site < oligo_seq.get_len()}
                # target_seqstr_ls = [(n14_id2residue_d[nt].name, ii) for ii,nt in enumerate(oligo_seq.sequence) if oligo_seq.get_len()-(i+1) <= ii < oligo_seq.get_len()]
                target_seqstr_ls = [(n14_id2residue_d[nt].name, ii) for ii,nt in enumerate(oligo_seq.sequence) if oligo_seq.get_len()-(i+1) <= ii < oligo_seq.get_len()]
            
            target_seqmodstr_ls = [[s, mod_d[ii] if ii in mod_d else ""] for s,ii in target_seqstr_ls]
            target_seqmodstr_ls = ['_'.join([s, modstr]) if modstr else s for (s, modstr) in target_seqmodstr_ls]
            for sl in seqlosses:

                # new_match_idt.main_neutral_mass = match_idt.main_neutral_mass
                lossstr = ''.join([l.generate_loss_str() for l in sl.losstypes])
                lossc = sum([l.loss_charge * l.loss_num for l in sl.losstypes])
                fc = c - lossc
                if fc > 0:
                    if (f'{iontype}|{lossstr}', c, fc) not in modified_sequencing_fragments:
                        # 每一种modname不一定都存在，可能不存在，需要判断当前的seqlen中是否有正在做的nt
                        # 如果NT1不在sequencing ion nt set中
                        modified_sequencing_fragments[(f'{iontype}|{lossstr}', c, fc)] = []
                    # 判断是否能够发生的时候要用原来的序列

                    if judge_loss_can_occured(target_seqmodstr_ls, c, sl.losstypes, seq_type) and seqmzs[i] != -1.0:
                        # 计算每个sequencing ion的prime5离子和prime3离子
                        mz = (seqmzs[i] * c - c * proton_mass +
                            sum([l.loss_ion_mass for l in sl.losstypes])) / fc
                        modified_sequencing_fragments[(f'{iontype}|{lossstr}', c, fc)].append(mz)
                    else:
                        modified_sequencing_fragments[(f'{iontype}|{lossstr}', c, fc)].append(-1.0)

    return modified_sequencing_fragments


def get_sequencing_fragments_str(fragments, seq: Sequence, prime5, prime3, mod_d, prec_mass,
                    ion_mode, charge, seq_type='RNA', sep='\t', round_num=4):
    """
    规整的打印fragments。可以指定sep符号，比如说'\t', 比如说','。可以指定round_num。
    这个fragments为了人眼检查打印。
    :param fragments:
    :param charge: 这里的charge只是在打印时展示出来的charge
    :param
    :return: seq_type, 默认是RNA，也可以是DNA
    Sequence	OH_AAAA_OH
    Precursors
    Charge	MZ	formula
    0	1254.2543	C(40)H(49)N(20)O(22)P(3)
    1	1253.247	C(40)H(48)N(20)O(22)P(3)
    2	626.1199	C(40)H(47)N(20)O(22)P(3)
    3	417.0775	C(40)H(46)N(20)O(22)P(3)
    """

    l = len(seq.sequence)
    # 打印seq head indo
    # rt_str = get_oligo_head_info_str(seq, prime5, prime3, mod_d, ion_mode, seq_type)

    rt_str = "Sequencing Ions\n"
    prime5_seqiontype2id = {}
    prime3_seqiontype2id = {}

    # 打印sequence ions的时候，每个sequencing ion的charge = min(precursor_charge, len(sequencing_ion))
    rt_str += f"#{sep}"
    for c in range(1, charge+1):
        rt_str += f"a-B({c}{ion_mode}){sep}"
        # prime5_seqiontype2id[0*charge+c] = f"a-B({c}{ion_mode})"
        prime5_seqiontype2id[0*charge+c] = (f"a-B", c)
    for c in range(1, charge+1):
        rt_str += f"a({c}{ion_mode}){sep}"
        # prime5_seqiontype2id[1*charge+c] = f"a({c}{ion_mode})"
        prime5_seqiontype2id[1*charge+c] = (f"a", c)
    for c in range(1, charge+1):
        rt_str += f"b({c}{ion_mode}){sep}"
        # prime5_seqiontype2id[2*charge+c] = f"b({c}{ion_mode})"
        prime5_seqiontype2id[2*charge+c] = (f"b", c)
    for c in range(1, charge+1):
        rt_str += f"c({c}{ion_mode}){sep}"
        # prime5_seqiontype2id[3*charge+c] = f"c({c}{ion_mode})"
        prime5_seqiontype2id[3*charge+c] = (f"c", c)
    for c in range(1, charge+1):
        rt_str += f"d({c}{ion_mode}){sep}"
        # prime5_seqiontype2id[4*charge+c] = f"d({c}{ion_mode})"
        prime5_seqiontype2id[4*charge+c] = (f"d", c)
    rt_str += f"Seq{sep}"
    for c in range(1, charge+1):
        rt_str += f"w({c}{ion_mode}){sep}"
        # prime3_seqiontype2id[5*charge+c] = f"w({c}{ion_mode})"
        prime3_seqiontype2id[5*charge+c] = (f"w", c)
    for c in range(1, charge+1):
        rt_str += f"x({c}{ion_mode}){sep}"
        # prime3_seqiontype2id[6*charge+c] = f"x({c}{ion_mode})"
        prime3_seqiontype2id[6*charge+c] = (f"x", c)
    for c in range(1, charge+1):
        rt_str += f"y({c}{ion_mode}){sep}"
        # prime3_seqiontype2id[7*charge+c] = f"y({c}{ion_mode})"
        prime3_seqiontype2id[7*charge+c] = (f"y", c)
    for c in range(1, charge+1):
        rt_str += f"z({c}{ion_mode}){sep}"
        # prime3_seqiontype2id[8*charge+c] = f"z({c}{ion_mode})"
        prime3_seqiontype2id[8*charge+c] = (f"z", c)

    rt_str += f"#{sep}\n"

    rt_str += f"5'{sep}"
    for i in range(charge*5):
        rt_str += f" {sep}"
    # print(seq.get_termini5_str())
    rt_str += f"{prime5}{sep}"
    for i in range(charge*4):
        rt_str += f" {sep}"
    rt_str += f"5'\n"

    prime5_seqiontype2id = {k: v for k, v in sorted(prime5_seqiontype2id.items(), key=lambda x:x[0], reverse=False)}
    prime3_seqiontype2id = {k: v for k, v in sorted(prime3_seqiontype2id.items(), key=lambda x:x[0], reverse=False)}
    for i in range(l):
        rt_str += f"{i + 1}{sep}"
        for _, ion_type in prime5_seqiontype2id.items():
            if i == l-1:
                rt_str += f" {sep}"
            else:
                mz = fragments[ion_type][i]
                if mz == -1.0:
                    rt_str += f" {sep}"
                else:
                    rt_str += f"{round(mz, round_num)}{sep}"
        rt_str += f"{seq.get_residue(i).name}{sep}"
        for _, ion_type in prime3_seqiontype2id.items():
            if l-i-1 == l-1:
                rt_str += f" {sep}"
            else:
                mz = fragments[ion_type][l-i-1]
                if mz == -1.0:
                    rt_str += f" {sep}"
                else:
                    rt_str += f"{round(mz, round_num)}{sep}"
        rt_str += f"{l-i}\n"

    # 打印prime3收尾
    rt_str += f"3'{sep}"
    for i in range(charge*5):
        rt_str += f" {sep}"
    # print(seq.get_termini3_str())
    rt_str += f"{prime3}{sep}"
    for i in range(charge*4):
        rt_str += f" {sep}"
    rt_str += f"3'\n"

    return rt_str


def get_baseloss_sequencing_fragments_str(fragments, seq: Sequence, prime5, prime3, mod_d, prec_mass,
                    ion_mode, charge, seq_type='RNA', sep='\t', round_num=4):
    """

    :param fragments:
    :param seq:
    :param prime5:
    :param prime3:
    :param mod_d:
    :param prec_mass:
    :param ion_mode:
    :param charge:
    :param seq_type:
    :param sep:
    :param round_num:
    :return:
    """
    rt_str = "Sequencing Ion With Base Loss\n"
    rt_str += f"Ion Type{sep}M/Z\n"
    for (iontype, c, fc), v in fragments.items():
        if set(v) != {-1.0}:
            rt_str += f"{iontype}({fc}{ion_mode}){sep}{sep.join([str(round(a, round_num)) for a in v])}\n"
    return rt_str


def generate_prime5_prime3_masses(oligo_seq: Sequence, prime5, prime3, mod_d, seq_type='RNA'):
    """
    返回prime5的terminal mass和prime3的terminal mass
    :param oligo_seq: List[int]
    :param prime5:
    :param prime3:
    :param mod_d:
    :param seq_type: 默认是RNA，也可以传入是DNA
    :return:
    """
    oligo_prime5_masses, oligo_prime3_masses = {}, {}
    oligo_mass_ls = cal_oligo_mass_ls(oligo_seq, prime5, prime3, mod_d, seq_type)
    id2basemass_d = {}
    if seq_type == 'RNA':
        # base2masses = get_RNA_base_mass()
        id2basemass_d = ResidueManager().rna_n14_idx2basemass_d
    elif seq_type == 'DNA':
        id2basemass_d = ResidueManager().dna_n14_idx2basemass_d
    
    seq_len = len(oligo_seq.sequence)
    modn14_mass_d = get_modn14_mass_d(seq_type)
    modn14_isbase_d = get_modn14_isbase_d(seq_type)
    # 获取修饰质量字典
    modonbase_mass_d = {}
    for idx, mod_name in mod_d.items():
        if idx >= 0 and idx < seq_len:  # 确保索引在有效范围内
            if modn14_isbase_d[mod_name]:
                modonbase_mass_d[idx] = modn14_mass_d[mod_name]
    # 补齐modonbase_mass_d的索引从0到seq_len-1
    for i in range(seq_len):
        if i not in modonbase_mass_d:
            modonbase_mass_d[i] = 0.0

    for s in ['a', 'a-B', 'b', 'c', 'd']:
        if s not in oligo_prime5_masses:
            oligo_prime5_masses[s] = []

    for s in ['w', 'x', 'y', 'z']:
        if s not in oligo_prime3_masses:
            oligo_prime3_masses[s] = []

    for i in range(seq_len - 1):
        # 5'端碎片
        prime5_masses = {
            "a": sum(oligo_mass_ls[:i+1]) - mono_mass_hpo3 - mono_mass_h,  # 减去PO3H的质量
            "a-B": sum(oligo_mass_ls[:i+1]) - mono_mass_hpo3 - (id2basemass_d[oligo_seq.sequence[i]] + modonbase_mass_d[i])
                      - mono_mass_h,  # 减去对应碱基质量和H的质量
            "b": sum(oligo_mass_ls[:i+1]) - mono_mass_hpo2 + mono_mass_h,  # 减去PO2H的质量
            "c": sum(oligo_mass_ls[:i+1]) - mono_mass_h,
            "d": sum(oligo_mass_ls[:i+1]) + mono_mass_o + mono_mass_h  # 加上O的质量
        }
        for k, v in prime5_masses.items():
            oligo_prime5_masses[k].append(v)

        # 3'端碎片
        prime3_masses = {
            "w": sum(oligo_mass_ls[i+1:]) + mono_mass_hpo3 + mono_mass_h,  # 加上PO3H的质量
            "x": sum(oligo_mass_ls[i+1:]) + mono_mass_hpo2 - mono_mass_h,  # 加上PO2H的质量
            "y": sum(oligo_mass_ls[i+1:]) + mono_mass_h,
            "z": sum(oligo_mass_ls[i+1:]) - mono_mass_o - mono_mass_h  # 减去O的质量
        }
        for k, v in prime3_masses.items():
            oligo_prime3_masses[k].append(v)

    # prime5 mass list与prime3 mass list都按照质量从小到大排序
    for k,v in oligo_prime5_masses.items():
        oligo_prime5_masses[k] = sorted(v, reverse=False)
    for k,v in oligo_prime3_masses.items():
        oligo_prime3_masses[k] = sorted(v, reverse=False)

    return oligo_prime5_masses, oligo_prime3_masses


def generate_internal_ions(oligo_seq: Sequence, prime5, prime3, mod_d, prec_c, ion_mode, seq_type='RNA'):
    """
    产生目标碎片的所有内部离子的纯质量，没有计算mz
    Generate internal ion mass of given oligo.
    :param seq_type: 默认是'RNA'，也可以传入DNA.
    :return:
    name2mass:
    Dict[(TheoOligo, startID_from_prime3, length, charge), [mz list of one internal fragment]]
    Dict: {'cy(1-)': [], 'ax(1-)': [], 'ay(1-)': [], 'az(1-)': [], 'dy(1-)': [], 'by(1-)':[],
            'cw(1-)': [], 'cx(1-)':[], 'dw(1-)':[], ...}
    ion_poses: [(theooligo, startpos, len)]
    """
    seq_len = len(oligo_seq.sequence)
    oligo_seq_str = oligo_seq.get_sequence_string()

    oligo_prime5_masses, oligo_prime3_masses = generate_prime5_prime3_masses(oligo_seq, prime5, prime3, mod_d, seq_type)
    proton_mass = get_proton_mass(ion_mode)

    # generate internal_ions
    rev_dict = {a: b for a, b in zip(list(range(1, seq_len - 1)), list(range(1, seq_len - 1))[::-1])}
    # itertools.combinations输入列表的位置选择指定个数，元素根据其位置而不是其值被看作唯一。
    # 返回的comb_list中的元素就是oriseq上的位置索引(spos, epos+1)
    # 对于同一条oligo，itertools.combinations返回的组合是恒定的。所以这一信息不用存储，只需要记录九种离子及其电荷这个信息，当前这个离子属于哪一段这个信息，就能
    # 根据oligo再求一次combinations得出
    comb_list = list(combinations(list(range(1, seq_len - 1)), 2))
    mass2name = {}  # mass2name = {mass: {seq, startid, len}}
    name2mass = {}  # name2massls = {(seq,startID_from_prime5,len):[9 masses of this internal frag]}

    for comb in comb_list:
        n1, n2 = comb
        n1, n2 = sorted([n1, n2], reverse=True)
        for c in range(1, prec_c):
            name = (oligo_seq_str, n2, n1 - n2 + 1, c)  # (oligo, startID_from_prime5, len, c)  # start id start from 0, not 1
            # name2mass={name: [cy, ax, ay, az, dy, by, cw, cx, dw]}， name2mass从0到8每个位置的内部离子标注
            # name2mass={name: [a-a, a-b, a-c, a-d, b-a, b-c, c-a, c-b, d-a]}， name2mass从0到8每个位置的内部离子标注
            # prime5_internal_masses
            for s1, s2 in zip(['a', 'a', 'a', 'a', 'b', 'b', 'c', 'c', 'd'], ['a', 'b', 'c', 'd', 'a', 'c', 'a', 'b', 'a']):
                mass = round(oligo_prime5_masses[s1][n1] - oligo_prime5_masses[s2][n2 - 1], 6)
                mz = (mass + proton_mass*c) / c
                # if mz not in mass2name:
                #     mass2name[mz] = []
                # mass2name[mz].append(name)
                if name not in name2mass:
                    name2mass[name] = []
                # if mz not in name2mass[name]:
                name2mass[name].append(mz)

            # 不需要再从prime3计算internal masses了，因为从prime5端计算之后已经能够全部包含9种目标质量
            # prime3_internal_masses
            # rev_n1, rev_n2 = rev_dict[n1], rev_dict[n2]
            # rev_n1, rev_n2 = sorted([rev_n1, rev_n2], reverse=True)
            # for s1 in ['w', 'x', 'y', 'z']:
            #     for s2 in ['w', 'x', 'y', 'z']:
            #         mass = round(oligo_prime3_masses[s1][rev_n1] - oligo_prime3_masses[s2][rev_n2 - 1], 6)
            #         mz = (mass + proton_mass*c) / c
            #         # name = s1+str(rev_n1)+'--'+s2+str(rev_n2)
            #         if mz not in mass2name:
            #             mass2name[mz] = []
            #         mass2name[mz].append(name)
            #         if name not in name2mass:
            #             name2mass[name] = []
            #         if mz not in name2mass[name]:
            #             name2mass[name].append(mz)

    # print(f"All internal ions of {self.oligo_seq}")
    # print(mass2name)
    # # print all internal ions
    # s = sum([len(mass_ls) for name, mass_ls in name2mass.items()])
    # print(f"{s} internal ions in total")
    # for name, mass_ls in name2mass.items():
    #     print(name)
    #     print(mass_ls)
    #
    # # print name2mass_d into matrix
    # print(f"All internal ions of {self.oligo_seq}")
    # for k, mass_ls in name2mass.items():
    #     m_str = k[0].seq[k[1]:(k[1]+k[2])] + '\t'
    #     for m in mass_ls:
    #         m_str += str(m)+'\t'
    #     print(m_str)

    # 把name2mass的行列交换输出
    # name2mass = {(oligo, startID_from_prime5, len, c) : ['cy', 'ax', 'ay', 'az', 'dy', 'by', 'cw', 'cx', 'dw']}
    biontypes = ['cy', 'ax', 'ay', 'az', 'dy', 'by', 'cw', 'cx', 'dw']
    # "cy":[], "ax":[], "ay":[], "az":[], "dy":[], "by":[], "cw":[], "cx":[], "dw":[]
    new_name2mass = {}
    rt_ionpos = []
    for name, v in name2mass.items():
        # 从name2mass的第一行开始，每一行代表一个internal ion types的位置，作为new_name2mass的value的索引
        oligo, startpos, l, charge = name
        # v的0-8分别是九种离子，将这9种离子的名称，电荷变成k
        for i in range(0, 9):
            # 这里不需要再判断v的长度是否大于i，前面计算v时并未去重，v的长度一定等于i
            # if f"{biontypes[i]}({charge}{ion_mode})" not in new_name2mass:
            #     new_name2mass[f"{biontypes[i]}({charge}{ion_mode})"] = []
            # new_name2mass[f"{biontypes[i]}({charge}{ion_mode})"].append(v[i])
            # 这里不采用str作为key，采用元组(iontype, charge)作为key
            if (biontypes[i], charge) not in new_name2mass:
                new_name2mass[(biontypes[i], charge)] = []
            new_name2mass[(biontypes[i], charge)].append(v[i])

    return new_name2mass


def get_internal_fragments_str(internal_name2masses, oligo_seq:Sequence, prime5, prime3, mod_d, ion_mode, prec_c, sep='\t'):
    """
    打印每个内部碎片的九种质量，分别按照质量从小到大命名为i1, i2, ..., i9
    :param internal_name2masses:
    :return:
    """
    l = len(oligo_seq.sequence)
    mod_str = get_RNA_mod_str(mod_d)
    rt_str = f"Sequence{sep}{prime5}-{oligo_seq}-{prime3}_{mod_str}\n"
    rt_str += f"Length{sep}{l}\n"
    rt_str += f"Ion Mode{sep}{ion_mode}\n"
    rt_str += f"Charge{sep}{prec_c}\n"

    # name2mass={name: [cy, ax, ay, az, dy, by, cw, cx, dw]}， name2mass从0到8每个位置的内部离子标注
    rt_str += f"Seq, [start, end), c{sep}cy{sep}ax{sep}ay{sep}az{sep}dy{sep}by{sep}cw{sep}cx{sep}dw\n"
    for k, v in internal_name2masses.items():
        seq, start, l, c = k
        rt_str += f"{seq}, [{start}, {start+l}), {c}{sep}"
        if len(v) < 9:
            rt_str += f'{sep}'.join([f"{round(m,4)}" for m in v])
            rt_str += f'{sep}'.join(['' for _ in [9-len(v)]])
        else:
            rt_str += f'{sep}'.join([f"{round(m,4)}" for m in v])
        rt_str += "\n"

    return rt_str


def get_internal_fragments_style2_str(internal_name2masses, oligo_seq: Sequence, prime5, prime3, 
                                      mod_d, ion_mode, prec_c, round_num=4, sep='\t'):
    """
    stype2 internal_name2mass = ['cy(1-)': [mz1, mz2, mz3, ...], 'ax(1-)':[], ...]
    :param internal_name2mass:
    :param oligo_seq:
    :param prime5:
    :param prime3:
    :param mod_d:
    :param sep:
    :return: Sequence	OH-UUUUUU-P_null
            Internal Ion Type
            cy(1-)	611.0433	917.0686	1223.0939	611.0433	917.0686	611.0433
            ax(1-)	593.0328	899.0581	1205.0834	593.0328	899.0581	593.0328
            ay(1-)	531.077	837.1023	1143.1276	531.077	837.1023	531.077
            az(1-)	513.0664	819.0917	1125.117	513.0664	819.0917	513.0664
            dy(1-)	629.0539	935.0792	1241.1045	629.0539	935.0792	629.0539
            by(1-)	549.0876	855.1129	1161.1382	549.0876	855.1129	549.0876
            cw(1-)	691.0097	997.035	1303.0603	691.0097	997.035	691.0097
            cx(1-)	672.9991	979.0244	1285.0497	672.9991	979.0244	672.9991
            dw(1-)	709.0202	1015.0455	1321.0708	709.0202	1015.0455	709.0202
            cy(2-)	305.018	458.0307	611.0433	305.018	458.0307	305.018
            ax(2-)	296.0127	449.0254	602.038	296.0127	449.0254	296.0127
            ay(2-)	265.0349	418.0475	571.0602	265.0349	418.0475	265.0349
            az(2-)	256.0296	409.0422	562.0549	256.0296	409.0422	256.0296
            dy(2-)	314.0233	467.036	620.0486	314.0233	467.036	314.0233
            by(2-)	274.0401	427.0528	580.0654	274.0401	427.0528	274.0401
            cw(2-)	345.0012	498.0138	651.0265	345.0012	498.0138	345.0012
            cx(2-)	335.9959	489.0086	642.0212	335.9959	489.0086	335.9959
            dw(2-)	354.0065	507.0191	660.0318	354.0065	507.0191	354.0065
    """
    l = len(oligo_seq.sequence)
    mod_str = get_RNA_mod_str(mod_d)
    # rt_str = f"Sequence{sep}{prime5}-{oligo_seq}-{prime3}_{mod_str}\n"
    # rt_str += f"Length{sep}{l}\n"
    # rt_str += f"Ion Mode{sep}{ion_mode}\n"
    # rt_str += f"Charge{sep}{prec_c}\n"
    # rt_str += f"Internal Ion Type{sep}cy{sep}ax{sep}ay{sep}az{sep}dy{sep}by{sep}cw{sep}cx{sep}dw\n"
    rt_str = f"Internal Ions\n"
    rt_str += f"Ion Type{sep}M/Z\n"
    for iontype, v in internal_name2masses.items():
        rt_str += f"{iontype}{sep}"
        # if len(v) < 9:
        #     rt_str += f'{sep}'.join([f"{round(m,4)}" for m in v])
        #     rt_str += f'{sep}'.join(['' for _ in [9-len(v)]])
        # else:
        # v的长度一定是9，因为在生成internal_name2masses的时候，v就要求长度是9，并没有去重之类的
        rt_str += f'{sep}'.join([f"{round(m, round_num)}" for m in v])
        rt_str += "\n"

    return rt_str


def get_lower_mz_range_peaks(lowermz_peaks, oligoseq: Sequence, prime5, prime3, 
                             mod_d, ion_mode, round_num=4, sep='\t'):
    """
    将低质量区的离子打印出来。
    :param lowermz_peaks:
    :param oligoseq:
    :param prime5:
    :param prime3:
    :param mod_d:
    :param ion_mode: '+' or '-'
    :param sep: 默认 \t
    :return:
    """
    rt_str = "Lower M/Z Range Peaks\n"
    rt_str += f"Ion Type{sep}M/Z\n"
    for match_id, v in lowermz_peaks.items():
        if isinstance(match_id, MatchIdentity):
            iontype = match_id.generate_match_str()
            c = match_id.maincharge
            mz = v[0] if isinstance(v, (list, tuple)) else v
            rt_str += f"{iontype}{sep}{round(mz, round_num)}\n"
        else:
            print(f"Unexpected key type: {type(match_id)}")

    return rt_str


def print_oligo_theoretical_peaks(oligoseq, prime5, prime3, mod_d, ion_mode, prec_c, adduct,
                                  seq_type='RNA', is_charge_len_restraint=True,  sep='\t'):

    # 计算prec mass
    prec_mass = 0.0

    if seq_type == 'DNA':
        prec_mass = cal_DNA_molecuMass_fm_seq(oligoseq, prime5, prime3, mod_d)
    elif seq_type == 'RNA':
        prec_mass = cal_RNA_molecuMass_fm_seq(oligoseq, prime5, prime3, mod_d)

    sequencing_fragments = generate_sequencing_fragments(oligoseq, prime5, prime3, mod_d, ion_mode, prec_mass, prec_c,
                                                             seq_type, is_charge_len_restraint,
                                                         is_add_H2O_loss=False, is_add_H3PO4_loss=False, is_add_HPO3_loss=False)
    base_loss_sequencing_fragments = generate_sequencing_fragments_with_base_loss(oligoseq, prime5, prime3, mod_d, ion_mode, prec_mass, prec_c,
                                                             seq_type, is_charge_len_restraint)
    internal_fragments = generate_internal_ions(oligoseq, prime5, prime3, mod_d, prec_c, ion_mode, seq_type)
    lowmz_peaks = generate_low_mz_range_peaks_4_match(oligoseq, prime5, prime3, mod_d, ion_mode, prec_mass, prec_c, seq_type)

    head_str = get_oligo_head_info_str(oligoseq, prime5, prime3, mod_d, ion_mode, seq_type)
    precursor_str = get_precursor_peaks_str(oligoseq, prime5, prime3, mod_d, prec_c, ion_mode, adduct, seq_type)
    sequencing_str = get_sequencing_fragments_str(sequencing_fragments, oligoseq, prime5, prime3, mod_d, prec_mass, ion_mode, prec_c, seq_type)
    internal_str = get_internal_fragments_style2_str(internal_fragments, oligoseq, prime5, prime3, mod_d, ion_mode, prec_c)
    lowermz_str = get_lower_mz_range_peaks(lowmz_peaks, oligoseq, prime5, prime3, mod_d, ion_mode)
    base_loss_sequencing_str = get_baseloss_sequencing_fragments_str(base_loss_sequencing_fragments, oligoseq, prime5, prime3, mod_d, prec_mass, ion_mode, prec_c, seq_type)
    rt_str = f"{head_str}\n{precursor_str}\n{sequencing_str}\n{internal_str}\n{lowermz_str}\n{base_loss_sequencing_str}\n"

    print(rt_str)

    return None


# # test
# seq_type = 'RNA'
# seq = "UUUUUUU"
# prime5 = "OH"
# prime3 = 'OH'
# ion_mode = '-'
# charge = 3
# adduct = ['H', 'K', 'Na']
# mod_d = {0:'Um'}
# sep = '\t'
# is_charge_len_restraint = True
#
# # fragments = generate_all_MS1_MS2_fragments_4print(seq, prime5, prime3, mod_d, ion_mode, charge, seq_type)
#
# print_oligo_theoretical_peaks(seq, prime5, prime3, mod_d, ion_mode, charge, adduct, seq_type, is_charge_len_restraint, sep)
#
# exit(0)


"""
计算theo mz和exp mz之间ppm的工具函数, 见peputil
给定mass，计算mh的工具函数
给定mh，charge，计算mz的工具函数
"""


def cal_mh(mass, charge_mode):
    """
    根据已经计算出的RNA的摩尔质量/分子量，以及用户输入的RNA电性，以及所带电荷数；
    计算RNA的带电后的质荷比。
    :param rna_mass:
    :param charge_mode: str, '+', '-'
    :return:
    """
    proton_mass = 0.0
    if charge_mode == '+':
        proton_mass = PROTON_MASS
    elif charge_mode == '-':
        proton_mass = -PROTON_MASS

    return mass+proton_mass


def cal_mz(mh, charge, charge_mode):
    """
    给定mh，charge，charge_mode，计算mz。
    如果给定mh小于0，返回-1。
    :param mh: float
    :param charge: int
    :param charge_mode: str, '+', '-'
    :return:
    """
    if mh < 0:
        return -1

    proton_mass = 0.0
    if charge_mode == '+':
        proton_mass = PROTON_MASS
    elif charge_mode == '-':
        proton_mass = -PROTON_MASS

    return (mh + (charge-1)*proton_mass) / charge


def cal_mh_4_mz(mz, charge, charge_mode):
    """
    根据RNA的mz，charge，charge_mode计算RNA的MH
    :param mz: float
    :param charge: int
    :param charge_mode: str, '+' or '-'
    :return: float, 计算出的mh
    """
    proton_mass = 0.0
    if charge_mode == '+':
        proton_mass = PROTON_MASS
    elif charge_mode == '-':
        proton_mass = -PROTON_MASS

    return (mz*charge)-proton_mass*(charge-1)


def cal_mass_from_mz(mz, charge, charge_mode):
    """
    从mz和charge计算出mass
    :param mz:
    :param charge:
    :param charge_mode:
    :return:
    """
    proton_mass = 0.0
    if charge_mode == '+':
        proton_mass = PROTON_MASS
    elif charge_mode == '-':
        proton_mass = -PROTON_MASS

    return mz*charge - charge*proton_mass

"""
计算离子匹配显著性的一些指标
"""


def match_spec(all_theo_ion_d, spec):
    """
    在spec中匹配所有理论离子
    :param all_theo_ion_d: 所有理论离子的字典
    :param spec: 等待匹配的spec, spec = [meta, peaks]
    meta是字典, peaks是列表
    [
        {'title': str,
                'rt_in_seconds': float,
                'pep_mz': float,
                'pep_intensity': float,
                'charge': int,
                'ion_mode': str, '+' / '-'
                },
        [(peak_mz, peak_intensity)]
    ]
    :return: ion_types, all_theo_mzs, match_all_theo_ints
    返回类型为np.Array
    """
    import scripts.pep_utils as peputils

    match_all_theo_ints = []
    all_theo_mzs = list(all_theo_ion_d.values())
    ion_types = list(all_theo_ion_d.keys())
    for (iontype, c), v in all_theo_ion_d.items():
        # k = 'M-H3PO4(1-)', k = 'a-H3PO4(1-)'
        # k = (iontype, charge)
        theo_mz_ls = list(v)
        match_ints, _ = peputils.match_batch(spec, theo_mz_ls, c)
        # matchnum = sum([1 for a in match_ints if a > 0])
        match_all_theo_ints.append(match_ints)

    return ion_types, all_theo_mzs, match_all_theo_ints


def cal_peakratio_of_iontype_i(typei_theo_ion_matches, all_theo_ion_matches):
    """
    计算类别i离子类型的匹配离子占谱图j中所有匹配离子的比例
    :param theo_ion_mz_ls: 当前离子类型的理论mz list
    :param all_theo_ion_matches: 这张谱图中所有离子类型的匹配情况
    [np.array(ion_types), np.array(all_theo_mzs), np.array(match_all_theo_ints)]
    :param spec:
    :param charge: 当前离子类型的charge
    :return: 返回值不需要保留小数,返回0,说明type1离子在这张谱图中所有匹配离子中占比为0
    """
    ion_types, all_theo_mzs, match_all_theo_ints = all_theo_ion_matches
    typei_ion_type, typei_theo_mzs, typei_match_ints = typei_theo_ion_matches

    all_match_ionnum = 0
    for ls in match_all_theo_ints:
        all_match_ionnum += sum([1 for a in ls if a > 0])
    catei_match_ionnum = sum([1 for a in typei_match_ints if a > 0])
    if all_match_ionnum == 0:
        return 0.0
    else:
        return catei_match_ionnum / all_match_ionnum


def cal_ionratio_of_iontype_i(typei_theo_ion_matches, oligo, is_internal_ion=False):
    """
    计算类别i离子类型的匹配离子占类别i所有理论离子的比例
    :param typei_theo_ion_matches:
    :param oligo:
    :param is_internal_ion: 默认False，不是internal ions。internal ion需要特殊处理。
    :return: 返回0，说明type1在这张谱图中没有匹配
    """
    typei_ion_type, typei_theo_mzs, typei_match_ints = typei_theo_ion_matches
    prime5, seq, prime3, mod_d = oligo

    catei_match_ionnum = sum([1 for a in typei_match_ints if a > 0])

    l = len(seq)

    # 如果是母离子相关离子，理论最大离子数目就不应该是seq长度，而应该是1
    if typei_ion_type.find("M") != -1:
        return catei_match_ionnum / 1.0

    # 该离子的理论离子应该计算typei_theo_mzs中的非-1值的数目作为当前离子的理论数目
    # 如果是internal_ion，那么理论离子数目需要求C(n-1,2)-(n-2)，这一点同普通离子不同
    theo_num = 0
    if is_internal_ion:
        comb_list = list(combinations(list(range(1, l - 1)), 2))
        theo_num = len(comb_list) - (l-2)
    else:
        theo_num = sum([1 for a in typei_theo_mzs if a != -1])

    return catei_match_ionnum / theo_num


def cal_avgint_of_iontype_i(typei_theo_ion_matches, maxint):
    """
    计算类别i的匹配离子的强度均值
    :param typei_theo_ion_matches:
    :param all_theo_ion_matches:
    :param maxint: 当前谱图中的basepeak强度
    :return: 返回0，说明typei离子在这张谱图中没有匹配
    """
    typei_ion_type, typei_theo_mzs, typei_match_ints = typei_theo_ion_matches


    typei_int_sum = sum(typei_match_ints)
    typei_match_ionnum = sum([1 for a in typei_match_ints if a > 0])
    if typei_match_ionnum == 0:
        return 0.0
    else:
        return typei_int_sum / (typei_match_ionnum * maxint)


def cal_continuousratio_of_iontype_i(typei_theo_ion_matches, oligo):
    """
    计算类别i的匹配离子的连续性，连续匹配的nt是连续有两个或以上nt匹配的位置
    :param typei_theo_ion_matches:
    :param oligo: (prime5, seq, prime3, mod_d)
    :param is_internal_ion: 默认False,就是普通sequencing ions。internal ion需要特殊处理。
    :return: cons_tag_len / (len(oligo)-1), 返回0，说明没有连续匹配nt
    """
    typei_ion_type, typei_theo_mzs, typei_match_ints = typei_theo_ion_matches
    prime5, seq, prime3, mod_d = oligo
    l = len(seq)
    # 如果是母离子，则母离子理论离子只有1个, 将continuous_ratio都置成1
    if typei_ion_type.find("M") != -1:
        if typei_match_ints[0] != 0:
            return 1.0
        else:
            return 0.0

    is_internal_ion = False
    if typei_ion_type in ['cy', 'ax', 'ay', 'az', 'dy', 'by', 'cw', 'cx', 'dw']:
        is_internal_ion = True

    if not is_internal_ion:
        typei_match_matrix = [1 for a in typei_match_ints if a > 0]
        max_tag_len = get_longest_consecutive_tag(typei_match_matrix)

        cons_tag_len = get_all_consecutive_tag_len(typei_match_matrix)
        # 该离子的理论离子应该计算typei_theo_mzs中的非-1值的数目作为当前离子的理论数目
        theo_num = sum([1 for a in typei_theo_mzs if a != -1])
        return cons_tag_len / theo_num
    else:
        # 内部离子的用来计算cons_tag_len的矩阵需要特殊处理
        comb_list = list(combinations(list(range(0, l - 1)), 2))
        # 内部离子的理论匹配矩阵需要改变一下
        typei_fragment_pos_ls = [0 for _ in range(l-1)]
        for i, comb in enumerate(comb_list):
            n1, n2 = comb
            if typei_match_ints[i] > 0:
                typei_fragment_pos_ls[n1] += 1
                typei_fragment_pos_ls[n2] += 1

        # 目前internal ions都不是-1，但是这个也可以做成支持-1的
        theo_num = sum([1 for a in typei_theo_mzs if a > 0])  # 这样算会更好，能考虑到理论离子列表中存在-1的情况
        # theo_num = len(comb_list) - (l-2)
        cons_tag_len = get_all_consecutive_tag_len(typei_fragment_pos_ls)

        return cons_tag_len / theo_num


def cal_sequencingion_nt_coverage(seqion_theo_ion_matches, oligo):
    """
    首先用所有seq ion match ints求出nt_match_count_arr，len(nt_match_count_arr) == len(oligo)
    然后基于nt_match_count_arr求出oligo中有多少nt被cover了。
    :param seqion_theo_ion_matches: [(iontype, v, match_batch([meta, peaks], v, int(iontype.split('(')[1][:-2]))) for iontype, v in fragments.items() if iontype.find('M') == -1]
                [(iontype1, theomzs1, matchints1), (iontype2, theomzs2, matchints2), ...(iontype3, theoms3, matchints3)]
    :param oligo: (prime5, seq, prime3, mod_d)
    :return: seuqencingion_coverage
    """
    seqion_types, seqion_theo_mzs, seqion_match_ints = [a[0] for a in seqion_theo_ion_matches], \
                                                        [a[1] for a in seqion_theo_ion_matches], \
                                                        [a[2] for a in seqion_theo_ion_matches]
    prime5, seq, prime3, mod_d = oligo
    oligol = len(seq)
    # 合并所有测序离子匹配向量
    nt_match_count_arr = [0 for _ in range(oligol)]
    # 区分prime5离子和prime3离子
    for iontype, arr in zip(seqion_types, seqion_match_ints):
        if re.search('[abcd]', iontype):
            # prime5离子加在nt match count arr的前n-1位
            for i, j in zip(range(0, len(nt_match_count_arr)-1, 1), range(len(arr))):
                if arr[j] > 0:
                    for k in range(0,i+1):
                        nt_match_count_arr[k] += 1
        elif re.search('[wxyz]', iontype):
            # prime3离子加在nt match count arr倒着数n-1位
            for i, j in zip(range(len(nt_match_count_arr)-1, 0, -1), range(len(arr))):
                if arr[j] > 0:
                    for k in range(i, oligol):
                        nt_match_count_arr[k] += 1

    sequencingion_nt_coverage = float(sum([1 if a > 0 else 0 for a in nt_match_count_arr]) / oligol)

    return sequencingion_nt_coverage


def cal_sequencingion_pos_coverage(seqion_theo_ion_matches, oligo):
    """
    首先用所有seq ion match ints求出nt_match_count_arr，len(nt_match_count_arr) == len(oligo)-1
    然后基于nt_match_count_arr求出oligo中有多少位置发生了碎裂事件。
    :param seqion_theo_ion_matches: [(iontype, v, match_batch([meta, peaks], v, int(iontype.split('(')[1][:-2]))) for iontype, v in fragments.items() if iontype.find('M') == -1]
                [(iontype1, theomzs1, matchints1), (iontype2, theomzs2, matchints2), ...(iontype3, theoms3, matchints3)]
    :param oligo: (prime5, seq, prime3, mod_d)
    :return: seuqencingion_coverage
    """
    seqion_types, seqion_theo_mzs, seqion_match_ints = [a[0] for a in seqion_theo_ion_matches], \
                                                        [a[1] for a in seqion_theo_ion_matches], \
                                                        [a[2] for a in seqion_theo_ion_matches]
    prime5, seq, prime3, mod_d = oligo
    oligol = len(seq)
    # 合并所有测序离子匹配向量
    nt_match_count_arr = [0 for _ in range(oligol-1)]
    # 区分prime5离子和prime3离子
    for iontype, arr in zip(seqion_types, seqion_match_ints):
        if re.search('[abcd]', iontype):
            # prime5离子加在nt match count arr的前n-1位
            for i, j in zip(range(0, len(nt_match_count_arr)-1, 1), range(len(arr))):
                if arr[j] > 0:
                    nt_match_count_arr[i] += 1
        elif re.search('[wxyz]', iontype):
            # prime3离子加在nt match count arr倒着数n-1位
            for i, j in zip(range(len(nt_match_count_arr)-1, 0, -1), range(len(arr))):
                if arr[j] > 0:
                    nt_match_count_arr[i] += 1

    sequencingion_nt_coverage = float(sum([1 if a > 0 else 0 for a in nt_match_count_arr]) / oligol)

    return sequencingion_nt_coverage


def get_longest_consecutive_tag(array):
    """
    array中只有0个1
    求出array中的1值，最长连续出现的序列长度
    :param array:
    :return:
    """
    max_tag_len, i = 0, 0
    while i < len(array):
        a = array[i]
        if a == 1:
            id_s = i
            id_e = i
            tag_len = 1
            j = i+1
            while j < len(array):
                if array[j] == 1:
                    id_e += 1
                else:
                    tag_len = id_e-id_s+1
                    i = j
                    break
                j += 1
            if tag_len > max_tag_len:
                max_tag_len = tag_len

        i += 1

    return max_tag_len


# # 测试
# array = np.array([0, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1, 1])
# result = longest_consecutive_tag(array)
# print(result)


def get_all_consecutive_tag_len(array):
    """
    array中只有0和1
    计算array中的所有连续tag长度和，连续意为：有2个或以上连续碎片覆盖即为连续
    :param array:
    :return:
    """
    cons_tag_len, i = 0, 0
    while i < len(array):
        a = array[i]
        if a == 1:
            id_s = i
            id_e = i
            tag_len = 1
            j = i+1
            while j < len(array):
                if array[j] == 1:
                    id_e += 1
                else:
                    tag_len = id_e-id_s+1
                    i = j
                    break
                j += 1
            if j == len(array):
                tag_len = id_e-id_s+1
                i = j
            if tag_len >= 2:
                cons_tag_len += tag_len
        i += 1

    return cons_tag_len


# # 测试
# array = np.array([0, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1, 1])
# result = get_all_consecutive_tag_len(array)
# print(result)


def draw_rna_with_oligos(rna_seq, prime5, prime3, mod_d, oligos, row_nt_num=40):
    """
    每行写20个字符，每个字符是正方形，长宽都是1。每行的长度是20+4， 每行的宽度是1.5。
    :param rna_seq:
    :param oligos:
    :return:
    """
    if plt is None:
        raise ImportError("matplotlib is required for draw_rna_with_oligos")

    def cal_row_col_pos(ntpos, row_nt_num):
        """
        输入RNA上一个nt的位置，和每行的nt数目，计算这个nt打印出来之后的行位置r、列位置c。
        :param ntpos: 目标nt在RNA序列中的位置。
        :param row_nt_num: 每行打印的nt数目
        :return:
        """
        if ntpos % row_nt_num == 0 and ntpos != 0:
            c = row_nt_num
        else:
            c = ntpos % row_nt_num
        r = ntpos // row_nt_num

        return r, c

    def add_oligo_into_one_row(spos, epos, ls_ls, rna_match_ls_ls, row_nt_num, line=None):
        """

        :param spos:
        :param epos:
        :param ls_ls: 是这一个嵌套列表[[], [],...]，每一个子列表代表一行，此函数会根据规则将oligo放入相应的行，也就是相应的列表。
        如果当前oligo属于第一行，就放在ls_ls[0]中；如果属于第二行，就放在ls_ls[1]中。
        :return:
        """
        srowpos = spos % row_nt_num
        if epos % row_nt_num == 0 and epos != 0:
            erowpos = row_nt_num
        else:
            erowpos = epos % row_nt_num
        if not line:
            for i in range(len(ls_ls)):
                if (not ls_ls[i]) or \
                        (sum(rna_match_ls_ls[i][srowpos:erowpos]) == 0):
                    ls_ls[i].append((spos, epos))
                    # rna_match_ls_ls[i][spos: epos] += 1
                    for a in range(srowpos, erowpos):
                        rna_match_ls_ls[i][a] += 1
                    ls_ls[i] = sorted(ls_ls[i], key=lambda x: x[1], reverse=False)
                    return i
                else:
                    continue
        else:
            # 指定了写在哪一行
            if (not ls_ls[line]) or \
                    (sum(rna_match_ls_ls[line][srowpos:erowpos]) == 0):
                ls_ls[line].append((spos, epos))
                for a in range(srowpos, erowpos):
                    rna_match_ls_ls[line][a] += 1
                ls_ls[line] = sorted(ls_ls[line], key=lambda x: x[1], reverse=False)
            else:
                pass
            return line



    def get_RNA_oligo_row(rna_seq, oligos, row_nt_num):
        """
        计算RNA分行写之后的总行数；计算每一行RNA要把其匹配上的oligo也写出来时，那么oligo的总行数。
        返回oligo_match_mat
        :param rna_seq:
        :param oligos:
        :return:
        """
        # 求rna_R
        l = len(rna_seq)
        rna_R = 0
        tmp = l % row_nt_num
        if tmp > 0:
            rna_R = l // row_nt_num + 1
        elif tmp == 0:
            rna_R = l // row_nt_num

        oligo_match_ls = [[0 for _ in range(row_nt_num)] for _ in range(rna_R)]
        oligo_match_mat = np.array(oligo_match_ls)
        oligos = [i for items in oligos for i in items]
        for oligo_seq, spos in oligos:
            epos = spos + len(oligo_seq)
            for i in range(spos, epos):
                r = 0
                c = i % row_nt_num
                if i > row_nt_num and c > 0:
                    r = i // row_nt_num
                elif c == 0:
                    r = i // row_nt_num-1
                oligo_match_mat[r][c] += 1
        row_max_arr = np.amax(oligo_match_mat, axis=1)  # 求每行最大值
        oligo_R = sum(row_max_arr)

        # 计算每个oligo属于哪个row
        row2oligo = dict([(a, [[] for _ in range(row_max_arr[a])]) for a in range(rna_R)])
        rna_match_ls_ls_ls = [[[0 for _ in range(row_nt_num)] for _ in range(a)] for i,a in enumerate(row_max_arr)]
        oligos = sorted(oligos, key=lambda x:x[1], reverse=False)  # 将oligos按照出现在RNA上的位置从最5'端到最3'端排序
        for oligo_seq, spos in oligos:
            epos = spos + len(oligo_seq)
            srow, scol = cal_row_col_pos(spos, row_nt_num)
            erow, ecol = cal_row_col_pos(epos, row_nt_num)
            if srow == erow:
                # 这个oligo只在一行出现
                add_oligo_into_one_row(spos, epos, row2oligo[srow], rna_match_ls_ls_ls[srow], row_nt_num)

            elif srow != erow:
                # 这个oligo出现在两行
                epos_tmp = (srow+1)*row_nt_num
                spos_tmp = (srow+1)*row_nt_num
                add_oligo_into_one_row(spos, epos_tmp, row2oligo[srow], rna_match_ls_ls_ls[srow], row_nt_num)
                add_oligo_into_one_row(spos_tmp, epos, row2oligo[srow], rna_match_ls_ls_ls[srow], row_nt_num)

        return rna_R, oligo_R, oligo_match_mat, row2oligo


    rna_R, oligo_R, oligo_match_mat, row2oligo = get_RNA_oligo_row(rna_seq, oligos, row_nt_num)

    l = len(rna_seq)
    empty_row_str = ''.join(['' for _ in range(row_nt_num)])
    my_fontsize = 20  # RNA序列中的核苷酸的字号大小
    ntl = 1
    rowh = 1
    figh = (rna_R + oligo_R) * rowh
    figl = figh / 2  # 1差不多是30个nt连着写的长度
    fig, ax = plt.subplots(ncols=1, nrows=1, figsize=(figl+6, figh))
    row_height = 1.5
    row_spacing = 0.1
    plt.axis('off')

    # max_oligos_in_row = max(len(list(g)) for _, g in group_consecutive(oligos, key=lambda x: x[1]))
    max_oligos_in_row = 10
    # 遍历每个核苷酸，画RNA序列
    total_R = rna_R + oligo_R
    # 一行一行打印
    # 把修饰的oligo标红
    i, rna_r, r = 0, 0, 0
    hpos = figh - r * rowh
    while i < l:
        if i+row_nt_num < l:
            # 打印RNA行
            ax.text(0, 1-r/total_R, rna_seq[i:i+row_nt_num], ha='left', va='center', font='Arial', fontsize=my_fontsize)
            i = i + row_nt_num
            r += 1
            # 从这里开始打印oligo行
            for a in row2oligo[rna_r]:
                s = ''
                s0, e0 = a[0], 0
                s += empty_row_str[:s0]
                for spos, epos in a:
                    _, scol = cal_row_col_pos(spos, row_nt_num)
                    s += rna_seq[spos:epos]
                ax.text(0, 1-r/total_R, s, ha='left', va='center', font='Arial', fontsize=my_fontsize)
                r += 1
            rna_r += 1
        if i < l and i+row_nt_num >= l:
            # 最后一行
            ax.text(0, 1-r/total_R, rna_seq[i:], ha='left', va='center', font='Arial', fontsize=my_fontsize)
            # 打印oligo行
            for a in row2oligo[rna_r]:
                s = ''
                s0, e0 = a[0]
                s += empty_row_str[:s0]
                for spos, epos in a:
                    _, scol = cal_row_col_pos(spos, row_nt_num)
                    s += +rna_seq[spos:epos]
                ax.text(0, 1 - r / total_R, s, ha='left', va='center', font='Arial', fontsize=my_fontsize)
                r += 1
            break
    plt.show()



def group_consecutive(data, key=lambda x: x):
    # 将列表按key分组，相邻相同的元素在同一组
    return groupby(data, key)


def simulate_enzymatic_digestion_bridge(rna_seq, prime5, prime3, mod_d, cut_num, min_oligo_len, max_oligo_len):
    """
    桥接模拟酶切版本，将n次模拟酶切产生的oligo进行前后桥接。
    :param rna_seq:
    :param prime5:
    :param prime3:
    :param mod_d:
    :param cut_num:
    :param min_oligo_len:
    :param max_oligo_len:
    :return:
    """
    # 模拟酶切
    average_len = (min_oligo_len + max_oligo_len) / 2
    l = len(rna_seq)
    cut_poses = [[] for _ in range(cut_num)]
    for i in range(cut_num):
        cut_poses[i] = [0]
        cut_poses[i].extend(sorted(np.random.choice(l, math.ceil(l / average_len), replace=False)))
        cut_poses[i].append(len(rna_seq))

    oligos = [[] for _ in range(cut_num)]
    for a in range(cut_num):
        tmp_cut_poses = cut_poses[a]
        for i in range(len(tmp_cut_poses)-1):
            # 在选定的rna位置的prime3切
            start, end = tmp_cut_poses[i], tmp_cut_poses[i+1]
            oligo_len = end-start
            oligo_seq = rna_seq[start:end]
            # 除去长度超过长度约束的oligos

            if min_oligo_len < oligo_len < max_oligo_len:
                oligos[a].append((oligo_seq, start))


    # 计算被覆盖的情况
    covered_nts = set()
    for a in range(cut_num):
        tmp_oligos = oligos[a]
        for oligo, start in tmp_oligos:
            covered_nts.update(range(start, start+len(oligo)))

    coverage_percentage = len(covered_nts) / len(rna_seq)

    # 绘制图形
    draw_rna_with_oligos(rna_seq, prime5, prime3, mod_d, oligos)

    return coverage_percentage



# rna_sequence = "ACGUAGCGUCGAUGCUAGUCGACGUAGCGUCGAUGCUAGUCGACGUAGCGUCGAUGCUAGUCG" \
#                "ACGUAGCGUCGAUGCUAGUCGACGUAGCGUCGAUGCUAGUCGACGUAGCGUCGAUGCUAGUCG" \
#                "ACGUAGCGUCGAUGCUAGUCGACGUAGCGUCGAUGCUAGUCGACGUAGCGUCGAUGCUAGUCG"
# prime5 = 'OH'
# prime3 = 'OH'
# mod_d = {}
# num_cuts = 5
# min_oligo_len = 3
# max_oligo_len = 6
#
#
# coverage_percentage = simulate_enzymatic_digestion_bridge(rna_sequence, prime5, prime3, mod_d,
#                                                           num_cuts, min_oligo_len, max_oligo_len)
# print(f"RNA覆盖率: {coverage_percentage:.2f}%")
#


"""
下面是一些匹配打分的工具函数
"""
def score_ksdp_match_matrix(cls, match_matrix: List[List[Dict]],
                            is_continuous_weigh, is_homo_weigh,
                            gamma: float = 0.5, theta: float = 0.9, l: int = 5) -> float:
    """
    计算ksdp分值。ksdp是核函数谱向量点积。实际谱图
    """
    m = len(match_matrix)  # row_num
    n = len(match_matrix[0])  # col_num
    l1 = math.floor((l-1)/2)
    l2 = math.floor((l-1)/2)

    # get t_matrix
    t_matrix = [[None for _ in range(len(match_matrix[0]))] for _ in range(len(match_matrix))]
    c_matrix = [[None for _ in range(len(match_matrix[0]))] for _ in range(len(match_matrix))]
    for row in range(len(match_matrix)):
        for col in range(len(match_matrix[0])):
            t_matrix[row][col] = 1
            if match_matrix[row][col] is None:
                c_matrix[row][col] = 0
            else:
                c_matrix[row][col] = 1

    K_sum = 0
    I_sum = 0
    for i in range(m):
        I_i = 0
        for j in range(n):
            r_sum = 0

            # get k_low and k_high
            if j - l1 < 0:
                k_low = 0
            else:
                k_low = j-l1
            if j + l2 + 1 > n:
                k_high = n
            else:
                k_high = j + l2 + 1

            for k in range(k_low, k_high):
                c = c_matrix[i][k]
                t = t_matrix[i][k]

                r_sum += (c-t)**2

            K = math.exp(-gamma * r_sum)
            K_sum += K
            # I_i = match_matrix[i][j]['peak'][1] if c_matrix[i][j] == 1 else 0
            if c_matrix[i][j] == 1:
                I_i += match_matrix[i][j]['peak'][1]
            else:
                I_i += 0
        I_sum += math.sqrt(I_i) * K_sum ** theta

    score = I_sum / n

    return score


def score_bm25_match_matrix(cls, match_matrix: List[List[Dict]], spectrum,
                            k1:float=1.2, b:float=0.75) -> float:
    # 计算文档（碎片）的平均长度
    avg_fragment_length = sum([len(row) for row in match_matrix]) / len(match_matrix)

    # 计算逆文档频率（IDF）
    def idf(fragment_count, total_fragments):
        return math.log((total_fragments - fragment_count + 0.5) / (fragment_count + 0.5))

    # 计算BM25分数
    score = 0
    for peak_intensity, row in zip(spectrum.peaks, match_matrix):
        peak_mz, intensity = peak_intensity
        fragment_length = len(row)
        tf = sum([1 for match_info in row if match_info is not None])  # 计算词频（匹配次数）
        fragment_count = sum([1 for match_info in match_matrix if match_info is not None])
        total_fragments = len(match_matrix)

        # 计算IDF值
        idf_value = idf(fragment_count, total_fragments)

        # 计算归一化词频
        norm_tf = (tf * (k1 + 1)) / (tf + k1 * (1 - b + b * (fragment_length / avg_fragment_length)))

        # 更新总分数
        score += intensity * idf_value * norm_tf

    return score


def is_numeric(s):
    if s:
        try:
            float(s)
            return True
        except ValueError:
            return False
    else:
        return False


def generate_nucleotide_compositions_4givenLength(length, seq_type='RNA'):
    """
    用隔板法计算长度为length的RNA oligo的所有核苷酸组合
    :param length: int
    :return: List[dict]
    """

    compositions = []
    # 使用隔板法计算组合
    for a in range(length + 1):
        for u in range(length - a + 1):
            for c in range(length - a - u + 1):
                g = length - a - u - c
                if seq_type.upper() == 'RNA':
                    composition = {'A': a, 'U': u, 'C': c, 'G': g}
                    compositions.append(composition)
                elif seq_type.upper() == 'DNA':
                    composition = {'A': a, 'T': u, 'C': c, 'G': g}
                    compositions.append(composition)

    return compositions


def calculate_compositions_count(min_length, max_length):
    """
    使用组合数学中的隔板法计算每个长度下的所有核苷酸组合数目
    :param min_length:
    :param max_length:
    :return:
    """
    compositions_count = {}
    for n in range(min_length, max_length + 1):
        # 计算将n个核苷酸分配给4种类型（A, U, C, G）的组合数
        # 这相当于计算(n + 3) choose 3
        combinations = (n + 3) * (n + 2) * (n + 1) // 6
        compositions_count[n] = combinations
    return compositions_count

