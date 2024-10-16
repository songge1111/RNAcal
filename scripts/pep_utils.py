"""
计算regular肽的含水质量
计算交联肽的含水质量
计算regular肽的碎片离子质量
计算可碎裂交联肽的含水质量：dsso，dsbu
计算不可碎裂交联肽的含水质量：dss

"""

import bisect
import pkg_resources  # https://stackoverflow.com/a/16892992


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


def get_aa_mass(aa_d, ele_d):
    """
    根据aa_d, ele_d计算的到aa_mass_d
    aa_mass_d = {'A': 71.03711030000001, 'B': 0.0, 'C': 103.00918030000001, 'D': 115.0269385, 'E': 129.0425877,
    'F': 147.0684087, 'G': 57.021461099999996, 'H': 137.05890589999998, 'I': 113.0840579, 'J': 0.0,
    'K': 128.09495569999999, 'L': 113.0840579, 'M': 131.0404787, 'N': 114.04292219999999, 'O': 0.0,
    'P': 97.05275950000001, 'Q': 128.0585714, 'R': 156.10110209999996, 'S': 87.03202440000001, 'T': 101.04767360000001,
    'U': 0.0, 'V': 99.0684087, 'W': 186.0793065, 'X': 0.0, 'Y': 163.0633228, 'Z': 0.0}

    # todo: 2024-05-10同之前算出来的不一样，是什么原因
    {'A': 71.0371137847, 'B': 0.0, 'C': 103.0091849591, 'D': 115.02694302384, 'E': 129.04259308812001,
    'F': 147.06841391326, 'G': 57.02146372042, 'H': 137.05891185784, 'I': 113.08406397754, 'J': 0.0, 'K': 128.09496301411,
    'L': 113.08406397754, 'M': 131.04048508766, 'N': 114.04292744084, 'O': 0.0, 'P': 97.05276384898, 'Q': 128.05857750511998,
    'R': 156.10111102297, 'S': 87.03202840427, 'T': 101.04767846855, 'U': 0.0, 'V': 99.06841391326, 'W': 186.07931294983,
    'X': 0.0, 'Y': 163.06332853282998, 'Z': 0.0}
    """
    aa_mass_d = {}
    for aa, formula in aa_d.items():
        mass = 0.0
        for e, n in formula.items():
            mass += (n * ele_d[e])
        aa_mass_d[aa] = mass

    return aa_mass_d


aa_ini_path = r"/Users/songge/RNAengine_py/config_files/aa.ini"
aa_d = read_aa_ini(aa_ini_path)
# print(aa_d)

ele_ini_path = r"/Users/songge/RNAengine_py/config_files/element.ini"
ele_d = read_ele_ini(ele_ini_path)
# print(ele_d)

aa_mass_d = get_aa_mass(aa_d, ele_d)
# print(aa_mass_d)

H2O_mass = ele_d['H'] * 2 + ele_d['O']  # 18.0105633
# print(H2O_mass)
proton_mass = 1.0072766


mod_mass_n14_d = {'Carbamidomethyl[C]': 57.021464, 'Oxidation[M]': 15.994915, 'Deamidated[N]': 0.984016,
           'Acetyl[ProteinN-term]': 42.010565, 'Sulfo-NHS-LC-LC-Biotin[AnyN-term]': 452.245726,
           'LG-anhydrolactam[AnyN-term]': 314.188195, 'Biotin_Thermo-21330[AnyN-term]': 473.219571,
           'NHS-LC-Biotin[AnyN-term]': 339.161662, 'LG-anhyropyrrole[AnyN-term]': 298.193280,
           'Cytopiloyne+water[AnyN-term]': 380.147118, 'LG-Hlactam-K[ProteinN-term]': 348.193674,
           'bisANS-sulfonates[T]': 437.201774, 'CLIP_TRAQ_3[AnyN-term]': 271.148736,
           'Gln->pyro-Glu[AnyN-termQ]': -17.026547, 'Nethylmaleimide[C]': 125.047679}  # 添加的修饰名称及质量

linker_xl_mass_d = {'DSS': 138.068, 'Leiker': 316.142, 'SS': -2.016, 'DSSO': 158.004, 'DSBU': 196.085}  # 添加的交联剂的名称以及质量
clv_linker_longshort_mass_d = {'DSSO': [85.983, 54.011], 'DSBU': [111.032, 85.053]}  # 可碎裂交联剂的长短臂的质量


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


from itertools import product
from math import prod
from joblib import Parallel, delayed
from tqdm import tqdm


def isotopic_distribution(molecular_formula, element_masses):
    # 计算同位素的组合
    element_combinations = generate_combinations_parallel(molecular_formula, element_masses)

    # 生成同位素的分布
    isotopes = generate_isotopes(element_combinations)

    # 计算相对丰度
    # total_abundance = sum(isotopes.values())
    # relative_abundances = {mass: abundance / total_abundance * 100.0 for mass, abundance in isotopes.items()}
    # print isotopes
    pt = f"mass_of_{molecular_formula},prob,relative_prob\n"
    for m,v in isotopes.items():
        prob = v[0]
        rel_prob = v[1]
        pt += f"{round(m,5)},{round(prob,8)},{round(rel_prob,2)}\n"

    # print(pt)
    return isotopes


def generate_combinations_recur(molecular_formula, element_masses):
    """
    产生分子式同位素组合的函数，递归版本，在分子式过大时不是很有效。
    """
    elements = [element for element, count in molecular_formula.items() for _ in range(count)]

    return list(product(*[element_masses[element] for element in elements]))


def generate_combinations(molecular_formula, element_masses):
    """
    产生分子式同位素组合的函数，循环版本，在分子式过大时有效。
    """
    elements = [element for element, count in molecular_formula.items() for _ in range(count)]

    combinations = [[]]
    for element in elements:
        new_combinations = []
        for combo in combinations:
            for iso in element_masses[element]:
                new_combinations.append(combo + [iso])
        combinations = new_combinations

    return combinations


def generate_combinations_single(element, element_masses):
    """
    为generate_combinations_parallel()服务的函数。
    """
    return [[iso] for iso in element_masses[element]]

def generate_combinations_parallel(molecular_formula, element_masses):
    """
    产生分子式同位素组合函数的并行版本，当分子式过大时，用来加速。
    n内部用循环而非递归来实现。
    """
    elements = [element for element, count in molecular_formula.items() for _ in range(count)]

    combinations = [[]]
    total_combinations = 1
    for element in elements:
        total_combinations *= len(element_masses[element])

    with tqdm(total=total_combinations, desc="Generating Combinations") as pbar:
        for element in elements:
            new_combinations = Parallel(n_jobs=-1)(
                delayed(lambda combo, iso: combo + [iso])(combo, iso)
                for combo in combinations for iso in element_masses[element]
            )
            combinations = new_combinations
            pbar.update(len(new_combinations))
    return combinations



def generate_isotopes(element_combinations):
    isotopes = {}
    for isotopomers in element_combinations:
        mass = sum([m for m,p in isotopomers])
        prob = prod([p for m,p in isotopomers])
        if prob < 1e-5:
            continue
        # prob = calculate_combinations(isotopomers)
        isotopes[mass] = []
        isotopes[mass].append(prob)

    maxprob = max([v[0] for m,v in isotopes.items()])
    for m,v in isotopes.items():
        prob = v[0]
        isotopes[m].append((prob / maxprob) * 100)

    isotopes = dict(sorted([(m,b) for m,b in isotopes.items()], key=lambda x:x[0]))

    return isotopes


# 示例用法
# molecular_formula = {'C': 1, 'H': 2, 'O': 1}  # 例如，CH2O
# # molecular_formula = {'C': 110, 'H': 175, 'N': 35, 'O': 32, 'S': 1}
#
# result = isotopic_distribution(molecular_formula, element_masses)
# print(result)



def cal_pep_mass(seq, mods={}):
    """
    计算含水单肽的完整质量
    """
    mass = H2O_mass
    for aa in seq:
        mass += aa_mass_d[aa]

    for msite, mname in mods.items():
        mass += mod_mass_n14_d[mname]

    return mass

# seq = 'EKYIDQEELNK'
# mods = {}
# n14mass = cal_pep_mass(seq, mods)
# print(n14mass)


def cal_xlpep_mass(seq, linker_name, mods={}):
    """
    计算含水的交联肽质量
    """
    linear = ''.join([i if i.isalpha() else '' for i in seq])
    n14mass = cal_pep_mass(linear, mods)
    linker_xl_mass = linker_xl_mass_d[linker_name]

    return n14mass + H2O_mass + linker_xl_mass


# seq = 'DSGKELHINLIPNKQ(3)-EKYIDQEELNK(2)'
# mods = {}
# linker = 'DSS'
# n14mass = cal_xlpep_mass(seq, linker, mods)
# print(n14mass)


def cal_fragmass_4_regular(seq, mods={}):
    """
    计算单肽的碎片离子质量
    """
    n = len(seq)
    mass = [0.0] * n
    for i, aa in enumerate(seq):
        mass[i] = aa_mass_d[aa]
    for msite, mname in mods.items():
        mass[msite] += mod_mass_n14_d[mname]

    b1_mass = [0.0] * n  # 1价b离子质量
    b1_mass[0] = mass[0] + proton_mass
    for i in range(1, n):
        b1_mass[i] = b1_mass[i-1] + mass[i]

    y1_mass = [0.0] * n  # 1价y离子质量
    y1_mass[n-1] = mass[n-1] + H2O_mass + proton_mass

    for i in range(n-2, -1, -1):
        y1_mass[i] = y1_mass[i+1] + mass[i]

    b2_mass = [0.0] * n  # 2价b离子质量
    b3_mass = [0.0] * n  # 3价b离子质量
    y2_mass = [0.0] * n  # 2价y离子质量
    y3_mass = [0.0] * n  # 3价y离子质量

    for i in range(n):
        b2_mass[i] = (b1_mass[i] + proton_mass) / 2
        b3_mass[i] = (b1_mass[i] + 2 * proton_mass) / 3

        y2_mass[i] = (y1_mass[i] + proton_mass) / 2
        y3_mass[i] = (y1_mass[i] + 2 * proton_mass) / 3

    b1_mass[n-1] = b2_mass[n-1] = b3_mass[n-1] = y1_mass[0] = y2_mass[0] = y3_mass[0] = -1

    # return b1_mass, b2_mass, b3_mass, y1_mass, y2_mass, y3_mass
    return b1_mass, b2_mass, b3_mass, y1_mass, y2_mass, y3_mass


# seq = 'DSGKELHINLIPNKQ'
# mods = {}
# ions = cal_fragmass_4_regular(seq, mods)
# for i in ions:
#     print(i)


def cal_mz(mh, charge):
    """
    给定正1价的mh，计算任意价态的mz
    """
    if mh < 0:
        return -1
    else:
        return (mh + proton_mass * (charge - 1)) / charge


def cal_fragmass_4_clv(seq, linker_name, linksite, mods={}):
    """
    计算可碎裂交联肽段的单条肽段的碎片离子质量
    交联剂断裂之后，相当于计算单肽的碎片离子质量
    """
    long_mass, short_mass = clv_linker_longshort_mass_d[linker_name]
    n = len(seq)
    mass = [0.0] * n
    for i, aa in enumerate(seq):
        mass[i] = aa_mass_d[aa]
    for msite, mname in mods.items():
        mass[msite] += mod_mass_n14_d[mname]

    # ------------b ion-------------
    linear_b1_mass = [0.0] * n
    linear_b1_mass[0] = mass[0] + proton_mass
    for i in range(1, n):
        linear_b1_mass[i] = linear_b1_mass[i-1] + mass[i]

    clv_long_b1_mass = [0.0] * n
    clv_short_b1_mass = [0.0] * n
    for i in range(n):
        if i >= linksite:
            clv_long_b1_mass[i] = linear_b1_mass[i] + long_mass
            clv_short_b1_mass[i] = linear_b1_mass[i] + short_mass
            linear_b1_mass[i] = -1  # 需要把线性1+价b离子的质量置-1，带linker质量和不带linker质量的碎片离子不能同时存在
        else:
            clv_long_b1_mass[i] = -1
            clv_short_b1_mass[i] = -1

    # -----------y ion-------------
    linear_y1_mass = [0.0] * n
    linear_y1_mass[n-1] = mass[n-1] + H2O_mass + proton_mass
    for i in range(n-2, -1, -1):
        linear_y1_mass[i] = linear_y1_mass[i+1] + mass[i]

    clv_long_y1_mass = [0.0] * n
    clv_short_y1_mass = [0.0] * n

    for i in range(n):
        if i <= linksite:
            clv_long_y1_mass[i] = linear_y1_mass[i] + long_mass
            clv_short_y1_mass[i] = linear_y1_mass[i] + short_mass
            linear_y1_mass[i] = -1  # 需要把线性1+价y离子质量置-1，带linker质量和不带linker质量的碎片离子不能同时存在
        else:
            clv_long_y1_mass[i] = -1
            clv_short_y1_mass[i] = -1

    # 2+
    linear_b2_mass = [0.0] * n
    clv_long_b2_mass = [0.0] * n
    clv_short_b2_mass = [0.0] * n

    linear_y2_mass = [0.0] * n
    clv_long_y2_mass = [0.0] * n
    clv_short_y2_mass = [0.0] * n

    for i in range(n):
        linear_b2_mass[i] = cal_mz(linear_b1_mass[i], 2)
        linear_y2_mass[i] = cal_mz(linear_y1_mass[i], 2)

        clv_long_b2_mass[i] = cal_mz(clv_long_b1_mass[i], 2)
        clv_long_y2_mass[i] = cal_mz(clv_long_y1_mass[i], 2)

        clv_short_b2_mass[i] = cal_mz(clv_short_b1_mass[i], 2)
        clv_short_y2_mass[i] = cal_mz(clv_short_y1_mass[i], 2)

    # 3+
    linear_b3_mass = [0.0] * n
    clv_long_b3_mass = [0.0] * n
    clv_short_b3_mass = [0.0] * n

    linear_y3_mass = [0.0] * n
    clv_long_y3_mass = [0.0] * n
    clv_short_y3_mass = [0.0] * n

    for i in range(n):
        linear_b3_mass[i] = cal_mz(linear_b1_mass[i], 3)
        linear_y3_mass[i] = cal_mz(linear_y1_mass[i], 3)

        clv_long_b3_mass[i] = cal_mz(clv_long_b1_mass[i], 3)
        clv_long_y3_mass[i] = cal_mz(clv_long_y1_mass[i], 3)

        clv_short_b3_mass[i] = cal_mz(clv_short_b1_mass[i], 3)
        clv_short_y3_mass[i] = cal_mz(clv_short_y1_mass[i], 3)

    linear_b1_mass[n-1] = linear_b2_mass[n-1] = linear_b3_mass[n-1] = linear_y1_mass[0] = linear_y2_mass[0] = linear_y3_mass[0] = -1
    clv_long_b1_mass[n-1] = clv_long_b2_mass[n-1] = clv_long_b3_mass[n-1] = clv_long_y1_mass[0] = clv_long_y2_mass[0] = clv_long_y3_mass[0] = -1
    clv_short_b1_mass[n-1] = clv_short_b2_mass[n-1] = clv_short_b3_mass[n-1] = clv_short_y1_mass[0] = clv_short_y2_mass[0] = clv_short_y3_mass[0] = -1

    return linear_b1_mass, linear_b2_mass, linear_b3_mass, linear_y1_mass, linear_y2_mass, linear_y3_mass, \
        clv_long_b1_mass, clv_long_b2_mass, clv_long_b3_mass, clv_long_y1_mass, clv_long_y2_mass, clv_long_y3_mass, \
        clv_short_b1_mass, clv_short_b2_mass, clv_short_b3_mass, clv_short_y1_mass, clv_short_y2_mass, clv_short_y3_mass


# seq = 'DSGKELHINLIPNKQ'
# ions = cal_fragmass_4_clv(seq, 'DSSO', 7)
# for i in ions:
#     print(i)


def cal_onepep_4_xl(seq, mods, linksite, another_mass, linker_name):
    """
    计算不可碎裂交联的单条肽段的碎片离子质量
    交联剂不会断裂，相当于在交联位点加上另一条肽的质量后，计算单肽的碎片离子质量。
    @param another_mass: 被交联剂交联的另一条肽的质量
    @linker_name: 交联剂名称
    @linksite: 交联位点，从0开始计数
    """
    linker_xl_mass = linker_xl_mass_d[linker_name]
    n = len(seq)
    mass = [0.0] * n
    for i, aa in enumerate(seq):
        mass[i] = aa_mass_d[aa]
    try:
        for msite, mname in mods.items():
            mass[msite] += mod_mass_n14_d[mname]
        mass[linksite] += linker_xl_mass + another_mass
    except IndexError:  # 可能交联位点错误或者修饰位点错误
        print(f"link site error, seq={seq}, linksite={linksite}, mod={str(mods)}")

    b1_mass = [0.0] * n
    b1_mass[0] = mass[0] + proton_mass
    for i in range(1, n):
        b1_mass[i] = b1_mass[i-1] + mass[i]
    y1_mass = [0.0] * n
    y1_mass[n-1] = mass[n-1] + H2O_mass + proton_mass
    for i in range(n-2, -1, -1):
        y1_mass[i] = y1_mass[i+1] + mass[i]

    b2_mass = [0.0] * n
    b3_mass = [0.0] * n
    y2_mass = [0.0] * n
    y3_mass = [0.0] * n
    for i in range(n):
        b2_mass[i] = (b1_mass[i] + proton_mass) / 2
        b3_mass[i] = (b1_mass[i] + 2 * proton_mass) / 3
        y2_mass[i] = (y1_mass[i] + proton_mass) / 2
        y3_mass[i] = (y1_mass[i] + 2 * proton_mass) / 3

    b1_mass[n-1] = b2_mass[n-1] = b3_mass[n-1] = y1_mass[0] = y2_mass[0] = y3_mass[0] = -1

    return b1_mass, b2_mass, b3_mass, y1_mass, y2_mass, y3_mass


def cal_fragmass_4_xl(seq1, mods1, linksite1, seq2, mods2, linksite2, linker_name):
    """
    计算不可碎裂交联肽段的两条肽的碎片质量
    """
    mass1 = cal_pep_mass(seq1)
    for msite, mname in mods1.items():
        mass1 += mod_mass_n14_d[mname]

    mass2 = cal_pep_mass(seq2)
    for msite, mname in mods2.items():
        mass2 += mod_mass_n14_d[mname]

    # mass2为pep1的质量
    b1_mass1, b2_mass1, b3_mass1, y1_mass1, y2_mass1, y3_mass1 = cal_onepep_4_xl(seq1, mods1, linksite1, mass2, linker_name)
    # mass1为pep2的质量
    b1_mass2, b2_mass2, b3_mass2, y1_mass2, y2_mass2, y3_mass2 = cal_onepep_4_xl(seq2, mods2, linksite2, mass1, linker_name)

    return b1_mass1, b2_mass1, b3_mass1, y1_mass1, y2_mass1, y3_mass1, \
            b1_mass2, b2_mass2, b3_mass2, y1_mass2, y2_mass2, y3_mass2


# seq1 = 'GKSDNVPSEEVVK'
# mods1 = {}
# linksite1 = 1
# seq2 = 'VKYVTEGMR'
# mods2 = {7: 'Oxidation[M]'}
# linksite2 = 1
# linkerName = 'DSS'

# ions = cal_fragmass_4_xl(seq1, mods1, linksite1, seq2, mods2, linksite2, linkerName)
# for i in ions:
#     print(i)

def get_peptide_fragments(pep_info, is_non_cleavable):
    """
    对于一个肽段，计算这个肽段的所有1，2，3价碎片离子的质量，并返回质量列表
    @param pep_info: seq1, mods1, linksite1, seq2, mods2, linksite2, linker_name
    linker_name: str, 'DSS', 'Leiker', 'DSSO', 'DSBU', ''
    @param is_non_cleavable: True for non-clv, False for clv
    """

    # 0 for linear, 1 for non-clv, 2 for clv
    pep_type = 1 if is_non_cleavable else 2

    # linksite1, seq1, mods2, linksite2 = -1, None, None, -1 for regular peptide
    seq1, mods1, linksite1, seq2, mods2, linksite2, linker_name = pep_info

    if pep_type == 0:
        b1_mass, b2_mass, b3_mass, y1_mass, y2_mass, y3_mass = \
            cal_fragmass_4_regular(seq1, mods1)

        return b1_mass, b2_mass, b3_mass, y1_mass, y2_mass, y3_mass

    elif pep_type == 1:
        b1_mass1, b2_mass1, b3_mass1, y1_mass1, y2_mass1, y3_mass1, \
            b1_mass2, b2_mass2, b3_mass2, y1_mass2, y2_mass2, y3_mass2 = \
            cal_fragmass_4_xl(seq1, mods1, linksite1, seq2, mods2, linksite2, linker_name)

        return b1_mass1, b2_mass1, b3_mass1, y1_mass1, y2_mass1, y3_mass1, \
            b1_mass2, b2_mass2, b3_mass2, y1_mass2, y2_mass2, y3_mass2

    elif pep_type == 2:
        linear_b1_mass1, linear_b2_mass1, linear_b3_mass1, linear_y1_mass1, linear_y2_mass1, linear_y3_mass1, \
            clv_long_b1_mass1, clv_long_b2_mass1, clv_long_b3_mass1, clv_long_y1_mass1, clv_long_y2_mass1, clv_long_y3_mass1, \
            clv_short_b1_mass1, clv_short_b2_mass1, clv_short_b3_mass1, clv_short_y1_mass1, clv_short_y2_mass1, clv_short_y3_mass1 = \
                cal_fragmass_4_clv(seq1, linker_name, linksite1, mods1)

        linear_b1_mass2, linear_b2_mass2, linear_b3_mass2, linear_y1_mass2, linear_y2_mass2, linear_y3_mass2, \
            clv_long_b1_mass2, clv_long_b2_mass2, clv_long_b3_mass2, clv_long_y1_mass2, clv_long_y2_mass2, clv_long_y3_mass2, \
            clv_short_b1_mass2, clv_short_b2_mass2, clv_short_b3_mass2, clv_short_y1_mass2, clv_short_y2_mass2, clv_short_y3_mass2 =  \
                    cal_fragmass_4_clv(seq2, linker_name, linksite2, mods2)

        return linear_b1_mass1, linear_b2_mass1, linear_b3_mass1, linear_y1_mass1, linear_y2_mass1, linear_y3_mass1, \
            clv_long_b1_mass1, clv_long_b2_mass1, clv_long_b3_mass1, clv_long_y1_mass1, clv_long_y2_mass1, clv_long_y3_mass1, \
            clv_short_b1_mass1, clv_short_b2_mass1, clv_short_b3_mass1, clv_short_y1_mass1, clv_short_y2_mass1, clv_short_y3_mass1, \
            linear_b1_mass2, linear_b2_mass2, linear_b3_mass2, linear_y1_mass2, linear_y2_mass2, linear_y3_mass2, \
            clv_long_b1_mass2, clv_long_b2_mass2, clv_long_b3_mass2, clv_long_y1_mass2, clv_long_y2_mass2, clv_long_y3_mass2, \
            clv_short_b1_mass2, clv_short_b2_mass2, clv_short_b3_mass2, clv_short_y1_mass2, clv_short_y2_mass2, clv_short_y3_mass2


def cal_xlpep_fragments(prec_charge, crosslinker,
                        seq1, mods1, linksite1,
                        seq2, mods2, linksite2):
    if crosslinker == 'DSSO' or crosslinker == 'DSBU':
        is_non_cleavable = False
    elif crosslinker == 'DSS' or crosslinker == 'Leiker':
        is_non_cleavable = True
    else:
        print(f"sorry, {crosslinker} is not supported")
        return
    pep_info = [seq1, mods1, linksite1, seq1, mods2, linksite2, crosslinker]
    pass


def calppm(theo, exp):
    """
    计算theo mz和exp mz之间的ppm误差，这里不要返回abs
    """
    return 1e6*(exp-theo)/theo


config = {'ppm_ms2': 20.0}
import sys

def is_match(spec, theo_mz, charge):
    """
    在spec中线性查找与theo_mz匹配的峰
    """
    if theo_mz < 0:
        return 0.0
    spec_info, peaks = spec
    for exp_mz, intensity in peaks:
        ppm = calppm(theo_mz * charge, exp_mz * charge)
        if abs(ppm) <= float(config['DEFAULT']['ppm_ms2']):
            return intensity
    return 0.0


def is_match_bs(spec, theo_mz, charge):
    """
    注！！！需要先对spec的peaks，按照mz从小到大进行排序。
    peaks = [(mz, inten), ...]
    在spec中二分查找与theo_mz匹配的峰的强度
    如果没有匹配，intensity返回0.0，error返回sysmaxsize
    如果theo_mz < 1, 返回0
    如果返回的intensity为0，说明theo_mz在spec中没有找到匹配上的谱峰
    """
    if theo_mz < 0:
        return 0.0, sys.maxsize
    spec_info, peaks = spec
    n = len(peaks)
    exp_mzs = [p[0] for p in peaks]  # spec_mz已经根据mz从小到大排序过了
    theo_mz_low, theo_mz_high = theo_mz - 1, theo_mz + 1  # 1 Da的误差肯定臂20ppm大
    low_idx, high_idx = bisect.bisect_left(exp_mzs, theo_mz_low), bisect.bisect_right(exp_mzs, theo_mz_high)
    for i in range(low_idx, high_idx + 1):
        if i >= 0 and i < n:
            exp_mz, intensity = peaks[i]
            ppm = calppm(theo_mz * charge, exp_mz * charge)
            if abs(ppm) <= float(config['ppm_ms2']):
                return intensity, ppm
    # 如果没有匹配，intensity返回0.0, error返回sys.maxsize
    return 0.0, sys.maxsize


def match_batch(spec, ion_mzs, ion_charge):
    """
    注！！！需要先对spec的peaks，按照mz从小到大进行排序。
    peaks = [(mz, inten), ...]
    在spec中通过二分查找，找到每一个和ion_mzs中的mz相匹配的peak的intensity，并且返回intensity列表
    如果返回的match_ints中的某个位置的值为0，说明ion_mzs的这个位置没有在该谱图中匹配上
    """
    n = len(ion_mzs)
    m_ints = [0.0] * n
    m_ppms = [0.0] * n
    for i, ion_mz in enumerate(ion_mzs):
        cut_int, cut_ppm = is_match_bs(spec, ion_mz, ion_charge)
        m_ints[i] = cut_int
        m_ppms[i] = cut_ppm
    return m_ints, m_ppms


def find_STY_fragments(pep_info, is_non_cleavable, spec):

    # linksite1, seq1, mods2, linksite2 = -1, None, None, -1 for regular peptide
    seq1, mods1, linksite1, seq2, mods2, linksite2, linker_name = pep_info
    n1, n2 = len(seq1), len(seq2)

    # 0 for linear, 1 for non-clv, 2 for clv
    pep_type = 1 if is_non_cleavable else 2

    frag_tuple = get_peptide_fragments(pep_info, is_non_cleavable)
    target_ions_1, target_ion_names_1, target_ions_2, target_ion_names_2 = [], [], [], []

    if pep_type == 0:
        b1_mass, b2_mass, b3_mass, y1_mass, y2_mass, y3_mass = frag_tuple

        target_ions_1 = []  # regular peptides 没有交联位点的问题，不需要有target ions
        target_ion_names_1 = []

    elif pep_type == 1:
        b1_mass1, b2_mass1, b3_mass1, y1_mass1, y2_mass1, y3_mass1, \
            b1_mass2, b2_mass2, b3_mass2, y1_mass2, y2_mass2, y3_mass2 = frag_tuple

        # find b, y ion m/z around crosslink sites of seq1 and seq2
        target_ions_1 = [
            b1_mass1[linksite1], b2_mass1[linksite1], b3_mass1[linksite1],
            b1_mass1[linksite1-1], b2_mass1[linksite1-1], b3_mass1[linksite1-1],
            y1_mass1[n1-linksite1-1], y2_mass1[n1-linksite1-1], y3_mass1[n1-linksite1-1],
            y1_mass1[n1-linksite1], y2_mass1[n1-linksite1], y3_mass1[n1-linksite1],
        ]
        target_ion_names_1 = []
        target_ions_2 = [
            b1_mass2[linksite2], b2_mass2[linksite2], b3_mass2[linksite2],
            b1_mass2[linksite2 - 1], b2_mass2[linksite2 - 1], b3_mass2[linksite2 - 1],
            y1_mass2[n2 - linksite2 - 1], y2_mass2[n2 - linksite2 - 1], y3_mass2[n2 - linksite2 - 1],
            y1_mass2[n2 - linksite2], y2_mass2[n2 - linksite2], y3_mass2[n2 - linksite2]
        ]
        target_ion_names_2 = []

    elif pep_type == 2:
        linear_b1_mass1, linear_b2_mass1, linear_b3_mass1, linear_y1_mass1, linear_y2_mass1, linear_y3_mass1, \
            clv_long_b1_mass1, clv_long_b2_mass1, clv_long_b3_mass1, clv_long_y1_mass1, clv_long_y2_mass1, clv_long_y3_mass1, \
            clv_short_b1_mass1, clv_short_b2_mass1, clv_short_b3_mass1, clv_short_y1_mass1, clv_short_y2_mass1, clv_short_y3_mass1, \
            linear_b1_mass2, linear_b2_mass2, linear_b3_mass2, linear_y1_mass2, linear_y2_mass2, linear_y3_mass2, \
            clv_long_b1_mass2, clv_long_b2_mass2, clv_long_b3_mass2, clv_long_y1_mass2, clv_long_y2_mass2, clv_long_y3_mass2, \
            clv_short_b1_mass2, clv_short_b2_mass2, clv_short_b3_mass2, clv_short_y1_mass2, clv_short_y2_mass2, clv_short_y3_mass2 = frag_tuple

        # find b，y ion m/z around crosslink sites of seq1 and seq2
        # Only one between linear_mass or (clv_long_mass , clv_short_mass) can appear
        # The not-appeared one is -1
        target_ions_1 = [
            linear_b1_mass1[linksite1], linear_b2_mass1[linksite1], linear_b3_mass1[linksite1],
            linear_b1_mass1[linksite1-1], linear_b2_mass1[linksite1-1], linear_b3_mass1[linksite1-1],
            linear_y1_mass1[n1-linksite1-1], linear_y2_mass1[n1-linksite1-1], linear_y3_mass1[n1-linksite1-1],
            linear_y1_mass1[n1-linksite1], linear_y2_mass1[n1-linksite1], linear_y3_mass1[n1-linksite1],

            clv_long_b1_mass1[linksite1], clv_long_b2_mass1[linksite1], clv_long_b3_mass1[linksite1],
            clv_long_b1_mass1[linksite1-1], clv_long_b2_mass1[linksite1-1], clv_long_b3_mass1[linksite1-1],
            clv_long_y1_mass1[n1-linksite1-1], clv_long_y2_mass1[n1-linksite1-1], clv_long_y3_mass1[n1-linksite1-1],
            clv_long_y1_mass1[n1-linksite1], clv_long_y2_mass1[n1-linksite1], clv_long_y3_mass1[n1-linksite1],

            clv_short_b1_mass1[linksite1], clv_short_b2_mass1[linksite1], clv_short_b3_mass1[linksite1],
            clv_short_b1_mass1[linksite1-1], clv_short_b2_mass1[linksite1-1], clv_short_b3_mass1[linksite1-1],
            clv_short_y1_mass1[n1-linksite1-1], clv_short_y2_mass1[n1-linksite1-1], clv_short_y3_mass1[n1-linksite1-1],
            clv_short_y1_mass1[n1-linksite1], clv_short_y2_mass1[n1-linksite1], clv_short_y3_mass1[n1-linksite1],

           ]
        target_ion_names_1 = []

        target_ions_2 = [
            linear_b1_mass2[linksite2], linear_b2_mass2[linksite2], linear_b3_mass2[linksite2],
            linear_b1_mass2[linksite2-1], linear_b2_mass2[linksite2-1], linear_b3_mass2[linksite2-1],
            linear_y1_mass2[n2-linksite2-1], linear_y2_mass2[n2-linksite2-1], linear_y3_mass2[n2-linksite2-1],
            linear_y1_mass2[n2-linksite2], linear_y2_mass2[n2-linksite2], linear_y3_mass2[n2-linksite2],

            clv_long_b1_mass2[linksite2], clv_long_b2_mass2[linksite2], clv_long_b3_mass2[linksite2],
            clv_long_b1_mass2[linksite2-1], clv_long_b2_mass2[linksite2-1], clv_long_b3_mass2[linksite2-1],
            clv_long_y1_mass2[n2-linksite2-1], clv_long_y2_mass2[n2-linksite2-1], clv_long_y3_mass2[n2-linksite2-1],
            clv_long_y1_mass2[n2-linksite2], clv_long_y2_mass2[n2-linksite2], clv_long_y3_mass2[n2-linksite2],

            clv_short_b1_mass2[linksite2], clv_short_b2_mass2[linksite2], clv_short_b3_mass2[linksite2],
            clv_short_b1_mass2[linksite2-1], clv_short_b2_mass2[linksite2-1], clv_short_b3_mass2[linksite2-1],
            clv_short_y1_mass2[n2-linksite2-1], clv_short_y2_mass2[n2-linksite2-1], clv_short_y3_mass2[n2-linksite2-1],
            clv_short_y1_mass2[n2-linksite2], clv_short_y2_mass2[n2-linksite2], clv_short_y3_mass2[n2-linksite2]
        ]
        target_ion_names_2 = []

    # Match target_ions with mzs of all spec peaks
    mzs, intensity = spec  # spec mz has been sorted in m/z ascending order
    target_intensitys_1 = []
    if target_ions_1:
        # flat_target_ions = [a for ls in target_ions for a in ls]
        for i in range(len(target_ions_1)):
            if i % 3 == 0:
                target_ins = is_match_bs(spec, target_ions_1[i], charge=1)
                target_intensitys_1.append(target_ins)
            elif i % 3 == 1:
                target_ins = is_match_bs(spec, target_ions_1[i], charge=2)
                target_intensitys_1.append(target_ins)
            elif i % 3 == 2:
                target_ins = is_match_bs(spec, target_ions_1[i], charge=3)
                target_intensitys_1.append(target_ins)
    target_intensitys_2 = []
    if target_ions_2:
        # flat_target_ions = [a for ls in target_ions for a in ls]
        for i in range(len(target_ions_2)):
            if i % 3 == 0:
                target_ins = is_match_bs(spec, target_ions_2[i], charge=1)
                target_intensitys_2.append(target_ins)
            elif i % 3 == 1:
                target_ins = is_match_bs(spec, target_ions_2[i], charge=2)
                target_intensitys_2.append(target_ins)
            elif i % 3 == 2:
                target_ins = is_match_bs(spec, target_ions_2[i], charge=3)
                target_intensitys_2.append(target_ins)

    # Calculate how many peaks around the crosslink sites match to the exp peaks in the spec
    match_pert_1, match_pert_2 = -1, -1
    if pep_type == 0:
        pass
    elif pep_type == 1 or pep_type == 2:
        # non-clv xl
        # OR clv xl
        # pep1, if no matched ion around crosslink site, match_pert_1 = 0
        target_ion_cnt_1 = sum([1 if x > 0 else 0 for x in [a for ls in target_ions_1 for a in ls]])
        matched_ion_cnt_1 = sum([1 if x > 0 else 0 for x in [a for ls in target_intensitys_1 for a in ls]])
        match_pert_1 = matched_ion_cnt_1 / target_ion_cnt_1
        # pep2, if no matched ion around crosslink site, match_lert_2 = 0
        target_ion_cnt_2 = sum([1 if x > 0 else 0 for x in [a for ls in target_ions_2 for a in ls]])
        matched_ion_cnt_2 = sum([1 if x > 0 else 0 for x in [a for ls in target_intensitys_2 for a in ls]])
        match_pert_2 = matched_ion_cnt_2 / target_ion_cnt_2

    return target_ions_1, target_ion_names_1, target_intensitys_1, match_pert_1, \
            target_ions_2, target_ion_names_2, target_intensitys_2, match_pert_2

"""
将一个肽段的所有碎片质量和谱图进行匹配
重点关注，K和STY之间的理论碎片质量是否被匹配了
输入：肽段的seq1，mods1，linksite1，seq2，mods2，linksite2，这条肽段匹配的谱图。
统计量：
这条肽段的K和STY之间的碎片，是否在谱图中得到了匹配。
这条肽段的非K交联位点的左右两边是否有匹配碎片。
"""

"""
osutil
"""


import os
import struct


def load_pf2(pf2_path):
    """读取pfind？？？导出的pf2文件"""
    nspec = []
    try:
        f = open(pf2_path, 'rb')
        spec_title = os.path.basename(pf2_path)[:-10]
        n_spec, len_title = struct.unpack('2i', f.read(8))
        pf2_title = struct.unpack("%ds"%len_title, f.read(len_title))
    except BaseException as error:
        print(f'An exception occurred: {error}')
        print(f'error pf2={pf2_path}')

    mp_spec = {}

    for __i__ in range(n_spec):
        scan_no, = struct.unpack("i", f.read(4))
        # print(">>Spectrum No = {scan_no")
        n_peak, = struct.unpack("i", f.read(4))
        peaks=[]
        mz_int = struct.unpack(str(n_peak * 2)+"d", f.read(n_peak*2*8))
        for i in range(n_peak):
            mz = mz_int[i*2]
            inten = mz_int[i*2+1]
            peaks.append((mz, inten))

        peaks = sorted(peaks, key=lambda x: x[0])  # 按照mz从小到大排序，也许pf2默认已经排过序了
        max_inten = 0
        if len(peaks) != 0:
            # 当谱图没有任何谱峰时，会出现bug: B170414_02_Lumos_ML_IN_205_FOMixSEC29BS3_TrypGluC_pepSECFr16.33307.33307.3.0.dta
            max_inten = max(peaks, key=lambda x: x[1])[1]

        n_mix, = struct.unpack("i", f.read(4))
        n_max_charge = 0
        for i in range(n_mix):
            precursor, = struct.unpack("d", f.read(8))
            n_charge, = struct.unpack("i", f.read(4))
            if n_charge > n_max_charge:
                n_max_charge = n_charge
                spec_name = f"{spec_title}.{scan_no}.{scan_no}.{n_charge}.{i}"
                spec_info = (spec_name, n_charge, precursor, max_inten)
                mp_spec[spec_name] = [spec_info, peaks]

    f.close()

    return pf2_title, mp_spec


# pf2_filepath = r""
# pf2_tile, mp_spec = load_pf2(pf2_filepath)
# print(list(mp_spec.items())[0])
# print(list(mp_spec.items())[-1])


def load_pfind3_filtered(pfind3_path):
    """
    读取pfind3已经按照FDR过滤的spectra文件
    """
    in_f = open(pfind3_path, 'r')
    lines = in_f.readlines()
    in_f.close()

    psm_ls = []

    for i in range(1, len(lines)):
        contents = lines[i].split('\t')
        title = contents[0].strip()
        scan = int(contents[1])
        exp_mh = float(contents[2])
        charge = int(contents[3])
        qvalue = float(contents[4])

        seq = contents[5].strip()
        ms = contents[10].strip().split(';')
        mods2 = {}
        for m in ms:
            if m == '':
                continue
            pos, name = m.split(',')
            pos = max(0, int(pos)-1)  # 转换，修饰的下标从0开始，如果是N端修饰，则本身是0，不能出现负数
            name = name.strip()
            mods2[pos] = name

        psm_ls.append([title, scan, charge, exp_mh, seq, mods2])

    return psm_ls


# pfind_filepath = r""
# psm_ls = load_pfind3_filtered(pfind_filepath)


def read_plink_filtered_psms(plink_filtered_path):
    """
    读取plink过滤后的csm.spectra结果
    """
    vplink_psm = []  # title, scan, charge, exp_mh, seq1, mods1, linksite1, seq2, mods2, linksite2
    in_f = open(plink_filtered_path, 'r')
    lines = in_f.readlines()
    in_f.close()
    for i in range(1, len(lines)):
        line = lines[i].strip()
        pass
    pass


def is_mod_valid(mods, good_mods):
    """
    判断mods是否是被当前流程接受，接受返回True，不接受返回False
    """
    for msite, mname in mods.items():
        if mname not in good_mods:
            return False

    return True



"""
下面的代码不属于pepmass_util，属于crosslink_site，是我用所里电脑远程的时候，觉得有点卡，就在这里写了。
切记切记，之后把这里代码转移之后删掉
"""

def get_match_pos(mb_ints, my_ints, is_non_cleavable):
    match_pos = 0
    # cleavable, DSSO, DSBU
    if not is_non_cleavable:
        all_pos = len(mb_ints[0][0])
        mpos_ls = [0] * all_pos

        for ls_ls in mb_ints:
            for ls in ls_ls:
                for i in range(0, all_pos):
                    if mpos_ls[i] == 1:
                        continue
                    if ls[i] > 0:
                        mpos_ls[i] = 1

        for ls_ls in my_ints:
            for ls in ls_ls:
                for i in range(0, all_pos):
                    if mpos_ls[i] == 1:
                        continue
                    if ls[i] > 0:
                        mpos_ls[i] = 1

        match_pos = sum([1 if a == 1 else 0 for a in mpos_ls])
    # non cleavable, DSS, BS3...
    else:
        pass

    return match_pos





























