from typing import List, Dict, Tuple
import os
import struct
import numpy as np

PROTON_MASS = 1.00727647
NEUTRON_MASS = 1.003355


class Peak:
    def __init__(self, mz, intensity):
        self.mz = mz
        self.intensity = intensity  # 原始强度
        self.mono_intensity_add = 0.0  # 如果这个peak是mono，那么在mono_intensity_add中记录cluster的所有peak的intensity之和；如果不是，赋值为原始强度
        self.isotope_intensity_max = 0.0  # 如果这个peak是isotope cluster中的mono，那么赋值为isotope cluster中的最大值；如果不是，赋值为原始强度
        self.annotation = PeakAnnotation()  # 每个峰都有自己的注释对象


class PeakAnnotation:
    def __init__(self):
        self.is_matched = False  # 是否匹配到了特定的身份
        self.matched_identity = None  # 匹配到的身份, 为当前peak在当前谱图中的match_ion_ls中的索引。
        self.is_isotope = False  # 是否是同位素峰
        self.is_mono = False  # 是否是单体（Monoisotopic）峰
        self.charge = None  # 默认peak是未知价态的，当能够判断同位素价态时，赋给charge
        self.cluster_len = None
        self.priority = None  # 当前匹配的优先级

    def annotate_matched(self, identity: List, priority: List):
        """注释匹配的身份"""
        self.is_matched = True
        self.matched_identity = identity
        self.priority = priority

    def has_anno(self):
        return True if self.matched_identity else False

    def has_multiple_anno(self):
        """self.matched_identity存在，并且长度大于1。
        :return:
        """
        return True if self.matched_identity and len(self.matched_identity) > 1 else False

    def delete_matched(self):
        """ 将所有peak的is_matched重置成False，matched_identity重置成None。
        :return:
        """
        self.is_matched = False
        self.matched_identity = None

    def annotate_isotope(self, charge, cluster_len, is_mono=False):
        """标记为同位素峰，可选标记为单体峰"""
        self.is_isotope = True
        self.is_mono = is_mono
        self.charge = charge
        self.cluster_len = cluster_len

    def deannotate_isotope(self):
        self.is_isotope = False
        self.is_mono = False
        self.charge = None
        self.cluster_len = None


class IsotopeCluster:
    def __init__(self, peaks: List[Peak], charge: int = -1):
        self.peaks = peaks
        self.charge = charge  # 如果一个peak不属于任何isotope cluster，那么就将charge记为-1
        self.intensity = self.get_isotope_cluster_intensity()

    def get_isotope_cluster_intensity(self):
        """计算当前这个isotope cluster的intensity，为所有peak的intensity之和
        :return:
        """
        return sum([p.intensity for p in self.peaks])


class Tolerance:
    def __init__(self, tolerance_unit: str, tolerance: float) -> None:
        self._tolerance_unit = tolerance_unit
        self._tolerance = tolerance

    @property
    def tolerance_unit(self) -> str:
        return self._tolerance_unit

    @tolerance_unit.setter
    def tolerance_unit(self, value) -> None:
        self._tolerance_unit = value

    @property
    def tolerance(self) -> float:
        return self._tolerance

    @tolerance.setter
    def tolerance(self, value) -> None:
        self._tolerance = value

    def get_lower_upper_m(self, m) -> Tuple[float, float]:
        lower_m, upper_m = 0.0, 0.0
        if self.tolerance_unit == 'ppm':
            # relative tolerance
            lower_m, upper_m = m - m * self.tolerance * 1e-6, m + m * self.tolerance * 1e-6

        elif self.tolerance_unit == 'Da':
            # absolute tolerance
            lower_m, upper_m = m - self.tolerance, m + self.tolerance

        return lower_m, upper_m

    def is_m1_m2_in_tolerance(self, m1: float, m2: float) -> bool:
        is_in_tolerance = False

        if self.tolerance_unit == 'ppm':
            if abs(( m1 - m2 ) / m2) * 1e6 < self.tolerance:
                is_in_tolerance = True
        else:
            if abs(m1 - m2) < self.tolerance:
                is_in_tolerance = False

        return is_in_tolerance

    @staticmethod
    def is_m_in_base_tolerance(m: float, base: float, tolerance_unit: str, tolerance: float) -> bool:
        """

        :param m:
        :param base:
        :param tolerance_unit: str, ppm or Da
        :param tolerance:
        :return:
        """
        is_in_tolerance = False

        if tolerance_unit == 'ppm':
            if abs((m - base) / base) * 1e6 < tolerance:
                is_in_tolerance = True
        elif tolerance_unit == 'Da':
            if abs(m - base) < tolerance:
                is_in_tolerance = True

        return is_in_tolerance


class IsotopePatternDetector:

    def __init__(self):
        self._max_mono2first_peakratio = 8  # todo: check rna isotope pattern
        self._min_mono2first_peakratio = 0.5  # todo: statistic more data, and set a properer value

    @property
    def max_mono2first_peakratio(self) -> float:
        return self._max_mono2first_peakratio

    @max_mono2first_peakratio.setter
    def max_mono2first_peakratio(self, value) -> None:
        self._max_mono2first_peakratio = value

    @property
    def min_mono2first_peakratio(self) -> float:
        return self._min_mono2first_peakratio

    @min_mono2first_peakratio.setter
    def min_mono2first_peakratio(self, value) -> None:
        self._min_mono2first_peakratio = value

    @classmethod
    def detect_isotope_clusters(cls, peaks: List[Peak], max_charge: int, NA_len: int=0, tolerance_unit: str='ppm',
                                tolerance: float=20) -> None:
        """
        detect isotope clusters in a Spectrum
        :param max_charge: charge of precursor charge, charge of isotope cluster do not exceed max charge
        :return:
        """
        # peaks = spectrum.peaks
        intensity_limit = max([p.intensity for p in peaks]) * 0.01
        peak_count = len(peaks)

        # Check each peak to see if it's the start of an isotopic cluster
        i = 0
        while i < peak_count - 1:
            # # 只考虑强度大于等于1%的peak
            # if peaks[i].intensity >= intensity_limit:
            # Only consider peaks that have no more than a distance of NEUTRON_MASS
            if Tolerance.is_m_in_base_tolerance(peaks[i + 1].mz, peaks[i].mz, 'Da',
                                                NEUTRON_MASS + 20 * NEUTRON_MASS / 1e6):

                # check for each charge
                for charge in range(1, max_charge + 1):
                    diff = NEUTRON_MASS / charge
                    cur_peak, next_peak = peaks[i], peaks[i + 1]

                    # 此时不考虑intensity约束, 只考虑mz约束
                    if Tolerance.is_m_in_base_tolerance(cur_peak.mz + diff, next_peak.mz, 'ppm', 20):
                        mono_id, end_id, cluster_len = i, i + 1, 2
                        # find after
                        j = i + 1
                        while j < list(range(peak_count - 1))[-1]:
                            cur_peak, next_peak = peaks[j], peaks[j + 1]
                            if Tolerance.is_m_in_base_tolerance(cur_peak.mz + diff, next_peak.mz, 'ppm', 20):
                                j += 1
                                cluster_len += 1
                            else:
                                end_id = j
                                i = j+1
                                break

                        # find before
                        if mono_id >= 1:
                            prev_peak, cur_mono_peak = peaks[mono_id - 1], peaks[mono_id]
                            if Tolerance.is_m_in_base_tolerance(prev_peak.mz + diff, cur_mono_peak.mz, 'ppm', 20):
                                j = mono_id - 1
                                mono_id -= 1
                                cluster_len += 1
                                while j - 1 >= 0:
                                    cur_mono_peak, prev_peak = peaks[j], peaks[j - 1]
                                    if Tolerance.is_m_in_base_tolerance(prev_peak.mz + diff, cur_mono_peak.mz, 'ppm',
                                                                        20):
                                        j -= 1
                                        cluster_len += 1
                                    else:
                                        mono_id = j
                                        break

                        # label peaks
                        for k in range(mono_id, end_id + 1):
                            peaks[k].annotation.annotate_isotope(charge=charge, cluster_len=cluster_len)
                        peaks[mono_id].annotation.is_mono = True
                        continue
            i += 1



    @classmethod
    def is_isotope_pattern(cls, data, n):
        """
        :param data: 由一个isotopeCluster转换来的data: 格式为：[(100.1, 200), (100.2, 300), (100.3, 250), (100.4, 150)]
        :param n: int, n代表第n根峰最高
        :return:
        """
        # 将输入数据转换为NumPy数组，方便处理
        data_array = np.array(data)
        intensities = data_array[:, 1]

        # 检查第n个值是否最大
        if intensities[n] != np.max(intensities):
            return False

        # 检查左侧是否逐渐减小并符合紧挨着n的左边一根的强度大于n的强度的1/8向下取整的值。
        if n > 0:
            if not all(intensities[i] < intensities[i + 1] for i in range(n - 1)):
                return False
            # 检查左侧特定条件
            if intensities[n - 1] < np.floor(intensities[n] / 8):
                return False

        # 检查右侧是否逐渐减小并符合紧挨着n的右边一根的强度大于n的强度的1/8向下取整的值。
        if n < len(intensities) - 1:
            if not all(intensities[i] > intensities[i + 1] for i in range(n, len(intensities) - 1)):
                return False
            # 检查右侧特定条件
            if intensities[n + 1] < np.floor(intensities[n] / 8):
                return False

        return True

    @classmethod
    def get_isotope_clusters(cls, peaks: List[Peak], alln=None):
        """
        :param peaks:
        :param alln: List, 接受isotope pattern中，第n根peak的强度最高。n从0开始计数
        :return:
        """
        if alln is None:
            # 对于核酸的MS2数据，默认可以出现第3根最高的isotope pattern，能够覆盖oligo_len<=21的NA
            alln = [0, 1, 2, 3]

        clusters = []
        i = 0
        # check peaks
        while i < len(peaks):
            peak = peaks[i]
            if peak.annotation.is_mono:
                cluster_len = peak.annotation.cluster_len
                new_cluster = IsotopeCluster(peaks[i: i+cluster_len], charge=peak.annotation.charge)
                data = [(p.mz, p.intensity) for p in new_cluster.peaks]

                # check if new_cluster is isotope pattern
                is_isotope = False
                for n in alln:
                    # is isotope pattern
                    if n < cluster_len:
                        if IsotopePatternDetector.is_isotope_pattern(data, n):
                            is_isotope = True
                            clusters.append(new_cluster)
                            break
                    else:
                        continue

                # is not isotope pattern
                if not is_isotope:
                    for k in range(i, i + cluster_len):
                        # print("delete")
                        peaks[k].annotation.deannotate_isotope()

                i += cluster_len

            i += 1

        return clusters


    # def detect_isotope_clusters(self, spectrum: Spectrum, max_charge: int, NA_len: int, tolerance_unit:str, tolerance:float) -> None:
    #     """
    #     detect isotope clusters in a Spectrum
    #     :param max_charge: charge of precursor charge, charge of isotope cluster do not exceed max charge
    #     :return:
    #     """
    #     peaks = spectrum.peaks
    #     peak_count = len(peaks)
    #
    #     # Check each peak to see if it's the start of an isotopic cluster
    #     for i in range(peak_count-1):
    #         if peaks[i].has_annotation("isotope"):
    #             continue
    #
    #         # Only consider peaks that have no more than a distance of NEUTRON_MASS
    #         if Tolerance.is_m_in_base_tolerance(peaks[i+1].mz, peaks[i].mz, 'Da', NEUTRON_MASS+20*NEUTRON_MASS/1e6):
    #
    #             # check for each charge
    #             for charge in range(1, max_charge + 1):
    #                 peak_ls = []
    #                 peak_ls.append(peaks[i])
    #
    #                 itc = IsotopeCluster(charge, spectrum.ion_mode)
    #                 itc.add_peak(peaks[i])
    #                 diff = NEUTRON_MASS / charge
    #                 cur_peak, next_peak = peaks[i], peaks[i+1]
    #
    #                 # 此时不考虑intensity约束
    #                 if Tolerance.is_m_in_base_tolerance(cur_peak.mz+diff, next_peak.mz, 'ppm', 20):
    #                     j = i + 1
    #                     itc.add_peak(peaks[j])
    #                     while j < list(range(peak_count-1))[-1]:
    #                         cur_peak, next_peak = peaks[j], peaks[j+1]
    #                         if Tolerance.is_m_in_base_tolerance(cur_peak.mz+diff, next_peak.mz, 'ppm', 20):
    #                             j += 1
    #                             itc.add_peak(peaks[j])
    #                             # itc.charge = charge
    #                         else:
    #                             i = j
    #                             break
    #
    #                     # Maybe some precious peaks were masked by a precious cluster
    #                     prev_idx = peaks.index(itc.get_peak(0)) - 1
    #                     prev_peak, cur_mono_peak = peaks[prev_idx], itc.get_peak(0)
    #                     if Tolerance.is_m_in_base_tolerance(prev_peak.mz+diff, cur_mono_peak.mz, 'ppm', 20):
    #                         j = prev_idx
    #                         itc.insert_peak(0, peaks[prev_idx])
    #                         while j < list(range(peak_count-1))[-1]:
    #                             cur_mono_peak, prev_peak = peaks[j], peaks[j-1]
    #                             if Tolerance.is_m_in_base_tolerance(prev_peak.mz+diff, cur_mono_peak.mz, 'ppm', 20):
    #                                 j -= 1
    #                                 itc.insert_peak(0, prev_peak)
    #                             else:
    #                                 break
    #
    #                     spectrum.add_isotope_cluster(itc)
    #
    #                     # annotate peaks in itc 1, which means 'isotope'
    #                     for a in itc.get_peaks():
    #                         peaks[peaks.index(a)].isotope_anno = 1
    #                         spectrum.peaks[peaks.index(a)].isotope_anno = 1
    #         else:
    #             itc = IsotopeCluster(charge=-1)
    #             itc.peaks.append(peaks[i])


class LossType:
    def __init__(self, seq_type=None, ion_mode=None, loss_name=None, loss_neutral_formula=None, loss_charge=0, loss_num=0, loss_ion_mass=0.0):
        self.seq_type = seq_type  # 序列类型，例如 RNA/DNA
        self.ion_mode = ion_mode  # 离子模式，例如 '+' 或 '-'
        self.loss_name = loss_name  # 损失名称，例如 'H2O'
        self.loss_neutral_formula = loss_neutral_formula  # 损失的中性分子式，例如 'H2O'
        self.loss_charge = loss_charge  # 损失的电荷数
        self.loss_num = loss_num  # 损失的数量
        self.loss_ion_mass = loss_ion_mass  # 损失的离子质量

    def generate_loss_str(self):
        s = ""
        name, charge, num = self.loss_name, self.loss_charge, self.loss_num
        loss_str = f"{''.join([MatchIdentity.format_pos_to_subscript(s) if s.isdigit() else s for s in name])}"
        if charge != 0:  # 如果有电荷信息
            loss_str += MatchIdentity.format_charge_to_superscript(charge, self.ion_mode)
        if num > 1:
            s += f"-{num}{loss_str}"
        else:
            s += f"-{loss_str}"
        return s


class MatchIdentity:
    # 定义主类型
    MAIN_TYPES = {'a', 'a-B', 'b', 'c', 'd', 'w', 'x', 'y', 'z', 'cy', 'ax', 'ay', 'az', 'dy', 'by', 'cw', 'cx', 'dw',
                  'M', 'B'}
    SEQUENCING_TYPES = {'a', 'a-B', 'b', 'c', 'd', 'w', 'x', 'y', 'z'}
    INTERNAL_TYPES = {'cy', 'ax', 'ay', 'az', 'dy', 'by', 'cw', 'cx', 'dw'}
    PARENT_TYPES = {'M'}
    LOW_MZ_RANGE_TYPES = {'A', 'U', 'C', 'G', 'a1-B', 'b1-B', 'c1-B', 'd1-B', 'PO3', 'H2PO4', 'HP2O6'}
    # 定义可能的loss类型
    LOSS_TYPES = {'H2O', 'NH3', 'A', 'U', 'C', 'G', 'T', 'H3PO4', 'HPO3', 'HNCO', 'CNO'}  # 示例，您可以根据需要添加更多
    ION_TYPES = {'low_mz_range_peaks', 'parent_peaks', 'sequencing_ions', 'internal_ions', 'charge_reduced_peaks'}
    def __init__(self, ion_mode, iontype, mainname, main_neutral_formula=None,
                 seq_type=None, main_neutral_mass=None,
                 maincharge=None, mainsid=None, maineid=None, losstypes=None):
        self.ion_mode = ion_mode  # '+' or '-'
        self.iontype = iontype
        self.mainname = mainname
        self.main_neutral_formula = main_neutral_formula
        self.seq_type = seq_type
        self.main_neutral_mass = main_neutral_mass
        self.maincharge = maincharge
        self.mainsid = mainsid  # start id from oriseq
        self.maineid = maineid  # end id from oriseq
        self.seqion_seqid = None  # c1, c2, c3
        self.losstypes = losstypes if losstypes is not None else []  # losstype = [LossType]

    def is_prime5_ion(self):
        # 示例判断方法，您可以根据实际情况调整
        return self.mainsid == 0

    def is_prime3_ion(self):
        # 示例判断方法，您可以根据实际情况调整
        return self.maineid == 0  # 假设如果maineid为0则为3'末端离子

    def is_sequencing_ion(self):
        # 根据您的定义，添加判断是否为sequencing ion的逻辑
        return self.iontype == 'sequencing_ions'

    def is_internal_peak(self):
        # 添加逻辑以判断是否为internal peak
        return self.iontype == 'internal_ions'

    def is_parent_peak(self):
        # 添加逻辑以判断是否为parent peak
        return self.iontype == 'parent_peaks'

    def is_low_mz_range_peak(self):
        # 添加逻辑以判断是否为base loss peak
        return self.iontype == 'low_mz_range_peaks'

    def is_charge_reduced_peak(self):
        return self.iontype == 'charge_reduced_peaks'

    def get_final_charge(self):
        return self.maincharge - sum([l.loss_num * l.loss_charge for l in self.losstypes])

    def get_ion_mz(self):
        proton_mass = PROTON_MASS
        if self.ion_mode == '-':
            proton_mass = -PROTON_MASS
        m = self.main_neutral_mass + self.maincharge * proton_mass
        m += sum([l.loss_ion_mass for l in self.losstypes])
        z = self.get_final_charge()
        return m/z

    @classmethod
    def format_pos_to_subscript(cls, pos):
        subscript_map = {'0': '₀', '1': '₁', '2': '₂', '3': '₃', '4': '₄',
                         '5': '₅', '6': '₆', '7': '₇', '8': '₈', '9': '₉',
                         '+': '₊', '-': '₋'}
        return ''.join(subscript_map.get(char, char) for char in str(pos))

    @classmethod
    def format_charge_to_superscript(cls, charge, ion_mode):

        superscript_map = {'0': '⁰', '1': '¹', '2': '²', '3': '³', '4': '⁴',
                           '5': '⁵', '6': '⁶', '7': '⁷', '8': '⁸', '9': '⁹',
                           '+': '⁺', '-': '⁻'}

        return ''.join(superscript_map.get(char, char) for char in str(charge)+ion_mode)

    @classmethod
    def convert_to_subscripts(cls, s):
        """
        这个方法并不好用
        :param s:
        :return:
        """
        result = ''
        for c in s:
            if c.isdigit():
                result += '_' + c
            else:
                result += c
        return result

    def generate_match_str(self):
        # 根据匹配信息生成字符串
        match_str = ''
        if self.is_sequencing_ion():
            seqid = 0
            if self.maineid >= self.mainsid:
                seqid = self.maineid - self.mainsid + 1
            elif self.mainsid > self.maineid:
                seqid = self.mainsid - self.maineid + 1

            if self.mainname != 'a-B':
                match_str += self.mainname + f"{MatchIdentity.format_pos_to_subscript(self.maineid)}"
            else:
                match_str += "[" + self.mainname.split('-')[0] + \
                             f"{MatchIdentity.format_pos_to_subscript(self.maineid)}-" + \
                             self.mainname.split('-')[1] + "]"
        elif self.is_internal_peak():
            match_str += "i"
            # match_str += self.mainname + f"{MatchIdentity.format_pos_to_subscript(self.mainsid)}_{MatchIdentity.format_pos_to_subscript(self.maineid)}"
        elif self.is_parent_peak():
            match_str += 'M'
        elif self.is_low_mz_range_peak():
            match_str += f"{''.join([MatchIdentity.format_pos_to_subscript(s) if s.isdigit() else s for s in self.mainname])}"
        elif self.is_charge_reduced_peak():
            match_str += f"{self.mainname}"

        if self.maincharge:
            # 将电荷数目变成上标
            charge_str = MatchIdentity.format_charge_to_superscript(self.maincharge, self.ion_mode)
            match_str += charge_str  # 这里不再需要加正负号，因为已经在format_charge_to_superscript函数中处理
        if self.losstypes:
            # 添加loss信息
            for loss in self.losstypes:
                name, charge, num = loss.loss_name, loss.loss_charge, loss.loss_num
                loss_str = f"{''.join([MatchIdentity.format_pos_to_subscript(s) if s.isdigit() else s for s in name])}"
                if charge != 0:  # 如果有电荷信息
                    loss_str += MatchIdentity.format_charge_to_superscript(charge, self.ion_mode)
                if num > 1:
                    match_str += f"-{num}{loss_str}"
                else:
                    match_str += f"-{loss_str}"
            fcharge = self.maincharge
            for loss in self.losstypes:
                c, num = loss.loss_charge, loss.loss_num
                if c != 0:
                    fcharge -= c * num
            if fcharge == self.maincharge:
                match_str = f"{match_str}"
            else:
                match_str = f"[{match_str}]{MatchIdentity.format_charge_to_superscript(fcharge, self.ion_mode)}"
        return match_str

# # test
# losses = [LossType(lossname='CNO', loss_charge=1, loss_num=2)]
# match_identity = MatchIdentity(ion_mode='-', iontype='internal_ions', mainname='y', maincharge=3,
#                                mainsid=1, maineid=8,
#                                losstypes=losses)
# print(match_identity.generate_match_str())
#
# exit(0)


class Spectrum:
    def __init__(self, filename_wtext, scan, ion_mode, scan_mode, base_peak_mz, base_peak_intensity, tic,
                 lowest_observed_mz, highest_observed_mz, spec_title, spec_filter, rt_in_seconds,
                 ion_injection_time,
                 scan_window_lower_limit, scan_window_upper_limit, peaks: List[Peak]):
        self.filename_wtext = filename_wtext
        self.scan = scan
        self.ion_mode = ion_mode  # + or -
        self.scan_mode = scan_mode  # 0是profile，1是centroid
        self.base_peak_mz = base_peak_mz
        self.base_peak_intensity = base_peak_intensity
        self.TIC = tic
        self.rt_in_seconds = rt_in_seconds
        self.lowest_observed_mz = lowest_observed_mz
        self.highest_observed_mz = highest_observed_mz
        self.spec_title = spec_title
        self.spec_filter = spec_filter
        self.ion_injection_time = ion_injection_time
        self.scan_window_lower_limit = scan_window_lower_limit
        self.scan_window_upper_limit = scan_window_upper_limit
        self.peaks = peaks  # before deisotope, original peaks
        self.is_deisotope = False  # for judge is the MS2 is deisotoped.

    #
    # def calculate_ab_ion_intensity_ratio(self, spectrum: Spectrum, mid):
    #     # 初始化总强度和匹配 'a-B' 的离子的强度总和
    #     total_intensity = 0
    #     ab_intensity = 0
    #
    #     # 遍历Spectrum中的所有Peak
    #     for peak in spectrum.peaks:
    #         total_intensity += peak.intensity  # 累加总强度
    #         # 检查该Peak的注释是否为 'a-B'
    #         if peak.annotation.is_matched and peak.annotation.matched_identity == mid:
    #             ab_intensity += peak.intensity  # 累加匹配 'a-B' 的离子强度
    #
    #     # 计算占比
    #     ratio = ab_intensity / total_intensity if total_intensity > 0 else 0  # 避免除以零
    #
    #     return ratio

    @classmethod
    def get_isotope_peaks(cls, peaks: List[Peak], max_charge):
        # 检测isotope peaks时，只考虑强度高于base peak intensity 1%的peak
        IsotopePatternDetector.detect_isotope_clusters(peaks, max_charge=max_charge)
        iso_clusters = IsotopePatternDetector.get_isotope_clusters(peaks)
        # new_peaks = [p for p in peaks if (not p.annotation.is_isotope) or (p.annotation.is_isotope and p.annotation.is_mono)]
        # new_peaks = [Peak(cluster.peaks[0].mz, cluster.intensity) for cluster in iso_clusters]
        # k = 0
        # print(len(iso_clusters))
        # # print(len(peaks))
        # for c in iso_clusters:
        #     print([(p.mz, p.intensity, p.annotation.charge) for p in c.peaks])
        # print(sum([1 for tp in peaks if tp.annotation.is_isotope and tp.annotation.is_mono]))
        for i, p in enumerate(peaks):
            if p.annotation.is_isotope and p.annotation.is_mono:
                cluster_len = p.annotation.cluster_len
                p.mono_intensity_add = sum([peaks[m].intensity for m in range(i, i+cluster_len)])
                p.isotope_intensity_max = max([peaks[m].intensity for m in range(i, i+cluster_len)])
            elif p.annotation.is_isotope and not p.annotation.is_mono:
                p.mono_intensity_add = p.intensity
                p.isotope_intensity_max = p.intensity
            elif not p.annotation.is_isotope:
                p.mono_intensity_add = p.intensity
                p.isotope_intensity_max = p.intensity

    @classmethod
    def delete_isotope_label(cls, peaks: List[Peak]):
        """将传入的peaks的isotope状态取消，将所有peak的is_isotope和is_mono全部都设置成False
        :param peaks: 需要处理的peaks
        :return:
        """
        for p in peaks:
            p.annotation.is_isotope = False
            p.annotation.is_mono = False
            p.mono_intensity_add = p.intensity
            p.isotope_intensity_max = p.intensity

    def convert_spectrum_to_binary(self):
        """
        Convert a Spectrum or MS2Spectrum to binary format.
        """
        binary_data = struct.pack('Ixxxx', self.scan)
        binary_data += self.ion_mode.encode('utf-8') + b'\0'*7  # Ensure fixed size by adding null terminator
        binary_data += struct.pack('Ixxxx', self.scan_mode)  # scan_mode is an integer
        binary_data += struct.pack('dd', self.base_peak_mz, self.base_peak_intensity)
        binary_data += struct.pack('d', self.TIC)
        binary_data += struct.pack('dd', self.lowest_observed_mz, self.highest_observed_mz)
        binary_data += struct.pack('d', self.rt_in_seconds)
        binary_data += struct.pack('d', self.ion_injection_time)
        binary_data += struct.pack('dd', self.scan_window_lower_limit, self.scan_window_upper_limit)

        # If spectrum is an instance of MS2Spectrum, pack its additional attributes
        if isinstance(self, MS2Spectrum):
            binary_data += struct.pack('dd', self.isolation_window_target_mz,
                                       self.isolation_window_lower_offset)
            binary_data += struct.pack('dd', self.isolation_window_upper_offset, self.prec_mz)
            binary_data += struct.pack('d', self.prec_intensity)
            binary_data += struct.pack('Ixxxx', self.prec_scan)
            binary_data += struct.pack('Ixxxx', self.prec_c)  # precursor charge is an integer
            binary_data += self.activation_method1.encode('utf-8') + b'\0' * (8 - len(self.activation_method1))
            binary_data += struct.pack('d', self.activation_energy1)
            binary_data += self.activation_method2.encode('utf-8') + b'\0' * (8 - len(self.activation_method2))
            binary_data += struct.pack('d', self.activation_energy2)

        binary_data += struct.pack('Ixxxx', len(self.peaks))  # Number of peaks

        for peak in self.peaks:
            binary_data += struct.pack('dd', peak.mz, peak.intensity)

        return binary_data

    @classmethod
    def parse_binary_spectrum(cls, binary_data: bytes, filepath, spec_level):
        # Read the basic spectrum information
        base_format = 'Ixxxx 8s Ixxxx d d d d d d d d d'
        base_size = struct.calcsize(base_format)
        unpacked_data = struct.unpack(base_format, binary_data[:base_size])

        scan = unpacked_data[0]
        ion_mode = unpacked_data[1].decode('utf-8').rstrip('\x00')  # Remove the null terminator
        scan_mode = unpacked_data[2]
        base_peak_mz, base_peak_intensity = unpacked_data[3:5]
        TIC = unpacked_data[5]
        lowest_observed_mz, highest_observed_mz = unpacked_data[6:8]
        rt_in_seconds = unpacked_data[8]
        ion_injection_time = unpacked_data[9]
        scan_window_lower_limit, scan_window_upper_limit = unpacked_data[10:12]
        # print(f"scan:{scan},ion_mode:{ion_mode},scan_mode:{scan_mode},base_peak_mz:{base_peak_mz},"
        #       f"base_peak_intensity:{base_peak_intensity},TIC:{TIC},lowest_observed_mz:{lowest_observed_mz},"
        #       f"highest_observed_mz:{highest_observed_mz},rt_in_seconds:{rt_in_seconds},"
        #       f"ion_injection_time:{ion_injection_time},scan_window_lower_limit:{scan_window_lower_limit},"
        #       f"scan_window_upper_limit:{scan_window_upper_limit}")
        offset = base_size
        # Check if it's MS2 spectrum based on remaining length
        if spec_level == 2:
            ms2_format = 'd d d d d Ixxxx Ixxxx 8s d 8s d'
            ms2_size = struct.calcsize(ms2_format)
            ms2_data = struct.unpack(ms2_format, binary_data[offset:offset + ms2_size])
            isolation_window_target_mz, isolation_window_lower_offset = ms2_data[:2]
            isolation_window_upper_offset, prec_mz = ms2_data[2:4]
            prec_intensity = ms2_data[4]
            prec_scan = ms2_data[5]
            prec_c = ms2_data[6]
            # print(f"isolation_window_target_mz: {isolation_window_target_mz}, "
            #       f"isolation_window_lower_offset: {isolation_window_lower_offset},"
            #       f"prec_intensity: {prec_intensity},prec_scan:{prec_scan},prec_c:{prec_c}")
            activation_method1 = ms2_data[7].rstrip(b'\x00').decode('utf-8')
            activation_energy1 = ms2_data[8]
            activation_method2 = ms2_data[9].rstrip(b'\x00').decode('utf-8')
            activation_energy2 = ms2_data[10]

            offset += ms2_size

        # Read the peaks
        (num_peaks,) = struct.unpack('Ixxxx', binary_data[offset:offset + 8])
        # print(num_peaks)
        offset += 8
        peaks_format = ''.join(['dd' for _ in range(num_peaks)])
        peaks_data = struct.unpack(peaks_format, binary_data[offset:])

        peaks = [Peak(mz, intensity) for mz, intensity in zip(peaks_data[::2], peaks_data[1::2])]

        filename_wtext = os.path.splitext(os.path.basename(filepath))[0]
        if spec_level == 2:
            ms2_title_filter = f""
            ms2_title_filter += f"{round(prec_mz, 4)}@{activation_method1}{round(activation_energy1, 2)}"
            if activation_method2:
                ms2_title_filter += f" {round(prec_mz, 4)}@{activation_method2}{round(activation_energy2, 2)}"
            ms2_title_filter += f" [{round(scan_window_lower_limit, 4)}-{round(scan_window_upper_limit, 4)}]"
            spec_title = f"{filename_wtext}.{scan}.{scan}.{prec_c}"
            return MS2Spectrum(isolation_window_target_mz=isolation_window_target_mz,
                               isolation_window_lower_offset=isolation_window_lower_offset,
                               isolation_window_upper_offset=isolation_window_upper_offset,
                               prec_scan=prec_scan, prec_mz=prec_mz,
                               prec_intensity=prec_intensity, prec_c=prec_c,
                               activation=[(activation_method1, activation_energy1), (activation_method2, activation_energy2)],
                               filename_wtext=filename_wtext, scan=scan, ion_mode=ion_mode, scan_mode=scan_mode,
                               base_peak_mz=base_peak_mz, base_peak_intensity=base_peak_intensity,
                               tic=TIC, lowest_observed_mz=lowest_observed_mz,
                               highest_observed_mz=highest_observed_mz, spec_title=spec_title, spec_filter=ms2_title_filter,
                               rt_in_seconds=rt_in_seconds, ion_injection_time=ion_injection_time,
                               scan_window_lower_limit=scan_window_lower_limit,
                               scan_window_upper_limit=scan_window_upper_limit,
                               peaks=peaks)
        else:
            spec_title = f"{filename_wtext}.{scan}.{scan}"
            return MS1Spectrum(filename_wtext=filename_wtext, scan=scan, ion_mode=ion_mode, scan_mode=scan_mode,
                               base_peak_mz=base_peak_mz, base_peak_intensity=base_peak_intensity,
                               tic=TIC, lowest_observed_mz=lowest_observed_mz,
                               highest_observed_mz=highest_observed_mz, spec_title=spec_title, spec_filter='',
                               rt_in_seconds=rt_in_seconds, ion_injection_time=ion_injection_time,
                               scan_window_lower_limit=scan_window_lower_limit,
                               scan_window_upper_limit=scan_window_upper_limit,
                               peaks=peaks)


class MS1Spectrum(Spectrum):
    def __init__(self,  *args, **kwargs):
        super().__init__(*args, **kwargs)


class MS2Spectrum(Spectrum):
    def __init__(self, isolation_window_target_mz, isolation_window_lower_offset,
                 isolation_window_upper_offset, prec_scan, prec_mz, prec_intensity, prec_c,
                 activation:List[Tuple[str, float]], *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.isolation_window_target_mz = isolation_window_target_mz
        self.isolation_window_lower_offset = isolation_window_lower_offset
        self.isolation_window_upper_offset = isolation_window_upper_offset
        self.prec_scan = prec_scan
        self.prec_mz = prec_mz
        self.prec_intensity = prec_intensity
        self.prec_c = prec_c
        self.activation_method1 = ""
        self.activation_energy1 = 0
        self.activation_method2 = ""
        self.activation_energy2 = 0
        self.__get_activation(activation)

    def __get_activation(self, activation: List[Tuple[str, float]]):
        if len(activation) > 2:
            raise ValueError(f"Activation list length ({len(activation)}) is too long.")
        elif len(activation) == 1:
            tmp1 = activation[0]
            self.activation_method1 = tmp1[0]
            self.activation_energy1 = tmp1[1]
        elif len(activation) == 2:
            tmp1 = activation[0]
            tmp2 = activation[1]
            self.activation_method1 = tmp1[0]
            self.activation_energy1 = tmp1[1]
            self.activation_method2 = tmp2[0]
            self.activation_energy2 = tmp2[1]


class ChromaPeak:
    def __init__(self, time, intensity, ms_level):
        self.time = time  # in minutes
        self.intensity = intensity
        self.ms_level = ms_level  # 1: MS1, 2: MS2, 3: MS3,...


class Chromatography:
    def __init__(self, chroma_peaks:List[ChromaPeak], filepath,
                 description=''):
        self.chroma_peaks = chroma_peaks
        self.filepath_wtext = os.path.basename(filepath).split('.')[0]
        self.description = description

