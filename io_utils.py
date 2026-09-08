import os
import sys
import re
import numpy as np
import pandas as pd
from typing import List, Dict, Tuple
from tqdm import tqdm

import psutil
import time

from scripts.spectrum import Spectrum, Peak, Chromatography, ChromaPeak, MS2Spectrum, MS1Spectrum



def read_mgf(mgf_filepath) -> Dict:
    """
    Read .mgf file, and save spectra as mgf_dict
    mgf_dict = {
    title: {
        'metadata': {
            'title': str,
            'scan': int,
            'rt_in_seconds': float,
            'pep_mz': float,
            'pep_intensity': float,
            'charge': int,
            'ion_mode': str, '+' / '-'
            },
        'peaks': [(peak_mz, peak_intensity)]
        }
    }
    :return: None
    """
    mgf_dict = {}
    with open(mgf_filepath, 'r') as mgf_f:
        cur_spec = {}
        peaks = []
        for line in tqdm(mgf_f, desc=f"Reading MGF file: {mgf_filepath}..."):
            line = line.strip()
            if line.startswith("BEGIN IONS"):
                cur_spec = {}
                peaks = []
            elif line.startswith('END IONS'):
                if 'title' in cur_spec:
                    mgf_dict[cur_spec['title']] = {
                        'metadata': cur_spec,
                        'peaks': peaks,
                    }
            elif line.startswith("TITLE"):
                title = '='.join(line.split('=')[1:]).strip()
                cur_spec['title'] = title
                cur_spec['scan'] = int(title.split('.')[1])

                if title.find('identity') != -1:
                    scan = int(title.split('_')[-4].split('.')[-2])
                elif title.find('Mode') != -1 and title.find('@') != -1:
                    scan = int(title.split('_')[-3].split('.')[-2])
                elif title.find('File') != -1:
                    # TITLE=63_OH-CUAG-P_7dot5mMhexylamine50%ACN_CID.3.3.3 File:"63_OH-CUAG-P_7dot5mMhexylamine50%ACN_CID.raw", NativeID:"controllerType=0 controllerNumber=1 scan=3"
                    # TITLE=Z-R6_CCAAUG_5OH3OH_10pmol1ul_inH2O_neg_grad38B_hcdNCE20_1ul.2.2.1 File:"Z-R6_CCAAUG_5OH3OH_10pmol1ul_inH2O_neg_grad38B_hcdNCE20_1ul.raw", NativeID:"controllerType=0 controllerNumber=1 scan=2"
                    scan = int(title.split(' ')[0].split('.')[-2])
                else:
                    scan = int(title.split('.')[-2])

                cur_spec['scan'] = scan

                # Get collision_method and collision_energy in title if these info are included in title
                if title.find('@') != -1:
                    collision_info = re.findall('_([a-zA-Z]+)@([\d.]+)', title)[0]
                    if len(collision_info) == 2:
                        collision_method = collision_info[0]
                        collision_energy = float(collision_info[1])
                        cur_spec['collision_method'] = collision_method
                        cur_spec['collision_energy'] = collision_energy

            elif line.startswith('RTINSECONDS'):
                cur_spec['rt_in_seconds'] = float(line.split('=')[1].strip())
            elif line.startswith('PEPMASS'):
                if len(line.split(' ')) > 1:
                    cur_spec['pep_mz'] = float(line.split('=')[1].split()[0].strip())
                    cur_spec['pep_intensity'] = float(line.split('=')[1].split()[1].strip())
                else:
                    cur_spec['pep_mz'] = float(line.split('=')[1].strip())
            elif line.startswith('CHARGE'):
                if '+' in line:
                    cur_spec['charge'] = int(line.split('=')[1].strip().rstrip('+'))
                    cur_spec['ion_mode'] = '+'
                elif '-' in line:
                    cur_spec['charge'] = int(line.split('=')[1].strip().rstrip('-'))
                    cur_spec['ion_mode'] = '-'
            else:
                peak_data = line.split()
                if len(peak_data) == 2:
                    peak_mz, peak_intensity = float(peak_data[0]), float(peak_data[1])
                    peaks.append((peak_mz, peak_intensity))

    # sort peaks in intensity descending order
    # remove peaks with intensity less than 1% intensity of the highest intensity peak
    return mgf_dict


def read_ms2(self, ion_mode: str) -> Dict:
    """
    This method parses the MS2 file line by line and creates a list of Spectrum objects and return this list.

    :return:     ms2_dict = {
    title: {
        'metadata': {
            'title': str,
            'rt_in_seconds': float,
            'pep_mz': float,
            'pep_intensity': float,
            'charge': int,
            'ion_mode': str, '+' / '-'
            },
        'peaks': [(peak_mz, peak_intensity)]
        }
    }
    """
    spectra_ls = []
    ms2_dict = {}
    is_new_ms2 = False
    title, mz, charge, ion_mode, prec_intensity, rt = '', -1, -1, ion_mode, -1, -1
    with open(self.filepath, 'r') as ms2_f:
        peaks = []
        lines = ms2_f.readlines()
        for i, line in tqdm(enumerate(lines), desc=f"Reading MS2 file: {self.filepath}..."):
            line = line.strip()
            if line.startswith('S') and not is_new_ms2:
                scan = int(line.split('\t')[1])
                mz = float(line.split('\t')[3])
                is_new_ms2 = True
            elif line.startswith('S') and is_new_ms2:
                spec = Spectrum(title, mz, charge, ion_mode, prec_intensity, rt, peaks)
                spec.scan = scan
                spec.ion_ionjection_time = ion_injection_time
                spec.collision_method = collision_method
                spec.collision_energy = collision_energy
                spec.scan_range = scan_range
                spec.prec_scan = prec_scan
                spec.title = f"{os.path.basename(self.filepath).split('.')[0]}.{spec.scan}.{spec.scan}.{spec.prec_charge}"
                spectra_ls.append(spec)
                del spec
                peaks = []
                scan = int(line.split('\t')[1])
                mz = float(line.split('\t')[3])
                is_new_ms2 = True
            elif line.find("RetTime") != -1:
                rt = float(line.split('\t')[2])
            elif line.find("IonInjectionTime") != -1:
                ion_injection_time = float(line.split('\t')[2])
            elif line.find("Filter") != -1:
                tmp = line.split(' ')[-2]
                collision_energy = float(re.findall(r'([^a-z]+)', tmp.split('@')[1])[0])
                collision_method = re.findall(r'([a-z]+)', tmp.split('@')[1])[0]
                tmp = line.split(' ')[-1]
                scan_ranges = re.findall(r"([\d.]+)", tmp)
                lower_limit = float(scan_ranges[0])
                upper_limit = float(scan_ranges[1])
                scan_range = [lower_limit, upper_limit]
            elif line.find('PrecursorScan') != -1:
                prec_scan = int(line.split('\t')[2])
            elif line.startswith('Z'):
                charge = int(line.split('\t')[1])
            elif line[0].isdigit():
                mz = float(line.split(' ')[0])
                intensity = float(line.split(' ')[1])
                peak = Peak(mz, intensity)
                peaks.append(peak)

        # the last spectrum
        if peaks:
            spec = Spectrum(title, mz, charge, ion_mode, prec_intensity, rt, peaks)
            spec.scan = scan
            spec.ion_ionjection_time = ion_injection_time
            spec.collision_method = collision_method
            spec.collision_energy = collision_energy
            spec.scan_range = scan_range
            spec.prec_scan = prec_scan
            spec.title = f"{os.path.basename(self.filepath).split('.')[0]}.{spec.scan}.{spec.scan}.{spec.prec_charge}"
            spectra_ls.append(spec)
            del spec

    return spectra_ls



def read_raw_msconvert_txt(filepath):
    """
    将txt格式的file读进去
    :param filepath:
    :return:
    """

    ms1_spec_ls = []
    ms2_spec_ls = []
    isMS1, isMS2 = False, False
    with open(filepath, 'r') as in_f:
        lines = in_f.readlines()
        # 初始化 tqdm 对象
        pbar = tqdm(total=len(lines), desc=f'Reading MSConvert txt file: {filepath}...')

        mz_ls, inten_ls = [], []
        i = 0
        while i < len(lines):
            line = lines[i].strip()
            if line.find('spectrum:') != -1:
                if mz_ls and isMS1:
                    peak_list = [Peak(mz, inten) for mz, inten in zip(mz_ls, inten_ls)]
                    ms1_spec = MS1Spectrum(scan=scan, ion_mode=ion_mode, scan_mode=scan_mode,
                                       base_peak_mz=basepeak_mz, base_peak_intensity=basepeak_inten,
                                       tic=tic, lowest_observed_mz=lowest_observed_mz,
                                       highest_observed_mz=highest_observed_mz, spec_title=spec_title,
                                       spec_filter=spec_filter, rt_in_seconds=rtinseconds, ion_injection_time=injection_time,
                                        scan_window_lower_limit=scan_lower_limit,
                                        scan_window_upper_limit=scan_upper_limit,
                                       peaks=peak_list, filename_wtext=filename_wtext)
                    ms1_spec_ls.append(ms1_spec)
                elif mz_ls and isMS2:
                    peak_list = [Peak(mz, inten) for mz, inten in zip(mz_ls, inten_ls)]
                    ms2_spec = MS2Spectrum(isolation_window_target_mz=target_mz,
                                         isolation_window_lower_offset=lower_offset,
                                         isolation_window_upper_offset=upper_offset,
                                           prec_scan=prec_scan, prec_mz=select_prec_mz,
                                           prec_intensity=select_prec_inten,
                                         prec_c=select_prec_c, activation=activation,
                                        scan=scan, ion_mode=ion_mode, scan_mode=scan_mode,
                                       base_peak_mz=basepeak_mz, base_peak_intensity=basepeak_inten,
                                       tic=tic, lowest_observed_mz=lowest_observed_mz,
                                       highest_observed_mz=highest_observed_mz, spec_title=spec_title,
                                       spec_filter=spec_filter, rt_in_seconds=rtinseconds, ion_injection_time=injection_time,
                                        scan_window_lower_limit=scan_lower_limit,
                                        scan_window_upper_limit=scan_upper_limit,
                                       peaks=peak_list, filename_wtext=filename_wtext)
                    ms2_spec_ls.append(ms2_spec)
                isMS1, isMS2 = False, False
                mz_ls, inten_ls = [], []
                id = lines[i+2].strip().split(': ')[1]  # id: controllerType=0 controllerNumber=1 scan=57
                scan = int(id.split('scan=')[1])
                mslevel = int(lines[i+5].strip().split('ms level, ')[1])  # cvParam: ms level, 2
                if mslevel == 1:
                    isMS1 = True
                elif mslevel == 2:
                    isMS2 = True
                ion_mode = lines[i+6].strip().split(' ')[1]  # cvParam: negative scan
                if ion_mode == 'negative':
                    ion_mode = '-'
                elif ion_mode == 'positive':
                    ion_mode = '+'
                scan_mode = lines[i+7].strip().split(' ')[1]  # cvParam: profile spectrum
                if scan_mode == 'profile':
                    scan_mode = 0
                elif scan_mode == 'centroid':
                    scan_mode = 1
                basepeak_mz = float(lines[i+8].strip().split(', ')[1]) # cvParam: base peak m/z, 202.078796386719, m/z
                basepeak_inten = float(lines[i+9].strip().split(', ')[1])  # cvParam: base peak intensity, 4.6726176e07, number of detector counts
                tic = float(lines[i+10].strip().split(', ')[1])  # cvParam: total ion current, 1.08297648e08
                lowest_observed_mz = float(lines[i+11].strip().split(', ')[1])  # cvParam: lowest observed m/z, 148.511211604185, m/z
                highest_observed_mz = float(lines[i+12].strip().split(', ')[1])  # cvParam: highest observed m/z, 2020.244138625324, m/z
                spec_title = lines[i+13].strip().split('spectrum title, ')[1]  # cvParam: spectrum title, ssDNA_LH6_neg_NETD.57.57.10 File:"ssDNA_LH6_neg_NETD.raw", NativeID:"controllerType=0 controllerNumber=1 scan=57", IonMobility:""
                filename_wtext = spec_title.split('",')[0].split(':"')[1].split('.')[0]
                i += 14
                pbar.update(14)
                continue
            elif line.find("scanList:") != -1:
                scan_start_time = float(lines[i+20].strip().split(', ')[1])  # cvParam: scan start time, 38.186901376020003, minute
                # get RT
                rtinseconds = scan_start_time * 60
                spec_filter = lines[i+21].strip().split('filter string, ')[1]
                # cvParam: filter string, FTMS - p NSI Full ms2 607.8000@etd60.00 [150.0000-2000.0000]
                # cvParam: filter string, FTMS - p NSI sa Full ms2 506.4000@etd35.00 506.4000@cid18.00 [197.0788-2000.0000]
                # get activation_method
                tmp = spec_filter.split('@')
                if len(tmp) == 2:
                    # 【FTMS - c NSI d Full ms2 1013.3414， hcd24.00 [156.0000-2000.0000]】
                    sample_str = tmp[1].split(' ')[0]
                    # 使用正则表达式分离字母和数字
                    activation_method = re.findall(r'[A-Za-z]+', sample_str)[0]
                    activation_energy = float(re.findall(r'\d+\.?\d*', sample_str)[0])
                    activation = [(activation_method, activation_energy)]
                elif len(tmp) == 3:
                    # 【FTMS - p NSI sa Full ms2 506.4000, etd35.00 506.4000, cid18.00 [197.0788-2000.0000]]
                    sample_str1 = tmp[1].split(' ')[0]
                    sample_str2 = tmp[2].split(' ')[0]
                    act_method1 = re.findall(r'[A-Za-z]+', sample_str1)[0]
                    act_method2 = re.findall(r'[A-Za-z]+', sample_str2)[0]
                    act_energy1 = float(re.findall(r'\d+\.?\d*', sample_str1)[0])
                    act_energy2 = float(re.findall(r'\d+\.?\d*', sample_str2)[0])
                    activation1 = (act_method1, act_energy1)
                    activation2 = (act_method2, act_energy2)
                    activation = [activation1, activation2]

                injection_time = float(lines[i+22].strip().split(', ')[1])  # cvParam: ion injection time, 1.380929946899, millisecond
                if isMS1:
                    scan_lower_limit = lines[i+25].strip().split(', ')[1]  # cvParam: scan window lower limit, 150.0, m/z
                    scan_upper_limit = lines[i+26].strip().split(', ')[1]  # cvParam: scan window upper limit, 2000.0, m/z
                    i += 27
                    pbar.update(27)
                    continue
                elif isMS2:
                    scan_lower_limit = lines[i+26].strip().split(', ')[1]  # cvParam: scan window lower limit, 150.0, m/z
                    scan_upper_limit = lines[i+27].strip().split(', ')[1]  # cvParam: scan window upper limit, 2000.0, m/z
                    i += 28
                    pbar.update(28)
                    continue
            elif isMS2 and line.find('precursorList') != -1:
                prec_scan = int(lines[i+2].strip().split('scan=')[1])  # spectrumRef: controllerType=0 controllerNumber=1 scan=56
                target_mz = float(lines[i+4].strip().split(', ')[1])  # cvParam: isolation window target m/z, 607.799987792969, m/z
                lower_offset = float(lines[i+5].strip().split(', ')[1])  # cvParam: isolation window lower offset, 1.0, m/z
                upper_offset = float(lines[i+6].strip().split(', ')[1])  # cvParam: isolation window upper offset, 1.0, m/z
                select_prec_mz = float(lines[i+10].strip().split(', ')[1])  # cvParam: selected ion m/z, 607.79998779296898, m/z
                select_prec_c = int(lines[i+11].strip().split(', ')[1])  # cvParam: charge state, 10
                select_prec_inten = float(lines[i+12].strip().split(', ')[1])  # cvParam: peak intensity, 1.946520435947e08, number of detector counts
                i += 13
                pbar.update(13)

                # if lines[i].find('activation:') != -1:
                #     active_method = []
                #     active_energy = []
                #     while lines[i].find('binaryDataArray') == -1:
                #         if lines[i].find('electronvolt') == -1:
                #             active_method.append(lines[i+1].strip().split(': ')[1])
                #         # if active_method == 'beam-type collision-induced dissociation':
                #         #     pass
                #         # elif active_method == 'collision-induced dissociation':
                #         #     pass
                #         # elif active_method == 'electron transfer dissociation':
                #         #     pass
                #         if lines[i].find('electronvolt') != -1:
                #             active_energy.append(lines[i+1].strip().split(': ')[1])
                        # i += 1

                continue

            elif line.find('binaryDataArray:') != -1 and lines[i+1].find('m/z array') != -1:
                tmp = lines[i+2].strip()
                mz_ls = [float(a) for a in tmp.split('] ')[1].split()]
                i += 2
                pbar.update(2)
            elif line.find('binaryDataArray:') != -1 and lines[i+1].find('intensity array') != -1:
                tmp = lines[i+2].strip()
                inten_ls = [float(a) for a in tmp.split('] ')[1].split()]
                i += 2
                pbar.update(2)
            elif line.find('chromatogramList') != -1 and lines[i+13].find('time array') != -1 \
                and lines[i+16].find('intensity array') != -1:
                chroma_time_ls = [float(a) for a in lines[i+14].strip().split('] ')[1].split()]
                chroma_inten_ls = [float(a) for a in lines[i+17].strip().split('] ')[1].split()]
                chroma_mslevel_ls = [float(a) for a in lines[i+20].strip().split('] ')[1].split()]
                chroma_des = lines[i+9].strip().split(': ')[1]
                chroma_peak_ls = []
                for t, inten, mslevel in zip(chroma_time_ls, chroma_inten_ls, chroma_mslevel_ls):
                    chroma_peak = ChromaPeak(t, inten, mslevel)
                    chroma_peak_ls.append(chroma_peak)
                chroma = Chromatography(chroma_peak_ls, filepath, chroma_des)
                i += 20
                pbar.update(20)

            i += 1
            pbar.update(1)

    # 将最后一个spec加入list
    if isMS1:
        peak_list = [Peak(mz, inten) for mz, inten in zip(mz_ls, inten_ls)]
        ms1_spec = MS1Spectrum(scan=scan, ion_mode=ion_mode, scan_mode=scan_mode,
                               base_peak_mz=basepeak_mz, base_peak_intensity=basepeak_inten,
                               tic=tic, lowest_observed_mz=lowest_observed_mz,
                               highest_observed_mz=highest_observed_mz, spec_title=spec_title,
                               spec_filter=spec_filter, rt_in_seconds=rtinseconds, ion_injection_time=injection_time,
                               scan_window_lower_limit=scan_lower_limit,
                               scan_window_upper_limit=scan_upper_limit,
                               peaks=peak_list, filename_wtext=filename_wtext)
        ms1_spec_ls.append(ms1_spec)
    elif isMS2:
        peak_list = [Peak(mz, inten) for mz, inten in zip(mz_ls, inten_ls)]
        ms2_spec = MS2Spectrum(isolation_window_target_mz=target_mz,
                               isolation_window_lower_offset=lower_offset,
                               isolation_window_upper_offset=upper_offset,
                               prec_scan=prec_scan, prec_mz=select_prec_mz,
                               prec_intensity=select_prec_inten,
                               prec_c=select_prec_c, activation=activation,
                               scan=scan, ion_mode=ion_mode, scan_mode=scan_mode,
                               base_peak_mz=basepeak_mz, base_peak_intensity=basepeak_inten,
                               tic=tic, lowest_observed_mz=lowest_observed_mz,
                               highest_observed_mz=highest_observed_mz, spec_title=spec_title,
                               spec_filter=spec_filter, rt_in_seconds=rtinseconds, ion_injection_time=injection_time,
                               scan_window_lower_limit=scan_lower_limit,
                               scan_window_upper_limit=scan_upper_limit,
                               peaks=peak_list, filename_wtext=filename_wtext)
        ms2_spec_ls.append(ms2_spec)

    pbar.close()

    return ms1_spec_ls, ms2_spec_ls, chroma


def write_mgf(mgf_d, file_path, style='pfind'):
    """
    将谱图字典中的信息写入成mgf，可以指定mgf格式
    mgf_dict = {
    title: {
        'metadata': {
            'title': str,
            'rt_in_seconds': float,
            'pep_mz': float,
            'pep_intensity': float,
            'charge': int,
            'ion_mode': str, '+' / '-'
            },
        'peaks': [(peak_mz, peak_intensity)]
        }
    }
    :return:
    """
    out_f = open(file_path, 'w')

    for k, v in tqdm(mgf_d.items(), desc=f'Writing MGF file: {file_path}...'):
        meta = v['metadata']
        peaks = v['peaks']
        title = k
        rt = meta['rt_in_seconds']
        prec_mz = meta['pep_mz']
        prec_int = meta['pep_intensity']
        prec_c = int(meta['charge'])
        ion_mode = meta['ion_mode']
        out_f.write("BEGIN IONS\n")
        out_f.write(f"TITLE={title}\n")
        out_f.write(f"RTINSECONDS={rt}\n")
        out_f.write(f"PEPMASS={prec_mz} {prec_int}\n")
        out_f.write(f"CHARGE={prec_c}{ion_mode}\n")
        for p in peaks:
            mz, inten = p[0], p[1]
            out_f.write(f"{mz} {inten}\n")
        out_f.write("END IONS\n")


def change_MS2Spectrum_into_mgf_d(ms2_spec_ls: List[MS2Spectrum], style='MSConvert'):
    """
    ****************
    pfind style:
    BEGIN IONS
    TITLE=CV1_DSSO_CV9_20200512_stepHCD_18_34B_R1.1544.1544.3.0.dta
    CHARGE=3+
    RTINSECONDS=614.027233
    PEPMASS=717.656660
    107.543200 955.4
    ......
    ****************
    MSConvert style:
    BEGIN IONS
    TITLE=ssDNA_LH6_neg_CID_10to45_20240205073429_cycleTime48s.3.3.9 File:"ssDNA_LH6_neg_CID_10to45_20240205073429_cycleTime48s.raw", NativeID:"controllerType=0 controllerNumber=1 scan=3"
    RTINSECONDS=2.106432719
    PEPMASS=675.11474609375 172480095.042699992657
    CHARGE=9-
    181.9391937 5295.6240234375
    ......
    :param ms2_spec_ls:
    :param style: 'pfind' style, and 'MSConvert' style (default)
    :return:     mgf_dict = {
    title: {
        'metadata': {
            'title': str,
            'rt_in_seconds': float,
            'pep_mz': float,
            'pep_intensity': float,
            'charge': int,
            'ion_mode': str, '+' / '-'
            },
        'peaks': [(peak_mz, peak_intensity)]
        }
    }
    """
    mgf_d = {}
    for ms2spec in ms2_spec_ls:
        # ms2spec.spec_title =
        # ssDNA_LH6_neg_NETD.57.57.10 File:"ssDNA_LH6_neg_NETD.raw", NativeID:"controllerType=0 controllerNumber=1 scan=57", IonMobility:""
        title = ms2spec.spec_title.split(', IonMobility')[0]
        rt_in_seconds = ms2spec.rt_in_seconds
        pep_mz = ms2spec.prec_mz
        pep_intensity = ms2spec.prec_intensity
        charge = ms2spec.prec_c
        ion_mode = ms2spec.ion_mode
        peaks = ms2spec.peak_list
        if title not in mgf_d:
            mgf_d[title] = {'metadata':{
            'title': title,
            'rt_in_seconds': rt_in_seconds,
            'pep_mz': pep_mz,
            'pep_intensity': pep_intensity,
            'charge': charge,
            'ion_mode': ion_mode
            }, 'peaks': peaks}

    return mgf_d


# filepath = r"/Users/songge/RNAengine_py/scripts/single_strand_Nucleid_Acid_MS2_annotation/ssDNA_LH6_neg_NETD.txt"
# out_path = r"/Users/songge/RNAengine_py/scripts/single_strand_Nucleid_Acid_MS2_annotation/ssDNA_LH6_neg_NETD_my.mgf"
#
# ms1_spec_ls, ms2_spec_ls = read_raw_msconvert_txt(filepath)
# mgf_d = change_MS2Spectrum_into_mgf_d(ms2_spec_ls)
# write_mgf(mgf_d, out_path)
# exit(0)


def filter_low_intensity_peaks(self) -> None:
    """
    Sort spectra in intensity descending order
    Remove peaks in spectrum with intensity lower than 1% of the highest peak in this spectrum
    :return: None
    """
    print(f"***{len(self.mgf_dict)} ms2 spectra before.")
    print(f"***Removing low intensity ms2 spectra and low intensity peaks in one ms2 spectra...")

    deleted_peak_num = 0
    deleted_keys = []
    for key, spectrum in self.mgf_dict.items():
        peaks = spectrum['peaks']
        if not peaks:
            continue
        # Sort peaks by intensity in descending order
        sorted_peaks = sorted(peaks, key=lambda x: x.intensity, reverse=True)

        # Keep peaks with intensity greater than or equal to 1% of the highest intensity peak
        highest_intensity = int(sorted_peaks[0].intensity)

        if highest_intensity < self.ms2_intensity_filter:
            deleted_keys.append(key)
            continue

        threshold = self.ms2_peak_intensity_cut * highest_intensity
        filtered_peaks = [peak for peak in peaks if peak.intensity >= threshold]

        deleted_peak_num += len(peaks) - len(filtered_peaks)

        self.mgf_dict[key]['peaks'] = filtered_peaks

    for key, value in self.mgf_dict.items():
        if key in deleted_keys:
            self.mgf_dict.pop(key)

    print(f"***{len(self.mgf_dict)} ms2 spectra after.")
    print(f"***{deleted_peak_num} peaks with lower intensity then ms1 peak intensity cut deleted.")


def read_fasta(rna_fasta_filepath: str) -> List:
    """
    将fasta信息读取到ls中，ls中的元素为元组，每个元组记录的信息为(id, de, sq)
    支持读取rna，也支持读取protein。
    :param rna_fasta_filepath:
    :return: rna_ls: [(rna_ac, rna_de, rna_sq), ...]
    """
    rt_ls = []
    with open(rna_fasta_filepath, 'r') as in_f:
        lines = in_f.readlines()
        i = 0
        while i < len(lines):
            id, seq = '', ''
            if lines[i].startswith('>'):
                id = lines[i].strip('>').strip().split(' ')[0]
                if len(lines[i].strip('>').strip().split(' ')) > 1:
                    de = ' '.join(lines[i].strip('>').strip().split(' ')[1:])
                else:
                    de = ''
                j = i + 1
                while j < len(lines):
                    if lines[j][0].isalpha():
                        seq += lines[j].strip()
                    else:
                        break
                    j += 1
                i = j
            if id and seq:
                # rna = RNA(id, de, seq, self.prime5_termini, self.prime3_termini, isTarget=True)
                rna = (id, de, seq)
                rt_ls.append(rna)

    return rt_ls


def write_fasta_wt_return(rna_ls, output_fasta_path) -> None:
    """
    根据输入的rna_ls信息，将这些rna写成一个fasta。
    这个fasta的seq不需要换行。
    :param rna_ls: [(rna_ac,rna_de,rna_seq), ...]
    :param output_fasta_path:
    :return: None
    """
    with open(output_fasta_path, 'w') as out_f:
        for rna in rna_ls:
            ac = rna[0]
            de = rna[1]
            sq = rna[2]
            wt_str = f">{ac} {de}\n{sq}"
            out_f.write(wt_str)

    return None


def write_fasta(rna_ls, output_fasta_path, return_char_num=60) -> None:
    """
    根据输入的rna_ls信息，将这些rna写成一个fasta。
    用户可以指定fasta中seq的换行字符数，默认60。
    :param rna_ls: [(rna_ac,rna_de,rna_seq), ...]
    :param output_fasta_path:
    :return: None
    """
    with open(output_fasta_path, 'w') as out_f:
        for rna in rna_ls:
            ac = rna[0]
            de = rna[1]
            sq = rna[2]
            i, sq_str = 0, ''
            while i < len(sq):
                if i + return_char_num > len(sq):
                    sq_str += sq[i:] + '\n'
                    break
                else:
                    j = i + return_char_num
                    sq_str += sq[i:j] + '\n'
                    i = j
            wt_str = f">{ac} {de}\n{sq_str}"
            out_f.write(wt_str)

    return None


def get_plot_parameters():
    """ Usage:
    my_font, my_font_size, my_is_font_bold, \
        my_title_font, my_title_font_size, my_is_title_font_bold, \
        my_colors = get_plot_parameters()
    :return:
    """
    my_font = "Arial"
    my_font_size = 20
    my_is_font_bold = True
    my_title_font = "Arial"
    my_title_font_size = 20
    my_is_title_font_bold = True
    my_colors =  ["#FF5733", "#C70039", "#900C3F", "#581845", "#FFC300",
               "#FF5733", "#C70039", "#900C3F", "#581845", "#FFC300",
               "#FF5733", "#C70039", "#900C3F", "#581845", "#FFC300",
               "#FF5733", "#C70039", "#900C3F", "#581845", "#FFC300"]

    return my_font, my_font_size, my_is_font_bold, \
        my_title_font, my_title_font_size, my_is_title_font_bold, \
        my_colors


def monitor_resource_usage(interval=1):
    """
    每隔1s打印CPU使用率和内存使用率。
    请注意，实时监控资源使用情况可能会对脚本的性能产生一些影响，因为获取这些信息本身也需要一些资源。
    :param interval: 时间，单位为s。
    :return:
    """
    try:
        while True:
            # 获取 CPU 使用率
            cpu_percent = psutil.cpu_percent(interval=interval)
            print(f"CPU Usage: {cpu_percent}%")

            # 获取内存使用情况
            memory_info = psutil.virtual_memory()
            print(f"Memory Usage: {memory_info.percent}%")

            time.sleep(interval)

    except KeyboardInterrupt:
        print("Monitoring stopped.")


# monitor_resource_usage()


def gen_precursor_mass_shift_negative_spectrum(spec, shift_mass, shift_mass_unit='Da'):
    """
    将每张谱图的母离子质量都偏移10 Da，产生阴性谱图
    :param spec: (meta, peaks)
        meta = {
            'title': str,
            'rt_in_seconds': float,
            'pep_mz': float,
            'pep_intensity': float,
            'charge': int,
            'ion_mode': str, '+' / '-'
            },
        peaks = [(peak_mz, peak_intensity)]
        }
        :param shift_mass: 母离子偏移质量
        :param shift_mass_unit: 母离子偏移质量单位，支持'Da', 'ppm'
    :return: 
    """
    meta, peaks = spec

    # def get_delta_pepmass(shift_mass, shift_mass_unit, pepmz, c):
    #     # 求inner_proton_mass
    #     inner_proton_mass = 1.0072766
    #     ion_mode = meta['ion_mode']
    #     if ion_mode == '-':
    #         inner_proton_mass = -inner_proton_mass
    #
    #     # 求delta pep mass，也就是需要将原来的pep mass偏移几个Da
    #     pepmass = pepmz * c - c * inner_proton_mass
    #     if shift_mass_unit == 'Da':
    #         return shift_mass
    #     elif shift_mass_unit == 'ppm':
    #         return shift_mass * pepmass * 1e-6

    neg_spec = spec
    pepmz = meta['pep_mz']
    c = meta['charge']
    newpepmz = 0.0
    if shift_mass_unit == 'Da':
        newpepmz = pepmz + shift_mass / c
    elif shift_mass_unit == 'ppm':
        newpepmz = pepmz + shift_mass * pepmz * 1e-6

    neg_spec[0]['pep_mz'] = newpepmz

    return neg_spec


def gen_negative_spectra(spec, shift_mass, shift_mass_unit='Th'):
    """
    谱图内的每根谱峰都偏移10 Th，产生阴性谱图。
    因为对于谱图内的每根谱峰并不能知道他们全部的价态，所以这里只能偏移n个Th
    :param spec:  (meta, peaks)
        meta = {
            'title': str,
            'rt_in_seconds': float,
            'pep_mz': float,
            'pep_intensity': float,
            'charge': int,
            'ion_mode': str, '+' / '-'
            },
        peaks = [(peak_mz, peak_intensity)]
        }
        :param shift_mass: 碎片离子峰偏移质量
        :param shift_mass_unit: 碎片离子峰偏移质量单位，支持'Th'
    :return:
    """
    # 因为只支持Th（汤普森），所以这里不用考虑其他方法，直接加就可以
    meta, peaks = spec
    new_mzs = [mz + shift_mass for mz, inten in peaks]
    ints = [inten for mz, inten in peaks]
    new_peaks = [(mz, inten) for mz, inten in zip(new_mzs, ints)]
    neg_spec = meta, new_peaks

    return neg_spec


