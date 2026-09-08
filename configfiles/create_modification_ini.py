import sys
import os

# 将项目根目录添加到Python路径
sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import pandas as pd
from RNA_utils_vcurrent import mono_molecular_mass_calculator, average_molecular_mass_calculator

def create_modification_ini(input_file, output_file):
    modifications = []
    
    # 读取 RNA_mod_final_wtTempinfo 文件
    with open(input_file, 'r', encoding='utf-8') as f:
        df = pd.read_excel(input_file)
        for index, row in df.iterrows():
            name = row['Name']
            short_name = row['Short_Name']
            sites = row['Sites']
            moiety = row['Moiety']
            formula = row['Final_Delta_Neutral_Formula']
            modomics_id = row['MODOMICS_Database_ID']
            mod_type = row['Modification_Type']
            # 计算单同位素质量和平均质量
            mono_mass = mono_molecular_mass_calculator(formula)
            average_mass = average_molecular_mass_calculator(formula)
            
            # 格式化公式
            # formatted_formula = ''
            # for element, count in formula.items():
            #     if count != 0:
            #         formatted_formula += f"{element}({count:+d})"
            
            # 创建修饰信息
            mod_info = f"[{name}][{short_name}]\t{mod_type}\t{sites}\t{moiety}\t{formula}\t{mono_mass:.6f}\t{average_mass:.6f}\t{modomics_id}"
            modifications.append(mod_info)
    
    # 写入 modification.ini 文件
    with open(output_file, 'w', encoding='utf-8') as f:
        f.write(f"@MODIFICATION_NUM={len(modifications)}\n")
        # 写入注释
        f.write("\n# Name1=[name][short name]\\\tModType\\\tSite\\\tMoiety\\\tFormula\\\tMonoMass\\\tAverageMass\\\tMODOMICSDatabaseID\n")
        f.write("# ModType: NORMAL, Oligo 5-term, Oligo 3-term, RNA 5-term, RNA 3-term\n")
        f.write("#          Oligo 5-term: happens on the 5' termini of oligo; Oligo 3-term: happens on the 3' termini of oligo;\n")
        f.write("#          RNA 5-term: happens on the 5' termini of RNA, like cap0, cap1, cap2...; RNA 3-term: happens on the 3' termini of RNA.\n")
        f.write("# Site: The Site(s) on which a certain modification could happen.\n")
        f.write("#       The 'NORMAL' modification happens on the designated site(s).\n")
        f.write("#       The 'Oligo 5-term', 'Oligo 3-term', 'RNA 5-term', and 'RNA 3-term' modifications happens on all concrete NTs recorded in nucleotide.ini\n")
        f.write("# Moiety: base/ribose/phosphate/no. \n")
        f.write("#         If a ; saperate two moiety, it means THIS CERTAIN MODIFICATION happens on both moiety of the site.\n")
        f.write("#         'no' means a certain modification has no moiety to specify.\n")
        f.write("# MonoMass: mono mass of a certain modification.\n")
        f.write("# AverageMass: averate mass of a certain modification.\n")
        f.write("# Formula: eg.C(+1)H(+2), C(-1)H(-2), the element symbol should be followed by a parenthesis, and the number of atoms is written inside the parenthesis.\n")
        f.write("# MODOMICSDatabaseID: If a certain modification is not present in the modomics database, record this value as -1.\n")
        f.write("#                     This value is intended to verify the convenience of accessing the MODOMICS database.\n\n")

        for i, mod in enumerate(modifications, 1):
            f.write(f"Name{i}={mod}\n")
        

if __name__ == '__main__':
    # 使用函数  
    create_modification_ini('/Users/songge/RNA/RNAcalculator/configfiles/RNA_mod_final_wtTempInfo_2024-09-11.xlsx',
                            '/Users/songge/RNA/RNAcalculator/configfiles/modification.ini')