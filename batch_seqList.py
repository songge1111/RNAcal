# 此脚本功能：用户输入序列列表，批量生成每条序列各种价态的母离子mz以及化学式。

import csv
import RNA_utils_vcurrent as rnautil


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

def main():
    sequence_list = [
        'AUAUUGAUCCUUCAUG', 'AUAUUGAUCCUUCCUG', 'AUAUUGAUGCUUCAUG', 'AUAUUGAUGCUUCCUG', 'AUGUUGAUCCUUCAUG', 'AUGUUGAUCCUUCCUG', 'AUGUUGAUGCUUCAUG', 'AUGUUGAUGCUUCCUG'
    ]
    output_file = "2025-01-17-02_neg.csv"

    # 这里需要根据实际情况设置其他参数
    prime5 = "OH"
    prime3 = "OH"
    mod_d = {}
    prec_c = None
    ion_mode = "-"

    batch_process_sequences(sequence_list, output_file, prime5, prime3, mod_d, prec_c, ion_mode)

if __name__ == "__main__":
    main()