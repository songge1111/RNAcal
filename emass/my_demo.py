import sys, getopt
from emass import EMass, Peak
from typing import List


def cal_relative_result(result: List[Peak]):
    max_rel_area = max(result, key=lambda peak: peak.rel_area).rel_area
    relative_result = [Peak(peak.mass, (peak.rel_area/max_rel_area)*100) for peak in result]
    return relative_result


def print_isotope_cluster(result):

    print("formula:" + formula + " limit:" + str(limit) + " charge:" + str(charge))
    for p in result:
        print(p.mass, p.rel_area)

    return None


formula = "C(20)H(50)O(30)"
limit = 1e-30
charge = 0

if __name__ == '__main__':

    emass = EMass()
    result = emass.calculate(formula, limit=limit, charge=charge)
    print_isotope_cluster(result)

    # 返回丰度最高的同位素峰在整个isotope clusters中占到第几根
    intens = [p.rel_area for p in result]
    max_inten = max(intens)
    ith = intens.index(max_inten) + 1
    print(f"The most intense peak is No.{ith} peak: {result[ith].mass} {max_inten}\n")

    relative_result = cal_relative_result(result)
    print_isotope_cluster(relative_result)

    sys.exit(0)
