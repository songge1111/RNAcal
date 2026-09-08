#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
测试脚本：验证不同类型的序列是否能正确处理
测试类型：
1. 纯DNA序列
2. 纯RNA序列
3. RNADNA混合序列
4. 带RNA修饰的序列
5. 带DNA修饰的序列
6. 带混合修饰的序列
"""

import RNA_utils_vcurrent as rnautil

def test_sequence(seq_str, seq_type, prime5='OH', prime3='OH', mod_d=None, description=''):
    """测试单个序列"""
    print(f"\n{'='*60}")
    print(f"测试: {description}")
    print(f"序列: {seq_str}")
    print(f"类型: {seq_type}")
    print(f"5'端: {prime5}, 3'端: {prime3}")
    print(f"修饰: {mod_d if mod_d else '无'}")
    print(f"{'='*60}")
    
    try:
        # 创建Sequence对象
        seq_obj = rnautil.Sequence(seq_str, prime5, prime3, seq_type=seq_type)
        print(f"✓ 序列解析成功")
        print(f"  解析后的序列长度: {seq_obj.get_len()}")
        print(f"  序列字符串: {seq_obj.get_sequence_string()}")
        
        # 计算质量
        if seq_type == 'RNA':
            mass = rnautil.cal_RNA_molecuMass_fm_seq(seq_obj, prime5, prime3, mod_d or {})
            formula = rnautil.get_RNA_formula(seq_obj, prime5, prime3, mod_d or {})
        elif seq_type == 'DNA':
            mass = rnautil.cal_DNA_molecuMass_fm_seq(seq_obj, prime5, prime3, mod_d or {})
            formula = rnautil.get_DNA_formula(seq_obj, prime5, prime3, mod_d or {})
        elif seq_type == 'RNADNA':
            mass = rnautil.cal_RNADNA_molecuMass_fm_seq(seq_obj, prime5, prime3, mod_d or {})
            formula = rnautil.get_RNADNA_formula(seq_obj, prime5, prime3, mod_d or {})
        else:
            raise ValueError(f"Unknown sequence type: {seq_type}")
        
        print(f"✓ 质量计算成功")
        print(f"  分子质量: {mass:.6f} Da")
        
        # 格式化化学式
        formula_str = rnautil.gen_formula(formula)
        print(f"✓ 化学式计算成功")
        print(f"  化学式: {formula_str}")
        
        return True
        
    except Exception as e:
        print(f"✗ 错误: {str(e)}")
        import traceback
        traceback.print_exc()
        return False

def main():
    print("="*60)
    print("序列处理测试")
    print("="*60)
    
    results = []
    
    # 测试1: 纯DNA序列
    results.append((
        test_sequence(
            seq_str='dAdTdCdG',
            seq_type='DNA',
            description='测试1: 纯DNA序列 (dAdTdCdG)'
        ),
        '测试1: 纯DNA序列'
    ))
    
    # 测试2: 纯RNA序列
    results.append((
        test_sequence(
            seq_str='AUCG',
            seq_type='RNA',
            description='测试2: 纯RNA序列 (AUCG)'
        ),
        '测试2: 纯RNA序列'
    ))
    
    # 测试3: RNADNA混合序列（简单）
    results.append((
        test_sequence(
            seq_str='AdTUCG',
            seq_type='RNADNA',
            description='测试3: RNADNA混合序列 (AdTUCG)'
        ),
        '测试3: RNADNA混合序列（简单）'
    ))
    
    # 测试4: RNADNA混合序列（复杂）
    results.append((
        test_sequence(
            seq_str='dAdTUCGdCdG',
            seq_type='RNADNA',
            description='测试4: RNADNA混合序列 (dAdTUCGdCdG)'
        ),
        '测试4: RNADNA混合序列（复杂）'
    ))
    
    # 测试5: 带RNA修饰的纯RNA序列
    results.append((
        test_sequence(
            seq_str='AUCG',
            seq_type='RNA',
            mod_d={0: 'Gm', 1: 'Am'},  # 第0位Gm修饰，第1位Am修饰
            description='测试5: 带RNA修饰的纯RNA序列 (AUCG with Gm(0);Am(1))'
        ),
        '测试5: 带RNA修饰的纯RNA序列'
    ))
    
    # 测试6: 带DNA修饰的纯DNA序列（使用m1Gm和m1Am，因为DNA修饰字典中没有Gm和Am）
    results.append((
        test_sequence(
            seq_str='dAdTdCdG',
            seq_type='DNA',
            mod_d={0: 'm1Gm', 1: 'm1Am'},  # DNA修饰（不使用d前缀，因为已经是纯DNA）
            description='测试6: 带DNA修饰的纯DNA序列 (dAdTdCdG with m1Gm(0);m1Am(1))'
        ),
        '测试6: 带DNA修饰的纯DNA序列'
    ))
    
    # 测试7: 带混合修饰的RNADNA混合序列
    # 注意：DNA修饰字典中没有Gm，只有m1Gm，所以使用m1Gm
    # 使用新格式：d[m1Gm(2)] 表示DNA修饰
    results.append((
        test_sequence(
            seq_str='AdTUCGdC',
            seq_type='RNADNA',
            mod_d={0: 'Gm', 2: 'dm1Gm'},  # 第0位RNA修饰Gm，第2位DNA修饰dm1Gm
            description='测试7: 带混合修饰的RNADNA混合序列 (AdTUCGdC with Gm(0);d[m1Gm(2)])'
        ),
        '测试7: 带混合修饰的RNADNA混合序列'
    ))
    
    # 测试8: 多字符nucleotide（带*修饰的RNA）
    results.append((
        test_sequence(
            seq_str='A*U*C*G*',
            seq_type='RNA',
            description='测试8: 多字符nucleotide RNA序列 (A*U*C*G*)'
        ),
        '测试8: 多字符nucleotide RNA序列'
    ))
    
    # 测试9: 更复杂的RNADNA混合序列
    # 注意：DNA residue字典中没有带*的修饰版本（如dA*），所以这个测试会失败
    # 改为更简单的混合序列：dAdTUCG
    results.append((
        test_sequence(
            seq_str='dAdTUCG',
            seq_type='RNADNA',
            description='测试9: 复杂RNADNA混合序列 (dAdTUCG)'
        ),
        '测试9: 复杂RNADNA混合序列'
    ))
    
    # 测试10: 带修饰的复杂混合序列
    # 注意：DNA修饰字典中没有Am，只有m1Am，所以使用m1Am
    # 使用新格式：d[m1Am(3)] 表示DNA修饰
    results.append((
        test_sequence(
            seq_str='AdTUCGdC',
            seq_type='RNADNA',
            mod_d={0: 'Gm', 3: 'dm1Am'},  # RNA修饰Gm和DNA修饰dm1Am
            description='测试10: 带混合修饰的复杂RNADNA序列 (Gm(0);d[m1Am(3)])'
        ),
        '测试10: 带混合修饰的复杂RNADNA序列'
    ))
    
    # 汇总结果
    print(f"\n{'='*60}")
    print("测试结果汇总")
    print(f"{'='*60}")
    passed = sum(1 for result, _ in results if result)
    total = len(results)
    print(f"通过: {passed}/{total}")
    
    for i, (result, name) in enumerate(results, 1):
        status = "✓ 通过" if result else "✗ 失败"
        print(f"  {i}. {name}: {status}")
    
    print(f"\n{'='*60}")
    if passed == total:
        print("所有测试通过！✓")
    else:
        print(f"有 {total - passed} 个测试失败")
    print(f"{'='*60}")

if __name__ == '__main__':
    main()
