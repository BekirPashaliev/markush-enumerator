import gc  # Добавим модуль для сборки мусора
import glob  # Импорт модуля glob для поиска файлов

import re
import itertools
from itertools import combinations

import csv
import gzip
import time
import math
import random
import multiprocessing
from multiprocessing import Manager, Process, Queue
import concurrent.futures

from tqdm import tqdm
import sys
from contextlib import redirect_stdout
import pandas as pd
from pathlib import Path
from itertools import product
from collections import defaultdict, Counter
import bisect
from collections import defaultdict

from rdkit.Chem import RDConfig
import os

# Добавляем путь к SA_Score
sys.path.append(os.path.join(RDConfig.RDContribDir, 'SA_Score'))
import sascorer

# Импортируем необходимые библиотеки RDKit
from rdkit import Chem
from rdkit.Chem import Descriptors, Crippen

from rdkit import RDLogger

# Отключаем вывод предупреждений RDKit
RDLogger.DisableLog('rdApp.*')

# print(rdkit.__version__)

# 1. Создание словаря group_dict, из листа "Mark"
def create_group_dict(mark_df):
    group_dict = {}
    for _, row in mark_df.iterrows():
        key = row['Key']
        # Проверяем, что ключ не NaN и не пустой
        if pd.notna(key):
            # Пропускаем ключи с пустыми значениями
            values = row.drop('Key').dropna().tolist()  # Убираем NaN значения из списка значений
            if values:  # Проверяем, что список значений не пуст
                group_dict[key] = values
    return group_dict

# 2. Создание базы radical_components из name_df
def create_radical_components(name_df):
    radical_components = {}
    for _, row in name_df.iterrows():
        key = row['Key']  # Первый столбец используется как ключ
        values = row.drop('Key').dropna().tolist()  # Прочие столбцы как значения
        if values:  # Проверяем, что список значений не пуст
            radical_components[key] = values
    return radical_components

# 3. Создание базы radical_db из smiles_df
def create_and_update_radical_db(smiles_df, radical_components):
    # 1. Создание базы radical_db из smiles_df
    radical_db = {}
    for _, row in smiles_df.iterrows():
        key = row['Key']  # Первый столбец используется как ключ
        values = row.drop('Key').dropna().tolist()  # Прочие столбцы как значения
        if values:  # Проверяем, что список значений не пуст
            radical_db[key] = values

    # 2. Обновление radical_db на основе соответствий в radical_components
    for key, values in radical_components.items():
        all_found = True  # Флаг, чтобы убедиться, что все значения ключа есть в radical_db
        combined_smiles = []  # Для хранения объединённых SMILES значений

        for value in values:
            if value in radical_db:
                # Если значение есть как ключ в radical_db, добавляем его значения
                combined_smiles.extend(radical_db[value])
            else:
                all_found = False  # Если хоть одного значения нет в radical_db, ключ не добавляется
                break

        if all_found:
            # Если все значения нашлись в radical_db, добавляем новый элемент в radical_db
            radical_db[key] = combined_smiles

    return radical_db

# Загрузка данных из Excel файла
def load_data_from_excel(file_path):

    # Получение текущей рабочей директории
    script_dir = Path.cwd()

    # Указание пути к файлу в той же папке
    file_path_excel = script_dir / file_path

    # Загрузка данных из Excel
    mark_df = pd.read_excel(file_path_excel, sheet_name='Mark')
    name_df = pd.read_excel(file_path_excel, sheet_name='Name')
    smiles_df = pd.read_excel(file_path_excel, sheet_name='SMILES')

    # Создаем базы данных из Excel файла
    group_dict = create_group_dict(mark_df)
    radical_components = create_radical_components(name_df)
    radical_db = create_and_update_radical_db(smiles_df, radical_components)

    return group_dict, radical_components, radical_db

def split_radical(radical):
    # Разделяем радикал на части по квадратным скобкам
    parts = re.split(r'(\[.*?\])', radical)

    # Убираем пустые элементы, элементы только с пробелами, а также '[]'
    parts = [part.strip() for part in parts if part.strip() and part != '[]']

    return parts

def extract_molecules(parts, radical_db, radical_components):
    molecules = []
    for i, part in enumerate(parts):
        if part.startswith('[') and part.endswith(']'):
            key = part[1:-1]  # убираем квадратные скобки

            # Если ключ содержит вертикальные линии, разделяем его по '|'
            if '|' in key:
                sub_keys = key.split('|')

                sub_molecules = set()  # Используем множество для удаления дубликатов

                for sub_key in sub_keys:
                    if sub_key in radical_db:
                        sub_molecules.update(radical_db[sub_key])  # Добавляем без повторений
                    elif sub_key in radical_components:
                        # Если ключ в radical_components, обрабатываем его значения
                        for value in radical_components[sub_key]:
                            sub_parts = split_radical(str(value))
                            value_molecules = extract_molecules(sub_parts, radical_db, radical_components)
                            for vm in value_molecules:
                                sub_molecules.update(vm)  # Добавляем без повторений
                    else:
                        raise ValueError(f"Шаблон '{sub_key}' не найден в базе данных радикалов или компонентов.")

                # # Если нужны абсолютно все комбинации
                # sub_molecules = []  # Используем список для сохранения всех повторений

                # for sub_key in sub_keys:
                #     if sub_key in radical_db:
                #         sub_molecules.extend(radical_db[sub_key])  # Добавляем с повторениями
                #     else:
                #         raise ValueError(f"Шаблон '{sub_key}' не найден в базе данных радикалов.")

                molecules.append(list(sub_molecules))  # Преобразуем множество обратно в список

            else:
                if key in radical_db:
                    molecules.append(radical_db.get(key, []))
                elif key in radical_components:
                    # Если ключ в radical_components, обрабатываем его значения
                    for value in radical_components[key]:
                        sub_parts = split_radical(str(value))
                        value_molecules = extract_molecules(sub_parts, radical_db, radical_components)
                        for vm in value_molecules:
                            molecules.extend(vm)  # Добавляем молекулы из значений components
                else:
                    raise ValueError(f"Шаблон '{key}' не найден в базе данных радикалов или компонентов.")

        else:
            # Если не в скобках, выбираем SMILES в зависимости от позиции
            if part in radical_db:
                # Первая часть — первый SMILES, вторая и далее — второй SMILES
                mol = radical_db[part][0] if i == 0 else radical_db[part][1]
                molecules.append([mol])
            elif part in radical_components:
                print()
                # Если часть в radical_components, извлекаем значения и рекурсивно вызываем extract_molecules
                for value in radical_components[part]:
                    sub_parts = split_radical(str(value))
                    value_molecules = extract_molecules(sub_parts, radical_db, radical_components)
                    for vm in value_molecules:
                        molecules.extend(vm)  # Добавляем молекулы из значений components
            else:
                raise ValueError(f"Шаблон '{part}' не найден в базе данных радикалов или компонентов.")

    return molecules

# Создаем глобальный кэш
generate_isotopic_smiles_cache = {}

def generate_isotopic_smiles(mol, isotopes, num_implicit_hydrogens):

    # Создаем уникальный ключ на основе аргументов
    mol_smiles = Chem.MolToSmiles(mol, canonical=True)
    isotopes_tuple = tuple(isotopes)
    cache_key = (mol_smiles, isotopes_tuple, num_implicit_hydrogens)

    # Проверяем, есть ли результат в кэше
    if cache_key in generate_isotopic_smiles_cache:
        return generate_isotopic_smiles_cache[cache_key]

    # Получаем количество атомов в молекуле
    num_atoms = mol.GetNumAtoms()

    # Составляем список атомов, которые могут образовывать новые связи (имеют заданное количество неявных водородов)
    atoms_with_hydrogens = [i for i in range(num_atoms) if
                            mol.GetAtomWithIdx(i).GetNumImplicitHs() >= num_implicit_hydrogens]

    # Генерируем все возможные комбинации атомов в зависимости от количества изотопных меток
    atom_combinations = list(itertools.combinations(atoms_with_hydrogens, len(isotopes)))

    # Множество для отслеживания уникальных канонических SMILES
    unique_isotopic_smiles = set()

    # Множество для хранения уникальных SMILES и их связей
    isotopic_smiles_with_bonds = []

    # Генерация SMILES с изотопными метками для каждой комбинации атомов
    for atom_combination in atom_combinations:
        mol_copy = Chem.Mol(mol)

        # Устанавливаем изотопные метки на соответствующие атомы
        isotope_bond_pairs = []
        for idx, atom_idx in enumerate(atom_combination):
            atom = mol_copy.GetAtomWithIdx(atom_idx)
            atom.SetIsotope(isotopes[idx])
            # Добавляем пару (значение изотопа, количество водородов на атоме)
            num_hydrogens = mol_copy.GetAtomWithIdx(atom_idx).GetNumImplicitHs()
            isotope_bond_pairs.append((isotopes[idx], num_hydrogens))

        # Преобразуем isotope_bond_pairs в кортеж для хэширования
        isotope_bond_pairs = tuple(isotope_bond_pairs)

        # Вычисляем количество связей (неявных водородов) у атомов с изотопами
        num_bonds = sum(mol_copy.GetAtomWithIdx(atom_idx).GetNumImplicitHs() for atom_idx in atom_combination)

        # Количество изотопных атомов
        num_isotopic_atoms = len(atom_combination)

        # Применяем ручное управление явными и неявными водородами:
        # 1. Оставляем явные водороды, которые есть в оригинальной молекуле.
        # 2. Убираем неявные водороды, которые добавляются автоматически.

        # Добавляем явные водороды
        mol_with_explicit_hs = Chem.AddHs(mol_copy)

        # Удаляем только неявные водороды
        mol_clean = Chem.RemoveHs(mol_with_explicit_hs, implicitOnly=True)

        isotopic_smiles = Chem.MolToSmiles(mol_clean)

        # Проверяем уникальность SMILES
        if isotopic_smiles not in unique_isotopic_smiles:
            # Если SMILES уникален, добавляем его в множество
            unique_isotopic_smiles.add(isotopic_smiles)

            # Добавляем кортеж (SMILES, количество изотопных атомов, количество связей, пары (изотоп, водород)) в список
            isotopic_smiles_with_bonds.append((isotopic_smiles, num_isotopic_atoms, num_bonds, isotope_bond_pairs))

    # После получения результата сохраняем его в кэше
    generate_isotopic_smiles_cache[cache_key] = isotopic_smiles_with_bonds

    # Возвращаем список кортежей (SMILES, количество изотопных атомов, количество связей, пары изотопов и связей)
    return isotopic_smiles_with_bonds

# Создаем глобальный кэш
process_isotopic_smiles_cache = {}

def process_isotopic_smiles(is_position_start, is_position_end, smiles):
    # Создаем уникальный ключ на основе аргументов
    cache_key = (is_position_start, is_position_end, smiles)

    # Проверяем, есть ли результат в кэше
    if cache_key in process_isotopic_smiles_cache:
        return process_isotopic_smiles_cache[cache_key]

    # print(f"Обрабатываемый SMILES: {smiles}")

    mol = Chem.MolFromSmiles(smiles)

    if mol is None:
        raise ValueError(f"Ошибка: Не удалось создать молекулу из SMILES: {smiles}")

    # 1. Получаем изотопы в зависимости от позиции
    if is_position_start:
        binding_isotope = [99]
    else:
        binding_isotope = [33]
    # print(f"binding_isotope {binding_isotope}")

    # 2. Считаем атомы с неявными водородами
    num_atoms = mol.GetNumAtoms()
    num_implicit_hs = [mol.GetAtomWithIdx(i).GetNumImplicitHs() for i in range(num_atoms)]
    # print(f"Неявные водороды на атомах: {num_implicit_hs}")

    # Количество атомов, способных образовывать связи (имеют неявные водороды)
    atoms_with_hydrogens = [i for i in range(num_atoms) if num_implicit_hs[i] > 0]
    # Если не найдено атомов с неявными водородами, проверяем явные водороды
    if not atoms_with_hydrogens:
        # print("Не найдено атомов с неявными водородами, проверяем явные водороды.")

        # Считаем атомы с явными водородами
        num_explicit_hs = [mol.GetAtomWithIdx(i).GetNumExplicitHs() for i in range(num_atoms)]
        atoms_with_hydrogens = [i for i in range(num_atoms) if num_explicit_hs[i] > 0]

        # Если не найдено ни одного атома с водородами, поднимаем ошибку
        if not atoms_with_hydrogens:
            raise ValueError("Нет атомов, которые могут образовывать связи (нет ни неявных, ни явных водородов).")

    # print(f"Атомы с неявными водородами: {atoms_with_hydrogens}")

    # Минимальное и максимальное количество неявных водородов (количество связей)
    min_hs = min(num_implicit_hs[i] for i in atoms_with_hydrogens)
    max_hs = 2
    # max_hs = len(atoms_with_hydrogens)
    # # Если нужны абсолютно все комбинации
    # max_hs = sum(num_implicit_hs[i] for i in atoms_with_hydrogens)

    if len(atoms_with_hydrogens) == 1:
        min_hs = 1
    elif min_hs > max_hs:
        min_hs = 2

    # print(f"min_hs: {min_hs}, max_hs: {max_hs}")

    max_num_isotopes = len(atoms_with_hydrogens)
    if max_num_isotopes > 2:
        max_num_isotopes = 2
    # print(f"Максимальное количество изотопных меток в молекуле (разветвление) max_num_isotopes: {max_num_isotopes}")

    # 3. Генерируем SMILES с изотопами
    all_isotopic_smiles = []
    generated_smiles = set()  # Множество для уникальных SMILES

    for num_implicit_hydrogens in range(min_hs, max_hs + 1):
        # print(f"Текущие num_implicit_hydrogens: {num_implicit_hydrogens}")

        # Объявляем переменную для накопления всех smiles_with_isotopes
        all_smiles_with_isotopes = []

        if not is_position_end:
            # Проверяем, если atoms_with_hydrogens длиной 1, то используем generate_isotopic_smiles с одним изотопом
            if (len(atoms_with_hydrogens) == 1):
                # Генерируем SMILES с одним изотопом
                smiles_with_isotopes = generate_isotopic_smiles(mol, binding_isotope, num_implicit_hydrogens)
                # print(f"Сгенерированные SMILES и связи (длина 1): {smiles_with_isotopes}")
                all_smiles_with_isotopes.extend(smiles_with_isotopes)

                # # Меняем количество связей на 1 для всех пар (SMILES, количество изотопных атомов, количество связей)
                # smiles_with_isotopes = [(smi, num_isotopic_atoms, 1, isotope_bond_pairs) for smi, num_isotopic_atoms, _, isotope_bond_pairs in smiles_with_isotopes]
                # print(f"Сгенерированные SMILES и связи (длина 1): {smiles_with_isotopes}")

            else:

                # Если не конец, генерируем с циклом по числу изотопов
                for num_isotopes in range(2, max_num_isotopes + 1):
                    isotopes = binding_isotope + [10 * i for i in range(1, num_isotopes)]
                    smiles_with_isotopes = generate_isotopic_smiles(mol, isotopes, num_implicit_hydrogens)
                    # print(f"Сгенерированные SMILES и связи (не конец): {smiles_with_isotopes}")
                    all_smiles_with_isotopes.extend(smiles_with_isotopes)

            # # Если smiles_with_isotopes пуст, сообщаем об этом
            # if not all_smiles_with_isotopes:
            #     print(f"На шаге с num_implicit_hydrogens = {num_implicit_hydrogens}, smiles_with_isotopes пуст")

            # Добавляем уникальные SMILES в множество
            for smi, num_isotopic_atoms, bonds, isotope_bond_pairs in all_smiles_with_isotopes:
                # print(f"Проверяем SMILES: {smi}")
                if smi not in generated_smiles:
                    generated_smiles.add(smi)
                    all_isotopic_smiles.append((smi, num_isotopic_atoms, bonds, isotope_bond_pairs))
                    # print(f"Добавлен SMILES: {smi}")

        else:
            # Если это конец, генерируем один SMILES с одним изотопом
            smiles_with_isotopes = generate_isotopic_smiles(mol, binding_isotope, num_implicit_hydrogens)

            # Меняем количество связей на 1 для всех пар (SMILES, количество изотопных атомов, количество связей)
            smiles_with_isotopes = [(smi, num_isotopic_atoms, 1, isotope_bond_pairs) for
                                    smi, num_isotopic_atoms, _, isotope_bond_pairs in smiles_with_isotopes]
            # print(f"Сгенерированные SMILES и связи (конец, изменены связи на 1): {smiles_with_isotopes}")

            # Добавляем уникальные SMILES в множество
            for smi, num_isotopic_atoms, bonds, isotope_bond_pairs in smiles_with_isotopes:
                # print(f"Проверяем SMILES (конец): {smi}")
                if smi not in generated_smiles:
                    generated_smiles.add(smi)
                    all_isotopic_smiles.append((smi, num_isotopic_atoms, bonds, isotope_bond_pairs))
                    # print(f"Добавлен SMILES (конец): {smi}")

    # Проверка, что все результаты добавлены
    # print(f"Итоговые сгенерированные SMILES для текущей части: {all_isotopic_smiles}")

    # После получения результата сохраняем его в кэше
    process_isotopic_smiles_cache[cache_key] = all_isotopic_smiles

    return all_isotopic_smiles

def calculate_num_bonds(smiles):
    # Создаем молекулу RDKit из SMILES
    mol = Chem.MolFromSmiles(smiles)

    # Проверка на корректность создания молекулы
    if mol is None:
        raise ValueError(f"Ошибка при создании молекулы из SMILES: {smiles}")

    # Добавляем явные водороды к молекуле
    mol = Chem.AddHs(mol)

    # Удаляем только неявные водороды
    mol = Chem.RemoveHs(mol, implicitOnly=True)

    # Находим атомы с изотопами
    isotopic_atoms = [atom.GetIdx() for atom in mol.GetAtoms() if atom.GetIsotope() > 0]

    # Вычисляем количество возможных связей (неявных и явных водородов) для каждого атома с изотопами
    isotope_bond_pairs = tuple(
        (mol.GetAtomWithIdx(atom_idx).GetIsotope(),
         mol.GetAtomWithIdx(atom_idx).GetNumImplicitHs() +
         len([nbr for nbr in mol.GetAtomWithIdx(atom_idx).GetNeighbors() if nbr.GetAtomicNum() == 1]))
        for atom_idx in isotopic_atoms
    )

    # Общее количество связей
    num_bonds = sum(bonds for _, bonds in isotope_bond_pairs)

    # Генерируем SMILES
    isotopic_smiles = Chem.MolToSmiles(mol)
    mol_new = Chem.MolFromSmiles(isotopic_smiles)
    isotopic_smiles = Chem.MolToSmiles(mol_new)

    return isotopic_smiles, len(isotopic_atoms), num_bonds, isotope_bond_pairs

def remove_hydrogen_from_atom(mol, atom_idx):
    mol = Chem.AddHs(mol)

    if atom_idx < 0 or atom_idx >= mol.GetNumAtoms():
        raise IndexError(f"Индекс атома {atom_idx} вне диапазона допустимых значений.")

    atom = mol.GetAtomWithIdx(atom_idx)

    hydrogens = [nbr.GetIdx() for nbr in atom.GetNeighbors() if nbr.GetAtomicNum() == 1]

    if hydrogens:
        # Удаляем водород
        mol.GetAtomWithIdx(hydrogens[0]).SetAtomicNum(0)
        mol = Chem.DeleteSubstructs(mol, Chem.MolFromSmarts('[#0]'))

        # Обновляем свойства атомов
        for atom in mol.GetAtoms():
            atom.UpdatePropertyCache()

        # Chem.SanitizeMol(mol)
        # mol = Chem.RemoveHs(mol)
    else:
        print(f"У атома с индексом {atom_idx} в молекуле {Chem.MolToSmiles(mol)} нет присоединенных атомов водорода.")

    return mol

def create_bond_between_molecules(mol1, mol2, atom_idx1, atom_idx2):
    # Создаем копии молекул для модификации
    mol1_copy = Chem.Mol(mol1)
    mol2_copy = Chem.Mol(mol2)

    # Удаляем водород у атомов, которые будем связывать
    mol1 = remove_hydrogen_from_atom(mol1_copy, atom_idx1)
    mol2 = remove_hydrogen_from_atom(mol2_copy, atom_idx2)

    # Определяем индексы для создания связи
    atom_idx2_shifted = atom_idx2 + mol1.GetNumAtoms()

    # Создаем объединенную молекулу
    combo = Chem.CombineMols(mol1, mol2)

    # Создаем связь
    editable_combo = Chem.EditableMol(combo)
    editable_combo.AddBond(atom_idx1, atom_idx2_shifted, Chem.BondType.SINGLE)

    # Возвращаем финальную молекулу
    return editable_combo.GetMol()

def create_bonds(smiles, single_distribution):
    # Создаем первую молекулу из SMILES
    mol1 = Chem.MolFromSmiles(smiles)

    # Проверка на корректность создания молекулы
    if mol1 is None:
        raise ValueError(f"Ошибка при создании молекулы из SMILES: {smiles}")

    # print(f"len(single_distribution) {len(single_distribution)}")
    # print(f"single_distribution {single_distribution}")

    # Цикл по single_distribution, чтобы создать связи
    for item in single_distribution:
        # print(f"type(item): {type(item)}, item: {item}")

        if not isinstance(item, tuple):
            raise ValueError(f"Ошибка: item не является кортежем {item}")
        if len(item) != 2:
            raise ValueError(f"Ошибка: item в single_distribution имеет неправильную длину: {item}")

        mol2_smiles, target_isotope = item

        # print(f"mol2_smiles {mol2_smiles}")
        # print(f"target_isotope {target_isotope}")

        # Пропускаем молекулу, если она равна "[33H]"
        if mol2_smiles == "[33H]":
            continue

        # Создаем молекулу из SMILES
        mol2 = Chem.MolFromSmiles(mol2_smiles)

        # Проверка на корректность создания молекулы
        if mol2 is None:
            raise ValueError(f"Ошибка при создании молекулы из SMILES: {mol2_smiles}")

        try:
            # Находим атом с изотопом 33 в mol2
            isotope_atom_mol2 = next(atom.GetIdx() for atom in mol2.GetAtoms() if atom.GetIsotope() == 33)
        except:
            raise ValueError(f"В молекуле {mol2_smiles} нет атома с изотопом 33. Проверьте корректность данных.")

        # Удаляем изотопную метку 33 с атома в mol2
        mol2.GetAtomWithIdx(isotope_atom_mol2).SetIsotope(0)

        # Находим атом в mol1 с соответствующим изотопом (индексы могут меняться после каждой итерации)
        atom_idx_mol1 = next(atom.GetIdx() for atom in mol1.GetAtoms() if atom.GetIsotope() == target_isotope)

        # Связываем молекулы
        mol1 = create_bond_between_molecules(mol1, mol2, atom_idx_mol1, isotope_atom_mol2)
        # print(f"{Chem.MolToSmiles(mol1)}")

    # 3. Удаляем изотопные метки десятков (10, 20, 30, ...)
    for atom in mol1.GetAtoms():
        isotope = atom.GetIsotope()
        if isotope % 10 == 0 and isotope != 0:  # Проверяем, что это десятка (10, 20, 30 и т.д.)
            atom.SetIsotope(0)  # Удаляем изотопную метку

    smiles = Chem.MolToSmiles(mol1)
    mol1 = Chem.MolFromSmiles(smiles)
    smiles = Chem.MolToSmiles(mol1)

    # Возвращаем результат
    return smiles

# Создаем глобальный кэш для функции
distribute_smiles_to_isotopes_cache = {}

def distribute_smiles_to_isotopes(comb, isotope_bond_pairs):
    # Создаем уникальный ключ для кэша
    cache_key = (comb, tuple(isotope_bond_pairs))
    if cache_key in distribute_smiles_to_isotopes_cache:
        return distribute_smiles_to_isotopes_cache[cache_key]

    # Извлекаем номера изотопов и их вместимости
    isotope_numbers = [pair[0] for pair in isotope_bond_pairs]
    isotope_capacities = {pair[0]: pair[1] for pair in isotope_bond_pairs}

    # Определяем изотопы с номерами десятков
    tens_isotopes = [isotope for isotope in isotope_numbers if isotope % 10 == 0]

    # Изотопы, на которых должно оставаться 1 свободное место, присутствующие в isotope_bond_pairs
    isotopes_with_free_space = [num for num in [33, 99] if num in isotope_numbers]

    # Сет для хранения уникальных распределений по составу SMILES на изотопах
    unique_distributions = set()
    # Список для хранения корректных и уникальных распределений
    valid_assignments = []

    # Генерируем все возможные комбинации размещения SMILES на изотопах
    for assignment in product(isotope_numbers, repeat=len(comb)):
        counts = Counter(assignment)
        # Проверяем ограничения вместимости для каждого изотопа
        if all(counts[iso] <= isotope_capacities[iso] for iso in counts):
            # Проверяем, что на изотопах с требуемым свободным местом условие выполнено
            free_space_condition = True
            for iso_num in isotopes_with_free_space:
                iso_capacity = isotope_capacities[iso_num]
                iso_used = counts.get(iso_num, 0)
                if iso_used > iso_capacity - 1:
                    free_space_condition = False
                    break
            if free_space_condition:
                # Проверяем, что каждый изотоп с номером десятков содержит хотя бы один SMILES
                if all(iso in assignment for iso in tens_isotopes):
                    # Создаем словарь изотоп -> список SMILES
                    isotope_to_smiles = defaultdict(list)
                    for smile, iso in zip(comb, assignment):
                        isotope_to_smiles[iso].append(smile)
                    # Представляем распределение как кортеж пар (номер изотопа, кортеж SMILES), отсортированных по номеру изотопа и SMILES
                    distribution = tuple(sorted((iso, tuple(sorted(smiles))) for iso, smiles in isotope_to_smiles.items()))
                    # Проверяем уникальность распределения
                    if distribution not in unique_distributions:
                        unique_distributions.add(distribution)
                        # Создаем пары (SMILES, номер изотопа)
                        smile_iso_pairs = tuple(zip(comb, assignment))
                        valid_assignments.append(smile_iso_pairs)

    # В конце сохраняем результат в кэше
    distribute_smiles_to_isotopes_cache[cache_key] = valid_assignments
    return valid_assignments

# Кэш для функции
constrained_compositions_cache = {}
#     Генерирует все композиции целого числа n на k неотрицательных целых чисел, где counts[i] <= max_counts[i]
def constrained_compositions(n, k, max_counts):
    # Преобразуем список max_counts в кортеж для хэширования
    cache_key = (n, k, tuple(max_counts))

    # Если результат уже есть в кэше, возвращаем его
    if cache_key in constrained_compositions_cache:
        return constrained_compositions_cache[cache_key]

    result = []

    # Основная логика функции
    if k == 1:
        if 0 <= n <= max_counts[0]:
            result.append([n])
    else:
        for i in range(0, min(n, max_counts[0]) + 1):
            for tail in constrained_compositions(n - i, k - 1, max_counts[1:]):
                result.append([i] + tail)

    # Сохраняем результат в кэш перед возвратом
    constrained_compositions_cache[cache_key] = result
    return result

# Создаем глобальный кэш для функции
generate_smiles_combinations_cache = {}
def generate_smiles_combinations(single_isotopic_smiles, current_smiles):
    # Создаем уникальный ключ для кэша
    cache_key = (single_isotopic_smiles, tuple(sorted(current_smiles)))
    if cache_key in generate_smiles_combinations_cache:
        return generate_smiles_combinations_cache[cache_key]

    combined_smiles = set()  # Используем множество для хранения уникальных комбинаций SMILES

    # Разбираем данные из single_isotopic_smiles
    smiles, num_isotopic_atoms, num_bonds, isotope_bond_pairs = single_isotopic_smiles

    # print(f"isotope_bond_pairs {isotope_bond_pairs}")
    # print(num_bonds)

    if num_isotopic_atoms == 1:
        start = num_isotopic_atoms
        # finish = num_bonds
        finish = 2
    else:
        start = num_isotopic_atoms - 1
        finish = 2
        # finish = num_isotopic_atoms
        # # Если нужны абсолютно все комбинации (+ комбинации со всеми заменами водородов на радикалы)
        # finish = num_bonds

    # Уникальные SMILES и их количество из current_smiles
    smiles_counts = Counter(current_smiles)
    unique_smiles = list(smiles_counts.keys())

    # Для хранения обработанных комбинаций
    processed_combs = set()

    # Генерируем комбинации из current_smiles в количестве от start до finish
    for num_comb in tqdm(range(start, finish), desc="Generating SMILES combinations"):
        # print(f"{num_comb}          num_comb")
        # print(f"Количество SMILES в комбинации: {num_comb}")

        if num_comb == 1:
            # Простая логика для случая, когда количество комбинаций равно 1
            for smile in unique_smiles:
                comb = (smile,)
                # print(f"Сгенерированная комбинация (comb): {comb}")

                distributed_smiles = distribute_smiles_to_isotopes(comb, isotope_bond_pairs)
                # print(f"Распределенные SMILES для {comb}: {distributed_smiles}")

                # Создаем отдельную комбинацию для каждого набора в distributed_smiles
                for single_distribution in distributed_smiles:
                    # print(f"Распределение: {single_distribution}")
                    try:
                        # print(f"single_distribution до create_bonds: {single_distribution}")
                        for item in single_distribution:
                            # print(f"type(item) до create_bonds: {type(item)}, item: {item}")

                            if not isinstance(item, tuple):
                                raise ValueError(f"Ошибка до create_bonds: item не является кортежем {item}")
                            if len(item) != 2:
                                raise ValueError(f"Ошибка до create_bonds: item в single_distribution имеет неправильную длину: {item}")

                        combined_entry = create_bonds(smiles, single_distribution)
                        combined_smiles.add(combined_entry)
                        # print(f"Добавлена новая комбинация: {combined_entry}")
                    except Exception as e:
                        print(f"Ошибка при создании комбинации с {single_distribution} и {smiles}: {e}")

        else:

            # Получаем максимальное количество для каждого SMILES
            max_counts = [min(num_comb, smiles_counts[smile]) for smile in unique_smiles]

            # Генерируем все комбинации счетчиков с заданной суммой и ограничениями
            for counts in constrained_compositions(num_comb, len(unique_smiles), max_counts):
                # Создаем комбинацию SMILES на основе счетчиков
                comb = []
                for smile, count in zip(unique_smiles, counts):
                    comb.extend([smile] * count)
                comb = tuple(sorted(comb))
                # Проверяем, не обработали ли мы уже эту комбинацию
                if comb in processed_combs:
                    continue
                processed_combs.add(comb)
                # print(f"Комбинация SMILES: {comb}")

                # Распределяем эти SMILES по изотопам
                distributed_smiles = distribute_smiles_to_isotopes(comb, isotope_bond_pairs)

                # print(distributed_smiles)

                # Создаем отдельную комбинацию для каждого набора в distributed_smiles
                for single_distribution in distributed_smiles:
                    combined_entry = create_bonds(smiles, single_distribution)
                    combined_smiles.add(combined_entry)

        # print(f"Количество уникальных комбинаций SMILES: {len(combined_smiles)}")
    # В конце сохраняем результат в кэше
    generate_smiles_combinations_cache[cache_key] = list(combined_smiles)
    return list(combined_smiles)

def process_isotopic_smiles_for_smarts(is_position_end, smiles):
    # print(f"Обрабатываемый SMILES: {smiles}")

    mol = Chem.MolFromSmiles(smiles)

    if mol is None:
        raise ValueError(f"Ошибка: Не удалось создать молекулу из SMILES: {smiles}")

    # Получаем обязательные изотопы
    binding_isotope = [99, 99]

    # Считаем атомы с неявными водородами
    num_atoms = mol.GetNumAtoms()
    num_implicit_hs = [mol.GetAtomWithIdx(i).GetNumImplicitHs() for i in range(num_atoms)]
    # print(f"Неявные водороды на атомах: {num_implicit_hs}")

    # Количество атомов, способных образовывать связи (имеют неявные водороды)
    atoms_with_hydrogens = [i for i in range(num_atoms) if num_implicit_hs[i] > 0]
    # Если не найдено атомов с неявными водородами, проверяем явные водороды
    if not atoms_with_hydrogens:
        # print("Не найдено атомов с неявными водородами, проверяем явные водороды.")

        # Считаем атомы с явными водородами
        num_explicit_hs = [mol.GetAtomWithIdx(i).GetNumExplicitHs() for i in range(num_atoms)]
        atoms_with_hydrogens = [i for i in range(num_atoms) if num_explicit_hs[i] > 0]

        # Если не найдено ни одного атома с водородами, поднимаем ошибку
        if not atoms_with_hydrogens:
            raise ValueError("Нет атомов, которые могут образовывать связи (нет ни неявных, ни явных водородов).")

    # print(f"Атомы с неявными водородами: {atoms_with_hydrogens}")

    # Минимальное и максимальное количество неявных водородов (количество связей)
    min_hs = min(num_implicit_hs[i] for i in atoms_with_hydrogens)
    # max_hs = len(atoms_with_hydrogens)
    # Если нужны абсолютно все комбинации
    max_hs = sum(num_implicit_hs[i] for i in atoms_with_hydrogens)

    if len(atoms_with_hydrogens) == 1:
        min_hs = 1
    elif min_hs > max_hs:
        min_hs = 2

    # print(f"min_hs: {min_hs}, max_hs: {max_hs}")

    # Генерируем SMILES с изотопами
    all_isotopic_smiles = []
    generated_smiles = set()  # Множество для уникальных SMILES

    for num_implicit_hydrogens in range(min_hs, max_hs + 1):
        # print(f"Текущие num_implicit_hydrogens: {num_implicit_hydrogens}")

        if not is_position_end:
            if (len(atoms_with_hydrogens) > 2):
                # Если не конец, генерируем с циклом по числу изотопов
                for num_isotopes in range(3, len(atoms_with_hydrogens) + 1):
                    isotopes = binding_isotope + [10 * i for i in range(1, num_isotopes - 1)]
                    smiles_with_isotopes = generate_isotopic_smiles(mol, isotopes, num_implicit_hydrogens)
                    # print(f"Сгенерированные SMILES и связи (не конец): {smiles_with_isotopes}")

            else:
                # Генерируем SMILES с одним изотопом
                smiles_with_isotopes = generate_isotopic_smiles(mol, binding_isotope, num_implicit_hydrogens)
                # print(f"Сгенерированные SMILES и связи (длина 1): {smiles_with_isotopes}")

                # # Меняем количество связей на 1 для всех пар (SMILES, количество изотопных атомов, количество связей)
                # smiles_with_isotopes = [(smi, num_isotopic_atoms, 1, isotope_bond_pairs) for smi, num_isotopic_atoms, _, isotope_bond_pairs in smiles_with_isotopes]
                # print(f"Сгенерированные SMILES и связи (длина 1): {smiles_with_isotopes}")

            # Добавляем уникальные SMILES в множество
            for smi, num_isotopic_atoms, bonds, isotope_bond_pairs in smiles_with_isotopes:
                if smi not in generated_smiles:
                    generated_smiles.add(smi)
                    all_isotopic_smiles.append((smi, num_isotopic_atoms, bonds, isotope_bond_pairs))

        else:
            # Если это конец, генерируем один SMILES с одним изотопом
            smiles_with_isotopes = generate_isotopic_smiles(mol, binding_isotope, num_implicit_hydrogens)

            # Меняем количество связей на 1 для всех пар (SMILES, количество изотопных атомов, количество связей)
            smiles_with_isotopes = [(smi, num_isotopic_atoms, 2, isotope_bond_pairs) for
                                    smi, num_isotopic_atoms, _, isotope_bond_pairs in smiles_with_isotopes]
            # print(f"Сгенерированные SMILES и связи (конец, изменены связи на 1): {smiles_with_isotopes}")

            # Добавляем уникальные SMILES в множество
            for smi, num_isotopic_atoms, bonds, isotope_bond_pairs in smiles_with_isotopes:
                if smi not in generated_smiles:
                    generated_smiles.add(smi)
                    all_isotopic_smiles.append((smi, num_isotopic_atoms, bonds, isotope_bond_pairs))

    # # Проверка, что все результаты добавлены
    # print(f"Итоговые сгенерированные SMILES для текущей части: {all_isotopic_smiles}")

    return all_isotopic_smiles


def get_smarts_for_separator(is_position_end, separator, smiles):
    # Словарь с основными соответствиями SMARTS -> separator
    smarts_dict = {
        '[#6]=[#6]': ['-CH=CH-', '-C=C-', '-C=C='],  # Двойная связь углерод-углерод
        '[#6]-[#6]': ['-C-C-', '-CH-CH-'],  # Одинарная связь углерод-углерод
        '[#6]': ['-C-'],  # Один углерод
        '[#6]-[#7]': ['-C-N-'],  # Связь углерод-азот
        '[#7]': ['-N-'],  # Азот
    }

    # Универсальный словарь для общих случаев
    universal_smarts_dict = {
        '[#6]~[#6]': ['-C-', '-CH-CH-', '-CH=CH-', '-C=C-', '-C=C='],  # Углерод-углерод (любой тип связи)
        '[#6]~[#7]': ['-C-N-'],  # Углерод-азот (любой тип связи)
    }

    # Преобразуем SMILES запись в молекулу
    mol = Chem.MolFromSmiles(smiles)
    if not mol:
        raise ValueError(f"Не удалось создать молекулу из SMILES: {smiles}")

    # print(f"smiles {smiles}")
    # Создаем переменную smarts_pattern, которая по умолчанию пустая
    # smarts_pattern = ""
    found_match = False  # Флаг для отслеживания нахождения совпадения

    # Поиск по основному словарю
    for smarts_pattern_key, separators in smarts_dict.items():
        # print(smarts_pattern_key)
        if separator in separators:  # Проверяем, есть ли separator в списке значений
            smarts_mol = Chem.MolFromSmarts(smarts_pattern_key)
            if mol.HasSubstructMatch(smarts_mol):
                # print(f"SMARTS pattern 1 {Chem.MolToSmiles(smarts_mol)}")
                # smarts_pattern = smarts_pattern_key  # Сохраняем найденный паттерн
                found_match = True  # Устанавливаем флаг нахождения совпадения
                break

    # print(smarts_pattern)
    # Если в основном словаре не найдено совпадений, проверяем в универсальном словаре
    if not found_match:
        # Поиск по универсальному словарю
        for smarts_pattern_key, separators in universal_smarts_dict.items():
            if separator in separators:  # Проверяем, есть ли separator в списке значений
                smarts_mol = Chem.MolFromSmarts(smarts_pattern_key)
                if mol.HasSubstructMatch(smarts_mol):
                    # print(f"SMARTS pattern 2 {Chem.MolToSmiles(smarts_mol)}")
                    # smarts_pattern = smarts_pattern_key  # Сохраняем найденный паттерн
                    found_match = True  # Устанавливаем флаг нахождения совпадения
                    break
        # print(smarts_pattern_key)
    # Если ничего не найдено, выводим ошибку
    if not found_match:
        raise ValueError(f"Не удалось найти SMARTS паттерн для separator: {separator}")

    # print(f"SMARTS pattern {Chem.MolToSmiles(smarts_mol)}")

    isotopic_smiles_smarts = process_isotopic_smiles_for_smarts(is_position_end, smiles)
    # print(f"isotopic_smiles SMARTS {len(isotopic_smiles_smarts)} {isotopic_smiles_smarts}")

    # Список для сохранения подходящих SMILES
    valid_smiles_list = []

    # Проход по каждому SMILES из isotopic_smiles_smarts
    for smi, num_isotopic_atoms, bonds, isotope_bond_pairs in isotopic_smiles_smarts:
    # for i, (smi, num_isotopic_atoms, bonds, isotope_bond_pairs) in enumerate(isotopic_smiles_smarts):
    #     print(f"\nОбрабатываем SMILES {i + 1}/{len(isotopic_smiles_smarts)}: {smi}")
        mol_isotopic = Chem.MolFromSmiles(smi)
        if not mol_isotopic:
            print(f"Не удалось создать молекулу из SMILES: {smi}")
            continue

        # Находим атомы с изотопом 99
        isotopic_atoms = [atom.GetIdx() for atom in mol_isotopic.GetAtoms() if atom.GetIsotope() == 99]
        # print(f"isotopic_atoms {isotopic_atoms}")
        # Проверка, что два изотопных атома найдены
        if len(isotopic_atoms) != 2:
            continue

        # Находим соединители между двумя атомами с изотопом 99
        path_between_isotopes = Chem.rdmolops.GetShortestPath(mol_isotopic, isotopic_atoms[0], isotopic_atoms[1])
        # print(f"path_between_isotopes {path_between_isotopes}")

        # Проверяем, что есть атомы между изотопами (не только сами изотопы)
        if len(path_between_isotopes) > 2:
            # Исключаем изотопные атомы из пути, оставляем только соединительные атомы
            connector_atoms = [atom_idx for atom_idx in path_between_isotopes if atom_idx not in isotopic_atoms]
            # print(f"connector_atoms (после исключения изотопов): {connector_atoms}")

            # Проверка: пропускать, если любой из соединительных атомов является ароматическим или находится в ароматическом кольце
            skip_smiles = False
            for atom_idx in connector_atoms:
                atom = mol_isotopic.GetAtomWithIdx(atom_idx)
                if atom.GetIsAromatic() or atom.IsInRing() and Chem.rdMolDescriptors.CalcNumAromaticRings(
                        mol_isotopic) > 0:
                    skip_smiles = True
                    break

            if skip_smiles:
                print(f"Пропущено {smi} из {smiles}: атомы соединителя содержат ароматические атомы или находятся в ароматическом кольце")
                continue  # Пропускаем SMILES

            # Попробуем извлечь соединитель как подструктуру
            try:
                submol = Chem.PathToSubmol(mol_isotopic, connector_atoms)
            except Exception as e:
                print(f"Ошибка при извлечении подструктуры: {e}")
                continue
            # print(f"submol SMILES {Chem.MolToSmiles(submol)}")

            # Удаляем атомы с изотопом 99 из подструктуры, если такие есть
            submol_editable = Chem.EditableMol(submol)

            # Собираем индексы атомов с изотопом 99 для удаления
            atoms_to_remove = [atom.GetIdx() for atom in submol.GetAtoms() if atom.GetIsotope() == 99]

            # Удаляем атомы в обратном порядке, чтобы избежать проблем с индексами
            for atom_idx in sorted(atoms_to_remove, reverse=True):
                # print(f"Удаление изотопного атома {atom_idx} из подструктуры")
                submol_editable.RemoveAtom(atom_idx)

            # Преобразуем редактируемую молекулу обратно в молекулу
            submol = submol_editable.GetMol()

            # print(f"submol SMILES без 99 {Chem.MolToSmiles(submol)}")

            # Сравниваем количество атомов в submol и в smarts_mol
            submol_atom_count = submol.GetNumAtoms()
            smarts_atom_count = smarts_mol.GetNumAtoms()

            # print(f"submol_atom_count {submol_atom_count}")
            # print(f"smarts_atom_count {smarts_atom_count}")

            # Если количество атомов совпадает, проверяем через HasSubstructMatch
            if submol_atom_count == smarts_atom_count and submol.HasSubstructMatch(smarts_mol):
                # print("SMARTS и разделитель совпали!")
                # Удаляем атомы подструктуры из исходной молекулы
                editable_mol = Chem.EditableMol(mol_isotopic)

                # Удаляем атомы соединителя
                for atom_idx in connector_atoms:
                    editable_mol.RemoveAtom(atom_idx)

                # Создаем новую молекулу без удаленных атомов
                mol_without_connector = editable_mol.GetMol()

                atoms_with_99 = [atom.GetIdx() for atom in mol_without_connector.GetAtoms() if atom.GetIsotope() == 99]
                # print(atoms_with_99)
                if len(atoms_with_99) == 2:
                    # Генерируем новый SMILES
                    new_smi = Chem.MolToSmiles(mol_without_connector)
                    # print(f"new_smi {new_smi}")
                    # Используем calculate_num_bonds для получения 4 параметров
                    full_smi_info = calculate_num_bonds(new_smi)

                    # Добавляем SMILES с 4 параметрами в список
                    valid_smiles_list.append(full_smi_info)
                    # break # Останавливаем цикл после нахождения одного подходящего SMILES

    # print(f"valid_smiles_list {valid_smiles_list}")
    # Возвращаем список подходящих SMILES
    return valid_smiles_list

# Создаем глобальный кэш для функции
generate_combination_cache = {}

def generate_combination(radical, radical_db, radical_components, separator):
    # Создаем ключ для кэша на основе radical и separator
    cache_key = (radical, separator)
    if cache_key in generate_combination_cache:
        return generate_combination_cache[cache_key]

    # 1. Разбиваем радикал на части
    parts = split_radical(radical)
    print(f"   Части радикала: {parts}")
    # Список для проверки
    alkyl_aromatic_hetero_list = {"[Aryl]", "[Heterocyclyl]", "[Heterocyclyl Aromatic]", "[NHeterocyclyl]"}
    # Дополнительные радикалы для добавления (как список)
    additional_radicals_list = [
        "Halogens",
        "Trifluoromethyl",
        "Nitrile",
        "Nitro",
        "Sulfo",
        "S(=O)(=O)N",
        "Carboxylic acid",
        "Methyl",
        "Hydroxy",
        "N",
        "Amine-Me-H",
        "Amine-Et-H",
        "Amine-Me-Me",
        "Amine-Me-Et",
        "Amine-Et-Et",
        "Amine-Et-OH",
        "Trifluoromethanamine",
        "Amide-H-H",
        "Amide-Me-H",
        "Amide-Et-H",
        "Amide-Me-Me",
        "Amide-Me-Et",
        "Amide-Et-Et",
        "Amide-Et-OH",
        "Amide-(2-oxa-7-azaspiro[3.5]nonane)",
        "Amide-(morpholine)",
        "Amide-(piperazine)",
        "Amide-(piperidine)",
        "Amide-(pyrrolidine)",
        "Amide-(succinimide)",
        "Amide-(thiomorpholine dioxide)",
        "Alkoxy-Me",
        "Trifluoromethoxy",
        "Sulfone-Me",
        "Sulfone-Et",
    ]

    # Объединяем дополнительные радикалы в строку через вертикальные линии
    additional_radicals = "|".join(additional_radicals_list)
    # # Проверяем, есть ли в parts элемент из alkyl_aromatic_hetero_list и является ли он последним
    # if any(part in alkyl_aromatic_hetero_list for part in parts) and parts[-1] in alkyl_aromatic_hetero_list:
    #     print(f"   Последний элемент в списке является из alkyl_aromatic_hetero_list: {parts[-1]}")
    #     # Добавляем дополнительные радикалы после последнего элемента
    #     parts.append(f"[{additional_radicals}]")
    #     print(f"   После добавления дополнительных радикалов: {parts}")

    # 2. Извлекаем молекулы для каждой части радикала
    molecules = extract_molecules(parts, radical_db, radical_components)
    # print(f"   Молекулы по частям: {molecules}")

    # Переменная для хранения SMILES-записей, которые будем связывать
    current_smiles = []

    # 3. Обрабатываем части радикала с конца
    for i in reversed(range(len(molecules))):
        is_position_start = i == 0
        is_position_end = i == len(molecules) - 1

        all_isotopic_smiles = []

        # Проходимся по всем молекулам текущей части
        for smiles in molecules[i]:
            isotopic_smiles = []
            # print(f"smiles {smiles}")

            # Если is_position_start и separator не пустой, используем функцию для получения SMARTS
            if is_position_start and separator:
                # print(f"SMILES (+separator): {smiles}")
                isotopic_smiles = get_smarts_for_separator(is_position_end, separator, smiles)
                # print(f"isotopic_smiles {isotopic_smiles}")
            else:
                # Проверка на наличие изотопов
                if "[99" in smiles or "[33" in smiles:
                    if ("[99" in smiles and is_position_start) or ("[33" in smiles and not is_position_start):
                        # Если SMILES уже содержит изотопы, то используем функцию calculate_num_bonds
                        smiles, num_isotopic_atoms, num_bonds, isotope_bond_pairs = calculate_num_bonds(smiles)

                        # Добавляем SMILES и количество связей в список isotopic_smiles
                        isotopic_smiles.append((smiles, num_isotopic_atoms, num_bonds, isotope_bond_pairs))
                    else:
                        # Пропускаем этот SMILES, если он не соответствует условиям
                        continue

                else:
                    # Иначе генерируем через process_isotopic_smiles
                    isotopic_smiles.extend(process_isotopic_smiles(is_position_start, is_position_end, smiles))

            all_isotopic_smiles.extend(isotopic_smiles)

        # print(f"Все изотопные SMILES: {all_isotopic_smiles}")

        # Удаляем 1 водород с атомов с изотопом 99 (потом будет нужен для образования связи).
        for idx, smiles_data in enumerate(all_isotopic_smiles):
            # print(f"Элемент {idx}: {smiles_data}, длина: {len(smiles_data)}")
            if len(smiles_data) != 4:
                print(f"Ошибка: ожидалось 4 значения, но получено {len(smiles_data)} для элемента {smiles_data}")
                continue  # Пропускаем такие элементы

            smi, num_isotopic_atoms, num_bonds, isotope_bond_pairs = smiles_data


            mol1 = Chem.MolFromSmiles(smi)

            # Проверка на корректность создания молекулы
            if mol1 is None:
                raise ValueError(f"Ошибка при создании молекулы из SMILES: {smi}")

            # Находим все атомы с изотопом 99
            atoms_with_99 = [atom.GetIdx() for atom in mol1.GetAtoms() if atom.GetIsotope() == 99]

            # Проходим по каждому атому с изотопом 99
            for atom_with_99_idx in atoms_with_99:
                # Удаляем один атом водорода с атома с изотопом 99
                mol1 = remove_hydrogen_from_atom(mol1, atom_with_99_idx)

            # Преобразуем молекулу обратно в SMILES
            smi = Chem.MolToSmiles(mol1)

            # Заново создаем молекулу из нового SMILES и снова преобразуем в SMILES (чтобы убрать лишние водороды)
            mol1 = Chem.MolFromSmiles(smi)
            smi = Chem.MolToSmiles(mol1)

            # Обновляем SMILES в all_isotopic_smiles
            all_isotopic_smiles[idx] = (smi, num_isotopic_atoms, num_bonds, isotope_bond_pairs)

        # print(f"Все изотопные SMILES после удаления водородов: {all_isotopic_smiles}")

        if is_position_end:
            # Для последней части сохраняем все SMILES
            # Извлекаем только SMILES из current_smiles для генерации комбинаций
            current_smiles = [smi for smi, _, _, _ in all_isotopic_smiles]
            # print(f"Все изотопные SMILES последняя позиция: {current_smiles}")
        else:
            new_combinations = []
            # print(f"Все изотопные SMILES в комбинациях: {all_isotopic_smiles}")
            for single_isotopic_smiles in all_isotopic_smiles:
                combinations = generate_smiles_combinations(single_isotopic_smiles, current_smiles)
                # current_smiles = []
                # print(len(combinations))
                # print(combinations)
                new_combinations.extend(combinations)

            # Сохраняем только что сгенерированные комбинации
            current_smiles = new_combinations
    # print(f"   Финальные структуры в SMILES: {current_smiles}\n\n")
    # print(f"   Финальные структуры в SMILES (количество): {len(current_smiles)}\n\n")
    # В конце сохраняем результат в кэше
    generate_combination_cache[cache_key] = current_smiles
    return current_smiles

# Функция для разделения строки на радикалы с учетом содержимого в квадратных скобках
def split_radicals(value):
    # print(f"Обрабатываем value: {value}")  # Выводим значение перед обработкой

    # Убираем "and others" и "and other"
    value = re.sub(r'\band others?\b', '', value).strip()

    # Инициализируем список для хранения содержимого квадратных скобок
    square_brackets = []

    # Счетчик для меток квадратных скобок
    bracket_counter = 1

    # Регулярное выражение для поиска квадратных скобок и их содержимого
    bracket_pattern = r'\[([^\]]+)\]'

    # Замена всех квадратных скобок на метки "square_{номер}_brackets"
    def replace_brackets(match):
        nonlocal bracket_counter
        square_brackets.append(match.group(1))  # Сохраняем содержимое квадратных скобок
        replacement = f"square_{bracket_counter}_brackets"  # Метка с подчеркиванием и счетчиком
        bracket_counter += 1
        return replacement

    # Заменяем квадратные скобки в исходной строке на метки
    value = re.sub(bracket_pattern, replace_brackets, value)

    # Строгое разделение строки по разделителям " and/or ", " and ", " or ", ",", ";"
    radicals = re.split(r'(?: and/or | and | or |[,;])', value)

    result = []

    # Функция для генерации всех комбинаций вариантов квадратных скобок
    def expand_brackets(base_string):
        # Регулярное выражение для поиска меток, которые содержат только цифры после "square_{номер}_brackets"
        matches = re.findall(r'square_(\d+)_brackets', base_string)
        if not matches:
            return [base_string]  # Если нет квадратных скобок, возвращаем строку как есть

        combinations = [base_string]

        for match in matches:
            idx = int(match) - 1  # Извлекаем индекс содержимого квадратных скобок
            # print(idx)
            if idx >= len(square_brackets):  # Проверка, чтобы индекс был корректным
                print(f"Ошибка: индекс {idx} выходит за пределы списка square_brackets для строки: {base_string}")
                continue

            # Проверяем, есть ли число после метки square_{номер}_brackets
            number_after_brackets_match = re.search(rf'square_{idx + 1}_brackets(\d+)', base_string)
            # print(number_after_brackets_match)
            num_combinations = 1  # По умолчанию одна комбинация
            if number_after_brackets_match:
                num_combinations = int(number_after_brackets_match.group(1))  # Извлекаем число после метки
                # Удаляем это число из всех комбинаций
                combinations = [re.sub(rf'(square_{idx + 1}_brackets)(\d+)', r'\1', comb) for comb in combinations]
                # print(num_combinations)

            elements = [el.strip() for el in square_brackets[idx].split(',')]  # Получаем элементы в скобках

            # Генерация всех комбинаций элементов
            element_combinations = list(itertools.combinations_with_replacement(elements, num_combinations))

            new_combinations = []
            for comb in combinations:
                for element_comb in element_combinations:
                    # Соединяем элементы вертикальной линией
                    # print(element_combinations)
                    combined_elements = '|'.join(element_comb)
                    # print(combined_elements)
                    # Заменяем метку на текущую комбинацию
                    new_combinations.append(re.sub(f'square_{idx + 1}_brackets', f'[{combined_elements}]', comb))
            combinations = new_combinations

        return combinations

    # Обрабатываем каждый радикал
    for radical in radicals:
        expanded_radicals = expand_brackets(radical)  # Генерация всех возможных вариантов
        # Удаляем лишние пробелы и точки в начале и конце радикала
        expanded_radicals = [rad.strip(" .") for rad in expanded_radicals]
        # Проверяем, не является ли радикал пустым
        expanded_radicals = [rad for rad in expanded_radicals if rad]
        result.extend(expanded_radicals)  # Добавляем все комбинации в результат

    return result


# Функция для обработки ключей радикалов
def process_radical_key(key):
    # Список допустимых радикалов
    allowed_radicals = set([
        'R1', 'R1a', 'R1b', 'R1c', 'R1d', 'R1e', 'R2', 'R2a', 'R2b', 'R2c', 'R2d', 'R2e',
        'R3', 'R3a', 'R3b', 'R3c', 'R3d', 'R3e', 'R4', 'R4a', 'R4b', 'R4c', 'R4d', 'R4e',
        'R5', 'R5a', 'R5b', 'R5c', 'R5d', 'R5e', 'R', 'X'
    ])

    # Список допустимых соединителей и связей
    allowed_connectors = ['C=C', 'C-N', 'C-C', 'CH=CH', 'CH-CH', 'N', 'C']

    processed_keys = set()
    bond_info = ''  # Строка для хранения информации о связях

    # Если ключ соответствует одному из допустимых радикалов
    if key in allowed_radicals:
        processed_keys.add(key)
        return processed_keys, bond_info

    # Обработка случаев с соединительными элементами (например, "R1a-N-R1b")
    for connector in allowed_connectors:
        if connector in key:
            # Проверяем наличие допустимой связи (например, "-", "=" или "")
            bond_match = re.search(r'([-=]*)({0})([-=]*)'.format(connector), key)
            if bond_match:
                # Разделяем ключ на два радикала по найденному соединению
                parts = re.split(f'{bond_match.group(1)}{connector}{bond_match.group(3)}', key)

                # Проверяем, что у нас два радикала
                if len(parts) == 2:
                    radical_1 = parts[0].strip()  # Левый радикал
                    radical_2 = parts[1].strip()  # Правый радикал

                    # Проверяем, содержатся ли радикалы в списке допустимых
                    if radical_1 in allowed_radicals and radical_2 in allowed_radicals:
                        # Формируем строку с радикалами и связями
                        bond_left = bond_match.group(1) if bond_match.group(1) else '-'  # Добавляем "-" по умолчанию, если связь пустая
                        bond_right = bond_match.group(3) if bond_match.group(3) else '-'  # Добавляем "-" по умолчанию

                        # Записываем строку в формате {bond_left}{connector}{bond_right}
                        bond_info = f"{bond_left}{connector}{bond_right}"

                        # В processed_keys сохраняем ключ в формате {radical_1}|{radical_2}
                        processed_keys.add(f"{radical_1}|{radical_2}")

                        return processed_keys, bond_info
                else:
                    print(f"Неверная обработка радикала: {key}")

            match = re.match(r'({0})(R\d+[a-e])(R\d+[a-e])'.format(connector), key)
            if match:
                # Если нашли соответствие, разделяем ключ
                radical_1 = match.group(2)
                radical_2 = match.group(3)

                # Проверяем, содержатся ли радикалы в списке допустимых
                if radical_1 in allowed_radicals and radical_2 in allowed_radicals:
                    # Связи по умолчанию будут "-"
                    bond_left = '-'
                    bond_right = '-'

                    # Записываем строку в формате {bond_left}{connector}{bond_right}
                    bond_info = f"{bond_left}{connector}{bond_right}"

                    # В processed_keys сохраняем ключ в формате {radical_1}|{radical_2}
                    processed_keys.add(f"{radical_1}|{radical_2}")

                    return processed_keys, bond_info

    # Проверка на диапазон радикалов (например, "R1a-d")
    match = re.match(r'(R\d+[a-e])-([a-e])', key)
    if match:
        base_radical = match.group(1)[:-1]
        start_suffix = match.group(1)[-1]
        end_suffix = match.group(2)
        for i in range(ord(start_suffix), ord(end_suffix) + 1):
            processed_keys.add(f"{base_radical}{chr(i)}")
        return processed_keys, bond_info

    # Обработка случаев "R1a,c" -> "R1a", "R1c"
    match = re.match(r'(R\d+[a-e]),([a-e])', key)
    if match:
        base_radical = match.group(1)[:-1]  # "R1" часть
        first_suffix = match.group(1)[-1]  # "a" часть
        second_suffix = match.group(2)  # "c" часть
        processed_keys.add(f"{base_radical}{first_suffix}")  # "R1a"
        processed_keys.add(f"{base_radical}{second_suffix}")  # "R1c"
        return processed_keys, bond_info

    # Обработка ключей с разделителями ",", "=", "-"
    # Например, "R1a=R1b", "R1,R2", "R1a-R1b"
    match = re.match(r'({0})[=,-]|, ({0})'.format('|'.join(allowed_radicals)), key)
    if match:
        split_keys = re.split(r'[=,-]', key)  # Разделяем по любому из символов "=", "-"
        for sub_key in split_keys:
            sub_key = sub_key.strip()
            if sub_key in allowed_radicals:
                processed_keys.add(sub_key)
        return processed_keys, bond_info

    match = re.match(r'({0})({0})'.format('|'.join(allowed_radicals)), key)
    if match:
        # Разделяем радикалы без явного разделителя
        split_keys = [match.group(1), match.group(2)]
        for sub_key in split_keys:
            sub_key = sub_key.strip()
            if sub_key in allowed_radicals:
                processed_keys.add(sub_key)
        return processed_keys, bond_info


def update_radicals_dict(radical_to_atom, radicals_dict):
    # print(radicals_dict)
    updated = True

    while updated:
        updated = False  # Флаг для отслеживания изменений

        # Проходим по каждому радикалу в radical_to_atom
        for radical_key in radical_to_atom.keys():
            if radical_key not in radicals_dict:
                # Проверяем, является ли радикал в формате "R{число}{буква}"
                match = re.match(r'R([1-5])([a-e])', radical_key)
                if match:
                    base_key = f"R{match.group(1)}"  # Формируем ключ "R{число}" (например, "R1" для "R1a")

                    # Проверяем, есть ли базовый ключ (например, "R1") в radicals_dict
                    if base_key in radicals_dict:
                        # Если базовый ключ есть, копируем его данные для нового радикала с буквой (например, "R1a")
                        radicals_dict[radical_key] = radicals_dict[base_key]
                        # print(radicals_dict)
                        updated = True  # Устанавливаем флаг, что был сделан апдейт

                # Если формат радикала без буквы, например, "R{число}"
                else:
                    match_simple = re.match(r'R([1-5])$', radical_key)
                    if match_simple:
                        base_key_number = match_simple.group(1)

                        # Проверяем, есть ли радикалы с таким же числом и буквой, например, "R1a", "R1b"
                        matching_keys_with_letters = [key for key in radical_to_atom if
                                                      key.startswith(f"R{base_key_number}")
                                                      and re.match(r'R[1-5][a-e]', key)]

                        if matching_keys_with_letters:
                            # Создаем новые записи для каждого радикала с буквой, скопировав данные из общего ключа
                            for lettered_key in matching_keys_with_letters:
                                if lettered_key not in radicals_dict:
                                    radicals_dict[lettered_key] = radicals_dict[radical_key]
                                    # print(radicals_dict)
                                    updated = True

    # Перед возвратом проверяем, что все ключи из radical_to_atom присутствуют в radicals_dict
    for radical_key in radical_to_atom.keys():
        if radical_key not in radicals_dict:
            radicals_dict[radical_key] = {(("H", "Alkyl"), "")}
            # print(radicals_dict)
    # print(radicals_dict)
    # Возвращаем обновленный radicals_dict
    return radicals_dict


def process_sdf_molecule(sdf_content):
    # Разбиваем SDF файл на строки
    lines = sdf_content.splitlines()

    # Инициализируем переменные
    library_id = None
    radicals_dict = {}
    radical_to_atom = {}
    ht_atom_indices = []  # Список для хранения индексов HT атомов
    all_isotope_numbers = set()  # Сохраняем все значения isotope_number

    # Ищем строку, где находится "V2000", чтобы начать отсчет атомов
    start_line = None
    for i, line in enumerate(lines):
        if "V2000" in line:
            start_line = i
            break

    if start_line is None:
        raise ValueError("Не удалось найти строку с V2000.")

    # Проходим по строкам начиная с первой атомной строки после "V2000"
    for i in range(start_line + 1, len(lines)):
        line = lines[i]

        # Проверяем, не является ли строка None
        if line is None:
            continue

        # Проверяем, есть ли в строке звездочка ("*")
        if "*" in line:
            # Номер атома соответствует номеру строки минус стартовая строка
            atom_index = i - start_line
            isotope_number = f"{atom_index:>2}"  # Формируем номер изотопа с отступом
            all_isotope_numbers.add(isotope_number)  # Сохраняем isotope_number
            # Заменяем "*   0" на "*  " с соответствующим изотопом
            lines[i] = line.replace("*   0", f"*  {isotope_number}", 1)

        # Удаление строки, начинающейся на "G", и следующей за ней строки
        elif line.startswith("G"):
            # Извлекаем первое число из строки
            match = re.search(r'\b\d+\b', line)
            if match:
                atom_number = int(match.group(0))  # Первое число в строке

                # Переходим на следующую строку для получения обозначения радикала
                next_line = lines[i + 1].strip()

                # Связываем радикал с номером атома
                radical_to_atom[next_line] = atom_number

                # Удаляем текущую и следующую строки
                lines[i] = None
                lines[i + 1] = None

        elif "SCN" in line and "HT" in line:  # Ищем строку с "SCN" и "HT"
            # Ищем строку с ровно 4 координатами
            for j in range(i + 1, len(lines)):
                coord_line = lines[j].strip()
                # Проверяем, есть ли в строке ровно 4 координаты в формате 4-значных чисел с точностью до 4 знаков после запятой
                coordinates = re.findall(r'-?\d\.\d{4}', coord_line)
                if len(coordinates) == 4:  # Нашли строку с 4 координатами
                    # Поднимаемся на 2 строки вверх, чтобы найти M SAL
                    sal_line = lines[j - 2].strip()
                    if sal_line.startswith("M  SAL"):
                        # Извлекаем индекс атома и добавляем в список
                        atom_index = int(
                            sal_line.split()[-1]) - 1  # Индексация начинается с 1, нужно вычесть 1 для RDKit
                        ht_atom_indices.append(atom_index)
                    break  # Прерываем цикл после нахождения SDI

    # Ищем Library_ID
    for i, line in enumerate(lines):
        if line and ">  <Library_ID>" in line:  # Проверяем, что line не является None
            library_id = lines[i + 1].strip()
            break

    # Ищем и обрабатываем блок Radicals
    for i, line in enumerate(lines):
        if line and ">  <Radicals>" in line:  # Проверяем, что line не является None
            for j in range(i + 1, len(lines)):
                if "$$$$" in lines[j]:
                    break
                elif ":" in lines[j]:
                    try:
                        # Разделяем ключ и значения
                        key, value = lines[j].split(":", 1)
                        key = key.strip()
                        value = value.strip()

                        if not value:
                            continue

                        # Обрабатываем ключи через process_radical_key
                        processed_keys, bond_info = process_radical_key(key)

                        # Разделяем радикалы в значении
                        substitutes = split_radicals(value)

                        # Добавляем в словарь radicals_dict пары значений для каждого обработанного ключа
                        for processed_key in processed_keys:
                            if processed_key in radicals_dict:
                                radicals_dict[processed_key].add((tuple(substitutes), bond_info))
                            else:
                                radicals_dict[processed_key] = {(tuple(substitutes), bond_info)}

                    except ValueError:
                        print(f"Ошибка обработки строки: {lines[j]}")
                elif lines[j].strip() == "":
                    continue
            break

    # Проверяем, не является ли radicals_dict пустым
    if not radicals_dict:
        # Если radicals_dict пуст, заполняем его значениями "Alkyl" для каждого ключа из radical_to_atom
        for radical_key in radical_to_atom.keys():
            radicals_dict[radical_key] = {(("H", "Alkyl"), "")}
        # print("radicals_dict был пуст. Подставлены значения 'Alkyl' для всех ключей из radical_to_atom.")

    updated_radicals_dict = update_radicals_dict(radical_to_atom, radicals_dict)

    # Преобразуем все значения в all_isotope_numbers в целые числа
    all_isotope_numbers = {int(num) for num in all_isotope_numbers}

    # print(all_isotope_numbers)
    # print()
    # print(radical_to_atom.values())
    # Проверка на наличие всех значений isotope_number в radical_to_atom
    if "X" in updated_radicals_dict:
        missing_isotopes = all_isotope_numbers - set(radical_to_atom.values())
        # print(missing_isotopes)
        if missing_isotopes:
            # Добавляем первый недостающий isotope_number в radical_to_atom с ключом "X"
            radical_to_atom["X"] = missing_isotopes.pop()

    # Фильтруем None строки и собираем обратно в текст
    processed_lines = [line for line in lines if line is not None]

    return "\n".join(processed_lines), radical_to_atom, library_id, updated_radicals_dict, ht_atom_indices


def read_sdf_file(file_path, txt_file):
# def read_sdf_file(file_path):
    script_dir = Path.cwd()

    # Путь к файлу TXT с номерами SDF
    file_path_txt = script_dir / txt_file

    # Читаем текстовый файл с номерами молекул
    with open(file_path_txt, 'r', encoding='utf-8') as txt:
        # Извлекаем номера молекул, преобразуя их в список индексов
        molecule_numbers = [int(line.strip()) - 1 for line in txt.readlines()]  # Коррекция индексации


    # Путь к файлу SDF
    file_path_sdf = script_dir / file_path

    # Открываем и читаем файл SDF
    with open(file_path_sdf, 'r', encoding='utf-8') as file:
        data = file.read()

    # Разделяем текст по строкам
    lines = data.splitlines()

    sdf_molecules = []
    current_sdf_molecule = []

    for i, line in enumerate(lines):
        current_sdf_molecule.append(line)
        if line.strip() == "$$$$":
            # Проверяем, если есть следующая строка, добавляем ее в отдельный блок
            if i + 1 < len(lines):
                sdf_molecules.append("\n".join(current_sdf_molecule))
                current_sdf_molecule = []

    # Добавляем оставшийся блок, если он есть
    if current_sdf_molecule:
        sdf_molecules.append("\n".join(current_sdf_molecule))




    # Извлекаем только те молекулы, номера которых указаны в текстовом файле
    extracted_molecules = [sdf_molecules[i] for i in molecule_numbers if i < len(sdf_molecules)]

    # # Ограничиваем список только второй молекулой (индекс 1)
    # if len(extracted_molecules) > 1:
    #     return [extracted_molecules[23]]  # Возвращаем список с одной второй молекулой
    # else:
    #     return []  # Возвращаем пустой список, если второй молекулы нет


    return extracted_molecules





    # # Ограничиваем список только первыми 10 молекулами
    # sdf_molecules = sdf_molecules[:10]
    #
    # return sdf_molecules
    #
    # # Ограничиваем список только второй молекулой (индекс 1)
    # if len(sdf_molecules) > 1:
    #     return [sdf_molecules[54]]  # Возвращаем список с одной второй молекулой
    # else:
    #     return []  # Возвращаем пустой список, если второй молекулы нет
    #
    # # Ограничиваем список молекулами с 3-й по 10-ю (индексы с 2 по 9)
    # if len(sdf_molecules) > 2:
    #     return sdf_molecules[14:20]  # Возвращаем список от 3-й до 10-й молекулы (или меньше, если их меньше 10)
    # else:
    #     return []  # Возвращаем пустой список, если третьей молекулы нет

    # # Список индексов молекул, которые нужно вернуть
    # indices_to_return = [2, 4, 5, 11, 16, 19, 21, 22, 27, 33, 34, 35, 36]  # Индексы молекул
    #
    # # Проверяем, что длина sdf_molecules достаточно велика для запрашиваемых индексов
    # filtered_molecules = [sdf_molecules[i] for i in indices_to_return if i < len(sdf_molecules)]
    #
    # return filtered_molecules


def process_radical(radical, group_dict):
    # Словарь замен
    substitution_dict = {
        "[Alkyl]": ["CH2n", "CH2m", "(CH2)m", "(CH2)n"],
        "[Methyl]": ["CH2", "CH[H]"],
        "[Ethyl]": ["(CH2)2", "C2H5"],
        "[Propyl]": ["(CH2)3"],
        "C(=O)O": ["COO"],
        "C(=O)N": ["CONH", "CON"],
        "[Methyl]O": ["CO"],
        "C(=O)": ["C(O)", "(O)"],
        "S(=O)(=O)": ["SO2", "S(O)2"],
        "N=C": ["N=CH"],
        "N": ["N2", "NH2", "NH", "N"],
        "C=C": ["=CH-", "CH=CH"],
        "O": ["OH", "O[H]", "O"],
        "S": ["S"],
        "[Any]": ["R2a", "R2b", "R"],
        "": ["-", ".", "H"],
    }

    # print(f"\nProcessing radical: {radical}")
    # Проверка точного совпадения радикала со значением из group_dict
    for group_key, group_values in group_dict.items():
        if radical.strip() in group_values:
            # print(f"Exact match found for {radical} in group_dict as [{group_key}]")
            if '[' in group_key or ']' in group_key:
                return group_key
            else:
                return f"[{group_key}]"

    original_radical = radical

    # # Удаление элементов "[H]", "[H|H]", "[H|", "|H]"
    # if "[H|H]" in radical:
    #     radical = radical.replace("[H|H]", "")
    #     # print("Removed [H|H]")

    if "[H]" in radical:
        radical = radical.replace("[H]", "")
        # print("Removed [H]")

    # if "[H|" in radical:
    #     radical = radical.replace("[H|", "[")
    #     # print("Replaced [H| with [")
    #
    # if "|H]" in radical:
    #     radical = radical.replace("|H]", "]")
    #     # print("Replaced |H] with ]")

    # Убираем квадратные скобки с числами (например, "[2]")
    radical = re.sub(r'\s*\[\d+\]', '', radical)

    # Разделяем радикал на части по квадратным скобкам
    parts = re.split(r'(\[.*?\])', radical)

    # Убираем пустые элементы и пробелы
    parts = [part.strip() for part in parts if part.strip()]
    # print(f"Parts after splitting: {parts}")
    # Начальная строка радикала для отображения
    # original_radical = radical
    updated_radical = ""  # Переменная для обновленной версии радикала

    # Обработка каждой части радикала
    for part in parts:
        # print(f"Processing part: {part}")
        if part.startswith('[') and part.endswith(']'):
            # print("в квадратных скобках")
            # Убираем квадратные скобки
            key = part[1:-1]
            # print(f"Key inside square brackets: {key}")
            # Если ключ содержит вертикальные линии, разделяем его по '|'
            if '|' in key:
                # print("есть вертикальная линия")
                sub_keys = key.split('|')
                processed_sub_keys = []
                for sub_key in sub_keys:
                    # print(sub_key)
                    processed_sub_key = process_sub_key(sub_key.strip(), group_dict, substitution_dict,
                                                        original_radical)  # Обрабатываем каждую альтернативу
                    processed_sub_keys.append(processed_sub_key)
                combined_part_sub_keys = '|'.join(processed_sub_keys)
                updated_radical += f"[{combined_part_sub_keys}]"
                # print(f"Processed multiple sub_keys: {combined_part_sub_keys}")
            else:
                part_key = process_sub_key(key, group_dict, substitution_dict, original_radical)
                # if part_key.startswith('[') and part_key.endswith(']'):
                # Строка содержит либо '[', либо ']'
                if '[' in part_key or ']' in part_key:

                    updated_radical += part_key
                else:
                    updated_radical += f"[{part_key}]"
                # print(f"Processed single key: {part_key}")
        else:
            # print("по частям")
            # Обработка части вне квадратных скобок
            # updated_radical += parse_remaining(part, substitution_dict, group_dict, original_radical)

            # Условие: если длина parts больше 1 и part является "S", то updated_part равен "[S]" (проблема с сульфидом)
            if len(parts) > 1 and part == "S":
                updated_part = "[S]"
            else:
                updated_part = process_sub_key(part, group_dict, substitution_dict, original_radical)

            if '[' in updated_part or ']' in updated_part:
                updated_radical += updated_part
            else:
                updated_radical += f"[{updated_part}]"
            # print(f"Processed outside square brackets part: {updated_radical}")

    # print(f"Final updated radical: {updated_radical}\n")
    return updated_radical

# Новая функция для проверки и извлечения радикалов из radical_components
def extract_radicals_from_components(radical, radical_db, radical_components):

    # print(f"Радикал перед обработкой: {radical}")
    parts = split_radical(radical)
    # print(f"Части радикала: {parts}")
    if len(parts) == 1:
        # print("len(parts) == 1")
        # Убираем квадратные скобки с обеих сторон радикала
        radical_stripped = radical.strip('[]')
        # print(f"Радикал после удаления скобок: {radical_stripped}")

        # Проверяем, является ли radical ключом в radical_components и не является ключом в radical_db
        if radical_stripped in radical_components and radical_stripped not in radical_db:
            values = radical_components[radical_stripped]  # Извлекаем значения для ключа
            # print(values)
            # Проверяем, что хотя бы одно значение не является ключом в radical_db
            if any(value not in radical_db for value in values):
                return values  # Возвращаем все эти значения для дальнейшей обработки
    return None  # Если условия не выполнены, возвращаем None

# Функция для обработки ключей внутри квадратных скобок
def process_sub_key(key, group_dict, substitution_dict, original_radical):
    # print(f"Processing sub_key: {key}")  # Выводим ключ с кавычками для наглядности
    # Сначала проверяем в group_dict
    for group_key, group_values in group_dict.items():
        if key in group_values:
            # print(f"Match found in group_dict for {key}: {group_key}")
            return group_key

    updated_key = parse_remaining(key, substitution_dict, group_dict, original_radical)

    if updated_key:
        # print(f"Match found in substitution_dict for {key}: {updated_key}")
        return updated_key
    else:
        return ""

# Функция для обработки частей радикала вне квадратных скобок
def parse_remaining(remaining_part, substitution_dict, group_dict, original_radical):
    updated_radical = ""
    found = False

    while remaining_part:
        # Проверяем, не стала ли строка пустой
        if not remaining_part:
            # print("вышли из цикла")
            break
        # print("еще раз")
        # print(remaining_part)
        found = False
        # Проверка по substitution_dict
        for key, values in substitution_dict.items():
            for value in values:
                if remaining_part.startswith(value):
                    updated_radical += key  # Заменяем на ключ из словаря
                    remaining_part = remaining_part[len(value):].strip()  # Оставшаяся часть радикала
                    # print(f"Matched {value} in substitution_dict, new remaining_part: {remaining_part}")
                    # print(key)
                    found = True
                    break
            if found:
                break

        # Если не найдено, проверяем по group_dict
        if not found:
            for group_key, group_values in group_dict.items():
                for group_value in group_values:
                    if remaining_part.startswith(group_value):
                        updated_radical += f"[{group_key}]"  # Заменяем на ключ в квадратных скобках
                        remaining_part = re.sub(f"^{re.escape(group_value)}", '', remaining_part).strip()
                        # print(f"Matched {group_value} in group_dict, new remaining_part: {remaining_part}")
                        # print(group_key)
                        found = True
                        break
            if not found:
                remaining_part = ""
                break

    return updated_radical

def generate_atom_to_smiles(radicals_dict, radical_to_atom, group_dict, radical_db, radical_components):
    # print(f"radical_to_atom {radical_to_atom}")
    # print("Обработка каждого радикала:")
    # print(radicals_dict)

    # Словарь для хранения атомов по базовым радикалам
    base_radical_groups = defaultdict(list)
    # Словарь для хранения SMILES для каждого радикала
    atom_to_smiles = {}

    # # Определяем радикалы и дополнительные модификаторы
    # alkyl_aromatic_hetero_list = {"[Alkyl]", "[Aryl]", "[Heterocyclyl]"}
    # additional_radicals = "[Halogens|Trifluoromethyl|Nitrile|Isocyanide|Nitro|Sulfo]"

    for radical_key, radical_values in tqdm(radicals_dict.items(), desc="Processing radicals"):
        print(f"Обрабатываем радикал: {radical_key}")
        print(radical_values)

        # Проверяем, есть ли вертикальная черта в ключе (объединенные радикалы)
        if '|' in radical_key:
            # Обработка объединенных радикалов (например, "R1a|R1b")
            parts = radical_key.split('|')
            atom_indices = []
            for part in parts:
                atom_index = radical_to_atom.get(part.strip())
                if atom_index is None:
                    print(f"Нет индекса атома для {part.strip()}")
                    break
                atom_indices.append(str(atom_index))
            else:
                smiles_list = []
                for radical_names, separator in radical_values:
                    for radical_name in radical_names:
                        radical = process_radical(radical_name, group_dict)
                        print(f"{radical_name} -> {radical}")
                        if radical:
                            isotopic_smiles_list = []
                            if radical in {"H", "[H]"}:
                                isotopic_smiles_list = ["[99H]"]
                            else:
                                print("Генерация SMILES:")
                                try:
                                    # Проверяем, нужно ли обрабатывать радикал через radical_components
                                    radical_values_from_components = extract_radicals_from_components(radical,
                                                                                                      radical_db,
                                                                                                      radical_components)

                                    if radical_values_from_components:
                                        # Обрабатываем каждый value, полученный из radical_components
                                        for sub_radical in radical_values_from_components:
                                            sub_isotopic_smiles = generate_combination(
                                                sub_radical, radical_db, radical_components, separator)
                                            isotopic_smiles_list.extend(sub_isotopic_smiles)
                                    else:
                                        # Если не нужно обрабатывать через radical_components, просто генерируем комбинацию
                                        isotopic_smiles_list = generate_combination(
                                            radical, radical_db, radical_components, separator)
                                except Exception as e:
                                    print(f"Не удалось сгенерировать SMILES для {radical}: {e}")
                            smiles_list.extend(isotopic_smiles_list)
                        else:
                            print(f"Не удалось найти соответствие для радикала: {radical_name}")
                if smiles_list:
                    key = '|'.join(atom_indices)
                    atom_to_smiles[key] = smiles_list
        else:
            # Обработка индивидуальных радикалов
            atom_index = radical_to_atom.get(radical_key)
            if atom_index is not None:
                smiles_list = []
                for radical_names, separator in radical_values:
                    for radical_name in radical_names:
                        radical = process_radical(radical_name, group_dict)
                        print(f"{radical_name} -> {radical}")
                        if radical:
                            isotopic_smiles_list = []
                            # # Проверка, является ли радикал одним из [Alkyl], [Aryl], [Heterocyclyl]
                            # if radical in alkyl_aromatic_hetero_list:
                            #     # Замена радикала на версию с дополнительными радикалами
                            #     radical = radical + additional_radicals
                            #     print(f"Модифицированный радикал: {radical}")

                            if radical in {"H", "[H]"}:
                                isotopic_smiles_list = ["[99H]"]
                            else:
                                print("Генерация SMILES:")
                                try:
                                    # Проверяем, нужно ли обрабатывать радикал через radical_components
                                    radical_values_from_components = extract_radicals_from_components(radical,
                                                                                                      radical_db,
                                                                                                      radical_components)

                                    if radical_values_from_components:
                                        # Обрабатываем каждый value, полученный из radical_components
                                        for sub_radical in radical_values_from_components:
                                            sub_isotopic_smiles = generate_combination(
                                                sub_radical, radical_db, radical_components, separator)
                                            isotopic_smiles_list.extend(sub_isotopic_smiles)
                                    else:
                                        # Если не нужно обрабатывать через radical_components, просто генерируем комбинацию
                                        isotopic_smiles_list = generate_combination(
                                            radical, radical_db, radical_components, separator)
                                except Exception as e:
                                    print(f"Не удалось сгенерировать SMILES для {radical}: {e}")
                            smiles_list.extend(isotopic_smiles_list)
                        else:
                            print(f"Не удалось найти соответствие для радикала: {radical_name}")
                if smiles_list:
                    atom_to_smiles[str(atom_index)] = smiles_list
                    # Группируем радикалы по базовому номеру
                    base_radical_match = re.match(r'(R\d+)', radical_key)
                    if base_radical_match:
                        base_radical = base_radical_match.group(1)
                        base_radical_groups[base_radical].append(str(atom_index))
            else:
                print(f"Нет индекса атома для {radical_key}")

    return atom_to_smiles, base_radical_groups

def create_combined_smiles(base_molecule, fragments):

    # Копируем исходную молекулу для последующих модификаций
    copy_base_molecule = Chem.Mol(base_molecule)

    # Инициализируем список молекул для объединения
    mols_to_combine = [copy_base_molecule]

    # Списки для хранения смещений индексов и связей для добавления
    bonds_to_add = []
    atoms_to_remove = set()
    total_atoms = copy_base_molecule.GetNumAtoms()

    # Вспомогательная структура данных для хранения информации о водородах, подлежащих удалению
    hydrogens_to_remove = []
    aromatic_bonds_to_add = []  # Новый список для ароматических связей

    # Пройдем по каждому фрагменту и его соответствующему изотопу
    for fragment, target_isotopes in fragments:

        # Убедимся, что target_isotopes является списком
        if not isinstance(target_isotopes, list):
            target_isotopes = [target_isotopes]

        try:
            # Находим атомы с изотопом 99 во фрагменте
            fragment_isotopic_atom_indices = [atom.GetIdx() for atom in fragment.GetAtoms() if atom.GetIsotope() == 99]
        except StopIteration:
            raise ValueError(f"Во фрагменте {Chem.MolToSmiles(fragment)} нет атома с изотопом 99. Проверьте корректность данных.")

        if len(fragment_isotopic_atom_indices) != len(target_isotopes):
            raise ValueError("Количество атомов с изотопом 99 во фрагменте не соответствует количеству target_isotope")

        # Удаляем изотопные метки с атомов во фрагменте
        for idx in fragment_isotopic_atom_indices:
            fragment.GetAtomWithIdx(idx).SetIsotope(0)

        # Сохраняем смещение индексов для текущего фрагмента
        index_shift = total_atoms
        total_atoms += fragment.GetNumAtoms()
        mols_to_combine.append(fragment)

        # Для каждого атома с изотопом 99 сопоставляем соответствующий target_isotope
        for frag_idx, target_isotope in zip(fragment_isotopic_atom_indices, target_isotopes):
            # Смещенный индекс атома во фрагменте после объединения молекул
            frag_idx_shifted = frag_idx + index_shift

            # Находим атом с соответствующим изотопом в основной молекуле
            try:
                target_atom_idx = next(atom.GetIdx() for atom in copy_base_molecule.GetAtoms()
                                       if atom.GetIsotope() == int(target_isotope) and atom.GetSymbol() == '*')
            except StopIteration:
                raise ValueError(
                    f"В основной молекуле нет атома с изотопом {target_isotope}. Проверьте корректность данных.")

            # Находим соседа атома с изотопом в основной молекуле
            neighbor_atoms = list(copy_base_molecule.GetAtomWithIdx(target_atom_idx).GetNeighbors())
            if not neighbor_atoms:
                print(f"Не найдены соседи для атома с изотопом {target_isotope}")
                continue

            if len(neighbor_atoms) == 1:
                neighbor_atom = neighbor_atoms[0]
                # Проверяем, если атом сосед является азотом
                if neighbor_atom.GetAtomicNum() == 7:

                    if neighbor_atom.GetIsAromatic():
                        # Если присоединяемый фрагмент является водородом, не добавляем водород
                        frag_atom = fragment.GetAtomWithIdx(frag_idx)
                        if frag_atom.GetAtomicNum() == 1:
                            # print(f"Присоединение водорода к ароматическому азоту {neighbor_atom.GetIdx()} пропущено.")
                            continue

                        # Если выполняется условие, то устанавливаем на атоме заряд +1
                        neighbor_atom.SetFormalCharge(1)
                        # print(f"Атом азота {neighbor_atom.GetIdx()} получил заряд +1")

                # Добавляем связь между соседом в основной молекуле и атомом во фрагменте
                bonds_to_add.append((neighbor_atom.GetIdx(), frag_idx_shifted))
            else:
                # Проверяем, являются ли все соседи ароматическими и находится ли target_atom_idx в цикле
                if all(neigh.GetIsAromatic() for neigh in neighbor_atoms) and copy_base_molecule.GetAtomWithIdx(
                        target_atom_idx).IsInRing():
                    fragment.GetAtomWithIdx(frag_idx).SetIsAromatic(True)
                    hydrogens_to_remove.append((frag_idx_shifted, len(neighbor_atoms)))
                    for neighbor_atom in neighbor_atoms:
                        aromatic_bonds_to_add.append(
                            (neighbor_atom.GetIdx(), frag_idx_shifted))  # Для ароматических связей
                else:
                    hydrogens_to_remove.append((frag_idx_shifted, len(neighbor_atoms) - 1))
                    for neighbor_atom in neighbor_atoms:
                        bonds_to_add.append((neighbor_atom.GetIdx(), frag_idx_shifted))


            # neighbor_atom = neighbor_atoms[0]
            #
            # # Проверяем, если атом сосед является азотом
            # if neighbor_atom.GetAtomicNum() == 7:
            #
            #     if neighbor_atom.GetIsAromatic():
            #         # Если присоединяемый фрагмент является водородом, не добавляем водород
            #         frag_atom = fragment.GetAtomWithIdx(frag_idx)
            #         if frag_atom.GetAtomicNum() == 1:
            #             # print(f"Присоединение водорода к ароматическому азоту {neighbor_atom.GetIdx()} пропущено.")
            #             continue
            #
            #         # Если выполняется условие, то устанавливаем на атоме заряд +1
            #         neighbor_atom.SetFormalCharge(1)
            #         # print(f"Атом азота {neighbor_atom.GetIdx()} получил заряд +1")
            #
            # # Добавляем связь между соседом в основной молекуле и атомом во фрагменте
            # bonds_to_add.append((neighbor_atom.GetIdx(), frag_idx_shifted))

            # Помечаем атом со звездочкой для удаления
            atoms_to_remove.add(target_atom_idx)

    # Объединяем все молекулы
    combined_mol = mols_to_combine[0]
    for mol in mols_to_combine[1:]:
        combined_mol = Chem.CombineMols(combined_mol, mol)

    # Создаем редактируемую молекулу
    editable_combined_mol = Chem.EditableMol(combined_mol)

    # Добавляем все накопленные связи
    for bond in bonds_to_add:
        editable_combined_mol.AddBond(bond[0], bond[1], Chem.BondType.SINGLE)

    for bond in aromatic_bonds_to_add:
        editable_combined_mol.AddBond(bond[0], bond[1], Chem.BondType.AROMATIC)  # Добавление ароматической связи

    # Получаем измененную молекулу после добавления связей
    updated_mol = editable_combined_mol.GetMol()

    # Проверка на успешное создание молекулы после добавления связей
    if updated_mol is None:
        raise ValueError("Ошибка: не удалось создать молекулу после добавления связей.")

    # Удаляем атомы со звездочкой, заменяя их на псевдоатомы
    for atom_idx in atoms_to_remove:
        if updated_mol.GetAtomWithIdx(atom_idx):
            updated_mol.GetAtomWithIdx(atom_idx).SetAtomicNum(0)
        else:
            print(f"Ошибка: не удалось найти атом со звездочкой с индексом {atom_idx} для замены.")

    if hydrogens_to_remove:
        # Добавляем явные водороды для всей молекулы и удаляем необходимые
        updated_mol = Chem.AddHs(updated_mol)
        for frag_idx, count in hydrogens_to_remove:
            frag_atom = updated_mol.GetAtomWithIdx(frag_idx)
            hydrogens = [nbr.GetIdx() for nbr in frag_atom.GetNeighbors() if nbr.GetAtomicNum() == 1]
            for _ in range(min(count, len(hydrogens))):
                updated_mol.GetAtomWithIdx(hydrogens.pop(0)).SetAtomicNum(0)

        # Перед генерацией SMILES убираем явные водороды
        updated_mol = Chem.RemoveHs(updated_mol, implicitOnly=True)

    # Удаление всех псевдоатомов
    updated_mol = Chem.DeleteSubstructs(updated_mol, Chem.MolFromSmarts('[#0]'))
    if updated_mol is None:
        raise ValueError("Ошибка: не удалось создать молекулу после удаления псевдоатомов.")

    # Удаляем изотопные метки
    for atom in updated_mol.GetAtoms():
        atom.SetIsotope(0)
    if updated_mol is None:
        raise ValueError("Ошибка: не удалось создать молекулу после удаления изотопных меток.")

    # Создание SMILES для окончательной комбинированной молекулы
    try:
        final_smiles = Chem.MolToSmiles(updated_mol)
        # print(f"SMILES: {final_smiles}")
    except Exception as e:
        raise ValueError(f"Ошибка при генерации SMILES для обновленной молекулы: {e}")

    # Заново создаем молекулу из нового SMILES и снова преобразуем в SMILES (чтобы убрать лишние водороды)
    combined_mol = Chem.MolFromSmiles(final_smiles, sanitize=False)
    # final_smiles = Chem.MolToSmiles(combined_mol)
    # print(final_smiles)

    try:
        Chem.SanitizeMol(combined_mol)
    except ValueError as e:
        print()
        # print(f"Ошибка санитизации: {e}")

    final_smiles = Chem.MolToSmiles(combined_mol)
    # print(final_smiles)

    sa_score_mol = None  # Инициализируем переменную
    try:
        sa_score_mol = sascorer.calculateScore(combined_mol)
        # print(f"Значение синтезируемости {sa_score_mol} для SMILES {final_smiles}")
    except Exception as e:
        print("Ошибка SA!")

    # Рассчитываем параметры для правила Липински
    mw = Descriptors.MolWt(combined_mol)  # Молекулярная масса
    logp = Crippen.MolLogP(combined_mol)  # Логарифм коэффициента распределения (LogP)
    hba = Descriptors.NumHAcceptors(combined_mol)  # Количество акцепторов водородных связей
    hbd = Descriptors.NumHDonors(combined_mol)  # Количество доноров водородных связей

    # Проверяем, является ли молекула синтезируемой и возвращаем результаты
    if sa_score_mol is not None:
        return final_smiles, sa_score_mol, mw, logp, hba, hbd
    else:
        return final_smiles, None, mw, logp, hba, hbd  # Возвращаем None для синтезируемости, если не подходит

def process_combination(args):
    mol_original_smiles, fragments_data, library_id = args
    mol_original = Chem.MolFromSmiles(mol_original_smiles)
    # Проверка на корректность создания молекулы
    if mol_original is None:
        raise ValueError(f"Ошибка при создании молекулы из SMILES: {mol_original_smiles}")
    fragments = []
    for key, smiles in fragments_data:
        indices = str(key).split('|')
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            raise ValueError(f"Не удалось создать молекулу из SMILES: {smiles}")
        fragments.append((mol, indices))
    try:
        final_smiles, sa_score_mol, mw, logp, hba, hbd = create_combined_smiles(mol_original, fragments)
        if sa_score_mol is not None:
            return (final_smiles, sa_score_mol, mw, logp, hba, hbd, library_id)
    except Exception as e:
        print(f"Не удалось связать фрагменты и основную молекулу. "
              f"\n{mol_original_smiles} + {fragments_data}"
              f"\nОшибка: {e}")
    return None  # Если не удалось обработать

# Функция для пакетной обработки комбинаций
def process_batch(batch_args):
    batch_results = []
    for args in batch_args:
        result = process_combination(args)
        if result is not None:
            batch_results.append(result)
    return batch_results

def get_smiles_combo_indices(local_idx, sizes):
    indices = []
    for size in reversed(sizes):
        indices.append(local_idx % size)
        local_idx = local_idx // size
    return list(reversed(indices))


# Если нужно сохранять все данные в CSV по 20 Гб (не каждый SDF в отдельный CSV)
def save_smiles_combinations(atom_to_smiles, processed_sdf, molecule_index, library_id, base_radical_groups):
    try:
        mol_original = Chem.MolFromMolBlock(processed_sdf)
        mol_original_smiles = Chem.MolToSmiles(mol_original)
        if mol_original is None:
            raise ValueError("Ошибка при создании молекулы")
    except Exception as e:
        print(f"Ошибка при обработке молекулы {molecule_index}: {e}")
        return

    print("Составляем комбинации...")

    # Получаем все индексы (как индивидуальные, так и комбинированные)
    all_indices = set()
    for key in atom_to_smiles.keys():
        indices = str(key).split('|')
        all_indices.update(indices)

    # Разделяем радикалы на базовые группы и остальные
    base_radical_keys = list(base_radical_groups.keys())
    base_radical_choices = []

    # Создаем выборки радикалов из каждой базовой группы
    for base_radical in base_radical_keys:
        atom_indices = base_radical_groups[base_radical]
        group_options = []
        for idx in atom_indices:
            key = None
            # Ищем ключ в atom_to_smiles, соответствующий индексу
            for k in atom_to_smiles.keys():
                indices = k.split('|')
                if idx in indices and len(indices) == 1:
                    key = k
                    break
            if key:
                group_options.append((key, atom_to_smiles[key]))
        if group_options:
            base_radical_choices.append(group_options)

    # Обработка радикалов, не входящих в базовые группы
    other_options = []
    used_indices = set()
    for key in atom_to_smiles.keys():
        indices = key.split('|')
        # Проверяем, не входят ли индексы в базовые группы
        if not any(idx in used_idx for idx in indices for used_idx in base_radical_groups.values()):
            other_options.append((key, indices, atom_to_smiles[key]))
            used_indices.update(indices)

    # Функция для генерации валидных комбинаций
    def generate_valid_combinations(base_choices, other_options, all_indices):
        valid_combinations = []
        # Генерируем все комбинации выбора по одному радикалу из каждой базовой группы
        base_combinations = itertools.product(*base_choices) if base_choices else [()]

        for base_combination in base_combinations:
            current_options = []
            covered_indices = set()
            # Добавляем выбранные радикалы из базовых групп
            for key, smiles_list in base_combination:
                indices = key.split('|')
                current_options.append((key, indices, smiles_list))
                covered_indices.update(indices)
            # Заменяем остальные радикалы из базовых групп на "[99H]"
            for base_radical in base_radical_keys:
                atom_indices = base_radical_groups[base_radical]
                for idx in atom_indices:
                    if idx not in covered_indices:
                        # Добавляем "[99H]" для этого индекса
                        current_options.append((idx, [idx], ["[99H]"]))
                        covered_indices.add(idx)
            # Добавляем остальные радикалы
            for key, indices, smiles_list in other_options:
                if not set(indices) & covered_indices:
                    current_options.append((key, indices, smiles_list))
                    covered_indices.update(indices)
            # Проверяем, покрыты ли все индексы
            if covered_indices == all_indices:
                valid_combinations.append(current_options)
        return valid_combinations

    # Генерируем валидные комбинации
    valid_combinations = generate_valid_combinations(base_radical_choices, other_options, all_indices)

    # total_combinations_all_selections = 0
    #
    # for combination in valid_combinations:
    #     smiles_lists = [smiles_list for key, indices, smiles_list in combination]
    #     total_combinations = math.prod(len(smiles_list) for smiles_list in smiles_lists)
    #     total_combinations_all_selections += total_combinations

    # Шаг 1: Вычисляем общее количество комбинаций для каждой комбинации и кумулятивные суммы
    total_combinations_per_combination = []
    cumulative_sums = [0]
    for combination in valid_combinations:
        smiles_lists = [smiles_list for key, indices, smiles_list in combination]
        total_combinations = math.prod(len(smiles_list) for smiles_list in smiles_lists)
        total_combinations_per_combination.append(total_combinations)
        cumulative_sums.append(cumulative_sums[-1] + total_combinations)

    total_combinations_all_selections = cumulative_sums[-1]

    print(f"Общее количество комбинаций: {total_combinations_all_selections}")

    # Форматируем число с разделением тысяч через точки
    formatted_combinations = "{:,}".format(total_combinations_all_selections).replace(",", ".")

    file_name = f"molecule_{molecule_index}.csv.gz"
    # with gzip.open(file_name, 'wt', newline='', encoding='utf-8') as f:
    #     writer = csv.writer(f)
    #     writer.writerow(["Molecule_Index", "Library_ID", "Total_Combinations"])
    #     writer.writerow([molecule_index, library_id, formatted_combinations])
    #
    #     combination_limit = 30000 # 67_131_000
    #     # sample_percentage = 1.0 if total_combinations_all_selections <= combination_limit else combination_limit / total_combinations_all_selections
    #     #
    #     # total_processed = 0
    #     # total_skipped = 0
    #     #
    #     # for combination in valid_combinations:
    #     #     keys = [key for key, indices, smiles_list in combination]
    #     #     smiles_lists = [smiles_list for key, indices, smiles_list in combination]
    #     #     combinations_smiles = itertools.product(*smiles_lists)
    #     #
    #     #     for smiles_combo in tqdm(combinations_smiles, desc="Processing combinations"):
    #     #         if random.random() > sample_percentage:
    #     #             total_skipped += 1
    #     #             continue
    #     #
    #     #         fragments_data = list(zip(keys, smiles_combo))
    #     #         args = (mol_original_smiles, fragments_data, library_id)
    #     #         result = process_combination(args)
    #     #         if result is not None:
    #     #             writer.writerow(result)
    #     #             total_processed += 1
    #
    #     if total_combinations_all_selections > combination_limit:
    #         sample_step = total_combinations_all_selections // combination_limit
    #         selected_indices = set(range(0, total_combinations_all_selections, sample_step))
    #     else:
    #         selected_indices = set(range(total_combinations_all_selections))
    #
    #     total_processed = 0
    #     total_skipped = 0
    #
    #     current_index = 0
    #     batch_args = []  # Коллекция для набора данных
    #
    #     batch_size = 30000  # Размер пакета для записи в файл
    #
    #     for combination in valid_combinations:
    #         keys = [key for key, _, smiles_list in combination]
    #         smiles_lists = [smiles_list for _, _, smiles_list in combination]
    #         combinations_smiles = itertools.product(*smiles_lists)
    #
    #         for smiles_combo in tqdm(combinations_smiles, desc="Processing combinations"):
    #             if current_index in selected_indices:
    #                 fragments_data = list(zip(keys, smiles_combo))
    #                 args = (mol_original_smiles, fragments_data, library_id)
    #                 batch_args.append(args)
    #
    #                 # Проверяем, если размер партии достиг предела
    #                 if len(batch_args) >= batch_size:
    #                     batch_results = process_batch(batch_args)
    #                     writer.writerows(batch_results)
    #                     total_processed += len(batch_results)
    #                     batch_args.clear()  # Очищаем для следующей партии
    #
    #             else:
    #                 total_skipped += 1
    #
    #             current_index += 1  # Увеличиваем текущий индекс
    #
    #         # Записываем оставшиеся данные, если они есть
    #     if batch_args:
    #         batch_results = process_batch(batch_args)
    #         writer.writerows(batch_results)
    #         total_processed += len(batch_results)

    # Устанавливаем лимит на количество комбинаций и отбираем нужные индексы
    combination_limit = 500
    if total_combinations_all_selections > combination_limit:
        selected_indices = set(random.sample(range(total_combinations_all_selections), combination_limit))
    else:
        selected_indices = set(range(total_combinations_all_selections))

    # Шаг 3: Создаем mapping от selected_indices к комбинациям и локальным индексам
    selected_indices_sorted = sorted(selected_indices)
    index_to_combination = []

    for idx in selected_indices_sorted:
        # Находим индекс комбинации
        combination_idx = bisect.bisect_right(cumulative_sums, idx) - 1
        # Локальный индекс внутри комбинации
        local_idx = idx - cumulative_sums[combination_idx]
        index_to_combination.append((combination_idx, local_idx))

    # Группируем локальные индексы по комбинациям
    combination_to_indices = defaultdict(list)
    for combination_idx, local_idx in index_to_combination:
        combination_to_indices[combination_idx].append(local_idx)

    with gzip.open(file_name, 'wt', newline='', encoding='utf-8') as f:
        writer = csv.writer(f)
        writer.writerow(["Molecule_Index", "Library_ID", "Total_Combinations"])
        writer.writerow([molecule_index, library_id, formatted_combinations])

        total_processed = 0
        batch_size = 10000  # Размер партии для обработки
        batch_args = []

        # Шаг 4: Обрабатываем только необходимые комбинации
        for combination_idx in tqdm(combination_to_indices.keys(), desc="Processing combinations"):
            combination = valid_combinations[combination_idx]
            smiles_lists = [smiles_list for key, indices, smiles_list in combination]
            smiles_lists_sizes = [len(smiles_list) for smiles_list in smiles_lists]

            keys = [key for key, indices, smiles_list in combination]

            # Получаем локальные индексы для текущей комбинации
            local_indices = combination_to_indices[combination_idx]

            for local_idx in local_indices:
                # Получаем индексы в smiles_lists
                smiles_indices = get_smiles_combo_indices(local_idx, smiles_lists_sizes)
                # Получаем конкретные smiles
                smiles_combo = [smiles_lists[i][smiles_indices[i]] for i in range(len(smiles_lists))]
                fragments_data = list(zip(keys, smiles_combo))
                args = (mol_original_smiles, fragments_data, library_id)
                batch_args.append(args)

                if len(batch_args) >= batch_size:
                    batch_results = process_batch(batch_args)
                    writer.writerows(batch_results)
                    total_processed += len(batch_results)
                    batch_args.clear()

        # Записываем оставшиеся данные
        if batch_args:
            batch_results = process_batch(batch_args)
            writer.writerows(batch_results)
            total_processed += len(batch_results)

    # Удаляем временные переменные перед завершением функции
    del valid_combinations, smiles_combo, combination, keys, smiles_lists, fragments_data
    gc.collect()

    print(f"Обработано комбинаций: {total_processed}")
    # print(f"Пропущено комбинаций: {total_skipped}")
    print(f"Результаты для молекулы {molecule_index} сохранены.")

# Функция для циклической очистки файла логов при достижении максимального количества строк
def cyclic_log_trim(file_path, max_lines=1_000_000):
    if os.path.exists(file_path):
        with open(file_path, 'r+', encoding='utf-8', errors='replace') as file:
            lines = file.readlines()

            # Если количество строк превышает max_lines, оставляем только последние max_lines строк
            if len(lines) > max_lines:
                lines_to_keep = lines[-max_lines:]

                # Очищаем файл и записываем только последние строки
                file.seek(0)  # Возвращаем указатель в начало файла
                file.writelines(lines_to_keep)
                file.truncate()  # Обрезаем файл до текущей позиции указателя
                # print(f"Файл {file_path} был частично очищен, оставлено {max_lines} строк.")

# Многопроцессорность в process_molecules
def process_molecule_task(args):
    sdf_molecule, i, group_dict, radical_components, radical_db = args

    # Проверка размера лога перед записью
    log_file_path = "output.txt"
    max_lines = 1_000_000  # Ограничение на 1000 строк

    # Перенаправляем stdout в файл output.txt в режиме добавления ('a')
    with open(log_file_path, "a", encoding="utf-8") as f_process:
        with redirect_stdout(f_process):

            start_time = time.time()

            print("-----------------------------------------------------------------------------------------------------")
            print("#####################################################################################################")
            print("-----------------------------------------------------------------------------------------------------")

            print(f"Processing molecule {i + 1}")

            # Обработка молекулы
            processed_sdf, radical_to_atom, library_id, radicals_dict, ht_atom_indices = process_sdf_molecule(sdf_molecule)

            # print(f"\nSMILES: {Chem.MolToSmiles(Chem.MolFromMolBlock(processed_sdf))}")
            #
            # print("\nRadical to Atom Mapping:")
            # for radical, atom_num in radical_to_atom.items():
            #     print(f"{radical}: {atom_num}")
            #
            # print(f"Library ID: {library_id}\n")
            #
            # print("\nRadicals Dictionary:")
            # for radical, substitutes in radicals_dict.items():
            #     print(f"{radical}: {substitutes}")
            #
            # print("\nHT atoms:")
            # for ht_atom in ht_atom_indices:
            #     print(f"{ht_atom}")
            #
            # print("-----------------------------")

            # Генерация atom_to_smiles и base_radical_groups
            atom_to_smiles, base_radical_groups = generate_atom_to_smiles(
                radicals_dict, radical_to_atom, group_dict, radical_db, radical_components)

            # Передача очереди в функцию сохранения комбинаций
            save_smiles_combinations(atom_to_smiles, processed_sdf, i + 1, library_id, base_radical_groups)

            print(f"Время выполнения для молекулы {i + 1}: {time.time() - start_time} секунд")

        # Очистка файла после каждой записи
        cyclic_log_trim(log_file_path, max_lines=max_lines)

    # Удаляем оставшиеся переменные после обработки молекулы
    del atom_to_smiles, base_radical_groups, processed_sdf
    gc.collect()

# Функция для объединения файлов
def merge_files(max_file_size=100 * 1024 * 1024 * 1024):
    output_file_index = 1
    current_file_size = 0
    current_file_name = f"{output_file_index}.csv.gz"
    current_file = gzip.open(current_file_name, 'wt', newline='', encoding='utf-8')
    writer = csv.writer(current_file)
    header_written = False

    # Сортируем файлы для объединения
    for file_name in sorted(glob.glob("molecule_*.csv.gz")):
        try:
            with gzip.open(file_name, 'rt', newline='', encoding='utf-8') as f:
                reader = csv.reader(f)
                header = next(reader)  # Считываем заголовок
                if not header_written:
                    writer.writerow(header)  # Записываем заголовок только один раз
                    header_written = True
                for row in reader:
                    writer.writerow(row)
                    current_file.flush()
                    current_file_size = current_file.tell()
                    if current_file_size >= max_file_size:
                        current_file.close()
                        output_file_index += 1
                        current_file_name = f"{output_file_index}.csv.gz"
                        current_file = gzip.open(current_file_name, 'wt', newline='', encoding='utf-8')
                        writer = csv.writer(current_file)
                        writer.writerow(header)  # Записываем заголовок для нового файла

            # # Удаляем оригинальный файл после успешного его объединения
            # os.remove(file_name)
            # print(f"Файл {file_name} был удален после объединения.")

        except Exception as e:
            print(f"Ошибка при обработке файла {file_name}: {e}")

    current_file.close()
    print("Объединение файлов завершено.")

def main():
    start_time = time.time()

    # Перенаправляем stdout в файл output.txt в режиме записи ('w')
    with open("output.txt", "w", encoding="utf-8") as f_main:
        with redirect_stdout(f_main):
            # Шаг 1: Загрузка данных из Excel
            group_dict, radical_components, radical_db = load_data_from_excel('library.xlsx')

            # Шаг 2: Чтение молекул из SDF файла
            sdf_molecules = read_sdf_file('Libraries_8517.sdf', 'Number_SDF.txt')

            # sdf_molecules = read_sdf_file('Libraries_8517.sdf')

            # Указываем имя файла для записи информации о комбинациях
            output_file = 'combinations_info.csv'

            # Создаем заголовок файла
            with open(output_file, 'w', newline='') as f:
                writer = csv.writer(f)
                writer.writerow(["Molecule_Index", "Library_ID", "Total_Combinations"])

            # Шаг 3: Обработка каждой молекулы
            total_molecules = len(sdf_molecules)
            args_list = [(sdf_molecule, i, group_dict, radical_components, radical_db)
                         for i, sdf_molecule in enumerate(sdf_molecules)]
            with multiprocessing.Pool() as pool:
                for _ in tqdm(pool.imap_unordered(process_molecule_task, args_list),
                              total=total_molecules, desc="Processing molecules"):
                    pass

    # print("Слияние файлов...")
    # merge_files()

    print("Data saved for all molecules.")
    print(f"Общее время выполнения: {time.time() - start_time} секунд")

if __name__ == "__main__":
    main()