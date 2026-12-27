from copy import deepcopy

from generate_table import generate_table_1d, generate_table_2d, generate_table_from_file
from approximation import (
    draw_graphic_1d,
    draw_graphic_2d,
    least_squares_1d,
    least_squares_2d,
)
from task3 import solve_task3
from diffeq import solve_diff_eq


def print_menu():
    print('\n=== Меню: ===')
    print('1. Задание 1: Одномерная аппроксимация (генерация данных)')
    print('2. Задание 2: Двумерная аппроксимация')
    print('3. Задание 3: Выбор оптимальной функции')
    print('4. Задание 4: Решение ОДУ')
    print('0. Выход')


def print_table_1d(table):
    print('\nТаблица данных:')
    for i, p in enumerate(table, start=1):
        print(f"{i}: x={p['x']:.3f}, y={p['y']:.3f}, w={p['weight']:.3f}")


def edit_weights_1d(table):
    while True:
        print_table_1d(table)
        raw = input(
            '\nВведите номер точки и новый вес через пробел '\
            '(например, 3 10). Для завершения нажмите Enter: '
        ).strip()
        if not raw:
            break
        try:
            index_str, weight_str = raw.split()
            index = int(index_str) - 1
            weight = float(weight_str)
            if not (0 <= index < len(table)):
                print('Некорректный номер точки')
                continue
            if weight <= 0:
                print('Вес должен быть положительным')
                continue
            table[index]['weight'] = weight
        except ValueError:
            print('Неверный формат ввода')



def compare_linear_weights(table):
    equal_weights_table = deepcopy(table)
    for p in equal_weights_table:
        p['weight'] = 1.0

    custom_weights_table = deepcopy(table)

    print('\nСравнение двух прямых для одного и того же набора точек:')
    print('Сначала будут веса 1 для всех точек, затем можно задать свои веса.')
    edit_weights_1d(custom_weights_table)

    approx_equal = least_squares_1d(equal_weights_table, 1)
    approx_custom = least_squares_1d(custom_weights_table, 1)

    import numpy as np
    from matplotlib import pyplot as plt

    x_min = min(p['x'] for p in table)
    x_max = max(p['x'] for p in table)
    x_values = np.linspace(x_min, x_max, 200)

    plt.figure(figsize=(10, 6))
    for p in table:
        plt.plot(p['x'], p['y'], 'ro', markersize=8)
        plt.annotate(f"w={custom_weights_table[table.index(p)]['weight']:.2f}", (p['x'], p['y']),
                     textcoords='offset points', xytext=(5, 5), fontsize=8)

    plt.plot(x_values, [approx_equal(x) for x in x_values], 'b-', linewidth=2, label='Все веса = 1')
    plt.plot(x_values, [approx_custom(x) for x in x_values], 'g--', linewidth=2, label='Пользовательские веса')
    plt.xlabel('X')
    plt.ylabel('Y')
    plt.title('Сравнение двух линейных аппроксимаций')
    plt.grid(True)
    plt.legend()
    plt.show()



def task_1d(table=None):
    if table is None:
        print('Генерация таблицы...')
        f = lambda x: x ** 2
        table = generate_table_1d(f, -3, 3, 7)

    print_table_1d(table)

    change_weights = input('Изменить веса точек? (y/n): ').strip().lower()
    if change_weights in {'y', 'yes', 'д', 'да'}:
        edit_weights_1d(table)

    try:
        n = int(input('Введите степень полинома n: '))
        if n < 0:
            print('Степень должна быть неотрицательной')
            return

        print(f'\nРешение для n={n}:')
        approx_func = least_squares_1d(table, n)
        error = draw_graphic_1d(
            approx_func,
            table,
            f'Аппроксимация полиномом степени {n}',
            degree=n,
            show_weights=True,
        )
        print(f'Среднеквадратичное отклонение: {error:.6f}')

        if n > 1:
            print('\nДополнительно: решение для n=1:')
            approx_func_1 = least_squares_1d(table, 1)
            draw_graphic_1d(approx_func_1, table, 'Аппроксимация прямой (n=1)', degree=1)

        compare_lines = input('Построить сравнение двух прямых: для весов 1 и пользовательских весов? (y/n): ').strip().lower()
        if compare_lines in {'y', 'yes', 'д', 'да'}:
            compare_linear_weights(table)

    except ValueError as error:
        print(f'Ошибка: {error}')
    except Exception as error:
        print(f'Неожиданная ошибка: {error}')



def task_2d():
    print('Генерация таблицы для двумерной аппроксимации...')
    f = lambda x, y: x ** 2 + y ** 2
    table = generate_table_2d(f, -2, 2, -2, 2, 5, 5)

    print('\nТаблица данных (первые 5 точек):')
    for i, p in enumerate(table[:5], start=1):
        print(f"{i}: x={p['x']:.2f}, y={p['y']:.2f}, z={p['z']:.2f}, w={p['weight']:.2f}")

    try:
        n = int(input('Введите степень полинома n (1 или 2): '))
        if n < 0:
            print('Степень должна быть неотрицательной')
            return
        if n not in [1, 2]:
            print('Предупреждение: в задании рекомендуются n=1 или n=2')

        uniform_table = deepcopy(table)
        for p in uniform_table:
            p['weight'] = 1.0

        print(f'\nПостроение аппроксимации степени {n} для одинаковых весов:')
        approx_uniform = least_squares_2d(uniform_table, n)
        draw_graphic_2d(approx_uniform, uniform_table, n)

        print(f'\nПостроение аппроксимации степени {n} для разных весов:')
        approx_weighted = least_squares_2d(table, n)
        draw_graphic_2d(approx_weighted, table, n)

    except Exception as error:
        print(f'Ошибка: {error}')



def main():
    while True:
        print_menu()
        try:
            choice = int(input('\nВыберите действие: '))
        except ValueError:
            print('Ошибка: введите число')
            continue

        if choice == 0:
            break
        if choice == 1:
            task_1d()
        elif choice == 2:
            task_2d()
        elif choice == 3:
            solve_task3()
        elif choice == 4:
            solve_diff_eq()
        else:
            print('Неверный выбор')


if __name__ == '__main__':
    main()
