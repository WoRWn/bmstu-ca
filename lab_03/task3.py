import numpy as np
from math import exp, log, sqrt
from matplotlib import pyplot as plt

from approximation import calculate_error_unweighted, least_squares_1d_coeffs
from generate_table import create_point


def linearize_power(table):
    new_table = []
    for p in table:
        if p['x'] > 0 and p['y'] > 0:
            new_table.append(create_point(log(p['x']), log(p['y']), 0, p['weight']))
    return new_table


def linearize_exp(table):
    new_table = []
    for p in table:
        if p['y'] > 0:
            new_table.append(create_point(p['x'], log(p['y']), 0, p['weight']))
    return new_table


def linearize_frac_linear(table):
    new_table = []
    for p in table:
        if p['y'] != 0:
            new_table.append(create_point(p['x'], 1.0 / p['y'], 0, p['weight']))
    return new_table


def linearize_hyperbolic(table):
    new_table = []
    for p in table:
        if p['x'] != 0:
            new_table.append(create_point(1.0 / p['x'], p['y'], 0, p['weight']))
    return new_table


def get_original_params_power(lin_coeffs):
    return exp(lin_coeffs[0]), lin_coeffs[1]


def get_original_params_exp(lin_coeffs):
    return exp(lin_coeffs[0]), lin_coeffs[1]


def get_original_params_frac_linear(lin_coeffs):
    if abs(lin_coeffs[1]) < 1e-12:
        raise ValueError('Невозможно восстановить параметры: деление на ноль')
    a = 1.0 / lin_coeffs[1]
    b = lin_coeffs[0] / lin_coeffs[1]
    return a, b


def get_original_params_hyperbolic(lin_coeffs):
    return lin_coeffs[0], lin_coeffs[1]


def func_power(x, a, b):
    return a * (x ** b)


def func_exp(x, a, b):
    return a * exp(b * x)


def func_frac_linear(x, a, b):
    if abs(x + b) < 1e-12:
        raise ValueError('Точка попала в разрыв функции a/(x+b)')
    return a / (x + b)


def func_hyperbolic(x, a0, a1):
    if abs(x) < 1e-12:
        raise ValueError('Точка x=0 недопустима для функции a0 + a1/x')
    return a0 + a1 / x


def _evaluate_model(table, label, linearized_table, params_builder, function_builder):
    if len(linearized_table) < 2:
        raise ValueError('Недостаточно точек после линеаризации')

    coeffs = least_squares_1d_coeffs(linearized_table, 1, verbose=False)
    params = params_builder(coeffs)
    approx = function_builder(*params)
    error = calculate_error_unweighted(table, approx)
    return {
        'label': label,
        'params': params,
        'error': error,
        'approx': approx,
    }


def solve_task3():
    table = [
        create_point(0.5, 10.5, 0, 1),
        create_point(1.0, 1.6, 0, 1),
        create_point(1.5, 0.55, 0, 1),
        create_point(2.0, 0.26, 0, 1),
        create_point(2.5, 0.15, 0, 1),
        create_point(3.0, 0.08, 0, 1),
    ]

    model_specs = [
        (
            'ax^b',
            linearize_power(table),
            get_original_params_power,
            lambda a, b: lambda x: func_power(x, a, b),
        ),
        (
            'ae^(bx)',
            linearize_exp(table),
            get_original_params_exp,
            lambda a, b: lambda x: func_exp(x, a, b),
        ),
        (
            'a/(x+b)',
            linearize_frac_linear(table),
            get_original_params_frac_linear,
            lambda a, b: lambda x: func_frac_linear(x, a, b),
        ),
        (
            'a0 + a1/x',
            linearize_hyperbolic(table),
            get_original_params_hyperbolic,
            lambda a0, a1: lambda x: func_hyperbolic(x, a0, a1),
        ),
    ]

    results = []
    for index, (label, lin_table, params_builder, function_builder) in enumerate(model_specs, start=1):
        try:
            result = _evaluate_model(table, label, lin_table, params_builder, function_builder)
            results.append(result)
            params_str = ', '.join(f'p{i}={value:.6f}' for i, value in enumerate(result['params'], start=1))
            print(f'{index}) {label}: {params_str}, error={result["error"]:.6f}')
        except Exception as error:
            print(f'{index}) {label}: ошибка - {error}')

    if not results:
        print('Не удалось подобрать ни одной аппроксимирующей функции.')
        return

    best = min(results, key=lambda item: item['error'])
    print(f'\nЛучшая функция: {best["label"]} с погрешностью {best["error"]:.6f}')

    plt.figure(figsize=(10, 6))
    x_vals = np.linspace(min(p['x'] for p in table), max(p['x'] for p in table), 200)
    y_vals = [best['approx'](x) for x in x_vals]

    plt.plot(x_vals, y_vals, 'b-', linewidth=2, label=f'Лучшая: {best["label"]}')
    for p in table:
        plt.plot(p['x'], p['y'], 'ro', markersize=8)

    plt.xlabel('X')
    plt.ylabel('Y')
    plt.title(f'Оптимальная аппроксимация: {best["label"]}')
    plt.legend()
    plt.grid(True)
    plt.show()
