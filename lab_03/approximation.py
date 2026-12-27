import numpy as np
from math import fabs, sqrt
from matplotlib import pyplot as plt


def get_interval_x(table):
    minim = table[0]['x']
    maxim = table[0]['x']
    for p in table:
        value = p['x']
        if value > maxim:
            maxim = value
        if value < minim:
            minim = value
    return minim, maxim


def get_interval_y(table):
    minim = table[0]['y']
    maxim = table[0]['y']
    for p in table:
        value = p['y']
        if value > maxim:
            maxim = value
        if value < minim:
            minim = value
    return minim, maxim


def get_interval_z(table):
    minim = table[0]['z']
    maxim = table[0]['z']
    for p in table:
        value = p['z']
        if value > maxim:
            maxim = value
        if value < minim:
            minim = value
    return minim, maxim


def print_coeffs(coeff_values, prefix='a'):
    print('Коэффициенты:')
    for i, value in enumerate(coeff_values):
        print(f'{prefix}{i} = {value:10.6g}')


def print_matrix(matrix):
    for row in matrix:
        for el in row:
            val = 0.0 if fabs(el) < 1e-6 else el
            print(f'{val:15.6g}', end=' ')
        print()


def gauss(matrix_slau):
    n = len(matrix_slau)
    matrix = [row[:] for row in matrix_slau]

    for k in range(n):
        max_row = k
        for i in range(k + 1, n):
            if abs(matrix[i][k]) > abs(matrix[max_row][k]):
                max_row = i
        matrix[k], matrix[max_row] = matrix[max_row], matrix[k]

        if abs(matrix[k][k]) < 1e-12:
            raise ValueError('Матрица вырождена')

        for i in range(k + 1, n):
            coeff = -(matrix[i][k] / matrix[k][k])
            for j in range(k, n + 1):
                matrix[i][j] += coeff * matrix[k][j]

    result = [0.0 for _ in range(n)]
    for i in range(n - 1, -1, -1):
        for j in range(n - 1, i, -1):
            matrix[i][n] -= result[j] * matrix[i][j]
        result[i] = matrix[i][n] / matrix[i][i]
    return result


def calculate_error_1d(table, approx_func):
    sum_weighted_error = 0.0
    sum_weights = 0.0
    for p in table:
        error = p['y'] - approx_func(p['x'])
        sum_weighted_error += p['weight'] * error ** 2
        sum_weights += p['weight']
    if sum_weights == 0:
        raise ValueError('Сумма весов равна нулю')
    return sqrt(sum_weighted_error / sum_weights)


def calculate_error_unweighted(table, approx_func):
    if not table:
        raise ValueError('Таблица пуста')
    return sqrt(sum((p['y'] - approx_func(p['x'])) ** 2 for p in table) / len(table))


def find_amount_equations_1d(n):
    return n + 1


def make_slau_1d(table, equation_count):
    matrix_slau = [[0.0 for _ in range(equation_count + 1)] for _ in range(equation_count)]

    for i in range(equation_count):
        for j in range(equation_count):
            sums = 0.0
            for p in table:
                sums += p['weight'] * (p['x'] ** (i + j))
            matrix_slau[i][j] = sums

        sums = 0.0
        for p in table:
            sums += p['weight'] * p['y'] * (p['x'] ** i)
        matrix_slau[i][equation_count] = sums

    return matrix_slau


def build_polynomial_function(coeffs):
    def approx_func(x):
        y = 0.0
        for i, coeff in enumerate(coeffs):
            y += coeff * (x ** i)
        return y

    return approx_func


def least_squares_1d_coeffs(table, n=1, verbose=True):
    if not table:
        raise ValueError('Таблица пуста')
    if n < 0:
        raise ValueError('Степень полинома должна быть неотрицательной')
    if n >= len(table):
        raise ValueError(
            f'Степень полинома n={n} должна быть меньше количества точек N={len(table)}'
        )

    equation_count = find_amount_equations_1d(n)
    slau = make_slau_1d(table, equation_count)

    if verbose:
        print_matrix(slau)
    coeffs = gauss(slau)
    if verbose:
        print_coeffs(coeffs)
    return coeffs


def least_squares_1d(table, n=1, verbose=True):
    coeffs = least_squares_1d_coeffs(table, n=n, verbose=verbose)
    return build_polynomial_function(coeffs)


def draw_graphic_1d(approx_func, table, title='Аппроксимация', degree=None, show_weights=False):
    x_min, x_max = get_interval_x(table)
    x_values = np.linspace(x_min, x_max, 200)

    plt.figure(figsize=(10, 6))
    plt.ylabel('Y')
    plt.xlabel('X')
    plt.title(title)
    plt.grid(True)

    for p in table:
        label = None
        if show_weights:
            label = f"w={p['weight']:.2f}"
            plt.annotate(label, (p['x'], p['y']), textcoords='offset points', xytext=(5, 5), fontsize=8)
        plt.plot(p['x'], p['y'], 'ro', markersize=8)

    y_values = [approx_func(x) for x in x_values]
    curve_label = 'Аппроксимирующий полином'
    if degree is not None:
        curve_label += f' степени {degree}'
    plt.plot(x_values, y_values, 'b-', linewidth=2, label=curve_label)

    error = calculate_error_1d(table, approx_func)
    plt.text(
        0.05,
        0.95,
        f'СКО: {error:.6f}',
        transform=plt.gca().transAxes,
        bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5),
        verticalalignment='top'
    )

    plt.legend()
    plt.show()
    return error


def find_amount_equations_2d(n):
    return int((n + 1) * (n + 2) / 2)


def get_value_2d(x, y, pow_x, pow_y):
    return (x ** pow_x) * (y ** pow_y)


def make_slau_2d(table, n):
    num_eq = find_amount_equations_2d(n)
    a = [[0.0 for _ in range(num_eq)] for _ in range(num_eq)]
    b = [0.0 for _ in range(num_eq)]

    index = 0
    for i in range(n + 1):
        for j in range(n + 1 - i):
            col_idx = 0
            for k in range(n + 1):
                for t in range(n + 1 - k):
                    sum_val = 0.0
                    for p in table:
                        sum_val += p['weight'] * get_value_2d(p['x'], p['y'], k + i, t + j)
                    a[index][col_idx] = sum_val
                    col_idx += 1

            sum_b = 0.0
            for p in table:
                sum_b += p['weight'] * get_value_2d(p['x'], p['y'], i, j) * p['z']
            b[index] = sum_b
            index += 1

    slau = []
    for i in range(num_eq):
        row = a[i][:]
        row.append(b[i])
        slau.append(row)
    return slau


def least_squares_2d(table, n=1, verbose=True):
    if not table:
        raise ValueError('Таблица пуста')
    if n < 0:
        raise ValueError('Степень полинома должна быть неотрицательной')

    slau = make_slau_2d(table, n)
    if verbose:
        print_matrix(slau)

    c = gauss(slau)
    if verbose:
        print_coeffs(c)

    def approx_func(x, y):
        result = 0.0
        c_index = 0
        for i in range(n + 1):
            for j in range(n + 1 - i):
                result += c[c_index] * get_value_2d(x, y, i, j)
                c_index += 1
        return result

    return approx_func


def parse_table_to_coords_3d(table):
    xs, ys, zs = [], [], []
    for p in table:
        xs.append(p['x'])
        ys.append(p['y'])
        zs.append(p['z'])
    return np.array(xs), np.array(ys), np.array(zs)


def draw_graphic_2d(approx_func, table, n):
    min_x, max_x = get_interval_x(table)
    min_y, max_y = get_interval_y(table)

    x_values = np.linspace(min_x, max_x, 40)
    y_values = np.linspace(min_y, max_y, 40)

    def make_2d_matrix():
        x_grid, y_grid = np.meshgrid(x_values, y_values)
        z_grid = np.array([
            [approx_func(x_grid[i][j], y_grid[i][j]) for j in range(len(x_values))]
            for i in range(len(y_values))
        ])
        return x_grid, y_grid, z_grid

    fig = plt.figure(figsize=(10, 8))
    x_points, y_points, z_points = parse_table_to_coords_3d(table)
    axes = fig.add_subplot(projection='3d')
    axes.scatter(x_points, y_points, z_points, c='red', s=50, label='Исходные точки')
    axes.set_xlabel('X')
    axes.set_ylabel('Y')
    axes.set_zlabel('Z')
    axes.set_title(f'Двумерная аппроксимация полиномом степени {n}')
    x_grid, y_grid, z_grid = make_2d_matrix()
    axes.plot_surface(x_grid, y_grid, z_grid, alpha=0.5, cmap='viridis')
    axes.legend()
    plt.show()
