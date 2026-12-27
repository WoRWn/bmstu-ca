import math

MAX_AUTO_STEPS = 16384


def get_nearest_indices(value, nodes, count=3):
    if len(nodes) < count:
        raise ValueError("В таблице недостаточно узлов для интерполяции второй степени")
    nearest = min(range(len(nodes)), key=lambda i: abs(nodes[i] - value))
    start = nearest - count // 2
    if start < 0:
        start = 0
    if start + count > len(nodes):
        start = len(nodes) - count
    return start


def divided_differences(x_nodes, y_nodes):
    table = [list(map(float, y_nodes))]
    for order in range(1, len(x_nodes)):
        row = []
        for i in range(len(x_nodes) - order):
            denom = x_nodes[i + order] - x_nodes[i]
            if abs(denom) < 1e-15:
                raise ZeroDivisionError("Совпадающие узлы интерполяции")
            row.append((table[order - 1][i + 1] - table[order - 1][i]) / denom)
        table.append(row)
    return table


def newton_interpolate(x_nodes, y_nodes, x_value):
    table = divided_differences(x_nodes, y_nodes)
    result = table[0][0]
    product = 1.0
    for order in range(1, len(x_nodes)):
        product *= x_value - x_nodes[order - 1]
        result += table[order][0] * product
    return result


def interpolate_2d(x, y, x_nodes, y_nodes, grid):
    ix = get_nearest_indices(x, x_nodes, 3)
    iy = get_nearest_indices(y, y_nodes, 3)
    local_x = x_nodes[ix:ix + 3]
    local_y = y_nodes[iy:iy + 3]

    values_after_x = []
    for row in range(iy, iy + 3):
        z_row = [grid[row][col] for col in range(ix, ix + 3)]
        values_after_x.append(newton_interpolate(local_x, z_row, x))

    return newton_interpolate(local_y, values_after_x, y)


def legendre_poly(n, x):
    if n < 0:
        raise ValueError("Степень полинома должна быть неотрицательной")
    if n == 0:
        return 1.0
    if n == 1:
        return x
    p_prev, p_curr = 1.0, x
    for k in range(2, n + 1):
        p_next = ((2 * k - 1) * x * p_curr - (k - 1) * p_prev) / k
        p_prev, p_curr = p_curr, p_next
    return p_curr


def legendre_deriv(n, x):
    if n == 0:
        return 0.0
    denom = x * x - 1.0
    if abs(denom) < 1e-14:
        denom = math.copysign(1e-14, denom if denom != 0 else x)
    return n * (x * legendre_poly(n, x) - legendre_poly(n - 1, x)) / denom


def get_gauss_nodes_weights(n, eps=1e-14):
    if n <= 0:
        raise ValueError("Количество узлов Гаусса должно быть положительным")
    nodes = [0.0] * n
    weights = [0.0] * n
    roots_to_find = (n + 1) // 2

    for i in range(roots_to_find):
        x = math.cos(math.pi * (4 * (i + 1) - 1) / (4 * n + 2))
        for _ in range(100):
            dx = legendre_poly(n, x) / legendre_deriv(n, x)
            x -= dx
            if abs(dx) < eps:
                break
        w = 2.0 / ((1.0 - x * x) * legendre_deriv(n, x) ** 2)
        nodes[i] = -x
        nodes[n - i - 1] = x
        weights[i] = w
        weights[n - i - 1] = w

    return nodes, weights


def method_trapz(f, a, b, n):
    if n <= 0:
        raise ValueError("Количество разбиений должно быть положительным")
    h = (b - a) / n
    total = 0.5 * (f(a) + f(b))
    for i in range(1, n):
        total += f(a + i * h)
    return total * h


def method_simpson(f, a, b, n):
    if n <= 0:
        raise ValueError("Количество разбиений должно быть положительным")
    if n % 2:
        n += 1
    h = (b - a) / n
    total = f(a) + f(b)
    for i in range(1, n):
        total += (4 if i % 2 else 2) * f(a + i * h)
    return total * h / 3.0


def composite_gauss(f, a, b, n_intervals, n_nodes=3):
    if n_intervals <= 0:
        raise ValueError("Количество разбиений должно быть положительным")
    nodes, weights = get_gauss_nodes_weights(n_nodes)
    h = (b - a) / n_intervals
    result = 0.0
    for interval in range(n_intervals):
        left = a + interval * h
        right = left + h
        center = (left + right) / 2.0
        half = (right - left) / 2.0
        for node, weight in zip(nodes, weights):
            result += weight * f(center + half * node) * half
    return result


def integrate_fixed(f, a, b, method_name, n_intervals, n_nodes=3):
    if abs(a - b) < 1e-15:
        return 0.0
    sign = 1.0
    if b < a:
        a, b = b, a
        sign = -1.0
    if method_name == "trapz":
        value = method_trapz(f, a, b, n_intervals)
    elif method_name == "simpson":
        value = method_simpson(f, a, b, n_intervals)
    elif method_name == "gauss":
        value = composite_gauss(f, a, b, n_intervals, n_nodes)
    else:
        raise ValueError("Неизвестный метод интегрирования")
    return sign * value


def method_order(method_name, n_nodes=3):
    if method_name == "trapz":
        return 2
    if method_name == "simpson":
        return 4
    if method_name == "gauss":
        return 2 * n_nodes
    raise ValueError("Неизвестный метод интегрирования")


def integrate_auto(f, a, b, method_name, eps, n_nodes=3, start_n=2):
    if abs(a - b) < 1e-15:
        return 0.0, 0, 0.0
    n = max(1, start_n)
    if method_name == "simpson" and n % 2:
        n += 1
    p = method_order(method_name, n_nodes)
    previous = integrate_fixed(f, a, b, method_name, n, n_nodes)

    while n < MAX_AUTO_STEPS:
        n *= 2
        current = integrate_fixed(f, a, b, method_name, n, n_nodes)
        runge_error = abs(current - previous) / (2 ** p - 1)
        if runge_error <= eps:
            return current, n, runge_error
        previous = current

    return previous, n, runge_error


def parse_table(file_path):
    with open(file_path, "r", encoding="utf-8", errors="ignore") as file:
        lines = [line.strip() for line in file if line.strip()]

    header = lines[0].replace("\t", " ").split()
    x_nodes = [float(value.replace(",", ".")) for value in header[1:]]
    y_nodes = []
    grid = []

    for line in lines[1:]:
        parts = line.replace("\t", " ").split()
        if len(parts) < len(x_nodes) + 1:
            continue
        y_nodes.append(float(parts[0].replace(",", ".")))
        grid.append([float(value.replace(",", ".")) for value in parts[1:1 + len(x_nodes)]])

    if not x_nodes or not y_nodes or len(grid) != len(y_nodes):
        raise ValueError("Некорректная таблица функции")
    return x_nodes, y_nodes, grid
