import time
import config
import math_core as mc

def double_integral(x_nodes, y_nodes, grid, alpha, beta, a, b, method_name, eps, gauss_nodes=3):
    def outer_integrand(x):
        y1 = alpha * x * x
        y2 = beta * x * x
        
        def inner_integrand(y):
            return mc.interpolate_2d(x, y, x_nodes, y_nodes, grid)

        inner_value, _, _ = mc.integrate_auto(
            inner_integrand, y1, y2, method_name, eps,
            n_nodes=gauss_nodes, start_n=2,
        )
        return inner_value

    return mc.integrate_auto(
        outer_integrand, a, b, method_name, eps,
        n_nodes=gauss_nodes, start_n=2,
    )

def print_result(method_title, result, parts, err, elapsed):
    print(f"{method_title:<24} I = {result:>14.8f}; разбиений по x = {parts:<6}; оценка = {err:.3e}; время = {elapsed:.3f} c")

def run_task2(alpha=None, beta=None, a=None, b=None, eps=None):
    alpha = config.ALPHA if alpha is None else alpha
    beta  = config.BETA  if beta  is None else beta
    a     = config.A     if a     is None else a
    b     = config.B     if b     is None else b
    eps   = config.EPSILON if eps is None else eps

    print("\n--- Задание 2. Двукратный интеграл ---")
    print(f"Область: x ∈ [{a}; {b}], y ∈ [{alpha}x²; {beta}x²]")
    print(f"Точность: eps = {eps:g}")

    try:
        x_nodes, y_nodes, grid = mc.parse_table(config.DATA_FILE)
    except OSError:
        print(f"Не найден файл таблицы: {config.DATA_FILE}")
        return

    for method_name, title, nodes in (
        ("simpson",  "Симпсон по x и y", 3),
        ("gauss",    "Гаусс по x и y",   3),
    ):
        start = time.perf_counter()
        result, parts, err = double_integral(x_nodes, y_nodes, grid, alpha, beta, a, b, method_name, eps, nodes)
        elapsed = time.perf_counter() - start
        print_result(title, result, parts, err, elapsed)

def run_legendre_demo():
    print("\n--- Корни полинома Лежандра и веса формулы Гаусса ---")
    n_str = input("Узлы (Enter - 3): ").strip()
    n = int(n_str) if n_str else 3
    
    nodes, weights = mc.get_gauss_nodes_weights(n)
    print(f"{'i':>3} {'t_i':>20} {'A_i':>20} {'P_n(t_i)':>16}")
    print("-" * 65)
    for i, (node, weight) in enumerate(zip(nodes, weights), 1):
        print(f"{i:>3} {node:>20.12f} {weight:>20.12f} {mc.legendre_poly(n, node):>16.3e}")

def run_grid_study(alpha=None, beta=None, a=None, b=None):
    alpha = config.ALPHA if alpha is None else alpha
    beta  = config.BETA  if beta  is None else beta
    a     = config.A     if a     is None else a
    b     = config.B     if b     is None else b
    
    x_nodes, y_nodes, grid = mc.parse_table(config.DATA_FILE)
    print("\n--- Влияние количества разбиений по каждому направлению ---")
    print(f"{'Метод':<10} {'nx':>6} {'ny':>6} {'I':>16}")
    print("-" * 44)

    def compute_fixed(method_name, nx, ny, gauss_nodes=3):
        def outer_integrand(x):
            y1 = alpha * x * x
            y2 = beta * x * x
            def inner_integrand(y):
                return mc.interpolate_2d(x, y, x_nodes, y_nodes, grid)
            return mc.integrate_fixed(inner_integrand, y1, y2, method_name, ny, gauss_nodes)
        return mc.integrate_fixed(outer_integrand, a, b, method_name, nx, gauss_nodes)

    for method_name in ("simpson", "gauss"):
        for nx, ny in ((2, 2), (4, 4), (8, 8), (16, 16)):
            value = compute_fixed(method_name, nx, ny)
            print(f"{method_name:<10} {nx:>6} {ny:>6} {value:>16.8f}")