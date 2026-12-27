import math_core as mc


def integrand(x, k):
    return abs(x) ** k


def exact_integral(k):
    return 2.0 / (k + 1)


def print_method_row(name, value, exact):
    print(f"{name:<22} {value:>16.10f} {abs(value - exact):>16.3e}")


def run_task1():
    print("\n--- Задание 1. Однократное интегрирование ---")
    print("Интеграл: I(k) = ∫[-1;1] |x|^k dx, k = 1 и k = 2")
    print("Методы: трапеции, Симпсон, Гаусс с 3 узлами")

    for k in (1, 2):
        exact = exact_integral(k)
        print(f"\nk = {k}; аналитическое значение = {exact:.10f}")
        print(f"{'Метод':<22} {'Значение':>16} {'Погрешность':>16}")
        print("-" * 58)

        trapz_value = mc.method_trapz(lambda x: integrand(x, k), -1.0, 1.0, 2)
        simpson_value = mc.method_simpson(lambda x: integrand(x, k), -1.0, 1.0, 2)
        gauss_value = mc.composite_gauss(lambda x: integrand(x, k), -1.0, 1.0, 1, n_nodes=3)

        print_method_row("Трапеции", trapz_value, exact)
        print_method_row("Симпсон", simpson_value, exact)
        print_method_row("Гаусс, 3 узла", gauss_value, exact)
