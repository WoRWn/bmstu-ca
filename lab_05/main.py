import sys

import config
import task1
import task2


def read_float(prompt, default):
    raw = input(f"{prompt} (по умолч. {default}): ").strip()
    return default if not raw else float(raw)


def print_menu():
    print("\n" + "=" * 64)
    print("=" * 64)
    print(" 1. Задание 1: сравнение трапеций, Симпсона и Гаусса")
    print(" 2. Задание 2: двойной интеграл с автоматическим шагом")
    print(" 3. Исследование количества разбиений по x и y")
    print(" 4. Корни Лежандра и веса формулы Гаусса")
    print(" 0. Выход")
    print("=" * 64)


def input_params():
    print("\nПараметры интегрирования (Enter - значение по умолчанию):")
    alpha = read_float("alpha", config.ALPHA)
    beta = read_float("beta", config.BETA)
    a = read_float("a", config.A)
    b = read_float("b", config.B)
    eps = read_float("eps", config.EPSILON)
    return alpha, beta, a, b, eps


def pause():
    input("\n[Enter для продолжения]")


def main():
    while True:
        print_menu()
        choice = input("Пункт [0-4]: ").strip()
        try:
            if choice == "1":
                task1.run_task1()
                pause()
            elif choice == "2":
                params = input_params()
                task2.run_task2(*params)
                pause()
            elif choice == "3":
                alpha, beta, a, b, _ = input_params()
                task2.run_grid_study(alpha, beta, a, b)
                pause()
            elif choice == "4":
                task2.run_legendre_demo()
                pause()
            elif choice == "0":
                return
            else:
                print("Неверный пункт меню")
        except ValueError as exc:
            print(f"Ошибка ввода: {exc}")


if __name__ == "__main__":
    try:
        main()
    except KeyboardInterrupt:
        print("\nРабота остановлена.")
        sys.exit(0)
