# src/lab4/cli.py
from __future__ import annotations

import json
from pathlib import Path

from .tasks.task1_system import solve_task1
from .tasks.task2_laplace import invert_laplace
from .tasks.task3_bvp import solve_task3


def _format_number(value: float) -> str:
    return f'{value:.10f}'


def _make_table(headers: list[str], rows: list[list[str]]) -> str:
    widths = [len(header) for header in headers]
    for row in rows:
        for i, cell in enumerate(row):
            widths[i] = max(widths[i], len(cell))
    border = '+-' + '-+-'.join('-' * width for width in widths) + '-+'
    header_line = '| ' + ' | '.join(header.ljust(widths[i]) for i, header in enumerate(headers)) + ' |'
    row_lines = [
        '| ' + ' | '.join(cell.ljust(widths[i]) for i, cell in enumerate(row)) + ' |'
        for row in rows
    ]
    return '\n'.join([border, header_line, border, *row_lines, border])


def _render_task1(result: list[dict]) -> str:
    rows = []
    for item in result:
        x = item['x']
        y = item['y']
        f1 = item.get('f1', __import__('math').log(x - y) * 20.0 - x - y - 6.0)
        f2 = item.get('f2', __import__('math').sin(0.7 * x - 0.7 * y) * 20.0 + 7.0 * x + 7.0 * y)
        rows.append([
            f"{item['eps']:.0e}",
            _format_number(x),
            _format_number(y),
            str(item['iterations']),
            f"{f1:.3e}",
            f"{f2:.3e}",
        ])
    return 'Задача 1. Решение системы нелинейных уравнений\n' + _make_table(
        ['eps', 'x', 'y', 'iter', 'f1(x,y)', 'f2(x,y)'],
        rows,
    )


def _render_task2(result: dict) -> str:
    rows = [[
        _format_number(result['phi']),
        _format_number(result['x']),
        str(result['iterations']),
        result['method'],
        str(result['intervals']),
        _format_number(result['check']),
    ]]
    return 'Задача 2. Обратная функция Лапласа\n' + _make_table(
        ['Phi(x)', 'x', 'iter', 'method', 'intervals', 'check'],
        rows,
    )


def _render_task3(result: dict) -> str:
    rows = [[
        str(result['iterations']),
        _format_number(result['x'][0]),
        _format_number(result['y'][0]),
        _format_number(result['x'][-1]),
        _format_number(result['y'][-1]),
        result['plot_path'] or '-',
    ]]
    sample_rows = []
    sample_indices = sorted({0, len(result['x']) // 4, len(result['x']) // 2, 3 * len(result['x']) // 4, len(result['x']) - 1})
    for idx in sample_indices:
        sample_rows.append([str(idx), _format_number(result['x'][idx]), _format_number(result['y'][idx])])
    return (
        'Задача 3. Краевая задача\n'
        + _make_table(['iter', 'x_left', 'y_left', 'x_right', 'y_right', 'plot'], rows)
        + '\n\nУзлы решения (выборочно)\n'
        + _make_table(['i', 'x_i', 'y_i'], sample_rows)
    )


def _render_all(task1: list[dict], task2: dict, task3: dict) -> str:
    summary_rows = [[
        '1', 'Система нелинейных уравнений', f"{len(task1)} запуск(а/ов)",
    ], [
        '2', 'Обратная функция Лапласа', f"x = {_format_number(task2['x'])}",
    ], [
        '3', 'Краевая задача', f"итераций = {task3['iterations']}",
    ]]
    return (
        'Сводный результат всех задач\n'
        + _make_table(['task', 'description', 'result'], summary_rows)
        + '\n\n' + _render_task1(task1)
        + '\n\n' + _render_task2(task2)
        + '\n\n' + _render_task3(task3)
    )


def _input_float(prompt: str, default: float) -> float:
    value = input(f"{prompt} [{default}]: ").strip()
    return float(value) if value else default


def _input_int(prompt: str, default: int) -> int:
    value = input(f"{prompt} [{default}]: ").strip()
    return int(value) if value else default


def _input_choice(prompt: str, choices: list[str], default: str) -> str:
    choice_str = '/'.join(choices)
    value = input(f"{prompt} [{choice_str}, default {default}]: ").strip().lower()
    return value if value in choices else default


def _input_eps_list() -> tuple[float, ...]:
    default = "1e-2,1e-4,1e-6,1e-8"
    raw = input(f"eps values comma-separated [{default}]: ").strip()
    if not raw:
        return (1e-2, 1e-4, 1e-6, 1e-8)
    return tuple(float(e.strip()) for e in raw.split(','))


def _run_task1_menu() -> None:
    print("\nЗадача 1: Система нелинейных уравнений (метод Ньютона)")
    print("f1 = 20*ln(x-y) - x - y - 6 = 0")
    print("f2 = 20*sin(0.7x-0.7y) + 7x + 7y = 0")
    
    x0 = _input_float("x0", 1.0)
    y0 = _input_float("y0", -1.0)
    eps_values = _input_eps_list()
    
    result = solve_task1(initial_guess=(x0, y0), eps_values=eps_values)
    print("\n" + _render_task1(result))


def _run_task2_menu() -> None:
    print("\nЗадача 2: Обратная функция Лапласа (метод половинного деления)")
    
    phi = _input_float("Phi value (-1 < Phi < 1)", 0.5)
    if not -1.0 < phi < 1.0:
        print("Error: Phi must be in (-1, 1)")
        return
    
    method = _input_choice("Integration method", ['trapezoid', 'midpoint', 'simpson'], 'simpson')
    intervals = _input_int("Number of intervals", 400)
    eps = _input_float("Root finding tolerance", 1e-8)
    
    result = invert_laplace(phi_value=phi, method=method, intervals=intervals, eps=eps)
    print("\n" + _render_task2(result))


def _run_task3_menu() -> None:
    print("\nЗадача 3: Краевая задача для нелинейного ОДУ")
    print("y'' = y^3 + x^2, y(0)=1, y(1)=3")
    
    n = _input_int("Number of intervals n", 100)
    eps = _input_float("Newton method tolerance", 1e-8)
    max_iter = _input_int("Max iterations", 100)
    
    output_dir = input("Output directory [output]: ").strip() or 'output'
    
    result = solve_task3(n=n, eps=eps, max_iter=max_iter, output_dir=output_dir)
    print("\n" + _render_task3(result))


def _run_all_menu() -> None:
    print("\nЗапуск всех задач")
    
    phi = _input_float("Phi for task 2", 0.5)
    method = _input_choice("Integration method", ['trapezoid', 'midpoint', 'simpson'], 'simpson')
    intervals = _input_int("Number of intervals", 400)
    n = _input_int("Intervals for task 3", 100)
    output_dir = input("Output directory [output]: ").strip() or 'output'
    
    task1 = solve_task1()
    task2 = invert_laplace(phi_value=phi, method=method, intervals=intervals)
    task3 = solve_task3(n=n, output_dir=output_dir)
    
    Path(output_dir).mkdir(parents=True, exist_ok=True)
    report_path = Path(output_dir) / 'results.json'
    report_path.write_text(
        json.dumps({'task1': task1, 'task2': task2, 'task3': task3}, 
                  ensure_ascii=False, indent=2), 
        encoding='utf-8'
    )
    
    print("\n" + _render_all(task1, task2, task3))
    print(f"\nReport saved to: {report_path}")


def _show_main_menu() -> None:
    print("\n" + "="*50)
    print("Лабораторная работа №4 — Численные методы")
    print("="*50)
    print("1. Система нелинейных уравнений")
    print("2. Обратная функция Лапласа")
    print("3. Краевая задача для нелинейного ОДУ")
    print("4. Запустить все задачи")
    print("0. Выход")
    print("-"*50)


def main() -> None:
    while True:
        _show_main_menu()
        choice = input("Select task [0-4]: ").strip()
        
        if choice == '1':
            _run_task1_menu()
        elif choice == '2':
            _run_task2_menu()
        elif choice == '3':
            _run_task3_menu()
        elif choice == '4':
            _run_all_menu()
        elif choice == '0':
            break
        else:
            print("Invalid choice")
        
        input("\nPress Enter to continue...")


if __name__ == '__main__':
    main()