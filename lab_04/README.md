# Лабораторная работа №4

Многофайловый проект на Python по заданию лабораторной работы №4.

Реализовано:

1. Решение нелинейной системы двух уравнений методом Ньютона.
2. Поиск аргумента функции Лапласа методом половинного деления с численным интегрированием.
3. Решение краевой задачи для нелинейного дифференциального уравнения методом Ньютона и прогонки.

## Структура

- `src/main.py` — точка входа.
- `src/lab4/methods` — численные методы.
- `src/lab4/tasks` — постановки трёх задач.
- `output` — результаты и график для третьей задачи.

## Запуск

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
PYTHONPATH=src python3 src/main.py task1
PYTHONPATH=src python3 src/main.py task2 --phi 0.5 --method simpson --intervals 400
PYTHONPATH=src python3 src/main.py task3 --n 100 --output-dir output
PYTHONPATH=src python3 src/main.py all --phi 0.5 --method simpson --intervals 400 --n 100 --output-dir output
```
