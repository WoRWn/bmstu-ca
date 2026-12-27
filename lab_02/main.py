from interpolation3d import interpolate3d


print("Введите координаты точки")

x = float(input("x: "))
y = float(input("y: "))
z = float(input("z: "))

print()
print("Степени полиномов")

nx = int(input("nx: "))
ny = int(input("ny: "))
nz = int(input("nz: "))

print()
print("Метод интерполяции")

print("1 — Ньютон")
print("2 — Сплайн")
print("3 — Смешанный")

method = int(input("Метод: "))

result = interpolate3d(
    x,
    y,
    z,
    nx,
    ny,
    nz,
    method
)

print()
print("Результат интерполяции:", result)