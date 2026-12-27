import numpy as np
from matplotlib import pyplot as plt
from approximation import gauss

def solve_diff_eq():
    def u0(x):
        return 1 - x
    
    def u1(x):
        return x * (1 - x)
    
    def u2(x):
        return (x ** 2) * (1 - x)
    
    def u3(x):
        return (x ** 3) * (1 - x)
    
    def du0(x):
        return -1
    
    def du1(x):
        return 1 - 2 * x
    
    def du2(x):
        return 2 * x - 3 * (x ** 2)
    
    def du3(x):
        return 3 * (x ** 2) - 4 * (x ** 3)
    
    def d2u0(x):
        return 0
    
    def d2u1(x):
        return -2
    
    def d2u2(x):
        return 2 - 6 * x
    
    def d2u3(x):
        return 6 * x - 12 * (x ** 2)
    
    def f(x):
        return 2 * x
    
    def operator_l(u, du, d2u, x):
        return d2u(x) + x * du(x) + u(x)
    
    def integrate(func, a=0, b=1, n=1000):
        h = (b - a) / n
        result = 0.5 * (func(a) + func(b))
        for i in range(1, n):
            result += func(a + i * h)
        result *= h
        return result
    
    def solve_galerkin(m):
        basis = [u1, u2, u3][:m]
        dbasis = [du1, du2, du3][:m]
        d2basis = [d2u1, d2u2, d2u3][:m]
        
        a = [[0.0 for _ in range(m)] for _ in range(m)]
        b = [0.0 for _ in range(m)]
        
        for i in range(m):
            for j in range(m):
                def integrand(x):
                    return operator_l(basis[i], dbasis[i], d2basis[i], x) * basis[j](x)
                a[i][j] = integrate(integrand)
            
            def integrand_b(x):
                return (f(x) - operator_l(u0, du0, d2u0, x)) * basis[i](x)
            b[i] = integrate(integrand_b)
        
        matrix = [row[:] + [b[idx]] for idx, row in enumerate(a)]
        
        try:
            c = gauss(matrix)
            return c
        except ValueError as e:
            print(f"Ошибка при решении системы для m={m}: {e}")
            return None
    
    print("Решение для m=2:")
    c2 = solve_galerkin(2)
    if c2:
        print(f"Коэффициенты: c1={c2[0]:.6f}, c2={c2[1]:.6f}")
    
    print("\nРешение для m=3:")
    c3 = solve_galerkin(3)
    if c3:
        print(f"Коэффициенты: c1={c3[0]:.6f}, c2={c3[1]:.6f}, c3={c3[2]:.6f}")
    
    x = np.linspace(0, 1, 100)
    
    if c2:
        y2 = [u0(xi) + c2[0] * u1(xi) + c2[1] * u2(xi) for xi in x]
    else:
        y2 = None
    
    if c3:
        y3 = [u0(xi) + c3[0] * u1(xi) + c3[1] * u2(xi) + c3[2] * u3(xi) for xi in x]
    else:
        y3 = None
    
    plt.figure(figsize=(10, 6))
    if y2:
        plt.plot(x, y2, 'b-', linewidth=2, label='m=2')
    if y3:
        plt.plot(x, y3, 'r--', linewidth=2, label='m=3')
    
    plt.xlabel('x')
    plt.ylabel('y')
    plt.title('Сравнение решений краевой задачи методом Галеркина')
    plt.legend()
    plt.grid(True)
    plt.show()