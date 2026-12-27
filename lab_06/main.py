import numpy as np

def task1():
    x = np.array([1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
    y = np.array([0.571, 0.889, 1.091, 1.231, 1.333, 1.412])
    h = x[1] - x[0]
    n = len(x)
    
    dy_one_sided = np.zeros(n)
    dy_central = np.zeros(n)
    dy_runge = np.zeros(n)
    dy_smoothed = np.zeros(n)
    d2y = np.zeros(n)
    
    for i in range(n):
        if i < n - 1:
            dy_one_sided[i] = (y[i+1] - y[i]) / h
        else:
            dy_one_sided[i] = (y[i] - y[i-1]) / h
            
    for i in range(n):
        if i == 0:
            dy_central[i] = (-3*y[i] + 4*y[i+1] - y[i+2]) / (2*h)
        elif i == n - 1:
            dy_central[i] = (3*y[i] - 4*y[i-1] + y[i-2]) / (2*h)
        else:
            dy_central[i] = (y[i+1] - y[i-1]) / (2*h)
            
    for i in range(n):
        if i == 0:
            d1_h = (-3*y[i] + 4*y[i+1] - y[i+2]) / (2*h)
            d1_2h = (-3*y[i] + 4*y[i+2] - y[i+4]) / (4*h) if i+4 < n else (y[i+2]-y[i])/(2*h)
            dy_runge[i] = 2 * d1_h - d1_2h
        elif i == n - 1:
            d1_h = (3*y[i] - 4*y[i-1] + y[i-2]) / (2*h)
            d1_2h = (3*y[i] - 4*y[i-2] + y[i-4]) / (4*h) if i-4 >= 0 else (y[i]-y[i-2])/(2*h)
            dy_runge[i] = 2 * d1_h - d1_2h
        else:
            d1_h = (y[i+1] - y[i-1]) / (2*h)
            d1_2h = (y[i+2] - y[i-2]) / (4*h) if i >= 2 and i < n-2 else d1_h
            dy_runge[i] = 2 * d1_h - d1_2h

    y_smooth = np.copy(y)
    for i in range(1, n-1):
        y_smooth[i] = (y[i-1] + y[i] + y[i+1]) / 3.0
        
    for i in range(n):
        if i == 0:
            dy_smoothed[i] = (-3*y_smooth[i] + 4*y_smooth[i+1] - y_smooth[i+2]) / (2*h)
        elif i == n - 1:
            dy_smoothed[i] = (3*y_smooth[i] - 4*y_smooth[i-1] + y_smooth[i-2]) / (2*h)
        else:
            dy_smoothed[i] = (y_smooth[i+1] - y_smooth[i-1]) / (2*h)

    for i in range(n):
        if i == 0:
            d2y[i] = (2*y[i] - 5*y[i+1] + 4*y[i+2] - y[i+3]) / (h**2)
        elif i == n - 1:
            d2y[i] = (2*y[i] - 5*y[i-1] + 4*y[i-2] - y[i-3]) / (h**2)
        else:
            d2y[i] = (y[i+1] - 2*y[i] + y[i-1]) / (h**2)

    print("Результаты Задания 1:")
    print(f"{'x':<5} {'y':<8} {'Одностор.':<10} {'Центр.':<10} {'Рунге':<10} {'Сглаж.':<10} {'2-я пр.':<10}")
    for i in range(n):
        print(f"{x[i]:<5.1f} {y[i]:<8.3f} {dy_one_sided[i]:<10.4f} {dy_central[i]:<10.4f} {dy_runge[i]:<10.4f} {dy_smoothed[i]:<10.4f} {d2y[i]:<10.4f}")

def task2():
    try:
        N_input = input("Введите количество интервалов N (по умолчанию 10): ")
        N = int(N_input) if N_input else 10
    except ValueError:
        N = 10
        
    try:
        gamma_input = input("Введите значение гамма u(1) (по умолчанию 1.5): ")
        gamma = float(gamma_input) if gamma_input else 1.5
    except ValueError:
        gamma = 1.5

    a = 0.0
    b = 1.0
    h = (b - a) / N
    x = np.linspace(a, b, N+1)
    
    A = np.zeros((N-1, N-1))
    B = np.zeros(N-1)
    
    for i in range(1, N):
        xi = x[i]
        idx = i - 1
        
        coeff_im1 = -1.0 - h * xi
        coeff_i = 2.0 + 4.0 * h**2
        coeff_ip1 = -1.0 + h * xi
        
        rhs = 2.0 * h**2 * np.exp(xi)
        
        if i == 1:
            rhs -= coeff_im1 * 1.0
        if i == N - 1:
            rhs -= coeff_ip1 * gamma
            
        A[idx, idx] = coeff_i
        if i > 1:
            A[idx, idx-1] = coeff_im1
        if i < N - 1:
            A[idx, idx+1] = coeff_ip1
            
        B[idx] = rhs

    u_inner = np.linalg.solve(A, B)
    
    u = np.zeros(N+1)
    u[0] = 1.0
    u[1:N] = u_inner
    u[N] = gamma
    
    print("\nРезультаты Задания 2 (первые 5 точек):")
    for i in range(min(5, N+1)):
        print(f"x={x[i]:.2f}, u={u[i]:.4f}")

if __name__ == "__main__":
    task1()
    task2()