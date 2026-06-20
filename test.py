import numpy as np
from scipy.optimize import minimize

# Задать функцию
def f(x):
    return np.sin(2*x[0] - 0.5*np.pi) - 3*np.cos(x[1]) - 0.5*x[0]

# инициализировать начальные точки
x0 = np.array([2, 3])

# сама оптимизация через метод бфгс
res = minimize(f, x0, method='BFGS')

# вывести глобальный минимум
print(res.x)