import numpy as np
import numdifftools as nd
from typing import Callable, List
from scipy import optimize
import math as mt

dimensionsInFunctions = [2 for i in range(7)]


def function_selection(function_number, x_i):
    if function_number == 1:
        return lambda x: 4 * (x[0] - 5) ** 2 + (x[1] - 6) ** 2
    if function_number == 2:
        if (x_i == 2):
            return lambda x: 10 * x_i + (
                        (x[0] ** 2 - 10 * mt.cos(2 * 3.14 * x[0])) + (x[1] ** 2 - 10 * mt.cos(2 * 3.14 * x[1])))
        if (x_i == 3):
            return lambda x: 10 * x_i + (
                        (x[0] ** 2 - 10 * mt.cos(2 * 3.14 * x[0])) + (x[1] ** 2 - 10 * mt.cos(2 * 3.14 * x[1])) + (
                            x[2] ** 2 - 10 * mt.cos(2 * 3.14 * x[2])))
        if (x_i == 4):
            return lambda x: 10 * x_i + (
                        (x[0] ** 2 - 10 * mt.cos(2 * 3.14 * x[0])) + (x[1] ** 2 - 10 * mt.cos(2 * 3.14 * x[1])) + (
                            x[2] ** 2 - 10 * mt.cos(2 * 3.14 * x[2])) + (x[3] ** 2 - 10 * mt.cos(2 * 3.14 * x[3])))
    if function_number == 3:
        return lambda x: -20 * mt.exp(-0.2 * mt.sqrt(0.5 * (x[0] ** 2 + x[1] ** 2))) - mt.exp(
            0.5 * (mt.cos(2 * 3.14 * x[0]) + mt.cos(2 * 3.14 * x[1]))) + 2.71828 + 20
    if function_number == 4:
        return lambda x: (1.5 - x[0] + x[0] * x[1]) ** 2 + (2.25 - x[0] + x[0] * x[1] ** 2) ** 2 + (
                    2.625 - x[0] + x[0] * x[1] ** 3) ** 2
    if function_number == 5:
        return lambda x: 100 * mt.sqrt(abs(x[1] - 0.01 * x[0] ** 2)) + 0.01 * abs(x[0] + 10)
    if function_number == 6:
        return lambda x: 0.26 * (x[0] ** 2 + x[1] ** 2) - 0.48 * x[0] * x[1]
    if function_number == 7:
        return lambda x: 100 * (x[1] - x[0] ** 2) ** 2 + (x[0] - 1) ** 2


def best_samples(func: Callable[[np.array], float], x_start: List[float], eps: float, N: int = 100, M: int = 300,
                 b: float = 0.5):
    x = x_start
    k = 0
    h = 1
    while k < N:
        y_xlam = []
        f = []

        for _ in range(M):
            e = np.random.uniform(-1, 1, len(x))
            y = x + h * e / np.linalg.norm(e)
            y_xlam.append(y)
            f.append(func(y))

        min_index = np.argmin(f)
        f_min = f[min_index]

        if f_min < func(x):
            x = y_xlam[min_index]
            k += 1
        else:
            if h <= eps:
                return x
            elif h > eps:
                h *= b

    return x


def adaptive_method(func: Callable[[np.array], float], x_start: List[float], eps: float, N: int = 100, M: int = 300,
                    a: float = 1.5, b: float = 0.5):
    x = x_start
    h = 1
    k = 0
    j = 1
    while k < N:
        e = np.random.uniform(-1, 1, len(x))
        y = x + h * e / np.linalg.norm(e)

        if func(y) < func(x):
            z = x + a * (y - x)
            if func(z) < func(x):
                x = z
                h *= a
                k += 1
                j = 1
                continue

        if j < M:
            j += 1
        else:
            if h <= eps:
                break

            h *= b
            j = 1

    return x


print("Выберите метод: ")
print('1. Метод адаптивного поиска')
print('2. Метод наилучших проб')

method = -1
while True:
    try:
        method = int(input('Выберите номер метода: '))
    except:
        print("Данные некоректны")
        continue
    if 0 < method < 3:
        break
    print('Такого номера не существует')
print('Выберите функцию:')
print('1. 4*(x1-5)**2 + (x2-6)**2')
print('2. 10n+∑[x*i**2-10*cos⁡(2*π*xi)] ')
print("3. =-20*exp(-0.2*√(0.5*(x1**2+x2**2))-exp(0.5*(cos(2*3.14*x1)+mt.cos(2*3.14*x1)))+e+20")
print("4. (1.5-x1+x1*x2)**2+(2.25-x1+x1*x2**2)**2+(2.625-x1+x1*x2**3)**2")
print("5. 100*√|x2-0.01*x1**2|+0.01*|x1+10|")
print("6. 0.26*(x1**2+x2**2)-0.48*x1*x2")
print("7. 100*(x2-x1**2)**2+(x1-1)**2")

function_num = -1
while True:
    try:
        function_num = int(input('Выберите номер функции: '))
    except:
        print("Данные некорректны")
        continue
    if 0 < function_num < 8:
        break
    print('Такого номера не существует')
x_i = -1
if (function_num == 2):
    while True:
        try:
            x_i = int(input('Выберите количество x (от 2 до 4): '))
        except:
            print("Данные некорректны")
            continue
        if 1 < x_i < 5:
            break
        print('Такого номера не существует')
    dimensionsInFunctions[function_num - 1] = x_i

function = function_selection(function_num, x_i)
x0 = [0. for i in range(dimensionsInFunctions[function_num - 1])]
h = [0.0001 for i in range(dimensionsInFunctions[function_num - 1])]
x_min = [0. for i in range(dimensionsInFunctions[function_num - 1])]

print('Введите точки:')
i = 0
while i < dimensionsInFunctions[function_num - 1]:
    try:
        x0[i] = float(input(str(i + 1) + ': '))
        i = i + 1
    except:
        print('Неверный ввод')

while True:
    try:
        eps = float(input("Введите точность (1 > eps > 0): "))
        if 1 > eps > 0:
            break
        elif eps <= 0:
            print('точность должно быть положительным числом, повторите попытку')
        elif eps > 1:
            print('Ваша точность слишком велика, попробуйте еще раз')
    except:
        print('Неверный ввод')

if method == 1:
    x_min = adaptive_method(function, x0, eps)

if method == 2:
    x_min = best_samples(function, x0, eps)

print("x_min:", x_min)
