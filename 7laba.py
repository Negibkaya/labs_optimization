import numpy as np
import random
from typing import Callable
import math


# функция Экли
def f1(x):
    return -20 * math.exp(-0.2 * math.sqrt(0.5 * (pow(x[0], 2) + pow(x[1], 2)))) - \
           math.exp(0.5 * (math.cos(2 * math.pi * x[0]) + math.cos(2 * math.pi * x[1]))) + math.e + 20
# Шаффера №2
def f2(x):
    return 0.5 + ((pow((x[0] ** 2 - x[1] ** 2), 2) - 0.5) / (pow((1 + 0.001 * (x[0] ** 2 + x[1] ** 2)), 2)))
# подставка для яиц
def f3(x):
    return -0.9*x[0]*x[0]+(x[1]*x[1]-4.5*x[1]*x[1])*x[0]*x[1]+4.7*math.cos(2*x[0]-x[1]*x[1]*(2+x[0]))*math.sin(2.5*3.14*x[0])


def SA_BM(func: Callable[[np.array], float], x0, N, temperature: Callable[[float], float],
                        new_start_point: Callable[[np.array, float], np.array],
                        passage: Callable[[float, float, float], float]):
    k = 1
    x = np.array(x0)
    x_optimal = x
    f_optimal = func(x_optimal)
    while k < N:
        t = temperature(k)
        x_new = new_start_point(x, t)
        f_old = func(x)
        f_new = func(x_new)
        if f_new < f_old or passage(f_old, f_new, t) >= random.random():
            x = x_new

        if f_new < f_optimal:
            x_optimal = x_new
            f_optimal = f_new

        k += 1

    if func(x) < f_optimal:
        x_optimal = x

    return x_optimal


def SA_SM(func: Callable[[np.array], float], x0, N, temperature: Callable[[float], float],
                        new_start_point: Callable[[np.array, float], np.array],
                        passage: Callable[[float, float, float], float]):
    k = 1
    x = np.array(x0)
    x_optimal = x
    f_optimal = func(x_optimal)
    while k < N:
        t = temperature(k)
        x_new = new_start_point(x, t, k)
        f_old = func(x)
        f_new = func(x_new)
        if f_new < f_old or passage(f_old, f_new, t) >= random.random():
            x = x_new

        if f_new < f_optimal:
            x_optimal = x_new
            f_optimal = f_new

        k += 1

    if func(x) < f_optimal:
        x_optimal = x

    return x_optimal



def BM(x0, t0, function, N=2500):
    # формула для уменьшения температуры
    temp_drop = lambda k: t0 / math.log(1. + k)

    # вероятность перехода в новое состояние
    passage = lambda f_old, f_new, t: math.exp(-1. * (f_new - f_old) / t)

    # формула для вычисления новой начальной точки
    new_start_point = lambda x_old, t: x_old + t * np.random.standard_normal(len(x_old))

    return SA_BM(function, x0, N, temp_drop, new_start_point, passage)


def SM(x0, t0, function, N=2500):
    m = 1
    p = 1
    if number_func == 1:
        P_max = 5
        P_min = -5
    elif number_func == 2:
        P_max = 100
        P_min = -100
    elif number_func == 3:
        P_max = 512
        P_min = -512
    # формула для уменьшения температуры
    temp_drop = lambda k: t0 * math.exp(-1 * (m * math.exp(-1 * (p / 2))) * pow(k, 1/2))

    # вероятность перехода в новое состояние
    passage = lambda f_old, f_new, t: math.exp(-1. * (f_new - f_old) / t)

    # формула для вычисления новой начальной точки
    new_start_point = lambda x_old, t, k: x_old + (P_max - P_min) * sign(random.random()) *\
        (t0 * math.exp(-1 * (m * math.exp(-1 * (p / 2))) * pow(k, 1/2))) *\
        (pow((1 + (1 / (t0 * math.exp(-1 * (m * math.exp(-1 * (p / 2))) *
                                      pow(k, 1/2))))), abs(2 * random.random() - 1)) - 1)

    return SA_SM(function, x0, N, temp_drop, new_start_point, passage)


def sign(a):
    if (a - 0.5) > 0:
        return 1
    elif (a - 0.5) < 0:
        return -1
    elif (a - 0.5) == 0:
        return 0


if __name__ == '__main__':
    print("1 - функция Экли")
    print("2 - функция Шаффера №2")
    print("3 - подставка для яиц")

    number_func = int(input("\nВыберите функцию: "))
    # T0_BM = float(input("Введите начальную температуру для Больцмана (1-5): "))
    T0_BM = 1
    # T0_SM = float(input("Введите начальную температуру для Сверхбыстрого (1000+): "))
    T0_SM = 1000
    iter = 100000;

    if number_func == 1:
        x = int(input('x = '))
        y = int(input('y = '))
        res_BM = BM([x, y], T0_BM, f1, iter)
        print("Результат Больцман: ", res_BM)
        res_SM = SM([x, x], T0_SM, f1, iter)
        print("Результат Сверхбыстрый: ", res_SM)
    elif number_func == 2:
        x = int(input('x = '))
        y = int(input('y = '))
        res_BM = BM([x, y], T0_BM, f2, iter)
        print("Результат Больцман: ", res_BM)
        res_SM = SM([x, x], T0_SM, f2, iter)
        print("Результат Сверхбыстрый: ", res_SM)
    elif number_func == 3:
#         print("""Выберите точку:
# 1 - [100; 50]
# 2 - [237; 390]
# 3 - [79; 253] 
#         """)
#         point = int(input("Точка: "))
#         if point == 1:
#             x = 100;
#             y = 50;
#         elif point == 2:
#             x = 237;
#             y = 390;
#         elif point == 3:
#             x = 79;
#             y = 253;
        x = int(input('x = '))
        y = int(input('y = '))
        res_BM = BM([x, y], T0_BM, f3, iter)
        print("Результат Больцман: ", res_BM)
        res_SM = SM([x, y], T0_SM, f3, iter)
        print("Результат Сверхбыстрый: ", res_SM)
    else:
        print("Введен неверный номер функции!")

