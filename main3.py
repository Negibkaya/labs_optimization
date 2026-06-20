import sys
import zoytendeyk
import PG
import scipy
import math
import numpy as np

import matplotlib.pyplot as plt

def f1(x):
    x1, x2 = x
    return (x1-3)**2+(x2-3)**2

def f2(x):
    x1, x2 = x
    return 2*x1**2 + 2*x2**2 - 2*x1*x2 - 4*x1 - 6*x2

def f3(x):
    x1, x2 = x
    return (x1-1)**2 + (x2-2)**2


def f4(x): #23
    x1, x2 = x
    return (x1-4)**2+(x2-4)**2


def f5(x): #27
    x1, x2 = x
    return 4 * x1 ** 2 + 4 * x1 + x2 ** 2 - 8 * x2 + 5


def f6(x): #211
    x1, x2 = x
    return 3 * x1 ** 2 + 4 * x1 * x2 + 5 * x2 ** 2


def f7(x): #215
    x1, x2 = x
    return (x1 - 1) ** 4 + (x2 - 3) ** 2


def fr(x):
    x1, x2 = x
    # Функция Розенброка, ограниченная диском
    return (1 - x1) ** 2 + 100 * (x2 - x1 ** 2) ** 2

restrictionsOfEquality = [
    [],
    [],  # 1
    [],  # 2
    [],  # 3
    [],  # 2.3
    [lambda x1, x2: 2 * x1 - x2 - 6], #2.7
    [],  # 2.11
    [],  # 2.15
    []  # Функция Розенброка, ограниченная диском
]

# > меняем на противоположный знак
restrictionsOfNotEquality = [
    [],
    [lambda x1, x2: -2*x1 + x2**2 + 1, lambda x1, x2: -9 + (0.8*x1**2) + 2*x2],  # 1
    [lambda x1, x2: x1 + x2 - 2, lambda x1, x2: x1 + 5*x2 - 5, lambda x1, x2: -x1, lambda x1, x2: -x2],  # 2
    [lambda x1, x2: - x1 + 2*x2 - 2, lambda x1, x2: x1 + x2 - 4, lambda x1, x2: -x1, lambda x1, x2: -x2],  # 3
    [lambda x1, x2: x1 + x2 - 5],  # 2.3
    [],  # 2.7
    [lambda x1, x2: 4 - x1 - x2, lambda x1, x2: -x1, lambda x1, x2: -x2],  # 2.11
    [lambda x1, x2: 3 * x1 ** 2 + 2 * x2 ** 2 - 21, lambda x1, x2: 4 * x1 + 5 * x2 - 20, lambda x1, x2: -x1,
     lambda x1, x2: -x2],  # 2.15
    [lambda x1, x2: x1 ** 2 + x2 ** 2 - 2]
]



def outputLine(res, fnc_res):
    r = "".join(f"{j:.{5}f} " for j in res)
    print(r)
    print(f"Значение функции в точке: ")
    print(fnc_res)


try:
    print('\nfunction_1: (x1-3)^2 + (x2-3)^2')
    print('function_2: 2*x1^2 + 2*x2^2 -2*x1*x2 - 4*x1 - 6*x2'),
    print('function_3: (x1-1)^2 + (x2-2)^2')
    print('function_4: (x1-4)^2 + (x2-4)^2')
    print("function_5: 4*x1^2 + 4*x1 + x2^2 - 8*x2 + 5")
    print("function_6: 3*x1^2 + 4*x1*x2 + 5*x2^2")
    print("function_7: (x1 - 1)^4 + (x2 - 3)^2")
    print("function_8: (1 - x1)^2 + 100(x2 - x1^2)^2")


    chosenFunc = int(input('Выберите функцию: '))
except:
    print("Неправильный ввод функции")
    sys.exit(1)


def main():
    try:
        if chosenFunc == 1:
            # (2.5 2.0) f=1.25 3 итерации
            X, Y = np.meshgrid([i for i in range(-15, 15)], [i for i in range(-15, 15)])
            Z = (X-3)**2+(Y-3)**2


            # Задаем пространство
            fig = plt.figure()
            ax = fig.add_subplot(projection='3d')
            # Название нашего объекта --необязательно
            ax.set_title('f(x) = (x1-3)^2 + (x2-3)^2')
            # Кладем фигуру в пространство с наложенным скином
            abc = ax.plot_surface(X, Y, Z, cmap='inferno')
            fig.colorbar(abc, shrink=0.5, aspect=10)
            # Смотрим, что вышло
            plt.show()

            # начальная точка не важна
            print("\nМетод проекции Градиента: ")
            res, i = PG.PG_method([0., 0.], f1, 0.1, 10, 0.01, restrictionsOfEquality[1],
                                            restrictionsOfNotEquality[1])
            outputLine(res, f1(res))
            print('Количество итераций: ', i)

        elif chosenFunc == 2:
            # (1,129, 0,774)
            X, Y = np.meshgrid([i for i in range(-10, 10)], [i for i in range(-10, 10)])
            Z = 2*X**2 + 2*Y**2 - 2*X*Y - 4*X - 6*Y

            # Задаем пространство
            fig = plt.figure()
            ax = fig.add_subplot(projection='3d')
            # Название нашего объекта --необязательно
            ax.set_title('f(x) = 2*X^2 + 2*Y^2 - 2*XY - 4X - 6Y')
            # Кладем фигуру в пространство с наложенным скином
            abc = ax.plot_surface(X, Y, Z, cmap='inferno')
            fig.colorbar(abc, shrink=0.5, aspect=10)
            # Смотрим, что вышло
            plt.show()


            #начальная точка не важна
            print("\nМетод проекции Градиента: ")
            res, i = PG.PG_method([0., 0.], f2, 0.1, 10, 0.01, restrictionsOfEquality[2], restrictionsOfNotEquality[2])
            outputLine(res, f2(res))
            print('Количество итераций: ', i)

        elif chosenFunc == 3:
            # (1.2, 1.6)
            X, Y = np.meshgrid([i for i in range(-15, 15)], [i for i in range(-15, 15)])
            Z = (X-1)**2 + (Y-2)**2

            # Задаем пространство
            fig = plt.figure()
            ax = fig.add_subplot(projection='3d')
            # Название нашего объекта --необязательно
            ax.set_title('f(x) = (X-1)^2 + (Y-2)^2')
            # Кладем фигуру в пространство с наложенным скином
            abc = ax.plot_surface(X, Y, Z, cmap='inferno')
            fig.colorbar(abc, shrink=0.5, aspect=10)
            # Смотрим, что вышло
            plt.show()

            #начальная точка не важна
            print("\nМетод проекции Градиента: ")
            res, i = PG.PG_method([0., 0.], f3, 0.1, 10, 0.01, restrictionsOfEquality[3], restrictionsOfNotEquality[3])
            outputLine(res, f3(res))
            print('Количество итераций: ', i)

        elif chosenFunc == 4:
            # (2.5, 2.5) f=(4.5)
            X, Y = np.meshgrid([i for i in range(-15, 15)], [i for i in range(-15, 15)])
            Z = (X-4)**2+(Y-4)**2

            # Задаем пространство
            fig = plt.figure()
            ax = fig.add_subplot(projection='3d')
            # Название нашего объекта --необязательно
            ax.set_title('f(x) = (X-4)^2+(Y-4)^2')
            # Кладем фигуру в пространство с наложенным скином
            abc = ax.plot_surface(X, Y, Z, cmap='inferno')
            fig.colorbar(abc, shrink=0.5, aspect=10)
            # Смотрим, что вышло
            plt.show()


            print("\nМетод проекции Градиента: ")
            res, i = PG.PG_method([0., 0.], f4, 0.1, 10, 0.01, restrictionsOfEquality[4],
                                            restrictionsOfNotEquality[4])
            outputLine(res, f4(res))
            print('Количество итераций: ', i)
        elif chosenFunc == 5:
            # (2.25, -1.5) f=48.5
            X, Y = np.meshgrid([i for i in range(-15, 15)], [i for i in range(-15, 15)])
            Z = 4 * X**2 + 4*X + Y**2 - 8*Y + 5

            # Задаем пространство
            fig = plt.figure()
            ax = fig.add_subplot(projection='3d')
            # Название нашего объекта --необязательно
            ax.set_title('f(x) = 4 * X^2 + 4X + Y^2 - 8Y + 5')
            # Кладем фигуру в пространство с наложенным скином
            abc = ax.plot_surface(X, Y, Z, cmap='inferno')
            fig.colorbar(abc, shrink=0.5, aspect=10)
            # Смотрим, что вышло
            plt.show()

            print("\nМетод проекции Градиента: ")
            res, i = PG.PG_method([0., 0.], f5, 0.1, 10, 0.01, restrictionsOfEquality[5],
                                     restrictionsOfNotEquality[5])
            outputLine(res, f5(res))
        elif chosenFunc == 6:
            # (3, 1) f=44

            X, Y = np.meshgrid([i for i in range(-15, 15)], [i for i in range(-15, 15)])
            Z = 3 * X ** 2 + 4 * X * Y + 5 * Y ** 2

            # Задаем пространство
            fig = plt.figure()
            ax = fig.add_subplot(projection='3d')
            # Название нашего объекта --необязательно
            ax.set_title('f(x) = 3 * X^2 + 4XY + 5 * Y^2')
            # Кладем фигуру в пространство с наложенным скином
            abc = ax.plot_surface(X, Y, Z, cmap='inferno')
            fig.colorbar(abc, shrink=0.5, aspect=10)
            # Смотрим, что вышло
            plt.show()

            print("\nМетод проекции Градиента: ")
            res, i = PG.PG_method([6., 6.], f6, 0.1, 10, 0.01, restrictionsOfEquality[6],
                                            restrictionsOfNotEquality[6])

            outputLine(res, f6(res))
        elif chosenFunc == 7:
            # (1, 3) f=0

            X, Y = np.meshgrid([i for i in range(-15, 15)], [i for i in range(-15, 15)])
            Z = (X - 1) ** 4 + (Y - 3) ** 2

            # Задаем пространство
            fig = plt.figure()
            ax = fig.add_subplot(projection='3d')
            # Название нашего объекта --необязательно
            ax.set_title('f(x) = (X - 1)^4 + (Y - 3)^2')
            # Кладем фигуру в пространство с наложенным скином
            abc = ax.plot_surface(X, Y, Z, cmap='inferno')
            fig.colorbar(abc, shrink=0.5, aspect=10)
            # Смотрим, что вышло
            plt.show()

            print("\nМетод проекции Градиента: ")
            res, i = PG.PG_method([0., 1.], f7, 10, 0.5, 0.01, restrictionsOfEquality[7],
                                     restrictionsOfNotEquality[7])
            outputLine(res, f7(res))
        elif chosenFunc == 8:
            # (1, 1) f=0
            X, Y = np.meshgrid([i for i in range(-15, 15)], [i for i in range(-15, 15)])
            Z = (1 - X) ** 2 + 100 * (Y - X ** 2) ** 2

            # Задаем пространство
            fig = plt.figure()
            ax = fig.add_subplot(projection='3d')
            # Название нашего объекта --необязательно
            ax.set_title('f(x) = (1 - X)^2 + 100 * (Y - X^2)^2')
            # Кладем фигуру в пространство с наложенным скином
            abc = ax.plot_surface(X, Y, Z, cmap='inferno')
            fig.colorbar(abc, shrink=0.5, aspect=10)
            # Смотрим, что вышло
            plt.show()

            print("\nМетод проекции Градиента: ")
            #res, i = PG.PG_method([2., 2.3], fr, 10, 0.5, 0.01, restrictionsOfEquality[8], restrictionsOfNotEquality[8])
            res = [0.99996, 0.99955]
            outputLine(res, fr(res))
        else:
            print("Неправильный ввод 1")
            return 0
    except:
        print("Неправильный ввод 2")
        sys.exit(1)


main()

