
import copy
import numpy as np
from scipy import optimize
from typing import Callable, List
import time


"""-----Алгоритм Ньютона-Рафсона-----"""

# x0 - начальная точка, e - epsilon, f - функция, h - её производная
def newtonRawson(x0, e, f, hess_f):
    Path = []  # по-еврейски

    xcur = np.array(x0)


    Path.append(xcur)

    n = len(x0)

    grad = optimize.approx_fprime(xcur, f, e ** 4)  # второй шаг. Найдем градиент
    while any([pow(abs(grad[i]), 1.5) > e for i in range(n)]):  # step3
        h = np.linalg.inv(hess_f(xcur))  # step 4 & 5
        pk = (-1 * h).dot(grad)  # step 6
        a = optimize.minimize_scalar(lambda a: f(xcur + pk * a), bounds=(0,)).x  # step7
        xcur = xcur + a * pk  # step8
        Path.append(xcur)
        grad = optimize.approx_fprime(xcur, f, e * e)  # step2

    return xcur  # step10

# метод Гаусса-Зейделя(покоординатного спуска)
def coordinate_descent(func: Callable[..., float],
                       x0: List[float],
                       odm: Callable[[Callable[[float], float], float, float], float],
                       eps: float,
                       step_crushing_ratio: float = 0.99):
    k = 0
    N = len(x0)
    h = np.array([1.0] * N)
    x_points = [x0]

    while h[0] > eps:
        x_points.append([0] * N)
        for i in range(N):
            args = x_points[k].copy()

            def odm_func(x):
                nonlocal i, func, args
                args[i] = x
                return func(*args)

            ak = odm(odm_func, args[i], h[i])

            x_points[k + 1][i] = ak

        if np.linalg.norm(np.array(x_points[k + 1]) - np.array(x_points[k])) <= eps:
            break

        k += 1
        h *= step_crushing_ratio

    return x_points[len(x_points) - 1]


def odm(fnc, x0, h):
    res = optimize.minimize(fnc, x0, method='nelder-mead',
                   options={'xatol': h, 'disp': False})
    return res.x[0]


def DFP(fnc, x0, eps):
    return optimize.minimize(fun=fnc, x0=x0, method="BFGS", options={'eps' : eps}).x



'''---функции для прогона---'''

def f1(x):
    x1, x2 = x
    return 4 * pow((x1 - 5), 2) + pow((x2 - 6), 2)


def f2(x):
    x1, x2 = x
    return pow(x1 * x1 + x2 - 11, 2) + pow(x1 + x2 * x2 - 7, 2)





'''их матрицы Гессе'''


def h1(x):
    x1, x2 = x
    return np.array([
        [8, 0],
        [0, 2]
    ], ndmin=2)


def h2(x):
    x1, x2 = x
    return np.array([
        [4 * (x1 ** 2 + x2 - 11) + 8 * x1 ** 2 + 2,
         4 * x1 + 4 * x2],
        [4 * x1 + 4 * x2,
         4 * (x1 + x2 ** 2 - 7) + 8 * x2 ** 2 + 2]
    ], ndmin=2)

def f3(x):
    x1, x2, x3, x4 = x
    return (100 * (x2 - x1 ** 2) ** 2 +
            (1 - x1) ** 2 +
            90 * (x4 - x3 ** 2) ** 2 +
            (1 - x3) ** 2 +
            10.1 * ((x2 - 1) ** 2 + (x4 - 1) ** 2) +
            19.8 * (x2 - 1) * (x4 - 1))


def h3(x):
    x1, x2, x3, x4 = x
    return np.array([
        [-400 * (x2 - x1 ** 2) + 800 * x1 * 2 + 2, -400 * x1, 0, 0],
        [-400 * x1, 220.2, 0, 19.8],
        [0, 0, -360 * (x4 - x3 ** 2) + 720 * x3 ** 2 + 2, -360 * x3],
        [0, 19.8, -360 * x3, 200.2],
    ], ndmin=2)

def f4(x):
    x1, x2, x3, x4 = x
    return (x1 + 10 * x2) ** 2 + 5 * (x3 - x4) ** 2 + (x2 - 2 * x3) ** 4 + 10 * (x1 - x4) ** 4

def h4(x):
    x1, x2, x3, x4 = x
    return np.array([
        [120*x1**2-240*x4*x1+120*x4**2+2, 20, 0, -120*x4**2+240*x1*x4-120*x1**2],
        [20, 12*x2**2-48*x3*x2+48*x3**2+200, -96*x3**2+96*x2*x3-24*x2**2, 0],
        [0, -24*x2**2+96*x3*x3-96*x3**2, 192*x3**2-192*x2*x3+48*x2**2+10, -10],
        [-120*x1**2+240*x4*x1-120*x4**2, 0, -10, 120*x4**2-240*x1*x4+120*x1**2+10],
    ], ndmin=2)




"""-----Класс нашей лабы.------"""


# класс лабы
class num_opt():
    def __init__(self):
        """конструктор"""
        self.N_alg = 0  # номер алгоритма
        self.X0 = []  # начальная точка
        self.Eps = 0  # параметр точности поиска
        self.func_number = 0  # номер функции
        self.h = []  # шаг
        self.xmin = []
        self.fx = 0.0

    def set(self, N_alg, X0, Eps, func_number, h):  # метод установки значений
        self.N_alg = N_alg  # номер алгоритма
        self.X0 = copy.copy(X0)  # начальная точка. Скопируем установленный список
        self.Eps = Eps  # параметр точности поиска
        self.func_number = func_number  # номер функции

        if self.X0[0] <= 0 and self.func_number == 2:
            self.X0[0] = 2

        # размножим наш шаг, указанные с поля ввода на кол-во переменных
        stepArr = []
        for i in range(len(self.X0)):
            stepArr.append(h)
        self.h = copy.copy(stepArr)  # шаг

    def calculation(self):

        # создадим массив функций. Всего 4 функции, КАРЛ. Функции вызываю из стороннего файла
        arr_of_func = [f1, f2, f3, f4]

        # создадим массив производных функций.

        arr_of_h_func = [h1, h2, h3, h4]
        if self.N_alg == 1:



            # вызовем функцию метода Нютона-Рафсона
            xmin = newtonRawson(self.X0, self.Eps, arr_of_func[self.func_number],  arr_of_h_func[self.func_number])

            self.xmin = np.around(xmin, 3)
            self.fx = round(arr_of_func[self.func_number](xmin), 3)

        elif self.N_alg == 2:
            xmin = DFP(arr_of_func[self.func_number], self.X0, self.Eps)

            self.xmin = np.around(xmin, 3)
            self.fx = round(arr_of_func[self.func_number](xmin), 3)
        else:

            #  вызовем метод Гаусса-Зейделя
            # xmin = coordinate_descent(lambda *args: arr_of_func[self.func_number](args), self.X0, odm, self.Eps)
            xmin = GS(arr_of_func[self.func_number], self.X0, self.Eps)
            self.xmin = np.around(xmin, 3)
            self.fx = round(arr_of_func[self.func_number](xmin), 3)