import numpy as np
import math
from typing import Callable, List
from scipy.optimize import minimize
import numdifftools as nd
import sys
from scipy.misc import derivative
from scipy import optimize

print('1.  Метод Дэвидсона-Флэтчера-Пауэлла ')
print('2.  Метод Гаусса Зейделя ')
print('3.  Метод Ньютона Рафсона ')
try:
   method = int(input('Выберите метод: '))
except:
    print("Ошибка вычисления")
    sys.exit(1)
#выбор метода и функции
def main():
   try  :
       if method == 1 :
           if function == 1 or function == 2:
               point = list(map(int, input("Введите 2 начальных точки через пробел:").split()))
               e = float(input("Введите точность:"))

               if (e < 0.01):
                   e = 0.01
           elif function == 3 or function == 4:
               point = list(map(int, input("Введите первые 4 начальных точки через пробел:").split()))
               e = float(input("Введите точность:"))
               if (e < 0.001):
                   e = 0.001

           a = DFP(func, point, e)
           print("Ответ:", a)
           
       if method == 2 :
            e = float(input("Введите точность:"))
            if function == 1 or function == 2:
               point = list(map(int, input("Введите 2 начальных точки через пробел:").split()))
        #    if function == 2:
        #        if point[0] > 2:
        #            point[0] = 2

        #        if point[1] > 2:
        #            point[1] = 2

            elif function == 3 or function == 4:
               point = list(map(int, input("Введите 4 начальных точки через пробел:").split()))
            a = coordinate_descent(lambda *args: func(args), point, e)
            print("Ответ:", a)

       if method == 3:
           if function == 1 or function == 2:
               point = list(map(int, input("Введите 2 начальных точки через пробел:").split()))#Newton_Raphson - 1
               e = float(input("Введите точность:"))#Newton_Raphson - 2

           elif function == 3 or function == 4:
               point = list(map(int, input("Введите 4 начальных точки через пробел:").split()))
               e = float(input("Введите точность:"))

           a = Newton_Raphson(point, e, func)
           print("Ответ:", a)


       else:
           return 0
   except:
       print("Ошибка вычисления")
       sys.exit(1)

print('Выберите необходимую функцию: ')
print('1.  4*(x1-5)**2 + (x2-6)**2')
print('2.  (x1**2+x2-11)**2+(x1+x2**2-7)**2')
print("3.  (x1+10*x2)**2+5*(x3-x4)**2+(x2-2*x3)**4+10*(x1-x4)**4")
print("4.  100*(x2-x1**2)**2+(1-x1)**2+90*(x4-x3**2)**2+(1-x3)**2+10.1((x2-1)**2+(x4-1)**2)+19.8*(x2-1)*(x4-1)")

try:
       function = int(input('Выберите функцию: '))
except:
       print("Ошибка вычисления")
       sys.exit(1)
dimensionsInFunctions = [2, 2, 4, 4]
x0 = [0. for i in range(dimensionsInFunctions[function - 1])]


def func(x: float):
   if function == 1 :
       x1, x2 = x
       return 4 * (x1 - 5) ** 2 + (x2 - 6) ** 2
   if function == 2 :
       x1, x2 = x
       return (x1 ** 2 + x2 - 11) ** 2 + (x1 + x2 ** 2 - 7) ** 2
   if function == 3 :
       x1, x2, x3, x4 = x
       return (x1 + 10 * x2) ** 2 + 5 * (x3 - x4) ** 2 + (x2 - 2 * x3) ** 4 + 10 * (x1 - x4) ** 4
   if function == 4:
       x1, x2, x3, x4 = x
       return 100 * (x2 - x1 ** 2) ** 2 + (1 - x1) ** 2 + 90 * (x4 - x3 ** 2) ** 2 + (1 - x3) ** 2 + 10.1 * (
                   (x2 - 1) ** 2 + (x4 - 1) ** 2) + 19.8 * (x2 - 1) * (x4 - 1)

Path = []
# Метод Ньютона Рафсона
def Newton_Raphson(x_start: List[float], epsilon: float, f: Callable[..., float]):
   xcur = np.array(x_start)
   Path.append(xcur)
   hess_f = nd.Hessian(f)
   n = len(x0)

   grad = optimize.approx_fprime(xcur, f, epsilon ** 4)
   y = 0
   while any([pow(abs(grad[i]), 1.5) > epsilon for i in range(n)]):
       y = y + 1
       h = np.linalg.inv(hess_f(xcur))
       pk = (-1 * h).dot(grad)
       a = optimize.minimize_scalar(lambda a: f(xcur + pk * a), bounds=(0,)).x
       xcur = xcur + a * pk
       Path.append(xcur)
       grad = optimize.approx_fprime(xcur, f, epsilon * epsilon)
       if y > 100:
           break
   return xcur

def DFP(fnc, x0, eps):
    return optimize.minimize(fnc, x0, method="BFGS", options={'eps' : eps}).x

#Метод Зейделя
def coordinate_descent(func: Callable[..., float],
                       x0: List[float],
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

            ak = odm(func, args[i], h[i])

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

main()