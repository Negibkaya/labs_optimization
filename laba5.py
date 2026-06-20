import math
from scipy import optimize
import numpy as np

def DFP(fnc, x0, eps: float = 0.001):
    return optimize.minimize(fun=fnc, x0=x0, method="BFGS", options={'eps' : eps}).x


# метод Зондейка
def SupportZoytendeyk(f, r, Equality, NotEquality, x):
    x1 = x[0]
    x2 = x[1]
    H = 0
    for i in Equality:
        H += pow(abs(i(x1,x2)),2)
    for i in NotEquality:
        H += pow(max(0, i(x1,x2)),2)
    return f(x) + r*H

def Zoytendyk(x0, f, r, z, eps, Equality, NotEquality):
    xcur = np.array(x0)
    iteration = 0
    xnew = DFP(lambda x:SupportZoytendeyk(f, r, Equality, NotEquality, x), xcur, eps)
    while ((xcur - xnew)**2).sum() > eps:
        iteration += 1
        r *= z
        xcur = xnew
        xnew = DFP(lambda x:SupportZoytendeyk(f, r, Equality, NotEquality, x), xcur, eps)
    return xnew, iteration


# функции
def f(x):
    x1,x2 = x
    return x1**2+x2**2

def f1(x):
    x1, x2 = x
    return ((x1-4)**2)+((x2-4)**2)

def f2(x):
    x1, x2 = x
    return 4*(x1**2)+4*x1+(x2**2)-8*x2+5

def f3(x):
    x1, x2 = x
    return 3*(x1**2)+4*x1*x2+5*(x2**2)

def f4(x):
    x1, x2 = x
    return ((x1-1)**4)+((x2-3)**2)

def f5(x):
    x1,x2 = x
    return math.sin(x2)*math.e**((1-math.cos(x1))**2)+math.cos(x1)*math.e**((1-math.sin(x2))**2)+(x1-x2)**2


# массивы ограничений
Equality = [
    [],
    [lambda x1, x2: x1 + x2 - 2], #1.1
    [lambda x1, x2: x1 - 1], #1.2
    [], #1.3
    [], #2.3
    [lambda x1, x2: 2 * x1 - x2 - 6], #2.7
    [], #2.11
    [], #2.15
    [] # функция
]

NotEquality = [
    [],
    [], # 1.1
    [lambda x1, x2: x1 + x2 - 2], #1.2
    [lambda x1, x2: x1 + x2 - 2, lambda x1, x2: 1 - x1], #1.3
    [lambda x1, x2: x1 + x2 - 5], #2.3
    [], #2.7
    [lambda x1, x2: 4 -x1 - x2 , lambda x1, x2: -x1, lambda x1, x2: -x2], #2.11
    [lambda x1, x2: 3 * x1 * x1 - 2 * x2 * x2 - 21, lambda x1, x2: 4 * x1 + 5 * x2 - 20, lambda x1, x2: -x1, lambda x1, x2: -x2], #2.15
    [lambda x1,x2: (x1 + 5)**2+(x2 + 5)**2 - 25] # функция
]


# вид функций
ViewFunc = [
    "x1^2+x2^2",
    "((x1-4)^2)+((x2-4)^2)",
    "4*x1^2+4*x1+x2^2-8*x2+5",
    "3*(x1**2)+4*x1*x2+5*(x2**2)",
    "((x1-1)**4)+((x2-3)**2)",
    "sin(x2)*e^((1-cos(x1))^2)+cos(x1)*e^((1-math.sin(x2))^2)+(x1-x2)^2"
]

def out(res, fnc_res):
    r = "".join(f"{j:.{8}f} " for j in res)
    print(r, f"\nf(x): {fnc_res}")


print("""Выберете функцию которую нужно минимизировать:
1 - (1.1)   x1^2+x2^2
2 - (1.2)   x1^2+x2^2
3 - (1.3)   x1^2+x2^2
4 - (2.3)   ((x1-4)^2)+((x2-4)^2)
5 - (2.7)   4*x1^2+4*x1+x2^2-8*x2+5
6 - (2.11)  3*x1^2+4*x1*x2+5*x2^2
7 - (2.15)  (x1-1)^4+(x2-3)^2"
8 - (Ограниченная функция Мишры-Бёрда) sin(x2)*e^((1-cos(x1))^2)+cos(x1)*e^((1-math.sin(x2))^2)+(x1-x2)^2
""")
chooseFunc = int(input("Ваш выбор: "))


if chooseFunc == 1:
    print("""Выбор координаты точки
    1 - [0,0]
    2 - [0,1]
    3 - [2,2]
    """)
    choosePoint = int(input("Выбор точки: "))
    if choosePoint == 1:
        point = [0,0]
    elif choosePoint == 2:
        point = [0,1]
    elif choosePoint == 3:
        point = [2,2]


    print(ViewFunc[0])
    print("Метод Зондтейка функций: ")
    res, i = Zoytendyk(point, f, 0.1, 10, 0.01, Equality[1], NotEquality[1])     
    out(res, f(res))

elif chooseFunc == 2:
    print("""Выбор координаты точки
    1 - [2,1]
    2 - [0,1]
    3 - [2,2]
    """)
    choosePoint = int(input("Выбор точки: "))
    if choosePoint == 1:
        point = [2,1]
    elif choosePoint == 2:
        point = [0,1]
    elif choosePoint == 3:
        point = [2,2]


    print(ViewFunc[0])
    print("Метод Зондтейка функций: ")
    res, i = Zoytendyk(point, f, 0.1, 10, 0.01, Equality[2], NotEquality[2])     
    out(res, f(res))

elif chooseFunc == 3:
    print("""Выбор координаты точки
    1 - [1.5,2]
    2 - [1,1]
    3 - [2,2]
    """)
    choosePoint = int(input("Выбор точки: "))
    if choosePoint == 1:
        point = [1.5,2]
    elif choosePoint == 2:
        point = [1,1]
    elif choosePoint == 3:
        point = [2,2]


    print(ViewFunc[0])

    print("Метод Зондтейка функций: ")
    res, i = Zoytendyk(point, f, 0.1, 10, 0.01, Equality[3], NotEquality[3])     
    out(res, f(res))

elif chooseFunc == 4:
    print("""Выбор координаты точки
    1 - [0,0]
    2 - [1,3]
    3 - [0,-2]
    """)
    choosePoint = int(input("Выбор точки: "))
    if choosePoint == 1:
        point = [0,0]
    elif choosePoint == 2:
        point = [1,3]
    elif choosePoint == 3:
        point = [0,-2]


    print(ViewFunc[1])
    print("Метод Зондтейка функций: ")
    res, i = Zoytendyk(point, f1, 0.1, 10, 0.01, Equality[4], NotEquality[4])     
    out(res, f1(res))

elif chooseFunc == 5:
    print("""Выбор координаты точки
    1 - [0,0]
    2 - [5,4]
    3 - [3,-1]
    """)
    choosePoint = int(input("Выбор точки: "))
    if choosePoint == 1:
        point = [0,0]
    elif choosePoint == 2:
        point = [5,4]
    elif choosePoint == 3:
        point = [3,-1]


    print(ViewFunc[2])
    print("Метод Зондтейка функций: ")
    res, i = Zoytendyk(point, f2, 0.1, 10, 0.01, Equality[5], NotEquality[5])     
    out(res, f2(res))

elif chooseFunc == 6:
    print("""Выбор координаты точки
    1 - [4,4]
    2 - [6,5]
    3 - [7,6]
    """)
    choosePoint = int(input("Выбор точки: "))
    if choosePoint == 1:
        point = [4,4]
    elif choosePoint == 2:
        point = [6,5]
    elif choosePoint == 3:
        point = [7,6]


    print(ViewFunc[3])
    print("Метод Зондтейка функций: ")
    res, i = Zoytendyk(point, f3, 0.1, 10, 0.01, Equality[6], NotEquality[6])     
    out(res, f3(res))

elif chooseFunc == 7:
    print("""Выбор координаты точки
    1 - [1,0]
    2 - [2,1]
    3 - [-1,-2]
    """)
    choosePoint = int(input("Выбор точки: "))
    if choosePoint == 1:
        point = [1,0]
    elif choosePoint == 2:
        point = [2,1]
    elif choosePoint == 3:
        point = [-1,-2]


    print(ViewFunc[4])
    print("Метод Зондтейка функций: ")
    res, i = Zoytendyk(point, f4, 0.1, 10, 0.01, Equality[7], NotEquality[7])     
    out(res, f4(res))

elif chooseFunc == 8:
    print("""Выбор координаты точки
    1 - [-1,-1]
    2 - [-1,-5]
    3 - [-3,-2]
    """)
    choosePoint = int(input("Выбор точки: "))
    if choosePoint == 1:
        point = [-1,-1]
    elif choosePoint == 2:
        point = [-1,-5]
    elif choosePoint == 3:
        point = [-3,-2]


    print(ViewFunc[5])
    print("Метод Зондтейка функций: ")
    res, i = Zoytendyk(point, f5, 0.1, 10, 0.01, Equality[8], NotEquality[8])     
    out(res, f5(res))

else:
    print("такой функции нет")

print()



