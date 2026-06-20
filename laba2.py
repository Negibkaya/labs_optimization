import numpy as np
from typing import Callable, List
from scipy.optimize import minimize
from scipy import optimize
import numdifftools as nd
import math

Path = []
countPoints = [2, 2, 4, 4, 2, 2, 2, 2]

# Выбор функции
def func(number):
    if number == 1:
        return lambda x: 4*(x[0]-5)**2 + (x[1]-6)**2
    if number == 2:
        return lambda x: (x[0]**2+x[1]-11)**2+(x[0]+x[1]**2-7)**2
    if number == 3:
        return lambda x: 100*(x[1]-x[0]**2)**2+(1-x[0])**2+90*(x[3]-x[2]**2)**2+(1-x[2])**2+10.1*((x[1]-1)**2+(x[3]-1)**2)+19.8*(x[1]-1)*(x[3]-1)
    if number == 4:
        return lambda x: (x[0]+10*x[1])**2+5*(x[2]-x[3])**2+(x[1]-2*x[2])**4+10*(x[0]-x[3])**4
    if number == 5:
        return lambda x: (1.5-x[0]+x[0]*x[1])**2+(2.25-x[0]+x[0]*x[1]**2)**2+(2.625-x[0]+x[0]*x[1]**3)**2
    if number == 6:
        return lambda x: -0.9*x[0]*x[0] + (x[1]*x[1]-4.5*x[1])*x[0]*x[1]+4.7*math.cos(2*x[0]-x[1]*x[1]*(2+x[0]))*math.sin(2.5*3.14*x[0])
    if number == 7:
        return lambda x: (x[0]*x[1]-x[0]+1.5)**2+(x[0]*x[1]*x[1]-x[0]+2.25)**2+(x[0]*x[1]*x[1]*x[1]-x[0]+2.625)**2
    if number == 8:
        return lambda x: math.sin(2*x[0]-0.5*3.14)-3*math.cos(x[1])-0.5*x[0]





def davis_swenn_kampy(func: Callable[..., float], x0: float, h: float):
    a = 0   # left border
    b = 0   # right border
    k = 0   # number of steps in one of
    wrong_x0_flag = 0
    # step right
    if func(x0 + k*h) >= func(x0 + (k+1)*h):
        a = x0  # x0 is left border
        k += 1  # take step right
        while True:
            if k > 1000:
                wrong_x0_flag = 1
                break
            if func(x0 + k*h) < func(x0 + (k+1)*h):
                b = x0 + (k+1)*h
                break
            else:
                a = x0 + k*h
                k += 1
    elif func(x0 - k*h) >= func(x0 - (k+1)*h):
        b = x0  # x_0 is right border
        k += 1  # take step left
        while True:
            if k > 1000:
                wrong_x0_flag = 1
                break
            if func(x0 - k * h) < func(x0 - (k+1)*h):
                a = x0 - (k + 1) * h
                break
            else:
                b = x0 - k * h
                k += 1

    else:
        a = x0 - h
        b = x0 + h

    if wrong_x0_flag == 0:
        return [a, b]
    else:
        print('ERROR: The function is decreasing too long. Try to choose another x0 or bigger step length.')
        quit()


def passive_minimization(func: Callable[..., float], x0: float, h: float, eps: float):
    a, b = davis_swenn_kampy(func, x0, h)
    x = a

    length = eps
    min_f_x = func(x)
    min_x = x
    i = 0
    while x+i*length < b:
        f_x = func(x+i*length)
        if f_x < min_f_x:
            min_f_x = f_x
            min_x = x+i*length
        i += 1
    return round(min_x *10 /eps) /10 *eps


#---------------------------     Функции     ---------------------------


# Метод Гаусса Зейделя
def GS(func: Callable[..., float], x_start: List[float], epsilon: float):
    iteration = 0
    step_crushing_ratio = 0.005
    dimensions_num = len(x_start)
    steps = np.array([1.0] * dimensions_num)
    point = x_start
    while steps[0] > 0:
        old_point = point.copy()
        i = iteration % dimensions_num

        def one_dimension_func(x):             
            args = point.copy()                  
            args[i] = x
            return func(args)

        point[i] = passive_minimization(one_dimension_func, point[i], steps[i], epsilon)

        full_old_point = old_point.copy()
        full_old_point.append(func(old_point))

        full_point = point.copy()
        full_point.append(func(point))

        length = np.linalg.norm(np.array(full_old_point)-np.array(full_point))

        if length <= epsilon:
            break

        steps -= step_crushing_ratio
        iteration += 1
    return point


# Метод Дэвидсона-Флэтчера-Пауэлла
def DFP(fnc, x0, eps):   
    return optimize.minimize(fun=fnc, x0=x0, method="BFGS", options={'eps' : eps}).x

def GSS(fnc, x0, eps):
    return optimize.minimize(fun=fnc, x0=x0, method="CG", options={'eps' : eps}).x

# Метод Ньютона Рафсона
def NR(func: Callable[..., float], x_start: List[float], epsilon: float):
    if x_start == [1, 1, 1, 1]: x_start = [1.0001, 1.0001, 1.0001, 1.0001]
    xcur = np.array(x_start)
    Path.append(xcur)
    hess_f = nd.Hessian(func)   
    dimensions_num = len(x_start)
    grad = optimize.approx_fprime(xcur, func, epsilon ** 4)  
    y = 0
    while any([pow(abs(grad[i]), 1.5) > epsilon for i in range(dimensions_num)]):  
        y = y + 1
        step = np.linalg.inv(hess_f(xcur))  
        pk = (-1 * step).dot(grad)  
        a = optimize.minimize_scalar(lambda a: func(xcur + pk * a), bounds=(0,)).x  
        xcur = xcur + a * pk 
        Path.append(xcur)
        grad = optimize.approx_fprime(xcur, func, epsilon * epsilon)  
        if y > 100:
            break
    return xcur  





#---------------------------     Код     ---------------------------
print("""
1 (6) уравнение 1,3
2 (8) уравнение
3 (9) уравнение
4 (7) уравнение 2,3

""")


print("Выберите метод: ")
print('1 | Метод Гаусса Зейделя')
print('2 | Метод Дэвидсона-Флэтчера-Пауэлла')
print('3 | Метод Ньютона Рафсона')

method = int(input('Метод: '))

print('Выберите функцию:')
print('1 | 4*(x1-5)**2 + (x2-6)**2')
print('2 | (x1**2+x2-11)**2+(x1+x2**2-7)**2')
print('3 | 100*(x2-x1**2)**2+(1-x1)**2+90*(x4-x3**2)**2+(1-x3)**2+10.1((x2-1)**2+(x4-1)**2)+19.8*(x2-1)*(x4-1)')
print('4 | (x1+10*x2)**2+5*(x3-x4)**2+(x2-2*x3)**4+10*(x1-x4)**4')

function_num = int(input('Функция: '))

function = func(function_num)

# Начальные значения
x0 = [0. for i in range(countPoints[function_num-1])]
h = [0.0001 for i in range(countPoints[function_num-1])]
x_min = [0. for i in range(countPoints[function_num-1])]

print('Введите точки:')
i = 0
while i < countPoints[function_num-1]:
    try:
        x0[i] = float(input(str(i+1)+': '))
        i = i+1
    except:
        print('Неверное значение')


eps = float(input("Введите eps: "))

# Метод Гаусса Зейделя
if method == 1:
    res = GSS(function, x0, eps)

# Метод Дэвидсона-Флэтчера-Пауэлла
if method == 2:
    res = DFP(function, x0, eps)

# Метод Ньютона Рафсона
if method == 3:
    res = NR(function, x0, eps)



print("Ответ:", res)






