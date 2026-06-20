# LIBRARIES SETUP
import numpy as np
from typing import Callable, List
from scipy import optimize
import numdifftools as nd
import OneDimensionOptimization as ODO

Path = []
dimensionsInFunctions = [2, 2, 4, 4]


def function_selection(function_number):
    if function_number == 1:
        return lambda x: 4*(x[0]-5)**2 + (x[1]-6)**2
    if function_number == 2:
        return lambda x: (x[0]**2+x[1]-11)**2+(x[0]+x[1]**2-7)**2
    if function_number == 3:
        return lambda x: 100*(x[1]-x[0]**2)**2+(1-x[0])**2+90*(x[3]-x[2]**2)**2+(1-x[2])**2+10.1*((x[1]-1)**2+(x[3]-1)**2)+19.8*(x[1]-1)*(x[3]-1)
    if function_number == 4:
        return lambda x: (x[0]+10*x[1])**2+5*(x[2]-x[3])**2+(x[1]-2*x[2])**4+10*(x[0]-x[3])**4


def gauss_seidel(func: Callable[..., float], x_start: List[float], epsilon: float):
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

        point[i] = ODO.passive_minimization(one_dimension_func, point[i], steps[i], epsilon)

        full_old_point = old_point.copy()
        full_old_point.append(func(old_point))
        # print('old point = ', full_old_point)

        full_point = point.copy()
        full_point.append(func(point))

        length = np.linalg.norm(np.array(full_old_point)-np.array(full_point))

        if length <= epsilon:
            break

        steps -= step_crushing_ratio
        iteration += 1

    print('iteration = ', iteration)
    return point


def DFP(fnc, x0, eps):
    return optimize.minimize(fun=fnc, x0=x0, method="BFGS", options={'eps' : eps}).x


def newton_raphson(func: Callable[..., float], x_start: List[float], epsilon: float):
    xcur = np.array(x_start)
    Path.append(xcur)
    hess_f = nd.Hessian(func)   
    dimensions_num = len(x0)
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


# METHOD PRINT
print("Choose method: ")
print('1. Gauss-Seidel method')
print('2. Fletcher-Reeves method')
print('3. Newton-Raphson method')

method = -1
while True:
    try:
        method = int(input('Input method number: '))
    except:
        print("Data is incorrect")
        continue
    if 0 < method < 4:
        break
    print('There is no such number')

print('Choose function:')
print('1. 4*(x1-5)**2 + (x2-6)**2')
print('2. (x1**2+x2-11)**2+(x1+x2**2-7)**2')
print("3. 100*(x2-x1**2)**2+(1-x1)**2+90*(x4-x3**2)**2+(1-x3)**2+10.1((x2-1)**2+(x4-1)**2)+19.8*(x2-1)*(x4-1)")
print("4. (x1+10*x2)**2+5*(x3-x4)**2+(x2-2*x3)**4+10*(x1-x4)**4")

function_num = -1
while True:
    try:
        function_num = int(input('Input function number: '))
    except:
        print("Data is incorrect")
        continue
    if 0 < function_num < 5:
        break
    print('There is no such number')

# GET FUNCTION
function = function_selection(function_num)

x0 = [0. for i in range(dimensionsInFunctions[function_num-1])]         # START POINT
h = [0.0001 for i in range(dimensionsInFunctions[function_num-1])]      # STEP LENGTHS (increments)
x_min = [0. for i in range(dimensionsInFunctions[function_num-1])]      # MIN POINT (answer)

print('Input coordinates of start:')
i = 0
while i < dimensionsInFunctions[function_num-1]:
    try:
        x0[i] = float(input(str(i+1)+': '))
        i = i+1
    except:
        print('Incorrect input')

# step length input (useless)
if method == -1:
    i = 0
    print('Input increments:')
    while i < dimensionsInFunctions[function_num-1]:
        try:
            h[i] = float(input(str(i+1)+': '))
            i = i+1
        except:
            print('Incorrect input')

# precision (eps) input
while True:
    try:
        eps = float(input("Введите eps: "))
        if 1 > eps > 0:
            break
        elif eps <= 0:
            print('eps must be positive number, try again')
        elif eps > 1:
            print('Your eps is too big, try again')
    except:
        print('Incorrect input')

# Метод Гаусса Зейделя
if method == 1:
    res = gauss_seidel(function, x0, eps)

# Метод Дэвидсона-Флэтчера-Пауэлла
if method == 2:
    res = DFP(function, x0, eps)

# Метод Ньютона Рафсона
if method == 3:
    res = newton_raphson(function, x0, eps)



print("Ответ:", res)


