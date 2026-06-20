from array import array
from cmath import sin
import math
from operator import truth
from random import Random
from tkinter import E
import array
from unittest import result

n=10

def Fibb(n):
    fib1 = 1
    fib2 = 1
    i = 0
    while i < n - 2:
        fibSum = fib1 + fib2
        fib1 = fib2
        fib2 = fibSum
        i = i + 1
    return fib2


def f(x):
    if number == 1:
        return (pow((x - 1), 2))
    elif number == 2:
        return (4 * pow(x, 3) - 8 * pow(x, 2) - 11 * x + 5)
    elif number == 3:
        if x == 0:
            x = 0.001
        return (x + 3 / pow(x, 2))
    elif number == 4: 
        if x == -2:
            x = -1.999
        if x == 2:
            x = 2.001
        return (x + 2.5) / (4 - pow(x, 2))
    elif number == 5:
        return (-math.sin(x) - math.sin(3 * x) / 3)
    elif number == 6:
        return (-2 * math.sin(x) - math.sin(2 * x) - 2 * math.sin(3 * x) / 3)


def f_gold(x):
    if number == 1:
        return (pow((x - 1), 2))
    elif number == 2:
        return (4 * pow(x, 3) - 8 * pow(x, 2) - 11 * x + 5)
    elif number == 3:
        if x == 0:
            x = 0.001
        return (x + 3 / pow(x, 2))
    elif number == 4:    
        if x == -2:
            x = -1.999
        if x == 2:
            x = 2.001
        return (x + 2.5) / (4 - pow(x, 2))
    elif number == 5:
        return (-math.sin(x) - math.sin(3 * x) / 3)
    elif number == 6:
        return (-2 * math.sin(x) - math.sin(2 * x) - 2 * math.sin(3 * x) / 3)

def f_fibb(x):
    if number == 1:
        return (pow((x - 1), 2))
    elif number == 2:
        return (4 * pow(x, 3) - 8 * pow(x, 2) - 11 * x + 5)
    elif number == 3:
        if x == 0:
            x = 0.001
        return (x + 3 / pow(x, 2))
    elif number == 4:    
        if x == -2:
            x = -1.999
        if x == 2:
            x = 2.001
        return (x + 2.5) / (4 - pow(x, 2))
    elif number == 5:
        return (-math.sin(x) - math.sin(3 * x) / 3)
    elif number == 6:
        return (-2 * math.sin(x) - math.sin(2 * x) - 2 * math.sin(3 * x) / 3)

truth = True


print("\n\n 1. (x - 1)^2 \n 2. 4x^3 - 8x^2 - 11x + 5 \n 3. x + 3/(x^2) \n \
4. (x + 2.5) / (4 - x^2) \n 5. sin(x) - sin(3x) / 3 \n 6. -2sin(x) - sin(2x) - (2sin(3x)) / 3 \n\n Номер уравнения для решения: ")
number = int(input())

print("Введите x0:")
x0 = float(input())

print("Введите h:")
h = float(input())
print("Введите eps")
eps = float(input())
# print("Введите кол-во итераций")
# n = int (input())

truth = True
flag = 0

if (f(x0) > f(x0 + h)):
    a = x0
    x = x0 + h
    k = 2
    f = f(x)
else: 
    if (f(x0 - h) >= f(x0)):
        a = x0 - h
        b = x0 + h
        flag = 1
        print (f"a = {a} \nb = {b}" )
    else:
        b = x0
        x = x0 - h
        h = -h
        k = 2
        f = f(x)

if flag == 0:
    while truth:
        xnext = x0 + pow(2, k-1) * h

        if number == 1:
            f1 = (pow((xnext - 1), 2))
        elif number == 2:
            f1 = (4 * pow(xnext, 3) - 8 * pow(xnext, 2) - 11 * xnext + 5)
        elif number == 3:
            if xnext == 0:
                xnext = 0.001
            f1 = (xnext + 3 / pow(xnext, 2))
        elif number == 4: 
            if xnext == -2:
                xnext = -1.999
            if xnext == 2:
                xnext = 2.001   
            f1 = (xnext + 2.5) / (4 - pow(xnext, 2))
        elif number == 5:
            f1 = (-math.sin(xnext) - math.sin(3 * xnext) / 3)
        elif number == 6:
            f1 = (-2 * math.sin(xnext) - math.sin(2 * xnext) - 2 * math.sin(3 * xnext) / 3)


        if (f < f1):
            if h > 0:
                b = xnext
            else:
                a = xnext
            truth = False
        else:
            if h > 0:
                a = x
            else:
                b = x

        k = k + 1
        f = f1
        x = xnext


a0 = a
b0 = b

print (f"\nИнтервал поиска [ {a} ; {b} ]\n" )



# ----------------------------------------
# ЗОЛОТОЕ СЕЧЕНИЕ (НАЧАЛЬНЫЕ ДАННЫЕ)
# ----------------------------------------

tau = 1.618
truth = True
a = a0
b = b0

# ----------------------------------------

while truth:
    x1 = b - (b - a) / tau
    x2 = a + (b - a) / tau
    if f_gold(x1) >= f_gold(x2):
        a = x1
    else:
        b = x2

    if abs(b - a) <= eps:
        truth = False

x_gold = 0.5 * (a + b)
f_x_gold = f_gold(x_gold)
print (f"\nРезультат методом золотого сечения:")
print (f"x* = {round(x_gold, 4)}")
print (f"f* = {round(f_x_gold, 4)}\n")



# ----------------------------------------
# ФИБОНАЧЧИ (НАЧАЛЬНЫЕ ДАННЫЕ)
# ----------------------------------------

a = a0
b = b0
k = 0
truth = True 


result = (b-a)/2*eps

while Fibb(n) < (b-a)/2*eps:
    n += 1

# ----------------------------------------

lym = a + (Fibb(n - 2) * (b - a))/Fibb(n)
tet = a + (Fibb(n - 1) * (b - a))/Fibb(n)

while truth:
    if f_fibb(lym) <= f_fibb(tet):
        b = tet
        tet = lym
        lym = a + (Fibb(n - k - 3) * (b - a))/Fibb(n - k - 1)
    else:
        a = lym
        lym = tet
        tet = a + (Fibb(n - k - 2) * (b - a))/Fibb(n - k - 1)

    if k == n - 3:
        truth = False
        tet = lym + (eps / 10)
        if (f_fibb(lym) <= f_fibb(tet)):
            b = tet
        else:
            a = lym
    else:
        k = k + 1

xmin = 0.5 * (a + b) 
f_xmin = f_fibb(xmin)


print (f"\nРезультат методом Фибоначчи:")
print (f"x* = {round(xmin, 4)}")
print (f"f* = {round(f_xmin, 4)}")








