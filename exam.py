import math
import numpy as np
from scipy.optimize import least_squares

def function_input ():

    def function_is_it_number(number):
        if number.isdigit():
            number = int(number)  
        else:
            number = 1234567890

        return number

    start_condition = ("""
1 уравнение

2 уравнение

3 уравнение

4 уравнение

""")

    choice_yp = input(start_condition)

    choice_yp = function_is_it_number(choice_yp)

    if choice_yp in [1, 2, 4]:
        x = np.zeros(2, float)
    if choice_yp == 3:
        x = np.zeros(3, float)

    for i in range(len(x)):
        x[i] = float(input(f"X{i}: "))

    return choice_yp, x

global choice_yp

def function (x0):
    if (choice_yp == 1):
        x, y = x0
        return -0.9*x*x+(y*y-4.5*y*y)*x*y+4.7*math.cos(2*x-y*y*(2+x))*math.sin(2.5*3.14*x), -0.9*x*x+(y*y-4.5*y*y)*x*y+4.7*math.cos(2*x-y*y*(2+x))*math.sin(2.5*3.14*x)

    if (choice_yp == 2):
        x, y = x0
        return math.sin(2*x-0.5*3.14)-3*math.cos(y)-0.5*x, math.sin(2*x-0.5*3.14)-3*math.cos(y)-0.5*x

    if (choice_yp == 3):
        x, y, z = x0
        return math.exp(-(25+(-50+math.log(0.01)-x))**(pow(x,3))/100)-0.01 + math.exp(-(25+(-50+math.log(0.02)-y))**(pow(y,3))/100)-0.02 + math.exp(-(25+(-50+math.log(0.03)-z))**(pow(z,3))/100)-0.03, math.exp(-(25+(-50+math.log(0.01)-x))**(pow(x,3))/100)-0.01 + math.exp(-(25+(-50+math.log(0.02)-y))**(pow(y,3))/100)-0.02 + math.exp(-(25+(-50+math.log(0.03)-z))**(pow(z,3))/100)-0.03, math.exp(-(25+(-50+math.log(0.01)-x))**(pow(x,3))/100)-0.01 + math.exp(-(25+(-50+math.log(0.02)-y))**(pow(y,3))/100)-0.02 + math.exp(-(25+(-50+math.log(0.03)-z))**(pow(z,3))/100)-0.03  

    if (choice_yp == 4):
        x, y = x0
        return (x*y-x+1.5)**2+(x*y*y-x+2.25)**2+(x*y*y*y-x+2.625)**2, (x*y-x+1.5)**2+(x*y*y-x+2.25)**2+(x*y*y*y-x+2.625)**2

if __name__ == '__main__':

    choice_yp, x0 = function_input()
    res = least_squares(function, x0, method='lm', ftol=1e-9, xtol=1e-9, max_nfev=int(1e6))
    if choice_yp == 2:
        if x0[1]<=1:
            print(f"\nx: {res.x[0]}:{-res.x[1]}\nf(x): {np.round(function(res.x)[0], 9)}")
        else:
            print(f"\nx: {np.round(res.x, 9)}\nf(x): {np.round(function(res.x)[0], 9)}")
    else:
        print(f"\nx: {np.round(res.x, 9)}\nf(x): {np.round(function(res.x)[0], 9)}")
