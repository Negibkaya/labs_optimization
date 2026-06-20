import barrier
import penalty
import math

def f(x):
    x1,x2 = x
    return x1**2+x2**2

def f1(x):
    x1, x2 = x
    return ((x1 - 4)**2)+((x2 - 4)**2)

def f2(x):
    x1, x2 = x
    return 4*(x1**2)+4*x1+(x2**2)-8*x2+5

def f3(x):
    x1, x2 = x
    return 3*(x1**2)+4*x1*x2+5*(x2**2)

def f4(x):
    x1, x2 = x
    return ((x1-1)**4)+((x2-3)**2)

restrictionsOfEquality = [
    [], # пустышка
    [lambda x1,x2: x1+x2-2],
    [lambda x1,x2: x1-1],
    [],
    [],
    [lambda x1,x2: 2*x1-x2-6],
    [],
    [],
]

restrictionsOfNotEquality = [
    [], # пустышка
    [],
    [lambda x1,x2: x1+x2-2],
    [lambda x1,x2: x1+x2-2, lambda x1,x2: -x1+1],
    [lambda x1,x2: x1+x2-5],
    [],
    [lambda x1,x2: -x1-x2-4, lambda x1,x2: -x1, lambda x1,x2: -x2],
    [lambda x1,x2: 3*x1*x1-2*x2*x2-10, lambda x1,x2: 4*x1+5*x2-10, lambda x1,x2: -x1, lambda x1,x2: -x2]
]

functionFormul = [
    "x1^2+x2^2",
    "((x1-4)^2)+((x2-4)^2)",
    "4*x1^2+4*x1+x2^2-8*x2+5",
    "3*(x1**2)+4*x1*x2+5*(x2**2)",
    "((x1-1)**4)+((x2-3)**2)"
]

def out(res, fnc_res):
    r = "".join(f"{j:.{7}f} " for j in res)
    print(r, f"Значение функции в этой точке: {fnc_res}")


print("""Выберете функцию которую нужно минимизировать:
1 - (1.1)   x1^2+x2^2
2 - (1.2)   x1^2+x2^2
3 - (1.3)   x1^2+x2^2
4 - (2.3)   ((x1-4)^2)+((x2-4)^2)
5 - (2.7)   4*x1^2+4*x1+x2^2-8*x2+5
6 - (2.11)  3*x1^2+4*x1*x2+5*x2^2
7 - (2.15)  (x1-1)^4+(x2-3)^2"
""")
chosenFoon = int(input("Ваш выбор: "))

point = [0,0]

point[0] = float(input("Первая точка: "))
point[1] = float(input("Вторая точка: "))
    
print("\nМинимизируемая функция:", end=" ")

if chosenFoon == 1:
    print(functionFormul[0])
    print("Метод штрафных функций: ")
    res, i = penalty.penalty(point, f, 0.1, 10, 0.01, restrictionsOfEquality[1], restrictionsOfNotEquality[1]) 
    
    out(res, f(res))
    print("Iter: " + str(i))

elif chosenFoon == 2:
    print(functionFormul[0])
    print("Метод штрафных функций: ")
    res, i = penalty.penalty(point, f, 0.1, 10, 0.01, restrictionsOfEquality[2], restrictionsOfNotEquality[2]) 
    
    out(res, f(res))
    print("Iter: " + str(i))

elif chosenFoon == 3:
    print(functionFormul[0])
    print("Метод штрафных функций: ")
    res, i = penalty.penalty(point, f, 0.1, 10, 0.01, restrictionsOfEquality[3], restrictionsOfNotEquality[3]) 
    # res = barrier.barrier(point, f, 100., 0.1, 0.001, restrictionsOfEquality[3]) 
    
    out(res, f(res))
    print("Iter: " + str(i))

elif chosenFoon == 4:
    print(functionFormul[1])
    print("Метод барьерных функций: ")
    res, i = barrier.barrier(point, f1, 100., 0.1, 0.001, restrictionsOfEquality[4])

    out(res, f1(res))
    print("Iter: " + str(i))

elif chosenFoon == 5:
    print(functionFormul[2])
    print("Метод штрафных функций: ")
    res, i = penalty.penalty(point, f2, 0.1, 10, 0.01, restrictionsOfEquality[5], restrictionsOfNotEquality[5])

    out(res, f2(res))
    print("Iter: " + str(i))

elif chosenFoon == 6:
    print(functionFormul[3])
    print("Метод барьерных функций: ")
    res, i = barrier.barrier(point, f3, 100., 0.1, 0.005, restrictionsOfEquality[6])

    out(res, f3(res))
    print("Iter: " + str(i))

elif chosenFoon == 7:
    print(functionFormul[4])
    print("Метод барьерных функций: ")
    res, i = barrier.barrier(point, f4, 100., 0.1, 0.005, restrictionsOfEquality[7])

    out(res, f4(res))
    print("Iter: " + str(i))

else:
    print("такой функции нет")

print()



