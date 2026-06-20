import numpy as np
import math
import typing as tf
# import tensorflow as tf

def f(x, number_func: int, n = 2):
    res: float = 0

    if number_func == 1:
        res = 4 * pow((x[0] - 5), 2) + pow((x[1] - 6), 2)
    elif number_func == 2:
        sum = 0
        for i in range(n):
            sum += x[i] ** 2 - 10 * math.cos(2 * math.pi * x[i])
        res = 10 * n + sum
    elif number_func == 3:
        res = -20 * math.exp(-0.2 * math.sqrt(0.5 * (pow(x[0], 2) + pow(x[1], 2)))) - \
              math.exp(0.5*(math.cos(2 * math.pi * x[0]) + math.cos(2 * math.pi * x[1]))) + math.e + 20
    elif number_func == 4:
        res = pow((1.5 - x[0] + x[0] * x[1]), 2) + pow((2.25 - x[0] + x[0] * pow(x[1], 2)), 2) + \
              pow((2.625 - x[0] + x[0] * pow(x[1], 3)), 2)
    elif number_func == 5:
        res = 100 * math.sqrt(abs(x[1] - 0.01 * pow(x[0], 2))) + 0.01 * abs(x[0] + 10)
    elif number_func == 6:
        res = 0.26 * (pow(x[0], 2) + pow(x[1], 2)) - 0.48 * x[0] * x[1]
    elif number_func == 7:
        
        res =  math.sin(2*x[0]-0.5*3.14)-3*math.cos(x[1])-0.5*x[0]

    return res


if __name__ == '__main__':
    print("Выберите нужную функцию:")
    print("1 - Химмельблау №1")
    print("2 - функция Расстрыгина")
    print("3 - функция Экли")
    print("4 - функция Била")
    print("5 - функция Букина")
    print("6 - функция Матьяса")
    print("7 - функция Розенброка\n")

    number_func = int(input("Введите номер функции: "))
    if number_func < 1 or number_func > 7:
        print("ОШИБКА! Введен неверный номер функции")
        exit(0)

    if number_func == 2:
        n = int(input("Введите n: "))
        if n < 2 or n > 4:
            print("ОШИБКА! Введено неверное n.")
            exit(0)
    else:
        n = 2

    M = 900

    N = 300
    # точность поиска
    eps: float = 0.001
    # коэффициент сжатия
    a: float = 1.618
    # коэффициент расширения
    b: float = 0.618

    x = [0. for i in range(n)]

    print('Введите начальные точки:')
    i = 0
    while i < n:
        x[i] = float(input('Координата '+str(i + 1) + ' - '))
        i = i + 1

    h = 1
    k = 0
    j = 1
    while k < N:
        e = np.random.uniform(-1, 1, len(x))
        y = x + h * e / np.linalg.norm(e)

        if f(y, number_func, n) < f(x, number_func, n):
            z = x + a * (y - x)
            if f(z, number_func, n) < f(x, number_func, n):
                x = z
                h *= a
                k += 1
                j = 1
                continue

        if j < M:
            j += 1
        else:
            if h <= eps:
                break

            h *= b
            j = 1

    print("Результат адаптивного случайного поиска: ", x)




    k = 0
    while k < N:
        Xj = []
        func = []
        for _ in range(M):
            e = np.random.uniform(-1, 1, len(x))
            y = x + h * e / np.linalg.norm(e)
            Xj.append(y)
            func.append(f(y, number_func, n))

        min_index = np.argmin(func)
        f_min = func[min_index]
        if f_min < f(x, number_func, n):
            x = Xj[min_index]
            k += 1
        else:
            if h <= eps:
                print("Результат стохастического градиента: ", x)
                quit()
            else:
                h *= b





    sgd = tf.keras.optimizers.SGD(learning_rate=0.1, momentum=0.9)

    for _ in range(100):
         sgd.minimize(func, var_list=[x])

    print("Результат стохастического градиента: ", x)
