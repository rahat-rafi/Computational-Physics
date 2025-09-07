import numpy as np
import matplotlib.pyplot as plt

def gammaint(x):
    p = 1
    if x < 0:
        return "I can not do this"
    elif x == 1:
        return p
    while x>1:
        p = p*(x-1)
        x = x - 1
    return p

def factorial(x):
    p = 1
    if x < 0:
        return "I can not do this"
    elif x == 1:
        return p
    while x>1:
        p = p*x
        x = x - 1
    return p

def legendre(N, x):
    P = np.zeros(N + 1, dtype=np.float64)
    P[0] = 1
    P[1] = x
    P[2] = (3*x**2-1)/2
    for n in range(2, N, 1):
        f1 = (2*n+1)*x*P[n]
        f2 = n*P[n-1]
        P[n+1] = (f1-f2)/(n+1)
    return P[-1]

def legendary(x):
    return legendre(N, x)

def midpoint_method(func, a, b, tol=1e-12, max_iter=100, step_size=0.01):
    roots = []  # List to store the roots
    x_start = a
    while x_start < b:
        x_end = x_start + step_size
        if x_end > b:
            x_end = b 
        if func(x_start) * func(x_end) < 0:
            a_sub = x_start
            b_sub = x_end
            iteration = 0
            while (b_sub - a_sub) / 2 > tol and iteration < max_iter:
                c = (a_sub + b_sub) / 2
                if func(c) == 0:
                    break
                if func(c) * func(a_sub) < 0:
                    b_sub = c
                else:
                    a_sub = c
                iteration += 1
            roots.append((a_sub + b_sub) / 2)
        x_start = x_end
    return roots

def pts_wts(N):
    a = 0
    b = 1
    roots = midpoint_method(legendary, a, b, step_size=0.01)
    roots.extend([-x for x in roots])
    weights = np.zeros(N, dtype=np.float64)
    for k in range(N//2):
        pn_prime = N*(legendre(N-1, roots[k])- roots[k]*legendre(N, roots[k]))/(1-roots[k]**2)
        weights[k] = 2/((1-roots[k]**2)*(pn_prime)**2)
        weights[k + N//2] = weights[k]
    return roots, weights

A = 2
l = 2

def n_func(p):
    x = (A**(-3))/factorial(p)
    y = (0.5**(2*l + 3))*gammaint(p + 2*l + 3)
    return x*y

def ln_func(p, r):
    sum = 0
    for i in range(p+1):
        x = ((-1)**i)*(2**i)*(A**i)*(r**i)*factorial(p + 2*l + 2)*np.exp(-A*r)
        y = factorial(p - i)*factorial(2*l + 2 + i)*factorial(i)
        sum += x/y
    return sum

def phi(p, r):
    x = (n_func(p)**(-0.5))*(A**l)*(r**l)
    y = ln_func(p, r)#*np.exp(-A*r)
    return x*y

N = int(input("Enter the number of points (N): "))
p = 5
q = 5
roots, weights = pts_wts(N)
r = np.zeros(len(roots))
w = np.zeros(len(weights))
for i in range(N):
    r[i] = np.tan((np.pi/4)*(roots[i] + 1))
    w[i] = (np.pi/4) / (np.cos((np.pi/4)*(roots[i] + 1))**2) * weights[i]

for i in range(p+1):
        for j in range(q+1):
            result = 0
            for k in range(N):
                y = phi(i, r[k])*phi(j, r[k])*(r[k]**2)
                result += y*w[k]
            print(f"The integral for m = {i} and n = {j} is {result}")