#!/usr/bin/env python
# coding: utf-8

# In[1]:


import numpy as np
import matplotlib.pyplot as plt


# In[2]:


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


# In[3]:


def legendary(x):
    return legendre(N, x)


# In[4]:


def midpoint_method(func, a, b, tol=1e-12, max_iter=100, step_size=0.1):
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


# In[14]:


def pts_wts(N):
    a = 0
    b = 1
    roots = midpoint_method(legendary, a, b, step_size=0.1)
    roots.extend([-x for x in roots])
    weights = np.zeros(N, dtype=np.float64)
    for k in range(N//2):
        pn_prime = N*(legendre(N-1, roots[k])- roots[k]*legendre(N, roots[k]))/(1-roots[k]**2)
        weights[k] = 2/((1-roots[k]**2)*(pn_prime)**2)
        weights[k + N//2] = weights[k]
    return roots, weights


# In[15]:


def f(x):
    return x**2


# In[16]:


def gaussian_quadrature(N):
    roots, weights = pts_wts(N)
    result = 0.0
    for i in range(N):
        result += f(roots[i])*weights[i]
    return result


# In[17]:


N = 10
approx_result = gaussian_quadrature(N)
exact_result = 2/3

print(f"Approximate Result: {approx_result}")
print(f"Exact Value (2/3): {exact_result}")
print(f"Absolute Error: {abs(approx_result - exact_result)}")


# In[ ]:




