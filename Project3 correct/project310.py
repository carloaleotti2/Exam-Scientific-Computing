# -*- coding: utf-8 -*-
"""
Created on Sun Jul 16 16:28:43 2023

@author: Carlo
"""

import numpy as np
import numpy.linalg as la
import matplotlib.pyplot as plt
from time import time 

# Exercise 1

def f(x):
    return (2*x - 1)**3

def jacobi_step_1d(uh, fh, omega):
    N = len(uh)-1 
    h = 1/N
    v = uh.copy()
    xh = np.linspace(0,1,N+1)
    smax = 0            
    for i in range(1,N):
        v[i] = (fh[i]*h**2 + uh[i-1] + uh[i+1]) / (2+h**2*(2-abs(xh[i])))     
        v[i] = (1 - omega) * uh[i] + omega * v[i]
        smax = max(smax, abs(v[i] - uh[i]))
    uh[:] = v
    return smax


def restriction(uh):
    N = len(uh)-1
    u2h = np.zeros(int(N/2)+1)
    for i in range(1,int(N/2)):
        u2h[i]=(1/4)*(uh[2*i-1]+2*uh[2*i]+uh[2*i+1])
    return u2h

def prolungation(u2h):
    N = len(u2h)-1
    uh=np.zeros(2*N+1)
    for k in range(0,N+1):
        uh[2*k]=u2h[k]
    for j in range(0,N):
        uh[2*j+1]=0.5*(u2h[j]+u2h[j+1])
    return uh


def w_cycle_step_1d(uh,fh,omega,alpha1,alpha2):
    N = len(uh)-1
    h = 1/N
    x = np.linspace(0,1,N+1)
    c = 2-abs(x)
    if len(uh) == 3:
        uh[1] = fh[1]/(2/h**2+c[1])
        return 0
    else: 
        for _ in range(0,alpha1):
            jacobi_step_1d(uh,fh,omega)
        
        r = fh.copy()
        for i in range(1,N):
            r[i] -= (-uh[i-1] + (2 + c[i]*h**2)*uh[i] + -uh[i+1]) / (h**2)
        
        r1 = restriction(r)
        u2h = np.zeros_like(r1)
                
        for i in range(0,2):
            w_cycle_step_1d(u2h,r1,omega,alpha1,alpha2)

        p = prolungation(u2h)
        
        for i in range(len(uh)):
            uh[i] += p[i]

        for _ in range (0,alpha2):
            a = jacobi_step_1d(uh,fh,omega)

        return a

def full_mg_1d(uh,fh,omega,alpha1,alpha2,nu):
    N = len(uh)-1
    h = 1/N
    x = np.linspace(0,1,N+1)
    c = 2-abs(x)
    if len(uh) == 3:
        uh[1] = fh[1]/(2/h**2+c[1])
        return 0
    else:
        f2h = restriction(fh)
        u2h = np.zeros_like(f2h)
        full_mg_1d(u2h,f2h,omega,alpha1,alpha2,nu)
        p = prolungation(u2h)
        for i in range(len(uh)):
            uh[i] = p[i]
        for _ in range(0,nu):
            a = w_cycle_step_1d(uh,fh,omega,alpha1,alpha2)
    return a

# task 2
# for omega in (1/3,2/3):
#     for l in range (3,8):
#         N=2**l
#         h=1/N
#         xh=np.linspace(0,1,N+1)
#         fh=f(xh)
#         fh[0]=0
#         fh[N]=0
#         uh=np.zeros(len(fh))
#         tol=1
#         k=0
#         tic=time()
#         while (tol>1e-8):
#             tol=jacobi_step_1d(uh,fh,omega)
#             k+=1
#         toc=time()-tic
#         print(f"For l={l} and omega={omega} the number of iteration is {k} and the elapsed time is t={toc:6.6f}")

# task 3 
# def two_grid(uh,fh,omega):
#     N = len(uh)-1
#     h = 1/N
#     jacobi_step_1d(uh,fh,omega)
#     v = uh.copy()
#     x = np.linspace(0,1,N+1)
#     c = 2-abs(x)
#     r = fh.copy()
#     for i in range(1,N):
#         r[i] -= (-uh[i-1] + (2+c[i]*h**2)*uh[i] -uh[i+1]) / (h**2)
#     r1 = restriction(r)
#     e = np.zeros_like(r1)
#     for _ in range(0,10):
#         jacobi_step_1d(e,r1,omega)
#     p = prolungation(e)
#     for i in range(len(uh)):
#         uh[i] = uh[i]+p[i]
#     jacobi_step_1d(uh,fh,omega) 
#     a = la.norm(v-uh,np.inf)
#     return a

# def two_grid_test(uh, fh, omega,tol=1e-8, kmax=10000):
#       for k in range(kmax):
#           if two_grid(uh, fh, omega ) < tol: return k + 1
#       return -1

# for omega in (1/3,2/3):
#     for l in range (3,8):
#         n=2**l
#         x = np.linspace(0, 1, n+1)
#         fh = np.zeros_like(x)
#         uh = np.zeros_like(x)
#         fh[:] = f(x)
#         fh[0], fh[-1] = 0, 0
#         tic=time()
#         k=two_grid_test(uh, fh, omega,tol=1e-8)
#         toc=time()-tic
#         print(f" For l={l} and omega={omega} the number of iteration is {k} and the elapsed time is t={toc:6.6f}")



# #task 5
# for alpha1 in (1,2):
#     for omega in (1/3,2/3):
#         for l in range (3,15):
#             N=2**l
#             h=1/N
#             xh=np.linspace(0,1,N+1)
#             fh=f(xh)
#             fh[0]=0
#             fh[N]=0
#             uh=np.zeros_like(fh)
#             tol=1
#             k=0
#             tic=time()
#             while (tol>1e-8):
#                 tol=w_cycle_step_1d(uh,fh,omega,alpha1,alpha1)
#                 k+=1
#             toc=time()-tic
#             print(f"For l={l}, omega={omega} and alpha1={alpha1}, the number of iteration is {k} and the elapsed time is t={toc:6.6f}")




# task 7    
# omega=2/3
# for alpha in (1,2):
#     for nu in (1,2):
#         for l in range (3,15):
#             n=2**l
#             h = 1/n
#             x = np.linspace(0, 1, n+1)
#             c=2-abs(x)
#             fh = np.zeros_like(x)
#             uh = np.zeros_like(fh)
#             fh[:] = f(x)
#             fh[0], fh[-1] = 0, 0
#             tic=time()
#             p_res=full_mg_1d(uh, fh, omega, alpha, alpha, nu)
#             toc=time()-tic
#             r=fh.copy()
#             res = 0
#             for i in range(1,n):
#                 r[i] -= (-uh[i-1] + (2+c[i]*h**2)*uh[i] -uh[i+1]) / (h**2)
#                 res = max(res,abs(r[i]))
#             print(f"For l={l}, omega={omega}, nu={nu} and alpha1 = alpha2={alpha}, the pseudo-residual is {p_res:6.6e}, the residual is {res:6.6e} and the elaped time is t={toc:6.6f}")


# #task 8 
# n=2**16
# h=1/n
# x=np.linspace(0,1,n+1)
# fh=f(x)
# fh[0]=0
# fh[-1]=0
# uh=np.zeros_like(fh)
# full_mg_1d(uh,fh,2/3,2,2,2)
# plt.plot(x,uh)
# plt.show()
# m=min(uh)
# print(f"The estimate for the minimum is {m} ")




#Exercise 2 

def f2(x,y):
    return 3*x**4 - y**2

def jacobi_step_2d(uh,fh,omega):
    N = uh.shape[0] - 1
    h = 1/N
    v = uh.copy()
    xh = np.linspace(0,1,N+1)
    yh = np.linspace(0,1,N+1)
    smax=0            
    for i in range(1,N):
        for j in range(1,N):
            v[i,j] = (fh[i,j]*h**2 + uh[i-1,j] + uh[i+1,j] + uh[i,j-1]+ uh[i,j+1]) / (4+h**2*(2-np.sqrt(xh[i]**2+yh[j]**2)))  
            v[i,j] = (1 - omega) * uh[i,j] + omega * v[i,j]
            smax = max(smax, abs(v[i,j] - uh[i,j]))
    uh[:] = v
    return  smax



def restriction_2d(uh):
    N = uh.shape[0]-1
    u2h = np.zeros((int(N/2)+1,int(N/2)+1))
    for i in range(1,int(N/2)):
        for j in range(1,int(N/2)):
            u2h[i,j]=(1/16)*(uh[2*i-1, 2*j-1]+uh[2*i-1, 2*j+1]+ uh[2*i+1, 2*j-1] +uh[2*i+1, 2*j+1] +2*(uh[2*i,2*j-1]+uh[2*i,2*j+1]+uh[2*i+1,2*j]+uh[2*i-1,2*j])+4*uh[2*i,2*j])
    return u2h

def prolungation_2d(u2h):
    N = u2h.shape[0]-1
    uh = np.zeros((2*N+1,2*N+1))
    for i in range(0,N+1):
        for j in range(0,N+1):
            uh[2*i,2*j] = u2h[i,j]
    for i in range(0,N):
        for j in range(0,N+1):
            uh[2*i+1,2*j] = (1/2)*(u2h[i,j]+u2h[i+1,j])
    for i in range(0,N+1):
        for j in range(0,N):
            uh[2*i,2*j+1] =  (1/2)*(u2h[i,j]+u2h[i,j+1]) 
    for i in range(0,N):
        for j in range(0,N):
            uh[2*i+1,2*j+1] =  0.25*(u2h[i,j]+u2h[i,j+1]+ u2h[i+1,j]+u2h[i+1,j+1])
    return uh


def w_cycle_step_2d(uh,fh,omega,alpha1,alpha2):
    N = uh.shape[0]-1
    h = 1/N
    x = np.linspace(0,1,N+1)
    y = np.linspace(0,1,N+1)
    xh,yh = np.meshgrid(x, y)
    c= 2 - np.sqrt(xh**2 + yh**2)
    if len(uh) == 3:
        uh[1,1] = fh[1,1]/(4/h**2+c[1,1])
        return 0 
    else: 
        for _ in range(0,alpha1):
            jacobi_step_2d(uh,fh,omega)
        r = fh.copy()
        for i in range(1,N):
            for j in range(1,N):
                r[i,j] -= ((4+c[i,j]*h**2)*uh[i,j] -uh[i-1,j] -uh[i+1,j] -uh[i,j-1] - uh[i,j+1]) / (h**2)
        r1 = restriction_2d(r)
        u2h = np.zeros_like(r1)
        for i in range(0,2):
            w_cycle_step_2d(u2h,r1,omega,alpha1,alpha2)
        p = prolungation_2d(u2h)
        for i in range(uh.shape[0]):
            for j in range(uh.shape[0]):
                uh[i,j] += p[i,j]
        for _ in range (0,alpha2):
            a = jacobi_step_2d(uh,fh,omega)
        return(a)



def full_mg_2d(uh,fh,omega,alpha1,alpha2,nu):
    N = uh.shape[0]-1
    h = 1/N
    x = np.linspace(0,1,N+1)
    y = np.linspace(0,1,N+1)
    xh,yh = np.meshgrid(x, y)
    c = 2 - np.sqrt(xh**2 + yh**2)
    if uh.shape[0] == 3:
        uh[1,1] = fh[1,1]/(4/h**2+c[1,1])
        return 0
    else:
        f2h = restriction_2d(fh)
        u2h = np.zeros_like(f2h)
        full_mg_2d(u2h,f2h,omega,alpha1,alpha2,nu)
        p = prolungation_2d(u2h)
        for i in range(uh.shape[0]):
            for j in range(uh.shape[0]):
               uh[i,j] = p[i,j] 
        for _ in range(0,nu):
            a = w_cycle_step_2d(uh,fh,omega,alpha1,alpha2)
    return a


# task 2
# for omega in (1/3,2/3):
#     for l in range (2,7):
#         N=2**l
#         h=1/N
#         xh = np.linspace(0,1,N+1)
#         yh = np.linspace(0,1,N+1)
#         f2h = np.zeros((N+1,N+1))
#         f2h[:]=f2(xh,yh)
#         f2h[0,:]=0
#         f2h[:,0]=0
#         f2h[-1,:]=0
#         f2h[:,-1]=0
#         uh=np.zeros((N+1,N+1))
#         tol=1
#         k=0
#         tic=time()
#         while (tol>1e-8):
#             tol=jacobi_step_2d(uh,f2h,omega)
#             k+=1
#         toc=time()-tic
#         print(f"For l={l} and omega={omega} the number of iteration is {k} and the elapsed time is t={toc:6.6f}")


# task 5
# for alpha1 in (1,2):
#     for omega in (1/3,2/3):
#         for l in range (2,9):
#             N=2**l
#             h=1/N
#             xh=np.linspace(0,1,N+1)
#             yh=np.linspace(0,1,N+1)
#             f2h = np.zeros((N+1,N+1))
#             for i in range (1,N):
#                   for j in range (1,N):
#                     f2h[i,j]=f2(xh[i],yh[j])
#             # f2h[:]=f2(xh,yh)
#             # f2h[0,:]=0
#             # f2h[:,0]=0
#             # f2h[:,-1]=0
#             # f2h[-1,:]=0
#             uh=np.zeros_like(f2h)
#             tol=1
#             k=0
#             tic=time()
#             while (tol>1e-8):
#                 tol=w_cycle_step_2d(uh,f2h,omega,alpha1,alpha1)
#                 k+=1
#             toc=time()-tic
#             print(f"For l={l}, omega={omega} and alpha1= alpha2={alpha1} the number of iteration is {k}, the elapsed time is t={toc:6.6f}")

# task 7    
# omega=2/3   
# for alpha in (1,2):
#     for nu in (1,2):
#         for l in range (2,9):
#             n=2**l
#             h = 1/n
#             x = np.linspace(0, 1, n+1)
#             y = np.linspace(0, 1, n+1)
#             xh,yh = np.meshgrid(x, y)
#             c= 2 - np.sqrt(xh**2 + yh**2) 
#             fh = np.zeros((n+1,n+1))
#             for i in range (1,n):
#                 for j in range (1,n):
#                     fh[i,j]=f2(x[i],y[j])
#             fh[0,:]=0
#             fh[:,0]=0
#             fh[:,-1]=0
#             fh[-1,:]=0
#             uh = np.zeros_like(fh)
#             tic=time()
#             p_res=full_mg_2d(uh, fh, omega, alpha, alpha, nu)             
#             toc= time()-tic
#             r=fh.copy()
#             res = 0
#             for i in range(1,n):
#                 for j in range(1,n):
#                     r[i,j] -=((4+c[i,j]*h**2)*uh[i,j] -uh[i-1,j] -uh[i+1,j] -uh[i,j-1] - uh[i,j+1]) / (h**2)
#                     res = max(res,abs(r[i,j]))
            
#             print(f"For one full_multigrid iteration with l={l}, omega={omega}, nu={nu} and alpha1,2={alpha}, the pseudo-residual is {p_res:6.6e}, the residual is {res:6.6e} and the elapsed time is t = {toc:6.6f}")

# task 8
# n=2**8
# h=1/n
# xh=np.linspace(0,1,n+1)
# yh=np.linspace(0,1,n+1)
# x, y = np.meshgrid(xh, yh)
# fh = np.zeros((n+1,n+1))
# fh[:]=f2(x,y)
# fh[0,:]=0
# fh[:,0]=0
# fh[:,-1]=0
# fh[-1,:]=0
# uh=np.zeros_like(fh)
# a =full_mg_2d(uh,fh,2/3,2,2,2)
# print(a)
# fig = plt.figure()
# ax = fig.add_subplot(111, projection='3d')
# ax.plot_surface(x, y, uh, cmap=plt.cm.hot)
# plt.show()
# m=min(uh.flat)
# print(f"The estimate for the minimum is min={m:6.4e}")