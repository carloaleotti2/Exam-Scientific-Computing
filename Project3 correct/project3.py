# -*- coding: utf-8 -*-
"""
Created on Thu Jul 20 19:18:54 2023

@author: Carlo
"""

import numpy as np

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
