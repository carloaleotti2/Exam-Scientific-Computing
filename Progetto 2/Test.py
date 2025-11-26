# -*- coding: utf-8 -*-
"""
Created on Sun Apr 16 22:48:34 2023

@author: Carlo
"""

def kmer_search(S,k,freq, x):
    tmp1 = {}   # use a dictionary instead of a list
    tmp2 = {}   # use a dictionary instead of a list
    R = []
    n = len(S)
    for i in range(n-k+1):
        if S[i:i+k] not in R:                # per identificare quali sono i k-meri presenti
            R.append(S[i:i+k])      
    for l in range(len(R)):
        tmp1[R[l]] = [0]    # use the k-mer as the key in tmp1 and initialize the value with 0
        tmp2[R[l]] = 0      # use the k-mer as the key in tmp2 and initialize the value with 0
        hp = hash(R[l])                           
        for i in range (1,n-k+1):              # implemento il rabin-karp
            hs = hash(S[i:i+k])
            if hs == hp:
                if S[i:i+k] == R[l]: 
                    tmp1[R[l]].append(i)
        c1 = list(R[l])            
        for j in range(len(R)):             # per evitare che conti se stesso 
            c2 = list(R[j])
            c1[x] = "D"
            c2[x] = "D"                     # point-x mutation
            if c1 == c2:
                tmp2[R[l]] += 1
    for l in range(len(R)):                 # per non contare il kmero stesso 
        tmp2[R[l]] = tmp2[R[l]] -1            
    tmp1[list(tmp1.keys())[0]].append(0)    # append 0 to the value of the first key in tmp1
    tmp1 = {k:v for k,v in tmp1.items() if len(v)>=freq+1}    # remove keys with values that have length less than freq+1
    L1 = [tmp1[k] for k in tmp1.keys()]
    L2 = [tmp2[k] for k in tmp1.keys()]
    return L1, L2


k, x, freq = 7, 1, 3
with open("dna.txt") as f: S = f.read().rstrip()
L1, L2 = kmer_search(S, k, freq, x)
for i, l in enumerate(L1):
    pos = l[0]
    kmer = S[pos:pos+k]
    print(f"{kmer} found {len(l)} times at locations {l}.")
    print(f"{' '*k} there are {L2[i]} point-{x} mutations of it in S.")




