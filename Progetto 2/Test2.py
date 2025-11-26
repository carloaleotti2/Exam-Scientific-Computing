# -*- coding: utf-8 -*-
"""
Created on Wed Apr 19 11:26:33 2023

@author: Carlo
"""


def kmer_search(S, k, freq, x):
    L1 = []
    L2 = []
    d = {}
    n = len(S)
    for i in range (n-k+1):
        if S[i:i+k] in d.keys():
            d[S[i:i+k]].append(i)
        else: 
            d[S[i:i+k]] = [i]
        if len(d[S[i:i+k]]) >= freq and d[S[i:i+k]] not in L1 :
            L1.append(d[S[i:i+k]])
        L1.sort()
    for h in range(len(L1)):
        c = 0
        for t in d.items():
            if S[L1[h][0] : L1[h][0]+k][0:x] == t[0][0:x] and S[L1[h][0] : L1[h][0]+k][(x+1):(k+1)] == t[0][(x+1):(k+1)] and S[L1[h][0] : L1[h][0]+k][x] != t[0][x]:
                c += 1
                u = len(t[1])   
        L2.append(c*u)

    return L1,L2

       

def spet_location(S, k, p):
    n = len(S)
    kmer_dict = {}
    for i in range(p-2*k, p-k):
        kmer = S[i:i+k]
        if kmer.count('C') + kmer.count('G') < 0.35*k or kmer.count('C') + kmer.count('G') > 0.65*k:
            continue
        if kmer.count(kmer) >= 5:
            continue
        if kmer not in kmer_dict:
            kmer_dict[kmer] = [i]
        else:
            kmer_dict[kmer].append(i)

    if not kmer_dict:
        return None

    min_freq = n+1
    best_q = None
    for kmer, positions in kmer_dict.items():
        if len(positions) < min_freq:
            min_freq = len(positions)
            best_q = min(positions, key = lambda x: abs(x-p))
        elif len(positions) == min_freq:
            best_q_candidate = min(positions, key = lambda x: abs(x-p))
            if abs(best_q_candidate-p) < abs(best_q-p):
                best_q = best_q_candidate

    return best_q

for k in [4, 7, 14, 21, 28]:
    q = spet_location(S, k, 50)
    if q is None:
        print(f"For k = {k} no location found.")
    else:
        print(f"For k = {k} best location is {q} with sequence {S[q:q+k]}.")
        
        
def spet_location(S,k,p):
    if p - 2*k < 0:
        return None 
    c = []
    R = []
    # considero tutte le stringhe valide
    for i in range(k):
        R.append("d")
        c.append(0)
        R[i] = S[(p - 2*k + i) : (p - k + i +1 ) ]
        c[i] = R[i].count("C") + R[i].count("G") # per contare le ricorrenze di G e C
    n = len(S)
    L = []                                      # applicare il rabin-karp per controllare quanto si ripetono certe sequenze             
    for i in range(len(R)):
        L.append(0)                           # serve per avere len(L) che è la frequenza del kmero iesimo di R   
        hp = hash(R[i])
        for j in range(0,n-k):
            hs = hash(S[j:j+k])
            if hs == hp:
                if S[j:j+k] == R[i]:
                    L[i] += 1
        if 0.65 * k < c[i] or 0.35 * k > c[i]:
            L[i] = 6
        if L[i] > 5 :
            L[i] = 6                        # per controllare che non ci siano più di 5 volte
    if min(L) != 0:
        L.reverse()    
        q = p - L.index(min(L)) - k
        return q
    else:
        while min(L) == 0:
            L[L.index(min(L))] = 6
    if all(L) > 5 or all(L) == 0:
        return None
    else:
        L.reverse()
        q = p - L.index(min(L)) - k
        return q        