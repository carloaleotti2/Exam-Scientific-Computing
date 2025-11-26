# Carlo Aleotti 

def h(L,b,q,k,d):
    for i in range(1,m):
        h += b ** k-1 * d[L[i-1]]
    h = h % q
    return h

def kmer_search(S,k,freq, x):
    L1 = []
    L2 = []
    R = []
    n = len(S)
    R.append(S[0:k-1])
    for i in range(n-k):
        for j in range(1,n-k+1):
            if S[i+j:i+j+k] not in R:       # per identificare quali sono i k-meri presenti
                R.append(S[i+j:i+j+k])
    q = 257
    b = 4
    bs = b ** (k-1) % q   
    d = {'A':0, 'C':1, 'G':2,'T':3}         # dizionario per dare valori alle basi azotate
    for l in range(len(R)):
        hp = h(R[l],b,q,k,d)
        hs = h([S[0:(len(R[l])-1)]],b,q,k,d)    # funzione hash definita prima 
        for i in range (1, n-k+1):
            L1[l] = []
            if hs == hp:
                if S[i:i+k-1] == R[l]: 
                    L1[l].append(i)
            if i+k <= n:
                hs = (hs - bs*d[S[i]])b + d[S[i+k]] % q  
            if R[l].replace(R[l][x],"") == R[i].replace(R[i][x],""):
                L2[l] += 1
        L2[l] = L2[l] -1   # per non contare il k-mero stesso  
        if len(L1[l]) < freq:
            del L1[l]
            del L2[l]
    return L1,L2        

    
        
       
        
       
        
       