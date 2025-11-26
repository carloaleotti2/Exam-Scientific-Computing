# Carlo Aleotti 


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
    if kmer_dict == {}:
        return None
    min_freq = len(S) + 1
    q = None
    for kmer, positions in kmer_dict.items():
        if len(positions) < min_freq:
            min_freq = len(positions)
            q = positions[0]
        elif len(positions) == min_freq:
            for pos in positions:
                if abs(pos - p) < abs(q - p):
                    q = pos
    return q
    
def get_my_pqs():
    S = open("tomato.txt","r").read()
    q1 = spet_location(S, 40, 20)
    q2 = spet_location(S, 40, 3500)
    q3 = spet_location(S, 40, 31600)
    l = [(20,q1), (3500,q2), (31600,q3)]
    return l
            
        
       
        
       