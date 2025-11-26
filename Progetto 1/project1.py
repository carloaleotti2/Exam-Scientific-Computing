

# Carlo Aleotti

def number2base_rep(n,b):
    if b< 2 or b > 10:
        return None 
    s = ""
    while n > 0:
        p = n % b
        s = str(p) + s
        n //= b
    return s   

def admissible(n,b):
    if number2base_rep(n, b) != None:
        k = number2base_rep(n, b)
        for i in range(1,len(k)):
            for j in range(len(k)):
                if k[j:j+i] == k[j+i:j+2*i]:
                    return False
        return True

def count_admissible(b, start, end):
    c = 0
    for i in range (start,end):
        if admissible(i, b):
            c += 1
    return c

def count_admissible_width(b,width):
    c = 0
    l = b ** (width-1)
    h = b ** width
    for i in range(l,h):
        if admissible(i,b) is True:
            c += 1 
    return c    

def largest_multi_admissible(L,start,end):
    for i in range(end -1,start -1,-1):
        if all(admissible(i,b) for b in L):
            return i
    return None






