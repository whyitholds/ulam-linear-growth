import numpy as np
def gen(B, N):
    """members of the one-pair rule from basis B, up to N (inclusive). distinct summands."""
    B = sorted(set(B)); mB = B[-1]
    cnt = np.zeros(2*N+2, dtype=np.int32)
    isA = np.zeros(N+1, dtype=bool)
    mem = []
    def add(m):
        if mem:
            arr = np.array(mem); cnt[arr + m] += 1
        mem.append(m); isA[m] = True
    for n in range(1, N+1):
        if n <= mB:
            if n in B: add(n)
        elif cnt[n] == 1:
            add(n)
    return isA, mem
def brute(B, N):
    B=set(B); mB=max(B); A=[]
    S=set()
    for n in range(1,N+1):
        if n<=mB:
            if n in B: A.append(n); S.add(n)
        else:
            c=sum(1 for x in A if x< n-x and (n-x) in S)
            if c==1: A.append(n); S.add(n)
    return A
