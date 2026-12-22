from itertools import combinations_with_replacement as CR, permutations as P
def conn(b,E):
    s={0};ch=1
    while ch:
        ch=0
        for x,y in E:
            if (x in s)!=(y in s):s|={x,y};ch=1
    return len(s)==b
out=[]
for b in range(1,5):
    prs=[(i,j) for i in range(b) for j in range(i,b)];seen=set()
    for E in CR(prs,b+2):
        d=[0]*b
        for x,y in E:d[x]+=1;d[y]+=1
        if min(d)<3 or not conn(b,E):continue
        c=min(tuple(sorted(tuple(sorted((p[x],p[y]))) for x,y in E)) for p in P(range(b)))
        if c in seen:continue
        seen.add(c);out.append((b,c))
print(len(out))
for b,E in out:print(b,len(E),*[z for e in E for z in e])
