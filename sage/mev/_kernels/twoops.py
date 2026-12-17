"""Exact linear part of the two-operator calculation (SymPy).
Pass exact matrices on evaluation columns to analyse(). No numerical
approximations to periods or to dyadic matrices are used. This module does not compute the full action on pro-2 covers.
"""

import sympy as sp

def basis(M):
    return M[:,M.rref()[1]] if M.cols else M

def close(A,B,v):
    U=basis(v)
    for s in range(1,A.rows+1):
        V=basis(U.row_join(A*U).row_join(B*U))
        if V.cols==U.cols:return U,s-1
        U=V
    raise AssertionError('span did not stabilise')

def fixed(F,unit=0):
    M=(F-sp.eye(F.rows)).col_join(sp.eye(F.rows)[unit,:])
    rhs=sp.zeros(F.rows+1,1)
    rhs[-1]=1
    v,pars=M.gauss_jordan_solve(rhs)
    assert not pars.rows and M*v==rhs
    return v

def restrict(U,A):
    piv=U.T.rref()[1]
    W=U[piv,:].inv()*(A*U)[piv,:]
    assert U*W==A*U
    return W

def generated_algebra(A,B):
    # Echelon reduction of the associative words with left insertions.
    d=A.rows
    piv={}
    gens=[sp.eye(d)]
    work=[]
    while gens:
        T=gens.pop()
        X={i*d+j:v for (i,j),v in T.todok().items()}
        while X:
            h=min(X)
            a=X[h]
            if h in piv:
                for j,x in piv[h].items():
                    n=X.get(j,0)-a*x
                    if n:X[j]=n
                    else:X.pop(j,None)
            else:
                piv[h]={i:x/a for i,x in X.items()}
                R=sp.SparseMatrix(d,d,{divmod(i,d):x for i,x in piv[h].items()})
                work.append(R)
                gens.extend([A*R,B*R])
                break
    return work

def radical(algebra):
    d=algebra[0].rows
    X=sp.SparseMatrix.hstack(*(a.reshape(d*d,1) for a in algebra))
    Y=sp.SparseMatrix.hstack(*(a.T.reshape(d*d,1) for a in algebra))
    form=Y.T*X
    assert form==form.T
    z=[(X*t).reshape(d,d) for t in form.nullspace()]
    return z

def filtration(B,J):
    a=sp.eye(B.cols)
    out=[B]
    for _ in range(B.cols):
        a=basis(sp.Matrix.hstack(*(x*a for x in J))) if J else sp.zeros(B.cols,0)
        out.append(B*a)
        if not a.cols:return out
        assert a.cols<out[-2].cols
    raise AssertionError('radical not nilpotent')

def analyse(C,F,unit=0):
    assert C**2==sp.eye(C.rows) and F.det()!=0
    assert C[unit,:]==F[unit,:]==sp.eye(C.rows)[unit,:]
    v=fixed(F,unit)
    B,s=close(C,F,v)
    B=B.T.rref()[0].T
    A=generated_algebra(restrict(B,C),restrict(B,F))
    J=radical(A)
    rows=filtration(B,J)
    return rows,(s,len(A),len(J))

def profile(rows,indices):
    tests=[X[indices,:].rank() for X in rows]
    assert tests[-1]==0
    return [a-b for a,b in zip(tests,tests[1:])]
