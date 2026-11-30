import pathlib, numpy as np, json
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigs
out=pathlib.Path(__import__('sys').argv[1]); results=[]
for p in sorted(out.glob('matrix-N32-*.txt')):
    n=int(p.open().readline().split()[0]); a=np.loadtxt(p,skiprows=1)
    L=coo_matrix((a[:,2]*1e10,(a[:,0].astype(int)-1,a[:,1].astype(int)-1)),shape=(n,n)).tocsr()
    # Most imaginary eigenvalues expose growing acoustic modes. This is a lower bound on worst growth.
    val,vec=eigs(L,k=12,which='LI',tol=1e-9,maxiter=10000)
    rates=350*np.sqrt(val/1e10); i=np.argmax(rates.real)
    r=dict(matrix=p.name,dimension=n,growth_rate_lower_bound=float(rates[i].real),efold_turnovers=float(1/(rates[i].real*1e5)),eigenvalue_real=float(val[i].real/1e10),eigenvalue_imag=float(val[i].imag/1e10),eigen_residual=float(np.linalg.norm(L@vec[:,i]-val[i]*vec[:,i])/np.linalg.norm(L@vec[:,i])))
    print(r,flush=True);results.append(r)
    np.savez_compressed(out/(p.stem+'-mode.npz'),mode=vec[:,i],eigenvalues=val/1e10)
(out/'production-operator-report.json').write_text(json.dumps(results,indent=2))
