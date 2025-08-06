import numpy as np
from matplotlib import pyplot as plt
import rebound as rb
import argparse

def get_times_and_aqQ(sa):
    sim0 = sa[0]
    N = len(sa)
    Npl = sim0.N-1
    times = np.zeros(N)
    a,q,Q = np.zeros((3,N,Npl))
    for i,sim in enumerate(sa):
        times[i] = sim.t
        star = sim.particles[0]
        orbits = sim.orbits(primary = star)
        for j, o in enumerate(orbits):
            a[i,j] = o.a
            q[i,j] = o.a * (1 - o.e)
            Q[i,j] = o.a * (1 + o.e)
    return times,(a,q,Q)
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--infile", required=True, help="Path to input file.")
    parser.add_argument("--outfile", required=False, help="Path to save plot.")
    args = parser.parse_args()
    sa = rb.Simulationarchive(args.infile)
    times, (a,q,Q) = get_times_and_aqQ(sa)
    Npl = a.shape[1]
    fig,ax =plt.subplots(1)
    for j in range(Npl):
        msk = a.T[j] > 0
        l,=ax.plot(times[msk]/1e6,a.T[j,msk])
        ax.fill_between(times[msk]/1e6,q.T[j,msk],Q.T[j,msk],color = l.get_color(),alpha = 0.5)
    ax.set_yscale("log")
    ax.set_ylim(0.09,1.1e3)
    ax.set_xlabel("Time [Myr]")
    ax.set_xscale("log")
    ax.set_xlim(xmin = 0.9e-2)
    if args.outfile:
        plt.tight_layout()
        print(f"Saving figure to {args.outfile}")
        fig.savefig(args.outfile)
    else:
        fig.show()



if __name__=="__main__":
    main()
    
