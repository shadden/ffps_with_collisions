import numpy as np
import rebound as rb
from celmech.miscellaneous import linking_l

def check_for_cross(sim):
    star = sim.particles[0]
    orbits = sim.orbits(primary=star)
    for i,o1 in enumerate(orbits):
        for o2 in orbits[i+1:]:
            if linking_l(o1,o2)<0:
                return True
    return False

def planet_loss_times(sa):
    Nparticles = sa[0].N
    Nbound = Nparticles-1 # intially planets are all bound
    star = sa[0].particles[0]
    Mstar = star.m
    ejection_times = []
    pp_collision_times = []
    star_collision_times = []
    tcross = np.inf
    for sim in sa:
        if np.isinf(tcross):
            if check_for_cross(sim):
                tcross = sim.t
        star = sim.particles[0]
        Nbound_new = np.sum([p.orbit(primary = star).a > 0 for p in sim.particles[1:]])
        Nevents = Nbound - Nbound_new
        assert Nevents < 2, "mutliple events, have to think harder!"
        if Nevents > 0:
            # Planet collided with star
            if star.m > Mstar:
                Mstar = star.m
                star_collision_times.append(sim.t)
            # Planets merged
            elif sim.N < Nparticles:
                pp_collision_times.append(sim.t)
            # Planet was ejected
            else:
                ejection_times.append(sim.t)
        Nbound = Nbound_new
        Nparticles = sim.N
    return {
        'tcross':tcross,
        'ejections':np.array(ejection_times),
        'planet_collisions':np.array(pp_collision_times),
        'star_collisions':np.array(star_collision_times)
    }

if __name__=="__main__" :
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--Mpl",required=True,help="Planet mass")
    parser.add_argument("--Rpl",required=True,help="Planet radius")
    parser.add_argument("--a0",required=True,help="Planet semimajor axis")
    parser.add_argument("--output",required=True,help="Output file")
    data_dir = "/fs/lustre/cita/hadden/12_ffps_with_collisions/02_data/"
    args = parser.parse_args()
    file_template = "./02_data/Mstar_0.5_Rstar_0.5_Mpl_{}_Rpl_{}_a0_{}_run_".format(args.Mpl,args.Rpl,args.a0)
    results = []
    for i in range(15):    
        infile = file_template+"{}.sa".format(i)
        print(infile)
        sa = rb.Simulationarchive(infile)
        results.append((sa.tmax,planet_loss_times(sa)))

    import pickle
    with open(args.output,"wb") as fi:
        pickle.dump(results,fi)