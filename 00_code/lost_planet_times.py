import numpy as np
import rebound as rb

def planet_loss_times(sa):
    
    Nparticles = sa[0].N
    Nbound = Nparticles # intially planets are all bound
    star = sa[0].particles[0]
    Mstar = star.m
    ejection_times = []
    pp_collision_times = []
    star_collision_times = []
    for sim in sa:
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
        'ejections':np.array(ejection_times),
        'planet_collisions':np.array(pp_collision_times),
        'star_collisions':np.array(star_collision_times)
    }

if __name__=="__main__" :
    data_dir = "/fs/lustre/cita/hadden/12_ffps_with_collisions/02_data/"
    sa = rb.Simulationarchive(data_dir + "Mstar_0.5_Rstar_0.5_Mpl_8.575_Rpl_3.055_a0_10_run_0.sa")
    result = planet_loss_times(sa)
    for key,val in result.items():
        print(key)
        print(np.array2string(val))
