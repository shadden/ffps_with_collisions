import rebound as rb
import numpy as np
import argparse
from celmech.nbody_simulation_utilities import align_simulation
import os

R_EARTH_IN_AU = 0.0000426352
R_SUN_IN_AU = 0.00465047
M_EARTH_IN_MSUN = 3.00352e-6

def lammers_inst_law(t,m): 
    A = 11.9 
    C = 5.2 
    log_delta = (np.log10(t * (m/3e-6)) - C) / A 
    da_by_a = 10**log_delta * m**(0.25) 
    return da_by_a 

def get_sim(t, m, a_10, r_pl_in_R_earth, Mstar = 1, Rstar_in_R_Sun = 1, inc_scale = 1e-3): 
    sim = rb.Simulation() 
    sim.units = ("Msun","AU","yr") 
    sim.integrator = 'ias15' 
    r_star = Rstar_in_R_Sun * R_SUN_IN_AU
    sim.add(m=Mstar,r = r_star) 
    da_by_a = lammers_inst_law(t,m / Mstar) 
    ai = a_10
    r_pl = r_pl_in_R_earth * R_EARTH_IN_AU 
    for i in range(5): 
        inc = np.random.rayleigh(scale=inc_scale) 
        sim.add(m=m,a=ai,l='uniform',inc=inc,Omega='uniform',r = r_pl) 
        ai = ai * (1+da_by_a)/(1-da_by_a) 
    sim.move_to_com() 
    align_simulation(sim) 
    sim.collision = "direct"
    sim.collision_resolve = "merge"
    return sim 

def safronov_to_a0(Theta,Mstar,Mpl,Rpl):
    a0 = Theta * (Mstar/Mpl) * Rpl
    return a0

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--file", required=True, help="Path to save file.")
    parser.add_argument("--Mstar", required=False, type=float, help="Mass of star in M_sun.")
    parser.add_argument("--Rstar", required=False, type=float, help="Radius of star in R_sun.")
    parser.add_argument("--Mpl", required=False, type=float, help="Mass of planets in M_earth.")
    parser.add_argument("--Rpl", required=False, type=float, help="Radius of planets in R_earth.")
    parser.add_argument("--a0", required=False, type=float, help="Initial orbital semi-major axis of innermost planet in AU.")

    args = parser.parse_args()

    sa_path = args.file
    if os.path.exists(sa_path):
        print(f"Resuming from archive: {sa_path}")
        sim = rb.Simulation(sa_path)
    else:
        print(f"Starting new simulation.")
        mpl = args.Mpl * M_EARTH_IN_MSUN
        mstar = args.Mstar 
        if mpl < 1e-4 * mstar:
            t_inst = 10**np.random.uniform(4,5)
        else:
            t_inst = 10**np.random.uniform(3,4)
        print(f"Target instability time (in orbits): {t_inst:.1f}")
        sim = get_sim(
                t_inst,
                mpl,
                args.a0,
                args.Rpl,
                Mstar = args.Mstar,
                Rstar_in_R_Sun= args.Rstar,
        )
        star,p1 = sim.particles[:2]
        print(f"Simulation Sarfronov number is: {(p1.a / star.m) * (p1.m / p1.r):.2f}")
    sim.integrator = 'ias15'
    sim.collision = "direct"
    sim.collision_resolve = "merge"
    sim.save_to_file(sa_path,walltime=10.)
    sim.integrate(3e9)


if __name__=="__main__":
    main()