import rebound as rb
import numpy as np
import argparse
import os
import glob

def time_and_Nbound(sim):
    time = sim.t
    star = sim.particles[0]
    Nbound = np.sum([p.orbit(primary=star).a > 0 for p in sim.particles[1:]])
    return time, Nbound

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--file_string", required=True, help="Path to input directory.")
    parser.add_argument("--outfile", required=True, help="Path to input directory.")
    args = parser.parse_args()

    file_string = args.file_string
    files = glob.glob(file_string)

    data = []
    print("Reading...", flush=True)
    for file in files:
        print(f"... {file}", flush=True)
        sim = rb.Simulation(file)
        time, Nbound = time_and_Nbound(sim)
        data.append((file, time, Nbound))

    with open(args.outfile, "w") as fi:
        for archive, time, Nbound in data:
            line = "{}\t{:.2f}\t{:d}\n".format(archive, time/3e9, Nbound)
            fi.write(line)

if __name__ == "__main__":
    main()
