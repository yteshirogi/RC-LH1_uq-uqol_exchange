#!/usr/bin/env python3
"""Optional independent check of the six archived pruning decisions with NumPy."""
from pathlib import Path
import numpy as np
from path_cleaning import clean_and_resample_points

def main():
    for species in ('uq','uqh2'):
        folder = Path(__file__).resolve().parent/species
        for step in (50,100,150):
            data = folder/'pruning'
            raw = np.loadtxt(data/f'mfep_raw{step}.dat')
            drift_file = data/f'swarm_drift_summary{step}.dat'
            drift = None
            if drift_file.exists():
                observed = np.loadtxt(drift_file)
                drift = np.full_like(raw, np.nan)
                drift[observed[:,0].astype(int)] = observed[:,4:7]
            _, _, path, indices, _ = clean_and_resample_points(
                raw, mode='greedy', mean_drift_by_point_index=drift)
            saved = np.loadtxt(data/f'mfep_pruned_indices{step}.dat', dtype=int)[:,0]
            np.testing.assert_array_equal(indices, saved)
            target = np.loadtxt(folder/'paths'/f'mfep{step}.dat')
            np.testing.assert_allclose(path, target, atol=5.1e-7, rtol=0.)
            print(species, step, len(indices), 'retained points, including endpoints')

if __name__ == '__main__':
    main()
