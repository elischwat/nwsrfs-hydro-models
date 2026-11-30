"""
Baseline ("Normal") NRKW1 run without data assimilation.

This is the control run for comparing against the SWE/AESC assimilation run
made by run_simulation.py. Both scripts use the same code, the same
example data (NwsrfsRun.load_example('NRKW1')) and the same period, so the
only difference between their outputs is the assimilation.

With no swe_assim_data / ae_assim_data, NwsrfsRun passes -999 ("no
observation") at every step, so snow17_update never changes the SNOW-17
states and the model runs as it did before assimilation was added.

Usage, from the repository root (outputs are written to the current directory):

    pixi run install-py   # only needed after Fortran changes
    pixi run python nwsrfs_py/examples/run_baseline.py

Outputs (same format as run_simulation.py):
    NRKW1_noassim.csv        simulated streamflow (column sqin, cfs)
    NRKW1_noassim_swe.csv    modeled SWE per zone (mm)
    NRKW1_noassim_aesc.csv   modeled areal extent of snow cover per zone
"""
from nwsrfs_py import simulation


def main():
    lid = 'NRKW1'
    output_fn = 'NRKW1_noassim.csv'

    # No swe_assim_data / ae_assim_data: assimilation is off
    nwsrfs_sim = simulation.NwsrfsRun.load_example(lid)

    print(f'Site: {lid}, zones: {nwsrfs_sim.n_zones}')
    print(f'Period: {nwsrfs_sim.sim.index[0]} to {nwsrfs_sim.sim.index[-1]}')

    nwsrfs_sim.sim.to_csv(output_fn)
    nwsrfs_sim.sacsnow_states['swe'].to_csv(output_fn.replace('.csv', '_swe.csv'))
    nwsrfs_sim.sacsnow_states['aesc'].to_csv(output_fn.replace('.csv', '_aesc.csv'))
    print(f'Wrote {output_fn} and the _swe/_aesc state files')


if __name__ == '__main__':
    main()
