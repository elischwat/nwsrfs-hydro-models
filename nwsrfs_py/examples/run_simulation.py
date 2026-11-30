import numpy as np
import pandas as pd
from nwsrfs_py import simulation

def main():
    print("Initializing NWSRFS Simulation Example...")
    print(" ")

    lid = 'NRKW1'
    streamflow_output_fn = "NRKW1_assim_uofa.csv"

    swe_df_zone1 = pd.read_csv("/Users/elischwat/Development/snow_product_compare/swe_timeseries_NRKW1XZ1.csv")
    swe_df_zone2 = pd.read_csv("/Users/elischwat/Development/snow_product_compare/swe_timeseries_NRKW1XZ2.csv")
    swe_data = np.array([swe_df_zone1['uofa'].values, swe_df_zone2['uofa'].values]).T

    ae_df_zone1 = pd.read_csv("/Users/elischwat/Development/snow_product_compare/ae_timeseries_NRKW1XZ1.csv")
    ae_df_zone2 = pd.read_csv("/Users/elischwat/Development/snow_product_compare/ae_timeseries_NRKW1XZ2.csv")
    ae_data = np.array([ae_df_zone1['uofa'].values, ae_df_zone2['uofa'].values]).T

    # The observations are daily values (they change at hour 0) repeated at
    # every 6-hour step. NaN = "no update this step".
    assim_hour = 0
    no_update = swe_df_zone1['hour'].values != assim_hour
    # SWE: update once per day, at hour 0
    swe_data[no_update, :] = np.nan
    # AESC: keep the daily (hour-0) values and linearly interpolate between
    # them to fill the 6-hour steps, so AESC is updated at every step
    ae_data[no_update, :] = np.nan
    ae_data = pd.DataFrame(ae_data).interpolate(method='linear', limit_area='inside').to_numpy()

    print(np.nanmax(swe_data))
    # 1. Access a the example data
    nwsrfs_sim = simulation.NwsrfsRun.load_example(
        lid, 
        swe_assim_data=swe_data, 
        ae_assim_data=ae_data
    )

    # 2. Print out the configuration
    print(f'~~Model Configuration~~')
    print(f'Site:  {lid}')
    print(f'Number of zones:  {nwsrfs_sim.n_zones}')
    print(f'Snow17/SAC-SMA/UNIT-HG Models:  {nwsrfs_sim.localflow_logic}')
    print(f'LAG-K Model:  {nwsrfs_sim.upflow_logic}')
    print(f'CHANLOSS Models:  {nwsrfs_sim.chanloss_logic}')
    print(f'CONS_USE Models:  {nwsrfs_sim.consuse_logic}')
    print(" ")

    # 3.  Print out unit hydrograph
    # print('~~~UNIT-HG~~')
    # print(nwsrfs_sim.uh)
    # print(" ")

    # # 4.  Print out unit hydrograph
    # print('~~~Monthly Climatological Forcing Adjustments~~')
    # print(nwsrfs_sim.fa_factors)
    # print(" ")

    # 5. Print out simulation
    print('~~~Streamflow Simulation~~')
    print(nwsrfs_sim.sim.head()) 
    print(nwsrfs_sim.sim.to_csv(streamflow_output_fn)) 
    nwsrfs_sim.sacsnow_states['aesc'].to_csv(streamflow_output_fn.replace(".csv", "_aesc.csv"))
    nwsrfs_sim.sacsnow_states['swe'].to_csv(streamflow_output_fn.replace(".csv", "_swe.csv"))
if __name__ == "__main__":
    main()