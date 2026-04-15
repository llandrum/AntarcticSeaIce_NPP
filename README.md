# AntarcticSeaIce_NPP
Scripts for creating data from pre-processed climate output time series files and for figures in submission "Robust relationships between Antarctic sea ice and marine net primary productivity in a changing climate"
These are descriptions for scripts below that were used to analyze post-processed
CESM2-LE files and create figures for submission to Geophysical Research Letters
"Robust relationships between Antarctic sea ice and marine net primary productivity in a changing climate"

Scripts are in NCAR Command Language (ncl): https://www.ncl.ucar.edu/
All scripts will require user to edit scripts for appropriate files and file/directory location.

Create netCDF files:
1. seasonal sea ice concentrations for winter (JJA), fall (OND) and summer (JFM):
     netCDF_aice_season.CESM2-LE.ncl

2. statistics for 10-yr running mean fall (OND) and summer (JFM) and 42-yr winter (JJA) seasonal sea ice concentrations:
     netCDF_aice_stats.CESM2-LE.nstats.ncl

3. calculate 150-m depth integrated spring (OND) and summer (JFM) light and iron (Fe) limitation terms for CESM2-LE ensemble members:
     netCDF_ocn_general_light.OR.N_limit_season.CESM2-LE.ncl

4. spring (OND) and summer (JFM) NPP (photoC_TOT_zint), Light (light_lim) and iron (Fe_lim):
     netCDF_ocn_var_season.CESM2-LE.ncl

5. statistics for 10-yr running mean seasonal NPP (photoC_TOT_zint), Light (light_lim) and iron (Fe_lim):
     netCDF_ocn_stats.CESM2-LE.nstats.ncl

6. Calculated correlations for beginning and end of the 21st Century, SIC-NPP, SIC:Lligh; SIC:Nlight
     netCDF_aice_NPP_corr_regress.CESM2-LE.ncl
     netCDF_aice_XLim_corr_regress.CESM2-LE.ncl

7. Calculate polynyas: use scripts and instructions from public repository:
    https://doi.org/10.5281/zenodo.18674466 (Landrum, 2026)

Figures:
Figure1.corr_NPP_SIC.ncl
Figure2.cont_light_N_lim_clim.ncl
Figure3.cont_NPP.ncl
Figure4.CESM2-LE.SH_NPP_SIZ_poly.ncl
