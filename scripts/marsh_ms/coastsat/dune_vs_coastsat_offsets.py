# Lexi (Van Blunk) Fiegelist
# 10/14/2026

# code for comparing the offsets created by using the dune line (see CASCADE Input Prep
# document for more details) and the method of just using the coastsat curvature for the
# start year (here, that is 2004)
import os
import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from scipy import stats
import math

plt.rcParams["font.size"]=14
save_dir = r"C:\Users\agfig\model\calibration\offsets"
if not os.path.exists(save_dir):
    os.makedirs(save_dir)

# set the year
year = 2004
coastsat_year = 2003
# set the domains used in cascade
d_start = 3
d_end = 25

# --------------------------------- dune offsets (CSV is in meters) ---------------------------------
# processing script already includes only the domains I wanted to include in cascade (ordered 3-25)
dune_offsets_file = r"C:\Users\agfig\model\calibration\offsets\Island_Dune_Offsets_{0}_CASCADE_Input.csv".format(year)
dune_offsets = np.loadtxt(dune_offsets_file, skiprows=1, delimiter=',')
# the dune offsets also assume that a more positive value is more landward (positive movement is landward), so the largest value in this array is the most landward
dune_offsets = (dune_offsets - np.max(dune_offsets))*-1

# --------------------------------- coastsat offsets (also in meters) ---------------------------------
# processing script already includes only the domains I wanted to include in cascade (ordered 3-25)
coastsat_offsets_file = r"C:\Users\agfig\model\calibration\offsets\coastsat_{0}\Island_CoastSat_Offsets_{0}_CASCADE_Input.csv".format(coastsat_year)
coastsat_offsets = np.loadtxt(coastsat_offsets_file, skiprows=1, delimiter=',')
# the dune offsets also assume that a more positive value is more landward (positive movement is landward), so the largest value in this array is the most landward
coastsat_offsets = (coastsat_offsets - np.max(coastsat_offsets))*-1


# ---------------------------- make plots  ----------------------------------------------------------------------------
labels = np.arange(d_start, d_end+1)
y_vals = np.arange(0,len(dune_offsets))
fig1 = plt.figure(figsize = (5,10))
plt.plot(dune_offsets, y_vals, label="dune offsets")
plt.plot(coastsat_offsets, y_vals, label="coastsat offsets")
plt.xlabel(r"$\leftarrow$ landward || seaward $\rightarrow$" +  "\n initial position (m)")
plt.ylabel("domain")
plt.yticks(y_vals, labels)
plt.legend()
fig1.tight_layout()

fig1.savefig(os.path.join(save_dir, "dune{0}_vs_coastsat{1}_offsets.png".format(year, coastsat_year)))

# just coastsat but orient with domains on bottom to align with other plots
fig2 = plt.figure(figsize = (20,4))
y_vals = np.arange(len(dune_offsets),0,-1)  # flip so domain 25 is on left, which is correct
plt.plot(y_vals, coastsat_offsets, label="coastsat offsets")
plt.ylabel(r"$\leftarrow$ landward || seaward $\rightarrow$" +  "\n initial position (m)")
plt.xlabel("domain")
plt.xticks(y_vals, labels)
plt.legend()
fig2.tight_layout()

fig2.savefig(os.path.join(save_dir, "coastsat{0}_offsets.png".format(coastsat_year)))