# Lexi (Van Blunk) Fiegelist
# 12/15/2026

# code for comparing the coastsat offsets using different buffers
import os
import numpy as np
from matplotlib import pyplot as plt


plt.rcParams["font.size"]=14

# set the year
year = 2004
coastsat_year = 2003
# set the domains used in cascade
d_start = 3
d_end = 25
n_real = d_end - d_start + 1
start_real = 0
end_real = start_real + n_real
# buffers per side
n_buf = 30
# total domains
n_total = (n_buf * 2) + n_real

# create labels accordingly
if n_buf > 0:
    buffer_labels = np.arange(1, n_buf + 1).astype("str")
    buffer_labels = buffer_labels + ["b"]
    domain_labels = np.arange(start_real, end_real)
    domain_buffer_labels = np.concatenate([buffer_labels, domain_labels, buffer_labels])
else:
    domain_buffer_labels = np.arange(start_real, end_real)

# location of the csv files, also where the figure will go
datadir = r"C:\Users\agfig\model\calibration\offsets\coastsat_{0}_test".format(coastsat_year)
os.chdir(datadir)

# use the scripts that contains the buffers  - coastsat offsets are in meters
buf_methods = ["linear_bridge", "hermite_bridge", "linear_per_side"]
fig1 = plt.figure(figsize = (20,6))

# loop through the files and plot them
for m in buf_methods:
    coastsat_offsets_file = "Island_CoastSat_Offsets_{0}_PADDED_{1}_{2}.csv".format(coastsat_year, n_total, m)
    coastsat_offsets = np.loadtxt(coastsat_offsets_file, skiprows=1, delimiter=',')
    # the offsets file is ordered left to right with ocean on top, so we need to reverse it
    coastsat_offsets = np.flip(coastsat_offsets)
    # the coastsat offsets assume that positive is landward, so basically that the ocean is on the bottom
    # flip so that ocean is on top
    coastsat_offsets = (coastsat_offsets - np.max(coastsat_offsets))*-1

    # ------ plots -------
    plt.plot(coastsat_offsets, label=m)

# after plotting all methods, update plot
# add vertical lines at the start and end of the real domains
plt.axvline(x=n_buf, color="grey", lw=0.5)
plt.axvline(x= (n_buf + n_real - 1), color="grey", lw=0.5)
plt.ylabel(r"$\leftarrow$ landward || seaward $\rightarrow$" +  "\n initial position (m)")
plt.xlabel("iB3D domain")
plt.xticks(np.arange(0, n_total), domain_buffer_labels, rotation=90)
plt.xlim(0, n_total-1)
plt.legend()
fig1.tight_layout()

fig1.savefig("coastsat{0}_buffer{1}_comparison.png".format(coastsat_year, n_total))
plt.close(fig1)