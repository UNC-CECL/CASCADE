# Lexi (Van Blunk) Fiegelist
# Dec. 10, 2026
# create gifs of existing figures

import imageio.v2 as iio
from tools.lexi_plotters import gif_creator
import os
import numpy as np

source_dif = r"C:\Users\agfig\model\calibration\results"
# calib_list = np.arange(57, 71, 1).astype(str)
# calib_list = list(calib_list)
# calib_list.insert(0, "39")
calib_list = ["24", "23", "25", "26"]
files = ["dunes.png", "dune_differences/dune_height_final_island.png", "shorelines_all_domains.png", "overwash.png", "shoreline_change_comparison.png"]
names = ["yearly_dunes", "final_dunes", "shoreline_pos", "overwash", "shoreline_change"]
calib_list_name = "_".join(calib_list)

save_dir = r"C:\Users\agfig\model\calibration\results\compare_runs\calib_{0}".format(calib_list_name)


for f in files:
    figure_list = []
    fig_name = names[files.index(f)]
    for c in calib_list:
        c_folder = "calib_{0}".format(c)
        fig_path = os.path.join(source_dif, c_folder, f)
        figure_list.append(iio.imread(fig_path))
    gif_creator(
        frames = figure_list,
        save_dir = save_dir,
        name = "{0}_{1}".format(fig_name, calib_list_name),
        duration = 1000  # default is 500, increase for slower transitions or decrease for faster
    )
