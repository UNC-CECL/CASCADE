# Lexi (Van Blunk) Fiegelist
# Dec. 7, 2026
# create gifs of existing figures

import imageio.v2 as iio
from tools.lexi_plotters import gif_creator

calib21_dunes_dif = iio.imread(r"C:\Users\agfig\model\calibration\results\calib_21\dune_differences\dune_height_dif_island.png")
calib22_dunes_dif = iio.imread(r"C:\Users\agfig\model\calibration\results\calib_22\dune_differences\dune_height_dif_island.png")
calib23_dunes_dif = iio.imread(r"C:\Users\agfig\model\calibration\results\calib_23\dune_differences\dune_height_dif_island.png")
calib24_dunes_dif = iio.imread(r"C:\Users\agfig\model\calibration\results\calib_24\dune_differences\dune_height_dif_island.png")

calib21_dunes_final = iio.imread(r"C:\Users\agfig\model\calibration\results\calib_21\dune_differences\dune_height_final_island.png")
calib22_dunes_final = iio.imread(r"C:\Users\agfig\model\calibration\results\calib_22\dune_differences\dune_height_final_island.png")
calib23_dunes_final = iio.imread(r"C:\Users\agfig\model\calibration\results\calib_23\dune_differences\dune_height_final_island.png")
calib24_dunes_final = iio.imread(r"C:\Users\agfig\model\calibration\results\calib_24\dune_differences\dune_height_final_island.png")

calib21_shoreline_pos = iio.imread(r"C:\Users\agfig\model\calibration\results\calib_21\shorelines_all_domains.png")
calib22_shoreline_pos = iio.imread(r"C:\Users\agfig\model\calibration\results\calib_22\shorelines_all_domains.png")
calib23_shoreline_pos = iio.imread(r"C:\Users\agfig\model\calibration\results\calib_23\shorelines_all_domains.png")
calib24_shoreline_pos = iio.imread(r"C:\Users\agfig\model\calibration\results\calib_24\shorelines_all_domains.png")

# gif_creator(
#     frames = [calib21_dunes_dif, calib24_dunes_dif],
#     save_dir = r"C:\Users\agfig\model\calibration\results\compare_runs",
#     name = "dune_dif_21_24",
#     duration = 800  # default is 500, increase for slower transitions or decrease for faster
# )

gif_creator(
    frames = [calib21_dunes_final, calib24_dunes_final],
    save_dir = r"C:\Users\agfig\model\calibration\results\compare_runs",
    name = "dune_final_21_24",
    duration = 1000  # default is 500, increase for slower transitions or decrease for faster
)

gif_creator(
    frames = [calib24_dunes_final, calib23_dunes_final],
    save_dir = r"C:\Users\agfig\model\calibration\results\compare_runs",
    name = "dune_final_23_24",
    duration = 1000  # default is 500, increase for slower transitions or decrease for faster
)

gif_creator(
    frames = [calib21_shoreline_pos, calib24_shoreline_pos],
    save_dir = r"C:\Users\agfig\model\calibration\results\compare_runs",
    name = "shoreline_pos_21_24",
    duration = 800  # default is 500, increase for slower transitions or decrease for faster
)

gif_creator(
    frames = [calib24_shoreline_pos, calib23_shoreline_pos],
    save_dir = r"C:\Users\agfig\model\calibration\results\compare_runs",
    name = "shoreline_pos_23_24",
    duration = 800  # default is 500, increase for slower transitions or decrease for faster
)