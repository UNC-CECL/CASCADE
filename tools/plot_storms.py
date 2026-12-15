import os.path

import numpy as np
import pandas as pd
import plotly.express as px
import plotly.io as pio
from matplotlib import pyplot as plt

# get the plotly plots to show up
pio.renderers.default = 'browser'

# enter berm info
berm_elev = 2.0  # m NAVD88
MHW = 0.421  # m NAVD88
berm_mMHW = berm_elev - MHW

# load the data
slope=0.03  # make sure this matches the file name!
datadir = r"C:\Users\agfig\model\historical_storms"
file = "storms_berm_2pt0_slope_0pt03_2004_2024_summary.csv"
storms = pd.read_csv(os.path.join(datadir, file))
years = storms.time.values  # model year
cal_year = storms.calendar_year.values
durs = storms.duration.values  # hours
rhigh = storms.Rhigh.values  # dam MHW
rhigh_m = rhigh * 10  # m MHW
water_level = storms.max_WL.values  # m MHW
storms_per_yr, bins = np.histogram(years, bins=20)

# average storms
avg_storms = np.mean(storms_per_yr)
std_storms = np.std(storms_per_yr)
print(avg_storms, std_storms)

# # default histogram
# bins = int(max(durs))+1
# fig = px.histogram(storms, x="duration", nbins=bins)

# # updates the figure parameters to have an outline
# fig.update_traces(marker_color='cornflowerblue', marker_line_color='black',
#                   marker_line_width=1.0, opacity=1)
# fig.update_layout(
#     font=dict(
#         size=18
#     ),
#     xaxis = dict(
#         tickmode = 'linear',
#         dtick = 2
#     ),
#     xaxis_tickangle=-90,
#     xaxis_title="duration (hours)",
#     yaxis_title="number of storms"
# )
# fig.show()
#
# # default histogram
# bins = int(max(durs))+1
# fig = px.histogram(storms, x="time", nbins=bins)
# vals = np.arange(2004, 2025, 1)
# labels = []
# for v in vals:
#     labels.append(str(v))
#
# # updates the figure parameters to have an outline
# fig.update_traces(marker_color='cornflowerblue', marker_line_color='black',
#                   marker_line_width=1.0, opacity=1)
# fig.update_layout(
#     font=dict(
#         size=18
#     ),
#     xaxis = dict(
#         tickmode = 'array',
#         tickvals = np.arange(1,22,1),
#         ticktext = labels
#     ),
#     xaxis_tickangle=-90,
#     xaxis_title="year",
#     yaxis_title="number of high water events"
# )
# fig.show()
#
#
# # plot duration of each storm
# # plot color by "time"
# fig = px.scatter(
#     storms,
#     x=storms.index,
#     y="duration",
#     color=storms.time,
#     color_continuous_scale = px.colors.cyclical.mygbm,
#     # color=storms.time.astype(str),  # plotly automatically uses continuous colors bars
#     # # for numbers and discrete color bars for strings
#     # color_discrete_sequence=px.colors.qualitative.Plotly,
#     symbol="time",
# )
# fig.update_traces(marker_size=10)
# fig.update_layout(
#     font=dict(
#         size=14
#     ),
#     xaxis_title="storm number",
#     yaxis_title="duration (hours)",
#     legend_title_text="model year",
#     showlegend=False,
#     # legend_orientation="h",
#     coloraxis_colorbar=dict(title='model year')
# )
# # fig.update_xaxes(showgrid=False)
# # fig.update_yaxes(showgrid=False)
# fig.show()

# simple matplotlib plots
plt.rcParams['font.size'] = 14
fig5 = plt.figure(figsize=[20,8])
plt.plot(rhigh_m, label='rhigh (TWL)', ls="-", marker="o", color="black")
plt.plot(water_level, label='measured water level', ls="-", marker="o", color="blue")
# plot berm elevation as horiztonal line
plt.axhline(y=berm_mMHW, color='grey', lw=0.5, label='berm')
# max rhigh value
max_rhigh_m = np.max(rhigh_m)
max_index = np.argmax(rhigh_m)
plt.text(x=max_index + 0.3, y=max_rhigh_m, s="{0}".format(np.round(max_rhigh_m, 2)), ha="left", va="center")
# plot labels
plt.legend()
plt.xlim(-0.5, len(rhigh_m)-0.5)
plt.xticks(ticks=range(len(rhigh_m)), labels=cal_year, rotation=45)
plt.ylabel("elevation (m MHW)")
plt.title("cascade storms for Masonboro Island - slope {0}".format(slope))
plt.tight_layout()
# save and close figure
fig5.savefig(os.path.join(datadir, "TWL_{0}.png".format(slope)))
plt.close()