# tandem-posture
r/python script to analyze data

- analysis
	- script
		- [data_prep_filtering.py](analysis/script/data_prep_filtering.py) - 1. preprocess SLEAP tracking data (inc., fill missing data by linear interpolation, applying median filter with kernel size 5 using scipy.signal.medfilt function, fill NAN for removed antenna vector, scaling in mm from pixel).
		- [data_prep_extract.py](analysis/script/data_prep_extract.py) - 2. extract data of interests for further analysis
		- [data_fmt_heatmap_antmove.py](analysis/script/data_fmt_heatmap_antmove.py) - 3. create fmt data to plot antenna distribution and analyze antenna angles in R. This includes  [output_heatmap.R](analysis/script/output_heatmap.R), 
		- [output_heatmap.R](analysis/script/output_heatmap.R) - 3-1. create heatmap plot for antenna positions
		- [output_antenna_move.R](analysis/script/output_antenna_move.R) - 3-2. analysis on antenna movements
	
		