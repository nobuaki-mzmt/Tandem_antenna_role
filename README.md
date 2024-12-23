# tandem-posture
r/python script to analyze data

- analysis
	- script
		- [data_prep_filtering.py](analysis/script/data_prep_filtering.py) - 1. preprocess SLEAP tracking data (inc., fill missing data by linear interpolation, applying median filter with kernel size 5 using scipy.signal.medfilt function, fill NAN for removed antenna vector, scaling in mm from pixel).
		- [data_prep_extract.py](analysis/script/data_prep_extract.py) - 2. extract data of interests for further analysis
		- [data_fmt_heatmap_antmove.py](analysis/script/data_fmt_heatmap_antmove.py) - 3. create fmt data to plot antenna distribution and analyze antenna angles in R. This includes  [output_heatmap.R](analysis/script/output_heatmap.R), 
		- [data_processing.R](analysis/script/data_processing.R) - 4-0. preprocess data to create rda files required for output stages
		- [output_heatmap.R](analysis/script/output_heatmap.R) - 4-1. create heatmap plot for antenna positions
		- [output_antenna_move.R](analysis/script/output_antenna_move.R) - 4-2. analysis on antenna movements
		- [output_distance.R](analysis/script/output_distance.R) - 4-3. analysis on the distance between leader and follower

		