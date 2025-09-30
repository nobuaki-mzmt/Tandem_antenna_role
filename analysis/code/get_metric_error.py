import numpy as np
import pandas as pd
import sleap

# Define node names
node_names = [
    "antennatipr", "antennamiddler", "antennabaser",
    "antennatipl", "antennamiddlel", "antennabasel",
    "headtip", "pronotumfront", "pronotumend",
    "abdomenfront", "abdomentip",
    "frontlegl", "middlelegr", "middlelegl",
    "hindlegr", "hindlegl", "frontlegr"
]

def summarize_keypoint_errors(metrics, percentiles=[70, 90], csv_path=None):
   # Extract per-sample, per-keypoint distances
    errors = metrics["dist.dists"]
    
    # Build summary dict
    summary_dict = {
        "median": np.nanmedian(errors, axis=0)
    }
    
    for p in percentiles:
        summary_dict[f"p{p}"] = np.nanpercentile(errors, p, axis=0)
    
    # Create DataFrame
    summary = pd.DataFrame(summary_dict, index=node_names).round(3)
    
    return summary



# Load metrics
model_file = r"Z:\test\sleap_node17_Ret-spe_Cop-for\Cop_for\models\240315_205711.centered_instance.n=100"
metrics = sleap.load_metrics(model_file, split="val")
summary = summarize_keypoint_errors(metrics)
summary.to_csv("per_keypoint_error_summary_Cf.csv")


model_file = r"Z:\test\sleap_node17_Ret-spe_Cop-for\Rspe-tandem\models\221219_125502.centered_instance.n=353"
metrics = sleap.load_metrics(model_file, split="val")
summary = summarize_keypoint_errors(metrics)
summary.to_csv("per_keypoint_error_summary_Rs.csv")

model_file = r"Z:\test\sleap_node17_Ret-spe_Cop-for\Rspe-tandem\models\231017_161216.centered_instance.n=24"
metrics = sleap.load_metrics(model_file, split="val")
summary = summarize_keypoint_errors(metrics)
summary.to_csv("per_keypoint_error_summary_Rs_antenna.csv")




print("Saved per-keypoint error summary to per_keypoint_error_summary.csv")
print(summary)
