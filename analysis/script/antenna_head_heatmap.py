# heatmap of body parts
def plot_head_heatmap(df):
    plt.figure()
    plt.hist2d(df["relative_head_x"], df["relative_head_y"], 
      bins=50, cmap='viridis', range = [[-0.5,0.5],[0.5,1.5]])
    plt.gca().set_aspect('equal')
    plt.xlim(-0.75, 0.75)
    plt.ylim(0, 1.5)
    #plt.colorbar()

## antenna heatmap
def plot_antenna_heatmap(df, plot_size=(6,3)):
  plt.figure(figsize = plot_size)
  plt.hist2d(df["relative_antennatipr_x"], df["relative_antennatipr_y"], bins=50, cmap='viridis',
    range = [[-2.5,0],[0,2.5]])
  plt.hist2d(df["relative_antennatipl_x"], df["relative_antennatipl_y"], bins=50, cmap='viridis',
    range = [[0, 2.5],[0, 2.5]])
  plt.hist2d(df["relative_antennabaser_x"], df["relative_antennabaser_y"], bins=50, cmap='viridis',
    range = [[-0.5, 0.1], [-0.5, 0.5]])
  plt.hist2d(df["relative_antennabasel_x"], df["relative_antennabasel_y"], bins=50, cmap='viridis',
    range = [[-0.1, 0.5], [-0.5, 0.5]])
  plt.xlim(-2.5,2.5)
  plt.ylim(-0.5,2.5)
  plt.xlabel("x (mm)")
  plt.ylabel("y (mm)")
  plt.gca().set_aspect('equal')


files = glob.glob("data" + "/*.h5")
  for f_name in files:

    df = pd.read_hdf(f_name, key='df')
    treat_name = os.path.basename(f_name.replace("_df.h5", ""))
    pairing = treat_name.split("_")[1]
    
    ind_name = ["f", "m"]
    for ind_i in ind_name:
      df_sub = df[df["sex"] == ind_i]
      if df_sub.shape[0] < 1:
        continue
      plot_head_heatmap(df_sub)
      plt.savefig('output/Head2D_'+treat_name+'_'+ind_i+'.pdf', dpi=300, bbox_inches='tight')
      
      plot_antenna_heatmap(df_sub, plot_size=(4,3))
      plt.savefig('output/antenna2D_'+treat_name+'_'+ind_i+'.pdf', dpi=300, bbox_inches='tight')
      
      if (ind_i == "m") & (pairing == "FM"):
        plot_antenna_heatmap(df_sub[ df_sub["fTip_mHead_dis"] < 2 ], plot_size=(4,3))
        plt.savefig('output/antenna2D_tandem_'+treat_name+'_'+ind_i+'.pdf', dpi=300, bbox_inches='tight')
        plot_antenna_heatmap(df_sub[ df_sub["fTip_mHead_dis"] > 2 ], plot_size=(4,3))
        plt.savefig('output/antenna2D_separate_'+treat_name+'_'+ind_i+'.pdf', dpi=300, bbox_inches='tight')
 
      
