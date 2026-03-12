import pandas as pd

file = "data/3_final_files/alpine_PV_data/rcp26/bio_current/public00/alpine_PV_gens_bio_current_public00.csv"



df = pd.read_csv(file)

print(df.head())