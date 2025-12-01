import pandas as pd

file = "data/1_inputs/nexuse/Nexuse_DB-Input_v48_TYNDP24-DE09_CentIvPV_template.xlsx"

df_gens = pd.read_excel(file, sheet_name="gens")
df_lookup = pd.read_excel(file, sheet_name="node_info_lookup")

cols_keep = ['NodeId', 'Country', 'Canton', 'CantonCode']
df_gens_ch = df_gens[df_gens['Country'] == 'CH']
df_gens_ch_unique = df_gens_ch[cols_keep].drop_duplicates()

df_merged = pd.merge(df_lookup, df_gens_ch_unique, on='NodeId', how='left')

# overwrite ONLY the lookup sheet, keep others
with pd.ExcelWriter(file, engine="openpyxl", mode="a", if_sheet_exists="replace") as writer:
    df_merged.to_excel(writer, sheet_name="node_info_lookup", index=False)
