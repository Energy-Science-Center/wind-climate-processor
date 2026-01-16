"""
Script: summary_files.py
Author: Jara Spaete
Created: 11.07.25
Last updated: 27.11.25

Description:
This script generates summary files for wind energy data, aggregating municipality-level data
to node-level and summarizing key metrics across different datasets and seasons.
"""
import logging
from pathlib import Path
import pickle
import pandas as pd
import os
import numpy as np

NODE_DICT_DIR = "data/3_final_files/wind/wind_node_dict_incr_climate"
SUMMARY_DIR = "data/3_final_files/summary_files"


logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s — %(levelname)s — %(message)s",
)

CF_BINS = [0, 0.15, 0.2, 0.25, 0.3, 1]
CF_LABELS = ["cf < 0.15", "0.15-0.2", "0.2-0.25", "0.25-0.3", "≥ 0.3"]


def load_pickle(path):
    with open(path, "rb") as f:
        return pickle.load(f)

def summarize_node_dict(dataset, seasons, years=None, pa_thresholds=None, rcps=None):
    """ Summarizes node-level data from the node dictionary."""
    
    
    rows = []
    for rcp in rcps or None:
        for year in years or [None]:
            print(year)
            for pa_threshold in pa_thresholds or [None]:

                data = load_pickle(f"{NODE_DICT_DIR}/node_dict_climate_{dataset}_{rcp}_{year}_pa{pa_threshold}.pkl")


                for node, bins in data.items():
                    if "exclude" in node.lower():
                        continue
                    for cf_bin, values in bins.items():
                        for season in seasons:
                            metrics = values.get(season, {})
                            rows.append({
                                "dataset": dataset,
                                "rcp": rcp,
                                "public_acceptance": pa_threshold,
                                # "threshold": threshold_name,
                                "year": year,
                                "node": node,
                                "season": season,
                                "cf_bin": int(cf_bin.replace("cf_bin", "")),
                                "N": metrics.get("N"),
                                "P": metrics.get("P"),
                                "E_ann": metrics.get("E_ann"),
                                "E_win": metrics.get("E_win"),
                                "cf_mean": metrics.get("cf_mean"),
                            })
    return pd.DataFrame(rows)



def order_columns(df, order):
    return df[order].sort_values(by=order).reset_index(drop=True)

def group_and_summarize(df, group_keys, cf_col="cf_mean", label=None):
    """ Groups and summarizes the DataFrame based on specified keys and calculates new CF bins."""
    df = df.copy()
    df["cf_bin_new"] = pd.cut(df[cf_col], bins=CF_BINS, labels=CF_LABELS, include_lowest=True)

    grouped = df.groupby(group_keys + ["cf_bin_new"], observed=True).agg({
        "N": "sum", "P": "sum", "E_ann": "sum", "E_win": "sum", "cf_mean": "mean"
    }).reset_index()

    # Add seasonal sum
    sum_keys = [k for k in group_keys if k != "season"] + ["cf_bin_new"]
    seasonal_sum = grouped.groupby(sum_keys, observed=True).agg({
        "N": "sum", "P": "sum", "E_ann": "sum", "E_win": "sum", "cf_mean": "mean"
    }).reset_index()
    seasonal_sum["season"] = "sum"

    all_data = pd.concat([grouped, seasonal_sum], ignore_index=True)

    total = all_data.groupby(group_keys, as_index=False).agg({
        "N": "sum", "P": "sum", "E_ann": "sum", "E_win": "sum", "cf_mean": "mean"
    })
    total["cf_bin_new"] = "total"
    total = total[all_data.columns.tolist()]

    return pd.concat([all_data, total], ignore_index=True).assign(data_structure=label)

def main():
    #datasets = ["current", "target"]
    # years = ["2039","2050","2030"]
    years = [2030, 2042, 2048]
    # seasons = ["annual_opti", "winter_opti"]
    # datasets = ["current","target"]
    datasets = ["current"]
    rcps = ["rcp85"]
    seasons = ["sum","annual_opti", "winter_opti"]
    thresholds=['00']


    
    Path(SUMMARY_DIR).mkdir(parents=True, exist_ok=True)
    output_folder_climate = "data\\3_final_files\\wind\\wind_node_dict_incr_climate"
    # Node summary  
    df_nodes = pd.concat([summarize_node_dict(d, seasons, years, thresholds, rcps) for d in datasets], ignore_index=True)

    df_nodes.dropna(subset=["N", "P",  "cf_mean"], how="all", inplace=True)
    #cols_order = ["dataset", "season", "node","public_acceptance", "threshold", "cf_bin", "N", "P", "E_ann", "E_win", "cf_mean"]
    cols_order = ["dataset","year","node","season","rcp", "public_acceptance","cf_bin",  "N", "P", "E_ann", "E_win", "cf_mean"]
    df_nodes = order_columns(df_nodes, cols_order)
    df_nodes_without_season = (
    df_nodes
    .groupby(["dataset","rcp","public_acceptance", "year","node","cf_bin"], as_index=False)
    .agg({
        "N": "sum",
        "P": "sum",
        "E_ann": "sum",
        "E_win": "sum",
        "cf_mean": "mean"
    })
)
    

    df_nodes_without_season.to_excel(os.path.join(SUMMARY_DIR, "2025-11-28_node_dict_summary.xlsx"), index=False)
    #logging.info(f"Node summary saved to {os.path.join(SUMMARY_DIR, "node_dict_summary.xlsx")}")


    # grouped_node = group_and_summarize(df_nodes, ["dataset", "season"], label="incr, node")

    # #logging.info(f"Grouped summary saved to {SUMMARY_DIR, "node_dict_grouped.xlsx")}")
    # grouped_node.to_excel(os.path.join(output_folder_climate, "node_dict_grouped.xlsx"), index=False)

    # print("Summary and grouped files saved.")

if __name__ == "__main__":
    main()
