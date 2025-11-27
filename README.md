
# S2Z_CLIMATE_TO_NEXUS

This document describes the workflow implemented in `create_node_dict_climate.py`, with a focus on:

- which datasets are used,
- where files are stored,
- how intermediate and final files are named.

Files:
- `create_node_dict_climate.py`: Aggregate Climate-impacted wind data to bus (Nexus-E)
- `summary_files.py`: Wind node summary of all files
- other files: for test purposes

# Aggregate Climate-impacted wind data to bus (Nexus-E)

1. **Run the script**
   ```bash
   python create_node_dict_climate.py
    ```

2. **Make sure the input datasets are available in the correct folders**

- Turbine placement

     ```
     data/1_inputs/turbine_placement/
     2025-09-30_turbine_placement_<bio_scenario>_adjusted.geojson
     ```

     (currently `bio_scenario = "current"`)

- Climate-impacted wind time series (Zarr)

     ```
     data/1_inputs/climate_wind/
     wind_power_<rcp_scenario>.zarr
     ```

     Example: `wind_power_rcp85.zarr`

- **Municipality → node mapping**

     ```
     data/1_inputs/nexuse/munis_nodes_names.pickle
     ```

3. **Define input parameters in the script**

   ```python
   main(
       mode="create_node_dict",      # or "create_turbine_dict"
       rcp_scenario="rcp85",         # "rcp26" or "rcp85"
       test_mode=False
   )
   ```
    - `mode`
        - `create_turbine_dict`: assigns climate CFs to turbines
        - `create_node_dict`: aggregates turbine data to node level
    - `rcp_scenario`
        - climate scenario used for Zarr input and output naming
    - `test_mode`
        - `True`: reduced dataset for fast testing
        - `False`: full dataset


# Datasets

## Input datasets

* **Turbine placement (GeoJSON)**
  • turbine locations with municipality and public acceptance  
  • reprojected to `EPSG:4326`  
  • fixed turbine capacity: `P = 2.35 MW`  
  • directory:  

  ```
  data/1_inputs/turbine_placement/
  ```

* **Climate-impacted wind power (Zarr)**
  • hourly wind power time series per `lat`/`lon`  
  • multiple RCPs and years  
  • main variable used: `E-92_2350`  
  • directory:  

  ```
  data/1_inputs/climate_wind/
  ```

* **Municipality → node mapping (Pickle)**
  • dictionary: `{municipality_name: node_name}`  
  • directory:  

  ```
  data/1_inputs/nexuse/munis_nodes_names.pickle
  ```

## Intermediate and final datasets

### Turbine-level climate dictionary (intermediate)

* **Turbine dictionary**
  • one entry per turbine with climate CF and grid mapping  
  • includes: municipality, node, CF bin, annual CF, grid distance  
  • stored as:  

  ```
  data/2_intermediate_files/turbine_dict_climate/
  turbine_dict_climate_<bio_scenario>_<rcp_scenario>.pkl
  ```

---

### Node-level aggregated wind dictionary (final)

* **Node dictionary per year**
  • turbines aggregated by `(node_name, CF bin)`  
  • weighted representative profiles  
  • metrics per bin and node:  

  * number of turbines `N`  
  * installed capacity `P` [MW]  
  * annual energy `E_ann` [GWh]  
  * winter energy `E_win` [GWh]  
  * mean annual capacity factor `cf_mean`  
  * representative power profile `np_profile`  
    • stored as:

  ```
  data/3_final_files/wind/wind_node_dict_incr_climate/
  node_dict_climate_<bio_scenario>_<rcp_scenario>_<year>.pkl
  ```

---



# Wind node summary 

This script summarizes node-level wind data from `node_dict_climate` files into simple tables for quick checks:

- fast comparison of multiple years and datasets,
- sanity checks of capacities, energy, and CFs,
- compact Excel outputs for further analysis.

---

# How to use

1. **Run the script**

   ```bash
   python summary_files.py
    ```

2. **Make sure the input datasets are available**

   The script expects node-level output files from the climate workflow:

    - **Node dictionaries (per dataset and year)**

     ```
     data/3_final_files/wind/wind_node_dict_incr_climate/
     node_dict_climate_<dataset>_<year>.pkl
     ```

     Example (as in the script):

    - `node_dict_climate_current_2039.pkl`
    - `node_dict_climate_current_2050.pkl`
    - `node_dict_climate_current_2016.pkl`

3. **Adjust settings (optional)**

   In `main()` you can change:

   ```python
   datasets = ["current"]                 # list of dataset names
   years = ["2039", "2050", "2016"]      # years to summarize
   seasons = ["sum", "annual_opti", "winter_opti"]
   ```

    - `datasets`: which node_dict variants to read
    - `years`: which years to include in the summary
    - `seasons`: which seasonal keys from the node_dict to process

---

# Datasets

## Input datasets

### Node-level climate dictionaries (Pickle)
- Output from `create_node_dict_climate.py`, one file per `<dataset>, <year>`:

- structure:

    ```python
    node_dict[node_name][cf_bin][season] = {
        "N": ...,
        "P": ...,
        "E_ann": ...,
        "E_win": ...,
        "cf_mean": ...,
        # plus np_profile in the original node_dict (not used here)
    }
    ```
- directory:

    ```text
    data/3_final_files/wind/wind_node_dict_incr_climate/
    ```

## Output datasets

### Node summary (Excel)
Aggregated overview per dataset, year, node, and CF bin (summed over seasons):
- columns:
    -  `dataset`, `year`, `node`, `cf_bin`,
    -  `N` (number of turbines),
    -  `P` (installed capacity, mean over seasons),
    -  `E_ann`, `E_win` (summed over seasons),
    -  `cf_mean` (mean over seasons)
- stored as:

    ```text
    data/3_final_files/summary_files/node_dict_summary3.xlsx
    ```

This gives a compact table you can use to quickly check if your node-level outputs look reasonable across years and scenarios.


