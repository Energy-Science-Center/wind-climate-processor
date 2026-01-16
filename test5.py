import zarr

store = zarr.DirectoryStore("C:/Users/jspaete/Downloads/wind/wind_power_rcp26.zarr")
root = zarr.open(store, mode="r")
arr = root["E-92_2350"]

broken = []

for k in arr._store:
    if k.startswith(arr.path):
        try:
            arr._compressor.decode(store[k])
        except Exception:
            broken.append(k)

print("Broken files:")
for b in broken:
    print(b)
