#!/bin/bash
# Download Muller2025 seafloor age grids every 5 Myr (0-1800 Ma) into the current directory.
base="https://repo.gplates.org/webdav/PlateModel_Age_SR_Grids/Muller_etal_2025/SeafloorAge"
seq 0 5 1800 | xargs -P 6 -I{} sh -c 'f="SEAFLOOR_AGE_grid_{}.00Ma.nc"; [ -s "$f" ] || curl -sS -m 300 --retry 3 -o "$f" "'"$base"'/$f"'
echo done
