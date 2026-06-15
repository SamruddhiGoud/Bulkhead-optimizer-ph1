import json

with open("rcv_model.json", "r") as f:
    data = json.load(f)

new_depth = 3.5   # bulkhead deck height (metres)

for station in data["stations"]:
    old_depth = station["depth"]
    station["depth"] = new_depth
    # Keep the original polygon but clip any points above new_depth
    poly = station["polygon"]
    new_poly = []
    for y, z in poly:
        if z > new_depth:
            # bring down to new depth at same y
            new_poly.append([y, new_depth])
        else:
            new_poly.append([y, z])
    # Also add the top horizontal line at new_depth if not present
    y_min = min(p[0] for p in new_poly)
    y_max = max(p[0] for p in new_poly)
    top_exists = any(abs(p[1] - new_depth) < 0.001 for p in new_poly)
    if not top_exists:
        new_poly.append([y_min, new_depth])
        new_poly.append([y_max, new_depth])
    station["polygon"] = new_poly

# Update source bounds
data["source"]["deck_edge_depth_m"] = new_depth
data["source"]["draft_note"] = "Depth set to bulkhead deck height 3.5 m"

with open("rcv_model_bhd_3.5.json", "w") as f:
    json.dump(data, f, indent=2)

print("Patched JSON saved as rcv_model_bhd_3.5.json")