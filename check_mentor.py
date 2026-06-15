from pathlib import Path
from inland_optimizer_2comp import load_model, assess_case_inland, DamageCase, compartment_volume, compartment_centroid

model = load_model(Path("rcv_model_bhd_3.5.json"))

# Mentor's bulkheads including ends (-1 and 74)
bulkheads = [-1.0, 2.0, 10.5, 17.5, 21.5, 33.0, 43.0, 51.0, 60.0, 65.0, 69.5, 74.0]
compartments = []
for i in range(len(bulkheads)-1):
    x0, x1 = bulkheads[i], bulkheads[i+1]
    vol = compartment_volume(model, x0, x1)
    cent = compartment_centroid(model, x0, x1)
    compartments.append((x0, x1, vol, cent))

# Single compartments
print("Single compartments:")
for i, (x0, x1, vol, cent) in enumerate(compartments):
    damage = DamageCase(id=f"Mentor{i}", x0=x0, x1=x1, side="full", volume_m3=vol, centroid=cent)
    res = assess_case_inland(model, damage)
    status = "PASS" if res.overall_pass else "FAIL"
    print(f"  {i}: {x0:.1f}–{x1:.1f} m (len={x1-x0:.1f}) – {status}")
    if not res.overall_pass:
        print(f"      Reasons: {res.reasons}")

# Adjacent pairs
print("\nAdjacent pairs (two‑compartment):")
for i in range(len(compartments)-1):
    x0 = compartments[i][0]
    x1 = compartments[i+1][1]
    vol = compartment_volume(model, x0, x1)
    cent = compartment_centroid(model, x0, x1)
    damage = DamageCase(id=f"Pair{i}", x0=x0, x1=x1, side="full", volume_m3=vol, centroid=cent)
    res = assess_case_inland(model, damage)
    status = "PASS" if res.overall_pass else "FAIL"
    print(f"  {i}: {x0:.1f}–{x1:.1f} m (len={x1-x0:.1f}) – {status}")
    if not res.overall_pass:
        print(f"      Reasons: {res.reasons}")