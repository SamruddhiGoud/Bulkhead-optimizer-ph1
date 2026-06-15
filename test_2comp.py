from pathlib import Path
from inland_optimizer_final import load_model, assess_case_inland, DamageCase, compartment_volume, compartment_centroid

# Load the model
model = load_model(Path("rcv_model_bhd_3.5.json"))

# Final bulkheads from your optimisation
bulkheads = [-1.0, 8.375, 17.75, 36.5, 55.25, 64.625, 74.0]

# Create compartments list
compartments = []
for i in range(len(bulkheads)-1):
    x0, x1 = bulkheads[i], bulkheads[i+1]
    vol = compartment_volume(model, x0, x1)
    cent = compartment_centroid(model, x0, x1)
    compartments.append((x0, x1, vol, cent))

# Test all adjacent pairs (two consecutive compartments)
print("Two-compartment damage stability check\n")
all_pass = True
for i in range(len(compartments)-1):
    x0 = compartments[i][0]
    x1 = compartments[i+1][1]   # combine compartment i and i+1
    vol = compartment_volume(model, x0, x1)
    cent = compartment_centroid(model, x0, x1)
    damage = DamageCase(id=f"Pair{i}", x0=x0, x1=x1, side="full", volume_m3=vol, centroid=cent)
    result = assess_case_inland(model, damage)
    status = "PASS" if result.overall_pass else "FAIL"
    print(f"Compartments {i} & {i+1} ({x0:.2f} to {x1:.2f} m): {status}")
    if not result.overall_pass:
        print(f"  Reasons: {result.reasons}")
        all_pass = False

if all_pass:
    print("\nAll adjacent compartment pairs satisfy 2-compartment status.")
else:
    print("\nTwo-compartment status NOT satisfied.")