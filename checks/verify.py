"""Compare the standalone checks with the public expected outputs."""
import argparse
import json
from pathlib import Path
import subprocess
import sys

base = Path(__file__).resolve().parent
parser = argparse.ArgumentParser()
parser.add_argument("--data", type=Path, help="folder of Zheng et al. Fig1 through Fig4 CSVs")
args = parser.parse_args()


def run(script, *paths):
    return json.loads(subprocess.check_output([sys.executable, "-I", "-B", "-X", "utf8", str(base/script), *paths]))


expected = json.loads((base/"expected.json").read_bytes())
if run("check.py") != expected:
    raise SystemExit("Public algebra differs from expected.json")
print("PASS: exact loop and energy identities match expected.json")
test = json.loads((base/"ev-st-010.json").read_bytes())
if run("pair.py") != test["phase_pair"]:
    raise SystemExit("Phase-rate identities differ")
data = test["clocks"]
baseline = run("clock.py")
if baseline != {k: data[k] for k in ("reference","systematic_supplied","table_correction","table_rss")}:
    raise SystemExit("Reference or budget differs")
print("PASS: EV-ST-010 exact mode identities, benchmark and printed budget")
if args.data is not None:
    if run("clock.py", args.data.resolve()) != data:
        raise SystemExit("Processed data reduction differs")
    print("PASS: four processed tables match ev-st-010.json")
else:
    print("SKIP: table reduction requires --data with four original CSVs")
if run("period.py") != json.loads((base/"period.json").read_bytes()):
    raise SystemExit("Period certificate differs from period.json")
print("PASS: EV-ST-011 period coefficient bounds match period.json")
if run("sites.py") != json.loads((base/"sites.json").read_bytes()):
    raise SystemExit("Site algebra differs from sites.json")
print("PASS: EV-ST-012 site identities match sites.json")
if run("returns.py") != json.loads((base/"returns.json").read_bytes()):
    raise SystemExit("Timing bounds differ from returns.json")
print("PASS: EV-ST-013 conditional timing bounds match returns.json")
if run("texture.py") != json.loads((base/"texture.json").read_bytes()):
    raise SystemExit("Directional geometry differs from texture.json")
print("PASS: EV-ST-014 directional geometry matches texture.json")
if run("drift.py") != json.loads((base/"drift.json").read_bytes()):
    raise SystemExit("Drift identities differ from drift.json")
print("PASS: EV-ST-015 drift identities match drift.json")
if run("reversal.py") != json.loads((base/"reversal.json").read_bytes()):
    raise SystemExit("Reversal identities differ from reversal.json")
print("PASS: EV-ST-016 reversal identities match reversal.json")
if run("torus.py") != json.loads((base/"torus.json").read_bytes()):
    raise SystemExit("Torus identities differ from torus.json")
print("PASS: EV-ST-017 torus identities match torus.json")
if run("resonance.py") != json.loads((base/"resonance.json").read_bytes()):
    raise SystemExit("Resonance identities differ from resonance.json")
print("PASS: EV-ST-018 resonance identities match resonance.json")
if run("counterflow.py") != json.loads((base/"counterflow.json").read_bytes()):
    raise SystemExit("Conditional drift identities differ from counterflow.json")
print("PASS: EV-ST-019 conditional drift identities match counterflow.json")
if run("paired.py") != json.loads((base/"paired.json").read_bytes()):
    raise SystemExit("Paired recurrence differs from paired.json")
print("PASS: EV-ST-020 paired recurrence matches paired.json")
if run("moments.py") != json.loads((base/"moments.json").read_bytes()):
    raise SystemExit("Backward moments differ from moments.json")
print("PASS: EV-ST-021 backward moments match moments.json")
if run("events.py") != json.loads((base/"events.json").read_bytes()):
    raise SystemExit("Event inequalities differ from events.json")
print("PASS: EV-ST-022 event inequalities match events.json")
if run("strip.py") != json.loads((base/"strip.json").read_bytes()):
    raise SystemExit("Spatial count tests differ from strip.json")
print("PASS: EV-ST-023 spatial count tests match strip.json")
if run("transfer.py") != json.loads((base/"transfer.json").read_bytes()):
    raise SystemExit("Transfer identities differ from transfer.json")
print("PASS: EV-ST-024 transfer identities match transfer.json")
if run("packets.py") != json.loads((base/"packets.json").read_bytes()):
    raise SystemExit("Packet response differs from packets.json")
print("PASS: EV-ST-025 overlap and point response match packets.json")
if run("phases.py") != json.loads((base/"phases.json").read_bytes()):
    raise SystemExit("Phase scores differ from phases.json")
print("PASS: EV-QC-001 phase scores match phases.json")

if run("choices.py") != json.loads((base/"choices.json").read_bytes()):
    raise SystemExit("Projected centers differ from choices.json")
print("PASS: EV-QC-002 four settings match choices.json")

if run("sampling.py") != json.loads((base/"sampling.json").read_bytes()):
    raise SystemExit("Sampling laws differ from sampling.json")
print("PASS: EV-QC-003 three laws match sampling.json")

if run("trials.py") != json.loads((base/"trials.json").read_bytes()):
    raise SystemExit("CHSH trial controls differ from trials.json")
print("PASS: EV-QC-004 CHSH trial controls match trials.json")

if run("ceilings.py") != json.loads((base/"ceilings.json").read_bytes()):
    raise SystemExit("CHSH ceilings differ from ceilings.json")
print("PASS: EV-QC-005 CHSH ceilings match ceilings.json")

if run("window.py") != json.loads((base/"window.json").read_bytes()):
    raise SystemExit("Clock operating intervals differ from window.json")
print("PASS: EV-ST-026 conditional exit and timing checks match window.json")

if run("harmonic.py") != json.loads((base/"harmonic.json").read_bytes()):
    raise SystemExit("Translation identities differ from harmonic.json")
print("PASS EV-MA-001 conditional detector and curvature identities")

if run("cutoffs.py") != json.loads((base/"cutoffs.json").read_bytes()):
    raise SystemExit("Cutoff comparison differs from cutoffs.json")
print("PASS EV-MA-002 conditional curvature intervals and Fourier count")

if run("fifth.py") != json.loads((base/"fifth.json").read_bytes()):
    raise SystemExit("Fifth harmonic comparison differs from fifth.json")
print("PASS EV-MA-003 detector identity, Fourier count and conditional step ratio")

if run("increments.py") != json.loads((base/"increments.json").read_bytes()):
    raise SystemExit("Paired changes differ from increments.json")
print("PASS EV-MA-004 step ordering, grid counts and highest pair control")

if run("feasible.py") != json.loads((base/"feasible.json").read_bytes()):
    raise SystemExit("Exact constraint feasibility differs from feasible.json")
print("PASS EV-MA-005 exact balance and conditional energy excess")
if run("balance.py") != json.loads((base/"balance.json").read_bytes()):
    raise SystemExit("Minimum compensation differs from balance.json")
print("PASS EV-MA-006 conditional optimal ratios and crossing")

if run("linear.py") != json.loads((base/"linear.json").read_bytes()):
    raise SystemExit("Linear inventory or algebra differs from linear.json")
print("PASS EV-MA-007 physical mask inventory and algebra controls")

if run("cubic.py") != json.loads((base/"cubic.json").read_bytes()):
    raise SystemExit("Cubic projection differs from cubic.json")
print("PASS EV-MA-008 conditional resonant mean and controls")

if run("shape.py") != json.loads((base/"shape.json").read_bytes()):
    raise SystemExit("Shape selection differs from shape.json")
print("PASS EV-MA-009 transverse selection and cubic controls")

if run("quartic.py") != json.loads((base/"quartic.json").read_bytes()):
    raise SystemExit("Quartic controls differ from quartic.json")
print("PASS EV-MA-010 quartic inventory and bracket controls")

if run("lifetimes.py") != json.loads((base/"lifetimes.json").read_bytes()):
    raise SystemExit("Time bounds differ from lifetimes.json")
print("PASS EV-MA-011 conditional time comparison and crossings")

if run("bands.py") != json.loads((base/"bands.json").read_bytes()):
    raise SystemExit("Band comparison differs from bands.json")
print("PASS EV-MA-012 conditional coupling signs and improved time ratio")

if run("tracking.py") != json.loads((base/"tracking.json").read_bytes()):
    raise SystemExit("Texture tracking differs from tracking.json")
print("PASS EV-MA-013 conditional separation and lifted position bounds")

if run("triads.py") != json.loads((base/"triads.json").read_bytes()):
    raise SystemExit("Cubic axial comparison differs from triads.json")
print("PASS EV-MA-014 offset geometry, conditional cubic gaps and nonlinear bounds")

if run("quartets.py") != json.loads((base/"quartets.json").read_bytes()):
    raise SystemExit("Quartic angular comparison differs from quartets.json")
print("PASS EV-MA-015 quartic sectors, conditional slacks and angular bounds")

if run("endpoint.py") != json.loads((base/"endpoint.json").read_bytes()):
    raise SystemExit("Ordinary angular mean differs from endpoint.json")
print("PASS EV-MA-016 formal cubic forces and conditional endpoint limits")

if run("phase_window.py") != json.loads((base/"phase_window.json").read_bytes()):
    raise SystemExit("Phase comparison differs from phase_window.json")
print("PASS EV-MA-017 harmonic labels, uniform budget and return contrast")

if run("harmonic18.py") != json.loads((base/"harmonic18.json").read_bytes()):
    raise SystemExit("Density check differs from harmonic18.json")
print("PASS EV-MA-018 density controls, axial harmonics and error bounds")

if run("fit19.py") != json.loads((base/"fit19.json").read_bytes()):
    raise SystemExit("Translation fit differs from fit19.json")
print("PASS EV-MA-019 translation controls, projection and uniform residual budget")

if run("pair20.py") != json.loads((base/"pair20.json").read_bytes()):
    raise SystemExit("Half-period fit differs from pair20.json")
print("PASS EV-MA-020 direct fit, moving reference and node controls")
